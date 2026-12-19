#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <cstdio>
#include <utility>

namespace spatial_median_lq {
using std::vector;
using std::size_t;
using Vec = vector<double>;
using RNG = std::mt19937_64;

struct Degenerate : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct Matrix {
    int rows, cols;
    Vec a;
    Matrix(int m,int n) : rows(m),cols(n),a(size_t(m)*n) {}
    double* operator[](int i) {return a.data()+size_t(i)*cols;}
    const double* operator[](int i) const {return a.data()+size_t(i)*cols;}
};

// Row-major matrix multiplication, blocked over draws and coordinates.
void product(const Matrix &x, const Matrix &y, Matrix &z){
    int m=x.rows,k=x.cols,n=y.cols;
    constexpr int mr=6, nr=16;
    int i=0;
    for(;i+mr<=m;i+=mr){
        int j=0;
        for(;j+nr<=n;j+=nr){
            alignas(64) double acc[mr][nr]={};
            for(int h=0;h<k;++h){
                const double *yh=y[h]+j;
                for(int r=0;r<mr;++r){
                    const double u=x[i+r][h];
                    for(int t=0;t<nr;++t) acc[r][t]+=u*yh[t];
                }
            }
            for(int r=0;r<mr;++r) std::copy_n(acc[r],nr,z[i+r]+j);
        }
        if(j<n) for(int r=0;r<mr;++r){
            std::fill(z[i+r]+j,z[i+r]+n,0.);
            for(int h=0;h<k;++h){
                const double u=x[i+r][h];
                for(int t=j;t<n;++t) z[i+r][t]+=u*y[h][t];
            }
        }
    }
    for(;i<m;++i){
        std::fill_n(z[i],n,0.);
        for(int h=0;h<k;++h){
            const double u=x[i][h];
            for(int t=0;t<n;++t) z[i][t]+=u*y[h][t];
        }
    }
}

// For every sign draw b compute the exact k-th order statistic of
// |s_bi*x_ij - s_bh*x_hj|, i>h, with k=ceil(n*(n-1)/4).
// The trial interval accelerates selection only. Every draw is checked
// against integer rank bounds and the interval is widened until valid.
Matrix pqr(const Matrix& x,const Matrix& sign) {
    const int n=x.rows,p=x.cols,m=sign.rows;
    const size_t k=(size_t(n)*(n-1)/2+1)/2;
    Matrix q(m,p);
    if(n>244){ // Keep 16-bit counters in the batched branch in range.
        Vec d(size_t(n)*(n-1)/2);
        for(int b=0;b<m;++b) for(int j=0;j<p;++j){
            size_t t=0;
            for(int i=1;i<n;++i) for(int h=0;h<i;++h)
                d[t++]=std::abs(sign[b][i]*x[i][j]-sign[b][h]*x[h][j]);
            std::nth_element(d.begin(),d.begin()+k-1,d.end());
            if(!(d[k-1]>0)) throw Degenerate("Zero PQR scale.");
            q[b][j]=1./(d[k-1]*d[k-1]);
        }
        return q;
    }
    using Short=std::int16_t;
    const int stride=(m+31)/32*32;
    vector<Short> z(n*stride),prefix((n+1)*stride),rem(stride);
    vector<std::uint16_t> index(stride);
    vector<std::pair<double,int>> ordered(n);
    struct Pair {double d; Short i,h,mask;};
    vector<Pair> candidates;
    candidates.reserve(8*n);
    Vec a(n);
    for(int j=0;j<p;++j){
        for(int i=0;i<n;++i) ordered[i]={std::abs(x[i][j]),i};
        std::sort(ordered.begin(),ordered.end());
        for(int i=0;i<n;++i){
            a[i]=ordered[i].first;
            int row=ordered[i].second;
            Short neg=x[row][j]<0;
            for(int b=0;b<m;++b){
                z[i*stride+b]=neg^(sign[b][row]<0);
                prefix[(i+1)*stride+b]=prefix[i*stride+b]+z[i*stride+b];
            }
        }
        if(!(a.back()>0)) throw Degenerate("Zero PQR scale.");
        // Pool both possible distances, a_i-a_h and a_i+a_h, solely
        // to find a short starting interval. Their count is monotone.
        double center=a[n/2]*1.5;
        if(center<=0) center=a.back();
        for(int it=0;it<4;++it){
            int left=0,right=n,cnt=0;
            for(int i=0;i<n;++i){
                while(left<i && a[i]-a[left]>center) ++left;
                while(right>0 && a[i]+a[right-1]>center) --right;
                cnt+=i-left+std::min(i,right);
            }
            center*=std::max(.3,1.+(2.*k-cnt)/(2.*k));
        }
        double span=4.*center/n;
        for(int trial=0;;++trial,span*=2){
            double lo=trial<5 ? center-span : -1.;
            double hi=trial<5 ? center+span : 2.*a.back();
            if(lo<0) lo=-1.;
            candidates.clear();
            std::fill(rem.begin(),rem.end(),Short(k));
            int dl=0,dh=0,sl=n,sh=n,certain=0;
            for(int i=0;i<n;++i){
                while(dl<i && a[i]-a[dl]>lo) ++dl;
                while(dh<i && a[i]-a[dh]>hi) ++dh;
                while(sl>0 && a[i]+a[sl-1]>lo) --sl;
                while(sh>0 && a[i]+a[sh-1]>hi) --sh;
                const int sure=std::min(sl,i);
                certain+=sure;
                // Both distances <= lo for h<sure. For the range
                // [first,i), only the difference counts, hence equal
                // signs on the corresponding sorted magnitudes.
                const int first=std::max(dl,sure);
                if(first<i){
                    const Short len=Short(i-first);
                    for(int b=0;b<stride;++b){
                        Short num=prefix[i*stride+b]-prefix[first*stride+b];
                        rem[b]-=z[i*stride+b]?num:len-num;
                    }
                }
                for(int h=dh;h<dl;++h) candidates.push_back({a[i]-a[h],Short(i),Short(h),1});
                for(int h=sure;h<std::min(i,sh);++h) candidates.push_back({a[i]+a[h],Short(i),Short(h),0});
            }
            if(*std::min_element(rem.begin(),rem.begin()+m)<=certain) continue;
            for(auto& r:rem) r-=certain;
            std::sort(candidates.begin(),candidates.end(),[](const Pair& u,const Pair& v){return u.d<v.d;});
            std::fill(index.begin(),index.end(),std::uint16_t(0));
            for(size_t h=0;h<candidates.size();++h){
                const Pair& c=candidates[h];
                const Short* u=z.data()+int(c.i)*stride;
                const Short* v=z.data()+int(c.h)*stride;
                // A difference is selected for equal effective signs,
                // a sum for opposite signs. Stop updating the index
                // when the integer count reaches the target rank.
                for(int b=0;b<stride;++b){
                    if(rem[b]>0) index[b]=std::uint16_t(h);
                    rem[b]-=(u[b]^v[b]^c.mask);
                }
            }
            if(*std::max_element(rem.begin(),rem.begin()+m)>0) continue;
            for(int b=0;b<m;++b){
                double c=candidates[index[b]].d;
                if(!(c>0)) throw Degenerate("Zero PQR scale.");
                q[b][j]=1./(c*c);
            }
            break;
        }
    }
    // The RMS normalization cancels in all fitted scores.
    return q;
}

// On a line the median set either contains a segment or is a data point.
// Both cases have zero scores. Positive PQR scales guarantee a varying
// first coordinate, and diagonal rescaling preserves collinearity.
bool collinear(const Matrix& x,const double* signs) {
    auto diff=[&](int i,int j)->long double {
        return static_cast<long double>(signs[i])*x[i][j]-signs[0]*x[0][j];
    };
    int k=1;
    while(k<x.rows && diff(k,0)==0) ++k;
    if(k==x.rows) return true;
    const long double pivot=diff(k,0);
    constexpr double tol=32*std::numeric_limits<double>::epsilon();
    for(int i=1;i<x.rows;++i) if(i!=k) {
        const long double t=diff(i,0);
        for(int j=1;j<x.cols;++j) {
            const long double a=pivot*diff(i,j), b=t*diff(k,j);
            if(std::abs(a-b)>tol*(std::abs(a)+std::abs(b))) return false;
        }
    }
    return true;
}

// Exceptional draws can include an observation at zero or two parallel
// lines produced by sign changes of collinear data. Test the spatial
// subgradient at every observation before fitting in PQR coordinates.
void exceptional_fit(const Matrix& x,const double* signs,const double* q,double* coeff) {
    const int n=x.rows,p=x.cols;
    Matrix y(n,p);
    Vec m(p),d(p),w(n);
    for(int i=0;i<n;++i) for(int j=0;j<p;++j){
        y[i][j]=signs[i]*x[i][j]*std::sqrt(q[j]);
        m[j]+=std::abs(coeff[i])*y[i][j];
    }
    for(int k=-n;k<2000;++k){
        const double* z=k<0?y[n+k]:m.data();
        std::fill(d.begin(),d.end(),0.);
        double den=0,objective=0;
        int ties=0;
        for(int i=0;i<n;++i){
            double r2=0;
            for(int j=0;j<p;++j) r2+=std::pow(y[i][j]-z[j],2);
            if(!r2){ ++ties; w[i]=0; continue; }
            objective+=std::sqrt(r2);
            den+=(w[i]=1./std::sqrt(r2));
            for(int j=0;j<p;++j) d[j]+=(y[i][j]-z[j])*w[i];
        }
        const double norm2=std::inner_product(d.begin(),d.end(),d.begin(),0.);
        const double tol=ties?32*std::numeric_limits<double>::epsilon():1.e-11;
        if(std::sqrt(norm2)<=ties+tol*n){
            for(int i=0;i<n;++i) coeff[i]=ties?0.:signs[i]*w[i]/den;
            return;
        }
        if(k<0) continue;
        if(ties){
            // Modified Weiszfeld step away from a nonoptimal observation.
            const double step=(1.-ties/std::sqrt(norm2))/den;
            for(int j=0;j<p;++j) m[j]+=step*d[j];
            continue;
        }
        // Alternate ordinary steps with safeguarded steps along the
        // same direction, using the curvature of the distance sum.
        double curvature=0;
        for(int i=0;i<n;++i){
            double dot=0;
            for(int j=0;j<p;++j) dot+=(y[i][j]-z[j])*d[j];
            curvature+=w[i]*(1.-std::pow(w[i]*dot,2)/norm2);
        }
        double step=k%2?1./den:1./std::max(curvature,1.e-12*den);
        while(step>1./den){
            double value=0;
            for(int i=0;i<n;++i){
                double r2=0;
                for(int j=0;j<p;++j) r2+=std::pow(y[i][j]-z[j]-step*d[j],2);
                value+=std::sqrt(r2);
            }
            if(value<=objective) break;
            step*=.5;
        }
        for(int j=0;j<p;++j) m[j]+=std::max(step,1./den)*d[j];
    }
    throw std::runtime_error("Median iteration failed to converge.");
}

// Refitted spatial medians. For each draw b, q[b] contains its own
// inverse squared PQR scales. They are held fixed during iteration.
int fit(const Matrix& x,const Matrix& sign,Matrix& coeff) {
    int n=x.rows,p=x.cols,m=sign.rows;
    Matrix q=pqr(x,sign),xt(p,n),xt2(p,n),base(m,n),h(m,n),mu(m,p);
    for(int i=0;i<n;++i) for(int j=0;j<p;++j){
        xt[j][i]=x[i][j];xt2[j][i]=x[i][j]*x[i][j];
    }
    product(q,xt2,base);
    vector<int> done(m);
    Vec norm(m);
    const bool zero_row=std::find(base[0],base[0]+n,0.)!=base[0]+n;
    for(int b=0;b<m;++b){
        if(collinear(x,sign[b])){
            std::fill_n(coeff[b],n,0.);
            done[b]=1;
            continue;
        }
        if(zero_row){
            std::fill_n(coeff[b],n,0.);
            exceptional_fit(x,sign[b],q[b],coeff[b]);
            done[b]=1;
            continue;
        }
        double den=0;
        for(int i=0;i<n;++i){
            coeff[b][i]=sign[b][i]/std::sqrt(base[b][i]);
            den+=std::abs(coeff[b][i]);
        }
        for(int i=0;i<n;++i) coeff[b][i]/=den;
    }
    for(int it=1;it<=500;++it){
        product(coeff,x,mu);
        for(int b=0;b<m;++b){
            double dist=0;
            for(int j=0;j<p;++j){
                double t=mu[b][j];
                mu[b][j]=t*q[b][j];
                dist+=t*mu[b][j];
            }
            norm[b]=dist;
        }
        product(mu,xt,h);
        bool finished=true;
        for(int b=0;b<m;++b) if(!done[b]){
            double den=0,maxdiff=0;
            for(int i=0;i<n;++i){
                double r2=base[b][i]-2*sign[b][i]*h[b][i]+norm[b];
                if(!(r2>1e-14*base[b][i])) throw Degenerate("Degenerate residual distance.");
                h[b][i]=sign[b][i]/std::sqrt(r2);
                den+=std::abs(h[b][i]);
            }
            for(int i=0;i<n;++i){
                const double val=h[b][i]/den;
                maxdiff=std::max(maxdiff,std::abs(val/coeff[b][i]-1));
                coeff[b][i]=val;
            }
            if(maxdiff<=1e-9) done[b]=1;
            else finished=false;
        }
        if(finished) return it;
    }
    for(int b=0;b<m;++b) if(!done[b]) exceptional_fit(x,sign[b],q[b],coeff[b]);
    return 500;
}

// The first eight entries are the tests. The remaining entries are
// intermediate quantities for ZWS (U26) and HXWP (UM26).
enum { Q2,Q4,Q6,QMAX,C2I,CALL,U26,UM26,K,U2=K,U6,UM2,UM6,COUNT };
using Scores=std::array<Vec,COUNT>;

void powers(const Matrix& num,const Matrix& den,Scores& st){
    for(int b=0;b<num.rows;++b){
        double s2=0,s4=0,s6=0,tmax=0;
        const double* d=den[b];
        for(int j=0;j<num.cols;++j){
            double t2=d[j]>0 ? num[b][j]*num[b][j]/d[j] : 0.;
            s2+=t2; s4+=t2*t2; s6+=t2*t2*t2;
            tmax=std::max(tmax,t2);
        }
        st[Q2][b]=s2; st[Q4][b]=s4; st[Q6][b]=s6; st[QMAX][b]=tmax;
    }
}

void statistics(const Matrix& x,const Matrix& sign,Scores& st,int& iterations, bool compare) {
    const int n=x.rows,p=x.cols,m=sign.rows;
    Matrix a(m,n),x2(n,p),num(m,p),den(m,p);
    try {
        iterations=fit(x,sign,a);
    } catch (const Degenerate&) {
        // Isolate exceptional sign draws and use the paper's zero-score
        // convention only on those draws. Other rows retain their own fits.
        for (int b=0;b<m;++b) {
            Matrix one(1,n), coef(1,n);
            std::copy_n(sign[b],n,one[0]);
            try {
                iterations=std::max(iterations,fit(x,one,coef));
                std::copy_n(coef[0],n,a[b]);
            } catch (const Degenerate&) {
                std::fill_n(a[b],n,0.);
            }
        }
    }
    product(a,x,num);
    for(double &v:a.a) v*=v;
    for(int i=0;i<n;++i) for(int j=0;j<p;++j){
        x2[i][j]=x[i][j]*x[i][j];
    }
    product(a,x2,den);
    powers(num,den,st);
    if (!compare) return;
    // Newton identities for raw-mean and spatial-sign U statistics.
    // Positive, draw-independent normalizers have no effect on the ranks.
    auto distinct_products = [&](bool spatial,int second,int sixth){
        Matrix u(n,p),u3(n,p),u5(n,p),v5(m,p);
        Vec v2(p),v4(p),v6(p);
        for(int i=0;i<n;++i){
            if (spatial && std::accumulate(x2[i],x2[i]+p,0.)==0)
                throw std::runtime_error("ZWS is undefined for a zero observation. Use compare = FALSE.");
            double scale=spatial?std::sqrt(p/std::accumulate(x2[i],x2[i]+p,0.)):1.;
            for(int j=0;j<p;++j){
                double y=x[i][j]*scale,q=y*y;
                u[i][j]=y; u3[i][j]=y*q; u5[i][j]=y*q*q;
                v2[j]+=q; v4[j]+=q*q; v6[j]+=q*q*q;
            }
        }
        product(sign,u,num);
        product(sign,u3,den); product(sign,u5,v5);
        for(int b=0;b<m;++b){
            double t2=0,t6=0;
            for(int j=0;j<p;++j){
                double x1=num[b][j],x2j=v2[j],x3=den[b][j],x4=v4[j],x5=v5[b][j],x6=v6[j];
                double e2=(x1*x1-x2j)/2;
                double e3=(e2*x1-x1*x2j+x3)/3;
                double e4=(e3*x1-e2*x2j+x1*x3-x4)/4;
                double e5=(e4*x1-e3*x2j+e2*x3-x1*x4+x5)/5;
                double e6=(e5*x1-e4*x2j+e3*x3-e2*x4+x1*x5-x6)/6;
                t2+=e2; t6+=e6;
            }
            st[second][b]=t2; st[sixth][b]=t6;
        }
    };
    distinct_products(true,U2,U6);
    distinct_products(false,UM2,UM6);
}

double combine(double a,double b,double c,double d){
    std::array<double,4> v={a,b,c,d};
    std::sort(v.begin(),v.end());
    return ((v[0]+v[3])+(v[1]+v[2]))/4.;
}
struct Output {
    std::array<int,K> rank;
    std::array<double,K> stat;
    int iterations;
};
Output test(const Matrix& x,int m,RNG& rng,bool compare){
    int n=x.rows;
    Scores s;
    for(auto &v:s) v.resize(m);
    Output out{};
    const int batch=std::min(200,std::max(1,4000000/std::max(n,x.cols)));
    for(int first=0;first<m;first+=batch){
        const int take=std::min(m-first,batch);
        Matrix sign(take,n);
        for(int b=0;b<take;++b) for(int i=0;i<n;++i)
            sign[b][i]=(first+b==0 || (rng()&1)) ? 1. : -1.;
        Scores tmp;
        for(auto& v:tmp) v.resize(take);
        int iter=0;
        statistics(x,sign,tmp,iter,compare);
        out.iterations=std::max(out.iterations,iter);
        for(int k=0;k<COUNT;++k) {
            for (double z:tmp[k]) if (!std::isfinite(z))
                throw std::runtime_error("Non-finite statistic. Check column magnitudes.");
            std::copy(tmp[k].begin(),tmp[k].end(),s[k].begin()+first);
        }
    }
    std::array<vector<int>,COUNT> r;
    // Fixed, one-based permutation slots make tie-breaking reproducible
    // across implementations using the same seeds. Advance unused slots
    // by shuffling alone, without computing any additional statistics.
    int slot=0;
    vector<int> order(m);
    auto rank_at = [&](int k,int target){
        if(target<=slot) throw std::logic_error("Unordered tie-breaking slots.");
        while(slot<target){
            std::iota(order.begin(),order.end(),0);
            std::shuffle(order.begin(),order.end(),rng);
            ++slot;
        }
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return s[k][i]>s[k][j];});
        r[k].resize(m);
        for(int i=0;i<m;++i) r[k][order[i]]=i+1;
    };
    rank_at(Q2,1); rank_at(Q4,2); rank_at(Q6,3); rank_at(QMAX,4);
    if (compare) {rank_at(U2,5); rank_at(U6,7);}
    Vec cot(m+1);
    for(int i=1;i<=m/2;++i){
        cot[i]=1./std::tan(std::acos(-1.)*(i-.5)/m);
        cot[m+1-i]=-cot[i];
    }
    for(int b=0;b<m;++b){
        auto f=[&](int k){return cot[r[k][b]];};
        s[C2I][b]=(f(Q2)+f(QMAX))/2;
        s[CALL][b]=combine(f(Q2),f(Q4),f(Q6),f(QMAX));
    }
    rank_at(C2I,12); rank_at(CALL,13);
    if (compare) {
    rank_at(UM2,19); rank_at(UM6,21);
    for(int b=0;b<m;++b){
        s[U26][b]=-std::min(r[U2][b],r[U6][b])/double(m);
        s[UM26][b]=-std::min(r[UM2][b],r[UM6][b])/double(m);
    }
    rank_at(UM26,24); rank_at(U26,26);
    }
    for(int k=0;k<(compare ? K : 6);++k){
        out.rank[k]=r[k][0];
        out.stat[k]=s[k][0];
    }
    return out;
}

using U64=std::uint64_t;
U64 mix(U64 x){
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
Matrix generate(int n,int p,int s,int law,double rho,double energy,RNG& rng){
    Matrix x(n,p);
    std::normal_distribution<double> norm;
    vector<int> idx(p);
    std::iota(idx.begin(),idx.end(),0);
    std::shuffle(idx.begin(),idx.end(),rng);
    Vec theta(p);
    double a=s?std::sqrt(energy*std::sqrt(double(p))/(double(n)*s)):0.;
    for(int i=0;i<s;++i) theta[idx[i]]=(rng()&1)?a:-a;
    for(int i=0;i<n;++i){
        double tau=1.;
        if(law==1){
            double q=0;
            for(int t=0;t<3;++t){double z=norm(rng);q+=z*z;}
            tau=std::sqrt(3./q);
        } else if(law==2) tau=std::bernoulli_distribution(.1)(rng)?3.:1.;
        double z=0;
        for(int j=0;j<p;++j){
            z=(j==0)?norm(rng):(rho*z+std::sqrt(1-rho*rho)*norm(rng));
            double d=1.+2.*j/(p-1);
            x[i][j]=d*(tau*z+theta[j]);
        }
    }
    return x;
}

// Row-Gram evaluation of the sign-calibrated mean test.
struct Orbit {
    const Matrix& x;
    int n,p,npair;
    Vec qq;
    Matrix prod;
    explicit Orbit(const Matrix& x_):x(x_),n(x.rows),p(x.cols),npair(n*(n+1)/2),qq(p),prod(npair,p){
        int k=0;
        for(int i=0;i<n;++i){
            for(int j=0;j<p;++j) qq[j]+=x[i][j]*x[i][j];
            for(int h=0;h<=i;++h,++k){
                for(int j=0;j<p;++j)prod[k][j]=x[i][j]*x[h][j];
            }
        }
    }
    // Columns of signs contain complete row sign changes, with the observed data first.
    void eval(const Matrix& signs,int offset,int bcount,Vec& sum,Vec& mx,Vec& tr)const{
        int b=bcount;
        Matrix st(n,b),inv(p,b),gram(npair,b),gs(n,b);
        for(int i=0;i<n;++i)for(int l=0;l<b;++l)st[i][l]=signs[offset+l][i];
        Matrix xt(p,n);
        for (int i=0;i<n;++i) for (int j=0;j<p;++j) xt[j][i]=x[i][j];
        product(xt,st,inv);
        double *tot=sum.data()+offset,*ext=mx.data()+offset,*tt=tr.data()+offset;
        for(int j=0;j<p;++j){
            double *u=inv[j];
            for(int l=0;l<b;++l){
                double num=u[l]*u[l],d=qq[j]-num/n;
                if (!(d>0.)) throw std::runtime_error("FJLL requires nonzero variances on every draw. Use compare = FALSE.");
                double t=num/d;
                tot[l]+=t;
                ext[l]=std::max(ext[l],t);
                u[l]=1./d;
            }
        }
        // G = X diag(1/d) X', where d is the vector of signed, centered sums of squares.
        product(prod,inv,gram);
        int k=0;
        for(int i=0;i<n;++i,++k){
            for(int h=0;h<i;++h,++k){
                const double *v=gram[k],*a=st[i],*c=st[h];
                double *y=gs[i],*w=gs[h];
                for(int l=0;l<b;++l){
                    tt[l]+=2*v[l]*v[l];
                    y[l]+=v[l]*c[l];
                    w[l]+=v[l]*a[l];
                }
            }
            const double *v=gram[k],*a=st[i];double *y=gs[i];
            for(int l=0;l<b;++l){tt[l]+=v[l]*v[l]; y[l]+=v[l]*a[l];}
        }
        Vec norm(b),proj(b);
        for(int i=0;i<n;++i){
            for(int l=0;l<b;++l){
                norm[l]+=gs[i][l]*gs[i][l];proj[l]+=st[i][l]*gs[i][l];
            }
        }
        for(int l=0;l<b;++l){
            double v=proj[l]/n;
            tt[l]+=v*v-2*norm[l]/n;
            const double var=2*(tt[l]-double(p)*p/(n-1));
            if(!(var>0)) throw std::runtime_error("Nonpositive variance");
            tot[l]=(tot[l]-(n-1.)*p/(n-3))/std::sqrt(var);
            if(!std::isfinite(tot[l]+ext[l])) throw std::runtime_error("Invalid statistic");
        }
    }
};


// Evaluate one signed row-Gram matrix at a time for larger problems.
void slow_mean(const Matrix& x, const double* signs, double& sum, double& mx) {
    const int n=x.rows,p=x.cols;
    Matrix z(n,p);
    for (int j=0;j<p;++j) {
        double t=0,den=0;
        for(int i=0;i<n;++i) t+=signs[i]*x[i][j];
        for(int i=0;i<n;++i) {
            z[i][j]=signs[i]*x[i][j]-t/n;
            den+=z[i][j]*z[i][j];
        }
        if (!(den>0)) throw std::runtime_error("FJLL requires positive variances.");
        sum+=t*t/den; mx=std::max(mx,t*t/den);
        for(int i=0;i<n;++i) z[i][j]/=std::sqrt(den);
    }
    double tr=0;
    if(n<=p){
        for(int i=0;i<n;++i) for(int h=0;h<=i;++h){
            double g=std::inner_product(z[i],z[i]+p,z[h],0.);
            tr+=(i==h?1.:2.)*g*g;
        }
    } else {
        for(int j=0;j<p;++j) for(int h=0;h<=j;++h) {
            double g=0;
            for(int i=0;i<n;++i)g+=z[i][j]*z[i][h];
            tr+=(h==j?1.:2.)*g*g;
        }
    }
    const double var=2*(tr-double(p)*p/(n-1));
    if(!(var>0)) throw std::runtime_error("Nonpositive variance for FJLL.");
    sum=(sum-(n-1.)*p/(n-3))/std::sqrt(var);
}
std::pair<int,double> mean_rank(const Matrix& x, int m, RNG& rng){
    const int n=x.rows,p=x.cols;
    Vec sum(m),mx(m);
    // Regenerate exactly the same signs as the spatial statistics.
    if (double(n)*(n+1)*p/2<=18000000 && n<=400) {
        Orbit orb(x);
        const int batch=std::max(1,std::min(320,4000000/std::max(p,orb.npair)));
        for(int first=0;first<m;first+=batch){
            int take=std::min(m-first,batch);
            Matrix signs(take,n);
            for(int b=0;b<take;++b) for(int i=0;i<n;++i)
                signs[b][i]=(first+b==0 || (rng()&1)) ? 1. : -1.;
            Vec sums(take),maxima(take),traces(take);
            orb.eval(signs,0,take,sums,maxima,traces);
            std::copy_n(sums.begin(),take,sum.begin()+first);
            std::copy_n(maxima.begin(),take,mx.begin()+first);
        }
    } else {
        Vec signs(n);
        for(int b=0;b<m;++b){
            for(double& sign:signs) sign=(b==0 || (rng()&1)) ? 1. : -1.;
            slow_mean(x,signs.data(),sum[b],mx[b]);
        }
    }
    vector<int> order(m);int slot=0;
    auto descending = [&](const Vec& score,int target){
        while(slot<target){std::iota(order.begin(),order.end(),0);std::shuffle(order.begin(),order.end(),rng);++slot;}
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return score[i]>score[j];});
        vector<int> ranks(m);for(int i=0;i<m;++i)ranks[order[i]]=i+1;
        return ranks;
    };
    auto rs=descending(sum,27),rm=descending(mx,28);
    Vec joint(m);for(int j=0;j<m;++j)joint[j]=-std::min(rs[j],rm[j]);
    auto rc=descending(joint,29);
    return {rc[0],-joint[0]/m};
}

// Original asymptotic calibration in Feng et al. (2024), Section 3.1.
// slow_mean uses sample covariance with divisor n.  This calculation
// is separate from the sign-calibrated comparison in mean_rank.
std::pair<double,double> fjll_asymptotic(const Matrix& x) {
    Vec signs(x.rows,1.);
    double sum=0., mx=0.;
    slow_mean(x,signs.data(),sum,mx);
    const double logp=std::log(double(x.cols));
    const double z=mx-2.*logp+std::log(logp);
    const double p_sum=0.5*std::erfc(sum/std::sqrt(2.));
    const double p_max=-std::expm1(-std::exp(-z/2.)/std::sqrt(std::acos(-1.)));
    const double u=std::min(p_sum,p_max);
    // Under the asymptotic null, the minimum has cdf 1 - (1 - u)^2.
    return {u*(2.-u),u};
}
} // namespace spatial_median_lq

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

namespace spatial_median_lq {
void compute(SEXP data, const double* arg, double* ans) {
    const int mode=int(arg[0]), n=int(arg[1]), p=int(arg[2]), m=int(arg[3])+1;
    const U64 seed=U64(arg[4]);
    const bool compare=arg[5]!=0;
    if (n<3 || p<2 || m<2 || (compare && n<6))
        throw std::runtime_error("Invalid dimensions for the requested tests.");
    RNG rng(mode==0 ? seed : mix(seed));
    Matrix x(n,p);
    if (mode==2 || mode==3) {
        x=generate(n,p,int(arg[6]),int(arg[7]),arg[8],arg[9],rng);
        if (mode==3) {
            const auto a=fjll_asymptotic(x);
            ans[0]=a.first;
            ans[1]=a.second;
            return;
        }
    } else {
        if (!Rf_isMatrix(data) || TYPEOF(data)!=REALSXP || Rf_ncols(data)!=p || Rf_nrows(data)<n)
            throw std::runtime_error("Incompatible data matrix.");
        const int N=Rf_nrows(data);
        vector<int> idx(N);
        std::iota(idx.begin(),idx.end(),0);
        if (mode==1) std::shuffle(idx.begin(),idx.end(),rng);
        for(int i=0;i<n;++i) for(int j=0;j<p;++j)
            x[i][j]=REAL(data)[idx[i]+size_t(j)*N];
    }
    RNG copy=rng;
    Output result=test(x,m,rng,compare);
    int d=compare?9:6;
    for(int j=0;j<(compare?8:6);++j){
        ans[j]=result.rank[j]/double(m);
        ans[j+d]=result.stat[j];
    }
    if(compare){
        auto a=mean_rank(x,m,copy);
        ans[8]=a.first/double(m);
        ans[8+d]=a.second;
        ans[6+d]*=-1;
        ans[7+d]*=-1;
    }
}
}
extern "C" SEXP C_spatial_median_lq(SEXP data, SEXP args) {
    if (TYPEOF(args)!=REALSXP || XLENGTH(args)!=10)
        Rf_error("Invalid simulation specification.");
    const double* arg=REAL(args);
    for(int j=0;j<10;++j) if(!std::isfinite(arg[j])) Rf_error("Invalid numerical argument.");
    if (arg[0]<0 || arg[0]>3 || arg[0]!=std::floor(arg[0]) ||
        (arg[0]==3 && (arg[1]<6 || arg[6]!=0)) ||
        arg[1]<3 || arg[2]<2 || arg[1]>10000000 ||
        arg[2]>10000000 || arg[1]*arg[2]>2147483647. || arg[3]<1 || arg[3]>10000000 ||
        arg[4]<0 || arg[4]>9007199254740991. || arg[6]<0 || arg[6]>arg[2] ||
        arg[7]<0 || arg[7]>2 || std::abs(arg[8])>=1 || arg[9]<0)
        Rf_error("Invalid argument to native test.");
    const int rows=arg[0]==3 ? 1 : (arg[5]!=0 ? 9 : 6);
    SEXP ans=PROTECT(Rf_allocMatrix(REALSXP,rows,2));
    char msg[512]={0};
    try {spatial_median_lq::compute(data,arg,REAL(ans));}
    catch (const std::exception& e) {std::snprintf(msg,sizeof msg,"%s",e.what());}
    catch (...) {std::snprintf(msg,sizeof msg,"Native calculation failed.");}
    if(msg[0]) {UNPROTECT(1); Rf_error("%s",msg);}
    UNPROTECT(1);
    return ans;
}
extern "C" void attribute_visible R_init_SpatialMedianLq(DllInfo* dll) {
    static const R_CallMethodDef entries[]={
        {"C_spatial_median_lq",reinterpret_cast<DL_FUNC>(&C_spatial_median_lq),2},
        {nullptr,nullptr,0}
    };
    R_registerRoutines(dll,nullptr,entries,nullptr,nullptr);
    R_useDynamicSymbols(dll,FALSE);
    R_forceSymbols(dll,TRUE);
}
