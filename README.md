# SpatialMedianLq

R package for *Higher-Order Aggregation of Spatial Medians for High-Dimensional Location Testing* by Ping Zhao, Xiaoxu Zhang and Long Feng.

Use `spatial_test()` to test the center of a multivariate sample or a matrix of paired differences. Use `paper_report()` to export the paper's tables and power figure immediately. The simulation and empirical analyses can also be run separately from R.

## Installation

```r
install.packages("remotes")  # once
remotes::install_github("flnankai/SpatialMedianLq")
library(SpatialMedianLq)
```

A source installation requires R 4.0 or later and a C++17 compiler. On Windows, use Rtools matching your version of R. All runtime dependencies ship with R. For a downloaded source package, use `install.packages("SpatialMedianLq_1.0.3.tar.gz", repos = NULL, type = "source")`.

## Test your own data

Supply a finite numeric matrix or data frame with one independent observation per row and one variable per column. Under the null, each row is symmetric about `mu`. Use a scalar for a common center or a vector of length `ncol(X)` for a coordinate-specific center.

```r
library(SpatialMedianLq)
set.seed(42)
X <- matrix(rnorm(40 * 100), nrow = 40)
fit <- spatial_test(X, mu = 0, B = 999, seed = 123)
print(fit)
fit$p.value["C246inf"]     # four-component adaptive test
fit$reject["C246inf"]      # decision at alpha = 0.05
fit$statistic["L4"]
as.data.frame(fit)         # method, statistic, p.value and reject
```

| Key | Test |
| --- | --- |
| `L2`, `L4`, `L6` | Sum of second, fourth or sixth powers of the studentized spatial median coordinates |
| `Linf` | Largest squared coordinate |
| `C2inf` | Cauchy combination of `L2` and `Linf` |
| `C246inf` | Cauchy combination of all four components |
| `ZWS`, `HXWP`, `FJLL` | Three comparison procedures included with `compare = TRUE` |

All methods share the same row signs. Each flip changes the sign of an entire centered observation. The observed sample and `B` sign flips give p-values in steps of `1 / (B + 1)`. The six spatial median tests need at least three observations and two variables. Comparisons need at least six observations, nonzero rows for ZWS and positive marginal variances for FJLL. See `?spatial_test` for tie handling and degenerate samples.

For paired observations, align rows by participant and columns by variable before taking `followup - baseline`. The package includes two such matrices of day-14 minus baseline gene set scores.

```r
D <- geo_pairs("GSE48023")
pqr_scale(D)[1:4]
paired <- spatial_test(D, B = 199, seed = 74921538, compare = TRUE)
paired$results
```

## Export the paper results

```r
paths <- paper_report("output/reference")
paths[["figure1"]]
read.csv(paths[["table2"]])
ref <- paper_results()
plot_power(ref$power)
```

These calls use the [installed summaries](inst/extdata) and require no simulation, resampling or network access.

| Paper output | R result | File | Scale |
| --- | --- | --- | --- |
| Table 1 | `ref$table1` | `Table1_Size.csv` | Size in percent |
| Figure 1 | `ref$power` | `Fig1_Power.csv`, `Fig1_Power.pdf` | Power in proportions, plotted as percentages |
| Table 2 | `ref$table2` | `Table2_Full.csv` | Full-cohort p-values |
| Table 3 | `ref$table3` | `Table3_Rates.csv` | Subset rejection rates in percent |
| Text after Table 1 | `reproduce_fjll()` | `FJLL_asymptotic_size.csv` | Rejection counts and percentages |

## Reproduce the simulations

Choose `"reference"` (the default) to read the stored summaries, `"quick"` to run a short example or `"full"` to recompute the article settings. Leave `output_dir` unset to work in memory. Choose a separate output directory for each run because files of the same name are replaced.

```r
size <- reproduce_simulations("quick", experiment = "size")
power <- reproduce_simulations("quick", experiment = "power")
size$table1
plot_power(power$power)

# Table 1 and Figure 1 with all 54 designs
sim <- reproduce_simulations("full", "output/simulations", workers = 4)
attr(sim, "files")
```

The 18 null designs and 36 alternatives use two replications and 19 sign flips per design in quick mode. The full study uses 2,000 replications per design with the flip counts and seeds in `simulation_design()`. All nine methods use sign-flip calibration. The separate `reproduce_fjll("full", "output/fjll")` experiment applies the original asymptotic calibration of Feng et al. (2024, Section 3.1) to the null samples.

For a custom experiment, select or edit design rows and call `run_simulation()`. Its rejection rates are proportions for both size and power. Set `keep = TRUE` to retain replicate p-values.

```r
d <- simulation_design()
small <- run_simulation(d[1:2, ], reps = 5, B = 19, keep = TRUE)
small$rates
small$p.value[[1]]
```

## Reproduce the empirical analyses

```r
# Table 2 for one cohort with the original sign count
one <- reproduce_empirical("full", cohort = "GSE48018", analysis = "full")
one$table2

# Table 3 at reduced settings for both cohorts
short <- reproduce_empirical("quick", analysis = "subsets")
short$table3

# Both tables with the original settings
emp <- reproduce_empirical("full", "output/empirical", workers = 4)
```

| Analysis | Quick run | Article settings |
| --- | --- | --- |
| Table 2, full samples | 99 flips per cohort | 49,999 flips per cohort, seed 74921538 |
| Table 3, nested subsets | 3 draws per size, 19 flips per draw | 10,000 draws per size, 199 flips per draw, starting seed 98102126 |

The two cohorts are analyzed separately at subset sizes 20 through 50 in steps of five. To use your own paired differences, call `subsample_test(D, sizes = c(20, 25), reps = 4, B = 199)`. This function reports percentages.

The package supplies paired matrices, gene mappings and sample metadata for [GSE48023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48023) and [GSE48018](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48018). The 346 columns cover 334 blood transcription modules and 12 cell-surface signatures from BTM 2013. To rebuild the inputs from normalized GEO series matrices and platform annotations, see `?prepare_pairs` and the four source links in [prepare_geo.R](inst/scripts/prepare_geo.R).

## Run the complete study

```r
article <- reproduce_article("full", "output/article", workers = 4)
```

This includes the simulations, both empirical tables and the separate FJLL experiment. Full runs can take hours. Workers divide independent simulation designs, cohorts and subset sizes. The asymptotic FJLL experiment runs in the calling session. Random streams are local to C++ and use the original starting seeds. The archived study used GNU libstdc++ on Linux. Other C++ standard libraries can produce different permutations or normal draws for the same seeds.

### Command line

After installation, run these commands from the repository root. The arguments are mode, output directory, worker count and target.

```sh
Rscript inst/reproduce/run.R reference output/reference 1 article
Rscript inst/reproduce/run.R quick output/quick-size 2 size
Rscript inst/reproduce/run.R quick output/quick-power 2 power
Rscript inst/reproduce/run.R full output/simulations 4 simulations
Rscript inst/reproduce/run.R full output/empirical 4 empirical
Rscript inst/reproduce/run.R full output/fjll 1 fjll
```

Use `system.file("reproduce", "run.R", package = "SpatialMedianLq")` to locate the installed script. The original [reproduce.R](inst/scripts/reproduce.R) still accepts `archive`, `quick`, `cohorts` and `full`. Its `archive` mode checks Table 3 against the stored subset ranks. The separate [check_fjll.R](inst/scripts/check_fjll.R) runs the asymptotic experiment and compares its output with the archive.
