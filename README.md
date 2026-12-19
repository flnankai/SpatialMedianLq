# SpatialMedianLq

High-dimensional location tests based on the L2, L4, L6 and maximum norms of a studentized spatial median. The adaptive test combines all four norms using a Cauchy statistic with sign-flip calibration.

Companion R package for *Higher-Order Aggregation of Spatial Medians for High-Dimensional Location Testing* by Ping Zhao, Xiaoxu Zhang and Long Feng.

## Install from source

Use R 4.0 or later and a C++17 toolchain. On Windows, install the version of Rtools matching R. No extra R packages or Python installation are required.

~~~r
install.packages("SpatialMedianLq_1.0.2.tar.gz", repos = NULL, type = "source")
library(SpatialMedianLq)
~~~

## Test a center

Supply a numeric matrix with one independent subject per row. For paired data, subtract baseline from follow-up before testing. A single random sign acts on each subject's entire vector.

~~~r
x <- geo_pairs("GSE48023")
pqr_scale(x)[1:4]
fit <- spatial_test(x, B = 199, seed = 74921538, compare = TRUE)
fit$results
fit$p.value["C246inf"]
~~~

The default returns the four spatial median components and two Cauchy tests. Set `compare = TRUE` to add ZWS, HXWP and FJLL. All tests use the same sign vectors. ZWS and HXWP rank the unstudentized second- and sixth-order U-statistics computed from spatial signs and raw observations, respectively. FJLL combines the quadratic and maximum statistics based on sample means. For each of these three tests, the smaller marginal rank is calibrated over the common sign flips. For a nonzero null center, supply the vector in `mu`.

A zero row need not give a zero statistic. With `compare = FALSE`, the spatial median calculation checks whether a coincident observation minimizes the objective. A nonunique median, a zero fitted distance, a zero PQR scale or a zero score denominator gives zero component scores for that signed sample. ZWS requires nonzero rows.

## Reproduce the paper

~~~r
paper_results()$table3
plot_power()
d <- simulation_design()
run_simulation(d[1:2, ], reps = 5, B = 19)
subsample_test(x, sizes = c(20, 25), reps = 4, B = 199)
~~~

The first two commands load stored estimates. The last two run small examples. Simulation output uses proportions, and subsample output uses percentages. To reproduce Table 2 for one cohort use the full sign count.

~~~r
spatial_test(geo_pairs("GSE48018"), B = 49999, seed = 74921538,
             compare = TRUE)$p.value
~~~

Run the embedded script from R. Choose a new output folder for each run.

~~~r
script <- system.file("scripts", "reproduce.R", package = "SpatialMedianLq")
run_paper <- function(mode, folder, workers = 1L) {
    system2(file.path(R.home("bin"), "Rscript"),
            c(shQuote(script), mode, shQuote(folder), workers))
}
run_paper("archive", "reference")
run_paper("quick", "small-run", 2)
~~~

- **archive** checks all 126 entries of Table 3 using the nine integer ranks in each of the 140,000 stored subset draws. It exports all three tables, the power data and a new rendering of Figure 1. The simulation results and full-sample p-values in this mode are stored references.
- **quick** runs all 54 designs with two replications and 19 flips, both full samples with 99 flips, and three subsets per size with 19 flips. Use it to test the installation.
- **cohorts** recalculates Tables 2 and 3 with the original seeds, 49,999 flips per full sample, and 10,000 draws per size with 199 flips.
- **full** adds the 108,000 simulation replications to the cohort run and reports maximum differences from the reference outputs. Both full-length modes are computationally intensive. Independent designs and cohort sizes can run on parallel R workers.

The script writes CSVs and a PDF to the specified directory. Stochastic calculations use local C++ random streams. The reference implementation used GNU libstdc++ on Linux. Identical seeds can produce different permutations or normal draws with other C++ libraries.

## Check the original FJLL calibration

The separate check below reproduces the comparison reported in the text following Table 1. It regenerates the same 2,000 null samples for each of the 18 settings and applies the asymptotic calibration of Feng et al. (2024, Section 3.1). The tables and Figure 1 retain the sign-flip calibration.

~~~r
check <- system.file("scripts", "check_fjll.R", package = "SpatialMedianLq",
                     mustWork = TRUE)
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c(shQuote(check), "FJLL_asymptotic_size.csv"))
stopifnot(status == 0L)
~~~

The output gives rejection counts and percentages at the 5% level. The script compares these with `extdata/fjll_asymptotic.csv`. The reference runs used GNU libstdc++ on Linux. A different C++ standard library may produce different random draws for the same seeds.

## Input data

The package supplies paired matrices, gene mappings and sample metadata for GSE48023 and GSE48018. The 346 columns comprise 334 blood transcription modules and 12 cell-surface signatures from the BTM 2013 collection. See the help topics for geo_pairs and prepare_pairs for data sources. The installed scripts/prepare_geo.R script rebuilds the matrices from the four local GEO files listed in its header.
