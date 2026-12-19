# Rscript inst/reproduce/run.R [reference|quick|full] [output_dir] [workers] [target]
library(SpatialMedianLq)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 4L) stop("Expected mode, output directory, workers and target.")
mode <- if (length(args)) args[1L] else "reference"
target <- if (length(args) >= 4L) args[4L] else "article"
out <- if (length(args) >= 2L) args[2L] else file.path("output", mode, target)
workers <- if (length(args) >= 3L) as.numeric(args[3L]) else 1L
result <- switch(target,
    article = reproduce_article(mode, out, workers),
    simulations = reproduce_simulations(mode, out, workers),
    size = reproduce_simulations(mode, out, workers, experiment = "size"),
    power = reproduce_simulations(mode, out, workers, experiment = "power"),
    empirical = reproduce_empirical(mode, out, workers),
    fjll = reproduce_fjll(mode, out),
    stop("Select article, simulations, size, power, empirical or fjll."))
message("Wrote ", target, " outputs in ", mode, " mode to ", out)
