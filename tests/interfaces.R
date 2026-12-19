library(SpatialMedianLq)

# The public reporting interface must work offline, without taking draws.
paths <- paper_report(tempfile("paper-"))
stopifnot(setequal(names(paths), c("table1", "power", "figure1", "table2",
                                   "table3", "fjll")),
          all(file.exists(paths)))
size <- reproduce_simulations(experiment = "size")
power <- reproduce_simulations(experiment = "power")
full <- reproduce_empirical(cohort = "GSE48018", analysis = "full")
subsets <- reproduce_empirical(cohort = "GSE48023", analysis = "subsets")
stopifnot(identical(names(size), "table1"),
          identical(names(power), "power"),
          identical(names(full), "table2"),
          identical(names(subsets), "table3"),
          identical(unique(full$table2$cohort), "GSE48018"),
          identical(unique(subsets$table3$cohort), "GSE48023"),
          inherits(try(reproduce_empirical(cohort = "other"), silent = TRUE),
                   "try-error"))
