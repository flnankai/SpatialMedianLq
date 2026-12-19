# Run after installing SpatialMedianLq. Use the normalized GEO series matrices
# and matching GPL annotations. The first argument is the input directory.
# Example: Rscript prepare_geo.R /path/to/geo
# Each series file is available at
# https://ftp.ncbi.nlm.nih.gov/geo/series/GSE48nnn/GSE48023/matrix/GSE48023_series_matrix.txt.gz
# https://ftp.ncbi.nlm.nih.gov/geo/series/GSE48nnn/GSE48018/matrix/GSE48018_series_matrix.txt.gz
# The platform files are available at
# https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz
# https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz
library(SpatialMedianLq)
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[[1L]] else "."
skip_header <- function(con, marker) {
    repeat {
        line <- readLines(con, n = 1L, warn = FALSE)
        if (!length(line)) stop("Missing GEO marker ", marker)
        if (startsWith(line, marker)) break
    }
}
probe_map <- function(path, genes) {
    con <- gzfile(path, open = "rt", encoding = "latin1")
    on.exit(close(con))
    skip_header(con, "!platform_table_begin")
    header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
    stopifnot(header[1L] == "ID", header[3L] == "Gene symbol")
    lines <- readLines(con, warn = FALSE)
    lines <- lines[!startsWith(lines, "!")]
    # Only the first and third columns are needed.
    ids <- sub("\t.*", "", lines)
    sym <- sub("^[^\t]*\t[^\t]*\t([^\t]*).*", "\\1", lines)
    keep <- sym %in% genes
    data.frame(probe = ids[keep], symbol = sym[keep], stringsAsFactors = FALSE)
}
series_matrix <- function(path, probes) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con))
    skip_header(con, "!series_matrix_table_begin")
    labels <- strsplit(gsub('"', "", readLines(con, n = 1L), fixed = TRUE),
                       "\t", fixed = TRUE)[[1L]][-1L]
    pieces <- list()
    repeat {
        lines <- readLines(con, n = 512L, warn = FALSE)
        if (!length(lines)) break
        ids <- gsub('"', "", sub("\t.*", "", lines), fixed = TRUE)
        keep <- ids %in% probes
        if (!any(keep)) next
        values <- sub("^[^\t]*\t", "", lines[keep])
        v <- scan(text = values, what = numeric(), sep = "\t", quiet = TRUE,
                  na.strings = c("NA", "null", "NaN", ""))
        stopifnot(length(v) == sum(keep) * length(labels))
        pieces[[length(pieces) + 1L]] <- matrix(v, ncol = length(labels),
            byrow = TRUE, dimnames = list(ids[keep], labels))
    }
    do.call(rbind, pieces)
}
verify_series <- function(cohort, platform) {
    archive <- function(type) {
        utils::read.csv(system.file("extdata", paste0(cohort, "_", type, ".csv.gz"),
            package = "SpatialMedianLq", mustWork = TRUE), stringsAsFactors = FALSE)
    }
    genes <- unique(unlist(strsplit(archive("modules")$mapped_symbols, " ",
                                    fixed = TRUE), use.names = FALSE))
    a <- probe_map(file.path(input, paste0(platform, ".annot.gz")), genes)
    series <- file.path(input, paste0(cohort, "_series_matrix.txt.gz"))
    if (!file.exists(series))
        series <- file.path(input, paste0(sub("^GSE", "", cohort), ".gz"))
    x <- series_matrix(series, a$probe)
    y <- prepare_pairs(x, a, archive("samples"), cohort)
    ref <- geo_pairs(cohort)
    stopifnot(identical(dimnames(y), dimnames(ref)), max(abs(y - ref)) < 1e-10)
    message(cohort, " verified, maximum absolute difference = ", max(abs(y - ref)))
    invisible(y)
}
verify_series("GSE48023", "GPL10558")
verify_series("GSE48018", "GPL6947")
