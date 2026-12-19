# Paired matrices and gene set maps for the two GEO cohorts.
.geo_file <- function(cohort, suffix) {
    if (!is.character(cohort) || length(cohort) != 1L ||
        !cohort %in% c("GSE48023", "GSE48018"))
        stop("cohort must be 'GSE48023' or 'GSE48018'.", call. = FALSE)
    file <- system.file("extdata", paste0(cohort, "_", suffix, ".csv.gz"),
                        package = "SpatialMedianLq", mustWork = TRUE)
    utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
}

geo_pairs <- function(cohort = "GSE48023") {
    d <- .geo_file(cohort, "d14_d0")
    x <- as.matrix(d[-1L])
    rownames(x) <- d$subject
    storage.mode(x) <- "double"
    x
}

prepare_pairs <- function(expr, annotation, samples, cohort = "GSE48023") {
    modules <- .geo_file(cohort, "modules")
    valid_ids <- function(x) {
        length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
    }
    if (!is.matrix(expr) || !is.numeric(expr) ||
        !valid_ids(rownames(expr)) || !valid_ids(colnames(expr)))
        stop("expr must be numeric with unique probe and sample names.",
             call. = FALSE)
    if (is.data.frame(annotation)) {
        if (all(c("probe", "symbol") %in% names(annotation))) {
            id <- annotation[["probe"]]
            symbol <- annotation[["symbol"]]
        } else if ("ID" %in% names(annotation) &&
                   any(c("Gene symbol", "Gene.symbol") %in% names(annotation))) {
            id <- annotation[["ID"]]
            col <- if ("Gene symbol" %in% names(annotation)) "Gene symbol" else "Gene.symbol"
            symbol <- annotation[[col]]
        } else {
            stop("Supply annotation columns probe and symbol or ID and Gene symbol.",
                 call. = FALSE)
        }
        annotation <- as.character(symbol)
        names(annotation) <- as.character(id)
    }
    if (!is.character(annotation) || !valid_ids(names(annotation)))
        stop("Supply one gene symbol per uniquely named probe.", call. = FALSE)
    if (!is.data.frame(samples) || !all(c("gsm", "subject", "day") %in% names(samples)) ||
        !valid_ids(as.character(samples[["gsm"]])))
        stop("samples must include unique gsm identifiers, subject and day.",
             call. = FALSE)
    # Align by accession before selecting the paired subjects.
    at <- match(colnames(expr), as.character(samples[["gsm"]]))
    if (anyNA(at))
        stop("A column of expr has no matching gsm identifier.", call. = FALSE)
    subject <- as.character(samples[["subject"]])[at]
    day <- as.character(samples[["day"]])[at]
    if (anyNA(subject) || any(!nzchar(subject)) || anyNA(day) || any(!nzchar(day)))
        stop("Missing subject or day.", call. = FALSE)
    pre <- which(day == "0")
    post <- which(day == "14")
    if (anyDuplicated(subject[pre]) || anyDuplicated(subject[post]))
        stop("A participant has multiple profiles on the same study day.",
             call. = FALSE)
    ids <- sort(intersect(subject[pre], subject[post]), method = "radix")
    if (!length(ids))
        stop("No participant has both day 0 and day 14 profiles.", call. = FALSE)
    baseline <- pre[match(ids, subject[pre])]
    followup <- post[match(ids, subject[post])]
    # A probe must have an exact symbol match and finite values in all samples.
    sets <- strsplit(modules$mapped_symbols, " ", fixed = TRUE)
    genes <- unique(unlist(sets, use.names = FALSE))
    g <- unname(annotation[rownames(expr)])
    keep <- which(g %in% genes)
    keep <- keep[rowSums(!is.finite(expr[keep, , drop = FALSE])) == 0L]
    if (!all(genes %in% g[keep]))
        stop("Some genes in the cohort's module map lack a finite probe. Check the platform and annotation.",
             call. = FALSE)
    group <- g[keep]
    sums <- rowsum(expr[keep, c(baseline, followup), drop = FALSE],
                   group, reorder = FALSE)
    gene_means <- sums / tabulate(match(group, rownames(sums)), nrow(sums))
    scores <- vapply(sets, function(z) colMeans(gene_means[z, , drop = FALSE]),
                     numeric(2L * length(ids)))
    i <- seq_along(ids)
    x <- scores[i + length(ids), , drop = FALSE] - scores[i, , drop = FALSE]
    dimnames(x) <- list(ids, modules$module)
    x
}
