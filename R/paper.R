# Published-scale results, without any Monte Carlo computation.
paper_results <- function() {
    read_table <- function(id) {
        path <- system.file("extdata", paste0("paper_", id, ".csv"),
                            package = "SpatialMedianLq", mustWork = TRUE)
        utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    }
    list(table1 = read_table("table1"), table2 = read_table("table2"),
         table3 = read_table("table3"), power = read_table("power"))
}

plot_power <- function(power = paper_results()$power) {
    tests <- c("L2", "L4", "L6", "Linf", "C2inf", "C246inf", "ZWS", "HXWP", "FJLL")
    laws <- c("N", "t3", "mix")
    if (!is.data.frame(power) || !all(c("law", "s", tests) %in% names(power)))
        stop("Supply a data frame with law, s and the nine test columns.")
    if (anyNA(power$law) || !setequal(as.character(power$law), laws))
        stop("The three law codes must be N, t3 and mix.")
    if (!is.numeric(power$s) || any(!is.finite(power$s)) ||
        any(power$s < 1 | power$s != floor(power$s)) ||
        anyDuplicated(power[c("law", "s")]))
        stop("Support sizes must be distinct positive integers within each law.")
    valid <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x <= 1)
    if (!all(vapply(power[tests], valid, logical(1))))
        stop("Supply finite rejection probabilities between 0 and 1.")

    # Place all six panels in a common coordinate system. Font and line
    # sizes scale with the device, without changing the caller's layout.
    old <- graphics::par(mar = rep(0, 4), xpd = FALSE, family = "sans")
    on.exit(graphics::par(old), add = TRUE)
    graphics::plot.new()
    graphics::plot.window(c(0, 466), c(0, 287), xaxs = "i", yaxs = "i")
    scale <- min(72 * graphics::par("pin") / c(466, 287))
    unit <- scale / (graphics::par("ps") * graphics::par("cex"))
    ink <- "#1B3044"
    label <- function(x, y, text, size = 7.5, ...) {
        graphics::text(x, y, labels = text, cex = size * unit, col = ink, ...)
    }
    cols <- c("#0964B3", "#CD4707", "#007553", "#AA3687", "#BC6E00",
              "#172E50", "#068276", "#824FA5", "#B62738")
    lty <- c("solid", "solid", "62", "solid", "42", "solid", "solid", "12", "4212")
    lwd <- c(1.08, 1.08, 1.12, 1.08, 1.20, 1.33, 1.10, 1.35, 1.15) * scale / .75
    titles <- expression(bold("Gaussian"), italic(t)[3], bold("Normal mixture"))
    labels <- expression(italic(L)[2], italic(L)[4], italic(L)[6], italic(L)[infinity],
                         italic(L)[2*","*infinity], italic(L)[2*","*4*","*6*","*infinity],
                         "ZWS", "HXWP", "FJLL")
    series <- list(c(1, 2, 4, 3), c(7, 6, 8, 5, 9))
    rows <- c("Individual tests", "Adaptive tests")
    w <- 404 / 3
    h <- 108
    domain <- range(log(power$s))
    if (diff(domain) == 0) domain <- domain + c(-0.5, 0.5)
    xoff <- function(s) (log(s) - domain[1L] + 0.116) * w / (diff(domain) + 0.256)
    ticks <- sort(unique(power$s))
    if (identical(as.numeric(ticks), c(1, 2, 3, 4, 6, 9, 12, 24, 40, 60, 120, 300)))
        ticks <- c(1, 2, 4, 6, 12, 24, 60, 120, 300)
    # Thin labels if needed for a custom grid of support sizes.
    tick_width <- graphics::strwidth(as.character(ticks), cex = 7.5 * unit)
    keep <- 1L
    for (i in seq_along(ticks)[-1L]) {
        j <- keep[length(keep)]
        if (xoff(ticks[i]) - xoff(ticks[j]) > (tick_width[i] + tick_width[j]) / 2 + 1)
            keep <- c(keep, i)
    }
    ticks <- ticks[keep]
    for (j in seq_along(laws)) {
        z <- power[power$law == laws[j], , drop = FALSE]
        z <- z[order(z$s), , drop = FALSE]
        x <- 38 + (j - 1) * (w + 9)
        graphics::rect(x, 272, x + w, 286, col = "#EAF0F5", border = NA)
        label(x + w / 2, 279, titles[j], 8.95)
        for (i in 1:2) {
            y <- if (i == 1L) 163 else 45
            ypos <- function(p) y + (p + 0.012) * h / 1.033
            yt <- ypos((0:4) / 4)
            xt <- x + xoff(ticks)
            graphics::segments(xt, y, xt, y + h, col = "#E1E7EE", lwd = 0.51 * scale)
            graphics::segments(x, yt, x + w, yt, col = "#CED7E0", lwd = 0.57 * scale)
            graphics::rect(x, y, x + w, y + h, border = "#97A6B4", lwd = 0.60 * scale)
            if (j == 1L) {
                label(x - 2.35, yt, paste0(0:4 * 25, "%"), adj = c(1, 0.5))
                label(6, y + h / 2, rows[i], 8.8, srt = 90)
            }
            if (i == 2L) label(xt, y - 6, as.character(ticks))
            for (k in series[[i]]) {
                val <- ypos(z[[tests[k]]])
                if (nrow(z) == 1L) {
                    graphics::points(x + xoff(z$s), val, col = cols[k],
                                     pch = 16, cex = 5 * unit)
                } else {
                    graphics::lines(x + xoff(z$s), val, col = cols[k],
                                    lwd = lwd[k], lty = lty[k], lend = "round")
                }
            }
        }
    }
    label(249, 24.5, expression("Number of nonzero coordinates, "*italic(s)*" (log scale)"), 8.75)
    # Position swatches using the device's actual plotmath metrics.
    widths <- graphics::strwidth(labels, cex = 8.55 * unit)
    swatch <- min(18, (420 - sum(widths) - 8 * 7 - 9 * 3) / 9)
    start <- 249 - (sum(widths) + 9 * (swatch + 3) + 8 * 7) / 2
    for (k in seq_along(tests)) {
        graphics::segments(start, 9, start + swatch, 9, col = cols[k],
                           lwd = lwd[k], lty = lty[k], lend = "round")
        label(start + swatch + 3 + widths[k] / 2, 9, labels[k], 8.55)
        start <- start + swatch + 3 + widths[k] + 7
    }
    invisible(power)
}
