#' Save a figure for publication
#'
#' Draws a figure into a file: PNG or TIFF at `dpi`, or PDF or SVG (vector), with the
#' size in centimetres. The app saves every figure with this function, so a figure drawn
#' in code with the `plot_*()` functions and saved here is the same file the app
#' downloads.
#'
#' @param file Path of the file to write.
#' @param draw A function without arguments that draws the figure (for example
#'   `function() plot_classes(raw, corrected, coords = xy)`).
#' @param format `"png"`, `"pdf"`, `"svg"` or `"tiff"`.
#' @param width_cm,height_cm Size of the figure in centimetres.
#' @param dpi Resolution of PNG and TIFF files.
#' @return `file`, invisibly.
#' @examples
#' f <- tempfile(fileext = ".png")
#' save_figure(f, function() plot(1:10), width_cm = 8, height_cm = 6)
#' file.exists(f)
#' @export
save_figure <- function(file, draw, format = c("png", "pdf", "svg", "tiff"), width_cm = 16, height_cm = 10, dpi = 300) {
  format <- match.arg(format)
  w <- width_cm / 2.54; h <- height_cm / 2.54
  switch(format,
    png = grDevices::png(file, width = w, height = h, units = "in", res = dpi),
    tiff = grDevices::tiff(file, width = w, height = h, units = "in", res = dpi, compression = "lzw"),
    pdf = grDevices::pdf(file, width = w, height = h),
    svg = grDevices::svg(file, width = w, height = h))
  on.exit(grDevices::dev.off())
  draw()
  invisible(file)
}

#' Map the classes of the observations before and after the correction
#'
#' Draws two panels, the classes found on the raw data and on the corrected data (for
#' example by k-means, a self-organising map or HDBSCAN), where the observations are: a
#' map of the sites in space, the time line in time, and, in space-time, the most
#' frequent class of each site over the times. Classes that form regions or periods on
#' the raw data and vanish after the correction were carried by the large scale. This is
#' the class preview of step 5 of the app ([run_app()]).
#'
#' @param raw,corrected Integer vectors of classes, one per observation (`0` for noise,
#'   drawn in light grey; `NA` for an observation without a class, drawn in a lighter
#'   grey).
#' @param coords Coordinates: in space, a two-column matrix with one row per
#'   observation; in space-time, with one row per site (row `s` is site `s`).
#' @param time In time, the time of each observation (then `coords` is not used).
#' @param site In space-time, the site of each observation (an integer row of `coords`).
#' @param main Titles of the two panels.
#' @param legend Logical: draw the legend of the classes on each panel.
#' @param pch Symbol of the observations on the maps; by default a dot in space and a
#'   square (one cell) per site in space-time. `15` draws the cells of a regular grid.
#' @param panels Logical: set a layout of two panels side by side. `FALSE` draws the two
#'   panels in the current layout, for example in a figure of several rows.
#' @param cex,pt Size of the text and of the points.
#' @return Invisibly, a list with the classes drawn in each panel, `raw` and `corrected`
#'   (in space-time, the most frequent class of each site, `NA` for a site without any).
#' @examples
#' set.seed(1)
#' xy <- cbind(lon = runif(200), lat = runif(200))
#' raw <- ifelse(xy[, 1] > 0.5, 1L, 2L)          # classes that are two regions
#' corrected <- sample(1:2, 200, replace = TRUE)  # no region left after the correction
#' plot_classes(raw, corrected, coords = xy)
#' @export
plot_classes <- function(raw, corrected, coords = NULL, time = NULL, site = NULL,
                         main = c("raw data", "corrected data"), legend = TRUE, pch = NULL, panels = TRUE, cex = 1, pt = 1) {
  raw <- as.integer(raw); corrected <- as.integer(corrected)
  if (length(raw) != length(corrected)) stop("`raw` and `corrected` need one class per observation each.", call. = FALSE)
  main <- rep_len(main, 2)
  if (!is.null(time)) {
    if (length(time) != length(raw)) stop("`time` needs one value per observation.", call. = FALSE)
    family <- "temporal"
  } else {
    if (is.null(coords)) stop("Give `coords` (space or space-time) or `time`.", call. = FALSE)
    coords <- as.matrix(coords)
    family <- if (is.null(site)) "spatial" else "spatiotemporal"
    if (family == "spatial" && nrow(coords) != length(raw))
      stop("`coords` needs one row per observation (or give `site` in space-time).", call. = FALSE)
    if (family == "spatiotemporal") {
      site <- as.integer(site)
      if (length(site) != length(raw)) stop("`site` needs one value per observation.", call. = FALSE)
      if (any(site < 1 | site > nrow(coords), na.rm = TRUE)) stop("`site` must index the rows of `coords`.", call. = FALSE)
    }
  }
  modal <- function(cl) vapply(seq_len(nrow(coords)), function(s) {
    z <- cl[site == s & !is.na(cl)]
    if (!length(z)) NA_integer_ else as.integer(names(which.max(table(z))))
  }, 0L)
  shown <- if (family == "spatiotemporal") list(raw = modal(raw), corrected = modal(corrected)) else list(raw = raw, corrected = corrected)
  colour <- function(cl) ifelse(is.na(cl), "grey93", .class_colours(cl))
  if (panels) {
    op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3.2, 1.5), cex = cex)
    on.exit(graphics::par(op))
  }
  for (k in 1:2) {
    cl <- shown[[k]]
    if (family == "temporal") {
      graphics::plot(time, cl, pch = 15, cex = 0.9 * pt, col = colour(cl), xlab = "time", ylab = "class", main = main[k], yaxt = "n")
      graphics::axis(2, at = sort(unique(stats::na.omit(cl))))
    } else {
      graphics::plot(coords[, 1:2, drop = FALSE], pch = if (is.null(pch)) (if (family == "spatiotemporal") 15 else 19) else pch, cex = 0.8 * pt,
                     col = colour(cl), asp = 1, xlab = .axis_names(coords)[1], ylab = .axis_names(coords)[2], main = main[k])
    }
    cls <- sort(unique(stats::na.omit(cl)))
    if (legend && length(cls))
      graphics::legend("topright", legend = ifelse(cls == 0, "noise", paste("class", cls)), pch = 19,
                       col = .class_colours(cls), bty = "n", cex = 0.75)
  }
  invisible(shown)
}

#' Plot each correlation before and after the correction
#'
#' Draws every pair of variables as a point, its raw correlation on the horizontal axis
#' and its corrected correlation on the vertical axis. Points on the diagonal did not
#' change; points pulled towards zero lost the part of their association that the large
#' scale carried. With several corrected matrices (for example the default mode and
#' whitening), each gets its own symbol, and the chosen pairs are joined across them by a
#' dotted line and labelled.
#'
#' @param R_raw Correlation matrix of the raw data, with the variable names as dimnames.
#' @param R_corrected A corrected correlation matrix (`correct()$R`), or a named list of
#'   them, with the same variables as `R_raw`.
#' @param highlight Pairs to label: a character vector of `"a-b"` names, or a two-column
#'   matrix or data frame of variable names.
#' @param legend Logical: draw the legend of the corrected matrices (when there are
#'   several, or when the list is named).
#' @param main Title of the plot.
#' @param cex,pt Size of the text and of the points.
#' @return Invisibly, a data frame with one row per pair: `a`, `b`, `raw` and one column
#'   per corrected matrix.
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(300), 100, 3, dimnames = list(NULL, c("a", "b", "c")))
#' R <- cor(X)
#' plot_correlation_change(R, R * 0.5, highlight = "a-b")
#' @export
plot_correlation_change <- function(R_raw, R_corrected, highlight = NULL, legend = TRUE, main = NULL, cex = 1, pt = 1) {
  R_raw <- as.matrix(R_raw)
  vars <- colnames(R_raw)
  if (is.null(vars)) stop("`R_raw` needs the variable names as its dimnames.", call. = FALSE)
  if (is.matrix(R_corrected) || is.data.frame(R_corrected)) R_corrected <- list(corrected = R_corrected)
  if (is.null(names(R_corrected))) names(R_corrected) <- paste("corrected", seq_along(R_corrected))
  R_corrected <- lapply(R_corrected, function(R) {
    R <- as.matrix(R)
    if (!all(vars %in% colnames(R))) stop("Every corrected matrix needs the variables of `R_raw`.", call. = FALSE)
    R[vars, vars]
  })
  low <- which(lower.tri(R_raw), arr.ind = TRUE)
  pairs <- data.frame(a = vars[low[, 2]], b = vars[low[, 1]], raw = R_raw[low], stringsAsFactors = FALSE)
  for (m in names(R_corrected)) pairs[[m]] <- R_corrected[[m]][low]
  key <- rep(FALSE, nrow(pairs))
  if (!is.null(highlight)) {
    hl <- if (is.character(highlight) && is.null(dim(highlight))) do.call(rbind, strsplit(highlight, "-", fixed = TRUE)) else
      as.matrix(highlight)[, 1:2, drop = FALSE]
    if (!all(hl %in% vars)) stop("`highlight` names a variable that is not in `R_raw`.", call. = FALSE)
    key <- (paste(pairs$a, pairs$b) %in% paste(hl[, 1], hl[, 2])) | (paste(pairs$b, pairs$a) %in% paste(hl[, 1], hl[, 2]))
  }
  pch <- c(21, 24, 22, 23)[(seq_along(R_corrected) - 1) %% 4 + 1]
  bg <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")[(seq_along(R_corrected) - 1) %% 4 + 1]
  op <- graphics::par(mar = c(4.2, 4.2, if (is.null(main)) 1 else 3, 1), cex = cex, las = 1)
  on.exit(graphics::par(op))
  graphics::plot(NA, xlim = c(-1, 1), ylim = c(-1, 1), asp = 1, xlab = "Correlation, raw data",
                 ylab = "Correlation, corrected", main = main)
  graphics::abline(0, 1, col = "grey80"); graphics::abline(h = 0, v = 0, col = "grey90")
  if (any(key) && length(R_corrected) > 1)
    for (m in seq_along(R_corrected)[-1])
      graphics::segments(pairs$raw[key], pairs[[names(R_corrected)[m - 1]]][key], pairs$raw[key],
                         pairs[[names(R_corrected)[m]]][key], col = "grey40", lty = 3)
  for (m in rev(seq_along(R_corrected)))
    graphics::points(pairs$raw, pairs[[names(R_corrected)[m]]], pch = pch[m], bg = bg[m], cex = 0.9 * pt)
  if (any(key)) {
    y <- pairs[[names(R_corrected)[1]]][key]
    graphics::text(pairs$raw[key], y, paste(pairs$a[key], pairs$b[key], sep = "-"),
                   pos = ifelse(pairs$raw[key] > 0.5, 1, 4), cex = 0.7, xpd = NA)
  }
  if (legend && (length(R_corrected) > 1 || !identical(names(R_corrected), "corrected")))
    graphics::legend("topleft", names(R_corrected), pch = pch, pt.bg = bg, bty = "n", cex = 0.8)
  invisible(pairs)
}
