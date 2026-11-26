test_that("save_figure writes raster and vector files", {
  for (fmt in c("png", "pdf", "svg", "tiff")) {
    f <- tempfile(fileext = paste0(".", fmt))
    expect_identical(save_figure(f, function() plot(1:10), fmt, width_cm = 8, height_cm = 6, dpi = 100), f)
    expect_gt(file.size(f), 0)
  }
})

test_that("plot_classes draws space and time and returns the classes it drew", {
  set.seed(1)
  xy <- cbind(lon = runif(50), lat = runif(50))
  raw <- ifelse(xy[, 1] > 0.5, 1L, 2L)
  cor <- sample(c(0L, 1L, 2L), 50, replace = TRUE)
  f <- tempfile(fileext = ".pdf")
  save_figure(f, function() out <<- plot_classes(raw, cor, coords = xy), "pdf")
  expect_identical(out$raw, raw)
  expect_identical(out$corrected, cor)
  save_figure(f, function() out <<- plot_classes(raw, cor, time = 1:50, main = c("a", "b")), "pdf")
  expect_identical(out$raw, raw)
})

test_that("plot_classes maps the most frequent class of each site in space-time", {
  coords <- cbind(x = 1:3, y = 1:3)
  site <- rep(1:3, each = 4)
  raw <- c(1, 1, 2, 1,  2, 2, 2, 1,  NA, NA, NA, NA)
  cor <- c(3, 3, 3, 3,  1, 2, 2, NA, 2, 2, 1, 1)
  f <- tempfile(fileext = ".pdf")
  save_figure(f, function() out <<- plot_classes(raw, cor, coords = coords, site = site, legend = FALSE), "pdf")
  expect_identical(out$raw, c(1L, 2L, NA))
  expect_identical(out$corrected, c(3L, 2L, 1L))          # a tie goes to the smaller class
})

test_that("plot_classes draws into the current layout when panels = FALSE", {
  xy <- cbind(x = 1:10, y = 1:10)
  f <- tempfile(fileext = ".pdf")
  save_figure(f, function() {
    graphics::par(mfrow = c(2, 2))
    plot_classes(rep(1:2, 5), rep(1, 10), coords = xy, panels = FALSE)
    plot_classes(rep(1:2, 5), rep(2, 10), coords = xy, panels = FALSE, pch = 15)
    expect_identical(graphics::par("mfrow"), c(2L, 2L))
  }, "pdf")
})

test_that("plot_classes checks its positions", {
  expect_error(plot_classes(1:3, 1:3), "coords")
  expect_error(plot_classes(1:3, 1:2, time = 1:3), "one class per observation")
  expect_error(plot_classes(1:3, 1:3, coords = cbind(1:2, 1:2)), "one row per observation")
  expect_error(plot_classes(1:3, 1:3, coords = cbind(1:2, 1:2), site = c(1, 2, 5)), "index the rows")
})

test_that("plot_correlation_change returns every pair with each corrected matrix", {
  set.seed(2)
  X <- matrix(rnorm(400), 100, 4, dimnames = list(NULL, c("a", "b", "c", "d")))
  R <- cor(X); R2 <- R * 0.5; diag(R2) <- 1
  f <- tempfile(fileext = ".pdf")
  save_figure(f, function() out <<- plot_correlation_change(R, list(default = R2, whitening = R2 * 0.5), highlight = "a-c"), "pdf")
  expect_identical(nrow(out), 6L)
  expect_named(out, c("a", "b", "raw", "default", "whitening"))
  ab <- out[out$a == "a" & out$b == "b", ]
  expect_equal(ab$raw, R["a", "b"])
  expect_equal(ab$default, R2["a", "b"])
  save_figure(f, function() out <<- plot_correlation_change(R, R2[4:1, 4:1], highlight = cbind("d", "b")), "pdf")
  expect_equal(out$corrected, R2[lower.tri(R2)])        # matched by name, not by position
})

test_that("plot_correlation_change checks the variables", {
  R <- diag(2); dimnames(R) <- list(c("a", "b"), c("a", "b"))
  expect_error(plot_correlation_change(unname(R), R), "dimnames")
  R3 <- diag(2); dimnames(R3) <- list(c("a", "z"), c("a", "z"))
  expect_error(plot_correlation_change(R, R3), "variables of `R_raw`")
  expect_error(plot_correlation_change(R, R, highlight = "a-q"), "not in `R_raw`")
})
