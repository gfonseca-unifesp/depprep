# Shared set-up of the Foz do Amazonas ocean case for the scripts of amendment
# protocol-v1.3.2 (analysis/10b, 10c). It repeats, without change, the data preparation and
# the readings of analysis/09d_fza_ocean_analysis.R (protocol 16), which is left as
# registered. Sourced from the repository root after devtools::load_all().

fza <- new.env()
local(envir = fza, {
  params <- list(
    base_seed = 17500L,
    min_fraction = 0.25,
    log_variables = c("chlorophyll", "kd490", "adg443"),
    variables = c("sst_night", "salinity", "precipitation", "wind_u", "wind_v", "par", "kd490", "adg443", "chlorophyll"),
    predicted_pairs = list(c("salinity", "adg443", -1), c("chlorophyll", "kd490", 1), c("par", "precipitation", -1)),
    congruence = c(same = 0.95, similar = 0.85),
    delta_r = 0.2, n_perm = 999, max_n = 3000, k_max = 6, B_gap = 20,
    cores = max(1L, min(16L, parallel::detectCores() - 4L)))
  out_dir <- file.path("results", "fza")

  cube <- utils::read.csv(file.path(out_dir, "ocean_cube.csv"), stringsAsFactors = FALSE)
  cells <- utils::read.csv(file.path(out_dir, "ocean_cells.csv"))
  topo <- utils::read.csv(file.path("data", "raw", "fza", "etopo1_search_box.csv"), skip = 2, header = FALSE,
                          col.names = c("lat", "lon", "altitude"))
  depth <- tapply(topo$altitude, paste(floor(topo$lon / 0.25), floor(topo$lat / 0.25)), stats::median)
  cells$region <- ifelse(as.vector(depth[paste(floor(cells$lon / 0.25), floor(cells$lat / 0.25))]) > -200, "shelf", "slope and deep")
  months <- sort(unique(cube$month))

  ocean_data <- function(f) {
    ok <- !is.na(cube$value) & cube$valid_pixels > 0 & cube$valid_fraction >= f
    v <- ifelse(ok, cube$value, NA_real_)
    lg <- cube$variable %in% params$log_variables
    v[lg] <- log10(v[lg])
    site <- match(cube$cell, cells$cell); time <- match(cube$month, months)
    X <- matrix(NA_real_, nrow(cells) * length(months), length(params$variables), dimnames = list(NULL, params$variables))
    X[cbind((time - 1) * nrow(cells) + site, match(cube$variable, params$variables))] <- v
    X
  }
  index <- data.frame(site = rep(seq_len(nrow(cells)), length(months)), time = rep(seq_along(months), each = nrow(cells)))
  coords <- as.matrix(cells[, c("lon", "lat")])

  # drivers of D27, as in analysis/09d
  drv <- utils::read.csv(file.path(out_dir, "drivers.csv"), stringsAsFactors = FALSE)
  s <- paste(readLines(file.path("data", "raw", "fza", "drivers", "ana_17050001_2015.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  recs <- regmatches(s, gregexpr("<SerieHistorica[^>]*>.*?</SerieHistorica>", s, perl = TRUE))[[1]]
  tag <- function(r, t) { m <- regmatches(r, regexpr(sprintf("<%s>[^<]*</%s>", t, t), r)); if (length(m)) sub("<[^>]*>([^<]*)<.*", "\\1", m) else NA }
  ana <- data.frame(month = substr(vapply(recs, tag, "", "DataHora"), 1, 7), level = as.integer(vapply(recs, tag, "", "NivelConsistencia")),
                    discharge = as.numeric(vapply(recs, tag, "", "Media")), row.names = NULL)
  ana <- ana[order(ana$month, -ana$level), ]; ana <- ana[!duplicated(ana$month) & !is.na(ana$discharge), ]
  q <- c(ana$discharge[match(c("2015-02", "2015-03"), ana$month)], drv$discharge_obidos[match(months, drv$month)])
  stopifnot(!anyNA(q))
  n_t <- length(months)
  covariates <- data.frame(time = seq_len(n_t), discharge = q[3:(n_t + 2)], discharge_lag1 = q[2:(n_t + 1)],
                           discharge_lag2 = q[1:n_t], drv[match(months, drv$month), c("oni", "tna", "tsa")], row.names = NULL)

  # readings of protocol 16.8
  broken_stick <- function(values) {
    p <- length(values); bs <- rev(cumsum(1 / rev(seq_len(p))))
    above <- values > bs
    if (above[1]) which.min(c(above, FALSE)) - 1 else 0
  }
  pca_of <- function(R) {
    e <- eigen(R, symmetric = TRUE)
    L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)))
    dimnames(L) <- list(colnames(R), paste0("PC", seq_len(ncol(R))))
    list(values = e$values, loadings = L, n_bs = broken_stick(e$values))
  }
  tucker <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
  first_axis <- function(R_raw, R_cor) {          # the first raw axis against its best match
    pr <- pca_of(R_raw); pc <- pca_of(R_cor)
    C <- abs(vapply(seq_len(ncol(R_cor)), function(b) tucker(pr$loadings[, 1], pc$loadings[, b]), 0))
    b <- which.max(C)
    data.frame(raw_share = pr$values[1] / length(pr$values), raw_above_broken_stick = pr$n_bs >= 1,
               corrected_axis = b, corrected_share = pc$values[b] / length(pc$values),
               corrected_above_broken_stick = b <= pc$n_bs, congruence = C[b],
               verdict = as.character(cut(C[b], c(-Inf, params$congruence[["similar"]], params$congruence[["same"]], Inf),
                                          c("changed", "similar", "same"), right = FALSE)))
  }
  pair_table <- function(R_raw, R_cor) {
    pairs <- t(utils::combn(params$variables, 2))
    rr <- R_raw[pairs]; rc <- R_cor[pairs]
    d <- data.frame(a = pairs[, 1], b = pairs[, 2], r_raw = rr, r_corrected = rc, delta = rc - rr,
                    changes = abs(rc - rr) >= params$delta_r, predicted_sign = NA_real_, prediction_holds = NA)
    for (pp in params$predicted_pairs) {
      j <- which((pairs[, 1] == pp[1] & pairs[, 2] == pp[2]) | (pairs[, 1] == pp[2] & pairs[, 2] == pp[1]))
      s0 <- as.numeric(pp[3])
      d$predicted_sign[j] <- s0
      d$prediction_holds[j] <- sign(rc[j]) == s0 && abs(rc[j]) >= params$delta_r
    }
    d
  }
  # queen neighbours on the 0.25-degree grid and the contiguity test of 16.7
  nb_pairs <- local({
    D <- pmax(abs(outer(coords[, 1], coords[, 1], "-")), abs(outer(coords[, 2], coords[, 2], "-")))
    unname(which(D > 0 & D < 0.25 * 1.01 & upper.tri(D), arr.ind = TRUE))
  })
  contiguity <- function(cl, perm_seed) {
    ok <- !is.na(cl[nb_pairs[, 1]]) & !is.na(cl[nb_pairs[, 2]])
    pr <- nb_pairs[ok, , drop = FALSE]
    share <- function(z) mean(z[pr[, 1]] == z[pr[, 2]])
    obs <- share(cl)
    set.seed(perm_seed)
    have <- which(!is.na(cl))
    null <- replicate(params$n_perm, { z <- cl; z[have] <- z[have][sample.int(length(have))]; share(z) })
    c(same_share = obs, p95 = unname(stats::quantile(null, 0.95)), regions = as.numeric(obs > stats::quantile(null, 0.95)))
  }
  mode_of <- function(x) { t <- table(x); as.integer(names(t)[which.max(t)]) }
})
