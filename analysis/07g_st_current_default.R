# Stage 7 — the space-time cells of the grid with the current default of R (decision D29).
#
# Why. In stage 7 the correction of R in space-time was whitening, the default of D7 at the
# time. After the stage 9 simulation (analysis/09f_r_mode_simulation.R), the default became
# the conditional mode by group followed by the autoregressive filter. This script reruns
# the parts of the space-time cells that depend on R, with the current default, so that
# the method the package recommends is the one evaluated in every data family. The data
# matrix is not affected: it has one basis per variable, which does not depend on the mode
# of R.
#
# The data are those of analysis/07_full_grid.R: the same combinations, replicates and
# seeds (8800 + 1000 * combination + replicate; results/stage7/grid.csv). As a check that
# the data are the same, the raw-data rows are recomputed and compared with
# results/stage7/combo_NNN.rds.
# Per replicate: PCA on the corrected R (the metrics of run_downstream()), the error of R
# against the true residual correlations and against R_true, and the error against the
# correlation of the true signal (the reference of amendment protocol-v1.1).
#
# Runs in parallel and resumes: one file per combination.
# Outputs (not tracked): results/stage7_st_default/combo_NNN.rds,
#   results/stage7_st_default/progress.log, results/stage7_st_default/check_raw.csv,
#   results/stage7_st_default_intervals.csv (means over the combinations, each weighted
#   equally, with the stratified standard error and the normal 95% interval, as in
#   analysis/07f_intervals.R; the truths grouped as there),
#   results/stage7_st_default_contrasts.csv (paired differences, on the same data, between
#   one basis per variable and the current default: the error of R against the true signal,
#   from results/stage7_amendment/, and the distance of the first PCA axes to those of the
#   true signal, from results/stage7/; structured, crossed and between-0.3 truths)

suppressMessages(devtools::load_all(quiet = TRUE))
library(parallel)
source(file.path("analysis", "d4_scenarios.R"))

base_seed <- 8800L
grid <- read.csv(file.path("results", "stage7", "grid.csv"), stringsAsFactors = FALSE)
todo <- grid[grid$family == "spatiotemporal" & grid$perturbation == "none", ]
reps_big <- utils::read.csv(file.path("results", "stage7", "timing_st100.csv"))$replicates
out_dir <- file.path("results", "stage7_st_default")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "progress.log")

one_st <- function(g, r) {
  seed <- base_seed + 1000L * g$combo + r                 # as in analysis/07_full_grid.R
  t_rep <- Sys.time()
  s <- simulate(g, seed, g$truth, between = g$between)
  truth_tab <- truth_table(s$groups)
  latent <- if (!is.null(s$X_latent)) s$X_latent else s$X
  signal <- latent - sweep(s$components$large, 2, sqrt(truth_tab$share), "*")
  tr <- list(R_true = s$R_true, classes = if (g$truth == "null") NULL else s$classes, signal = signal)
  sig <- diagnose_variables(s)
  gr <- group_regimes(sig)
  cr <- correct(s, gr, seed = seed, data_basis = "union")
  R_raw <- stats::cor(s$X)
  R_res <- stats::cor(s$components$residual)
  R_sig <- stats::cor(signal)
  ut <- upper.tri(R_res)
  rms <- function(R, T) sqrt(mean((R - T)[ut]^2))
  one <- function(approach, R) cbind(approach = approach, rbind(
    run_downstream(s$X, "pca", truth = tr, R = R),
    data.frame(method = "correlation", metric = c("rms", "rms_vs_R_true", "rms_signal"),
               value = c(rms(R, R_res), rms(R, s$R_true), rms(R, R_sig)))))
  out <- rbind(one("none", R_raw), one("conditional_ar", cr$R))
  cbind(combo = g$combo, replicate = r, seed = seed, mode = cr$mode %||% NA_character_, out,
        seconds_replicate = as.numeric(difftime(Sys.time(), t_rep, units = "secs")))
}

if (!identical(Sys.getenv("DEPPREP_SOURCE_ONLY"), "1")) {
  Sys.setenv(RENV_CONFIG_SANDBOX_ENABLED = "FALSE")
  cl <- makeCluster(max(1, min(16, detectCores() - 4)), setup_timeout = 900)
  clusterCall(cl, function(wd) { setwd(wd); suppressMessages(devtools::load_all(quiet = TRUE))
    source(file.path("analysis", "d4_scenarios.R")); NULL }, getwd())
  clusterExport(cl, c("base_seed", "one_st"))
  cat(format(Sys.time()), "start;", nrow(todo), "combinations\n", file = log_file, append = TRUE)
  for (k in todo$combo) {
    g <- todo[todo$combo == k, ]
    f <- file.path(out_dir, sprintf("combo_%03d.rds", k))
    if (file.exists(f)) next
    t0 <- Sys.time()
    reps <- seq_len(if (g$n == 100) reps_big else g$n_rep)
    saveRDS(do.call(rbind, parLapply(cl, reps, function(r, g) one_st(g, r), g = g)), f)
    cat(format(Sys.time()), sprintf("combo %d (%s %s) done in %.1f min\n", k, g$label, g$truth_label,
                                    as.numeric(difftime(Sys.time(), t0, units = "mins"))), file = log_file, append = TRUE)
  }
  stopCluster(cl)

  # check: the raw-data rows must equal those of stage 7 (same data)
  new <- do.call(rbind, lapply(todo$combo, function(k) readRDS(file.path(out_dir, sprintf("combo_%03d.rds", k)))))
  old <- do.call(rbind, lapply(todo$combo, function(k) readRDS(file.path("results", "stage7", sprintf("combo_%03d.rds", k)))))
  key <- c("combo", "replicate", "method", "metric")
  m <- merge(new[new$approach == "none", c(key, "value")], old[old$approach == "none", c(key, "value")], by = key)
  check <- data.frame(rows_compared = nrow(m),
                      max_abs_difference = max(abs(m$value.x - m$value.y), na.rm = TRUE),
                      modes = paste(unique(new$mode[new$approach == "conditional_ar"]), collapse = "; "))
  write.csv(check, file.path(out_dir, "check_raw.csv"), row.names = FALSE)
  print(check)

  # means with 95% intervals
  new <- merge(new, todo[, c("combo", "label", "truth_label")], by = "combo")
  new$truth_group <- ifelse(new$truth_label == "null", "null", ifelse(new$truth_label == "contiguous", "contiguous", "structured"))
  strat <- function(value, stratum) {
    ok <- is.finite(value); by <- split(value[ok], stratum[ok])
    mu <- vapply(by, mean, 0); v <- vapply(by, function(x) if (length(x) > 1) stats::var(x) / length(x) else NA_real_, 0)
    c(estimate = mean(mu), se = sqrt(sum(v, na.rm = TRUE)) / length(mu), scenarios = length(mu), replicates = sum(ok))
  }
  keys <- unique(new[, c("truth_group", "approach", "method", "metric")])
  iv <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- new[new$truth_group == keys$truth_group[i] & new$approach == keys$approach[i] & new$method == keys$method[i] &
             new$metric == keys$metric[i], ]
    s <- strat(d$value, d$combo)
    data.frame(data_family = "spatiotemporal", keys[i, ], estimate = s[["estimate"]], se = s[["se"]],
               scenarios = s[["scenarios"]], replicates = s[["replicates"]], stringsAsFactors = FALSE)
  }))
  iv$lower <- iv$estimate - stats::qnorm(0.975) * iv$se
  iv$upper <- iv$estimate + stats::qnorm(0.975) * iv$se
  write.csv(iv, file.path("results", "stage7_st_default_intervals.csv"), row.names = FALSE)

  # paired contrasts with one basis per variable (positive: the current default errs less)
  key2 <- c("combo", "replicate")
  st_str <- todo$combo[todo$truth_label %in% c("structured", "crossed", "between03")]
  amd <- do.call(rbind, lapply(st_str, function(k) readRDS(file.path("results", "stage7_amendment", sprintf("combo_%03d.rds", k)))))
  a <- merge(amd[amd$approach == "independent", c(key2, "rms_signal")],
             new[new$approach == "conditional_ar" & new$metric == "rms_signal", c(key2, "value")], by = key2)
  p <- merge(old[old$approach == "independent" & old$method == "pca" & old$metric == "subspace_distance_signal" &
                   old$combo %in% st_str, c(key2, "value")],
             new[new$approach == "conditional_ar" & new$metric == "subspace_distance_signal" & new$combo %in% st_str,
                 c(key2, "value")], by = key2)
  one <- function(metric, x, y, combo) {
    s <- strat(x - y, combo)
    data.frame(contrast = "independent - conditional_ar", metric = metric, mean_independent = mean(x), mean_conditional_ar = mean(y),
               estimate = s[["estimate"]], se = s[["se"]], scenarios = s[["scenarios"]], replicates = s[["replicates"]])
  }
  ct <- rbind(one("rms_signal", a$rms_signal, a$value, a$combo),
              one("subspace_distance_signal", p$value.x, p$value.y, p$combo))
  ct$lower <- ct$estimate - stats::qnorm(0.975) * ct$se
  ct$upper <- ct$estimate + stats::qnorm(0.975) * ct$se
  write.csv(ct, file.path("results", "stage7_st_default_contrasts.csv"), row.names = FALSE)
}
