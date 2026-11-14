# Stage 7 — confidence intervals of the reported means, and the joint comparators.
#
# Descriptive, on the replicates already written by analysis/07_full_grid.R,
# analysis/07c_amendment.R and analysis/09f_r_mode_simulation.R (no new data, no test,
# no decision).
#
# 1. Means with 95% intervals. For every data family, group of truths (the null truth; the
#    structured, crossed and between-0.3 truths pooled; the contiguous truth), approach,
#    method and metric of the stage 7 grid without perturbation: the mean over the
#    combinations (scenario x truth), each weighted equally, as in analysis/07_analysis.R,
#    with the stratified standard error sqrt(sum s_c^2 / n_c) / C and the normal 95%
#    interval. The same for the paired difference of each approach minus the raw data
#    ("none"), which is more precise because both are computed on the same data.
# 2. The same for the error of the correlations against the true signal (amendment
#    protocol-v1.1), by data family and approach.
# 3. The same for the space-time simulation of the modes of R, by cell and mode (one
#    stratum: the replicates of the cell).
# 4. The joint comparators (SBSS and MAF, spatial data only): every metric of the
#    combinations where they were run, beside the raw data and the proposal on the SAME
#    combinations and replicates, so that the comparison is paired.
#
# Outputs (not tracked): results/stage7_intervals.csv, results/stage7_amendment_intervals.csv,
#   results/r_mode_intervals.csv, results/stage7_comparators.csv

z <- stats::qnorm(0.975)
truth_group <- function(t) ifelse(t == "null", "null", ifelse(t == "contiguous", "contiguous", "structured"))

# mean of the combination means and its stratified standard error
strat <- function(value, stratum) {
  ok <- is.finite(value)
  by <- split(value[ok], stratum[ok])
  if (!length(by)) return(c(estimate = NA, se = NA, scenarios = 0, replicates = 0))
  mu <- vapply(by, mean, 0)
  v <- vapply(by, function(x) if (length(x) > 1) stats::var(x) / length(x) else NA_real_, 0)
  c(estimate = mean(mu), se = sqrt(sum(v, na.rm = TRUE)) / length(mu), scenarios = length(mu), replicates = sum(ok))
}
with_ci <- function(d) { d$lower <- d$estimate - z * d$se; d$upper <- d$estimate + z * d$se; d }

# --- 1. stage 7 grid -----------------------------------------------------------------------
grid <- read.csv(file.path("results", "stage7", "grid.csv"), stringsAsFactors = FALSE)
grid$data_family <- ifelse(grid$family == "fields", "spatial", grid$family)
grid <- grid[grid$perturbation == "none", ]
all <- do.call(rbind, lapply(grid$combo, function(k) readRDS(file.path("results", "stage7", sprintf("combo_%03d.rds", k)))))
all <- merge(all, grid[, c("combo", "label", "data_family", "truth_label")], by = "combo")
all$truth_group <- truth_group(all$truth_label)

raw <- all[all$approach == "none", c("combo", "replicate", "method", "metric", "value")]
names(raw)[names(raw) == "value"] <- "raw"
all <- merge(all, raw, by = c("combo", "replicate", "method", "metric"), all.x = TRUE)

keys <- unique(all[, c("data_family", "truth_group", "approach", "method", "metric")])
intervals <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  d <- all[all$data_family == k$data_family & all$truth_group == k$truth_group & all$approach == k$approach &
           all$method == k$method & all$metric == k$metric, ]
  lv <- strat(d$value, d$combo)
  df <- strat(d$value - d$raw, d$combo)
  data.frame(k, estimate = lv[["estimate"]], se = lv[["se"]], scenarios = lv[["scenarios"]], replicates = lv[["replicates"]],
             diff_raw = df[["estimate"]], diff_raw_se = df[["se"]], stringsAsFactors = FALSE)
}))
intervals <- with_ci(intervals)
intervals$diff_raw_lower <- intervals$diff_raw - z * intervals$diff_raw_se
intervals$diff_raw_upper <- intervals$diff_raw + z * intervals$diff_raw_se
write.csv(intervals, file.path("results", "stage7_intervals.csv"), row.names = FALSE)

# --- 2. amendment protocol-v1.1 --------------------------------------------------------------
files <- list.files(file.path("results", "stage7_amendment"), pattern = "^combo_\\d+\\.rds$", full.names = TRUE)
am <- do.call(rbind, lapply(files, readRDS))
am <- merge(am, grid[, c("combo", "data_family")], by = "combo")
keys <- unique(am[, c("data_family", "approach")])
am_int <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  d <- am[am$data_family == keys$data_family[i] & am$approach == keys$approach[i], ]
  s <- strat(d$rms_signal, d$combo)
  data.frame(keys[i, ], metric = "rms_signal", estimate = s[["estimate"]], se = s[["se"]],
             scenarios = s[["scenarios"]], replicates = s[["replicates"]], stringsAsFactors = FALSE)
}))
write.csv(with_ci(am_int), file.path("results", "stage7_amendment_intervals.csv"), row.names = FALSE)

# --- 3. modes of R in space-time ------------------------------------------------------------
files <- list.files(file.path("results", "r_mode_simulation"), pattern = "^cell_\\d+_rep_\\d+\\.rds$", full.names = TRUE)
rm <- do.call(rbind, lapply(files, function(f) { x <- readRDS(f); x[, c("association", "noise_share", "truth", "cell", "replicate",
                                                                         "grouping", "mode", "class", "rms")] }))
rm <- rm[rm$truth == "structured" & rm$grouping == "estimated" & rm$class == "all", ]
keys <- unique(rm[, c("association", "noise_share", "mode")])
rm_int <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  d <- rm[rm$association == keys$association[i] & rm$noise_share == keys$noise_share[i] & rm$mode == keys$mode[i], ]
  s <- strat(d$rms, d$cell)
  data.frame(keys[i, ], metric = "rms", estimate = s[["estimate"]], se = s[["se"]], replicates = s[["replicates"]],
             stringsAsFactors = FALSE)
}))
write.csv(with_ci(rm_int), file.path("results", "r_mode_intervals.csv"), row.names = FALSE)

# --- 4. joint comparators -------------------------------------------------------------------
joint <- unique(all[all$approach %in% c("sbss", "maf"), c("combo", "method", "metric")])
cmp <- merge(all, joint, by = c("combo", "method", "metric"))
cmp <- cmp[cmp$approach %in% c("none", "sbss", "maf", "default", "independent"), ]
# only replicates where every compared approach has a value, so that the comparison is paired
cmp <- cmp[is.finite(cmp$value), ]
n_ap <- stats::aggregate(approach ~ combo + replicate + method + metric, data = cmp, FUN = function(a) length(unique(a)))
need <- stats::aggregate(approach ~ combo + method + metric, data = cmp, FUN = function(a) length(unique(a)))
names(need)[4] <- "needed"
n_ap <- merge(n_ap, need, by = c("combo", "method", "metric"))
cmp <- merge(cmp, n_ap[n_ap$approach == n_ap$needed, c("combo", "replicate", "method", "metric")],
             by = c("combo", "replicate", "method", "metric"))
keys <- unique(cmp[, c("truth_group", "approach", "method", "metric")])
comparators <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  d <- cmp[cmp$truth_group == k$truth_group & cmp$approach == k$approach & cmp$method == k$method & cmp$metric == k$metric, ]
  s <- strat(d$value, d$combo)
  data.frame(k, scenarios_labels = paste(sort(unique(d$label)), collapse = "; "), estimate = s[["estimate"]], se = s[["se"]],
             scenarios = s[["scenarios"]], replicates = s[["replicates"]], stringsAsFactors = FALSE)
}))
write.csv(with_ci(comparators), file.path("results", "stage7_comparators.csv"), row.names = FALSE)
cat("written: stage7_intervals.csv, stage7_amendment_intervals.csv, r_mode_intervals.csv, stage7_comparators.csv\n")
