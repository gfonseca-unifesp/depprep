# Amendment protocol-v1.3.2, section 18.3 — global basis against bases by group.
#
# In spatial and temporal data the default of R is one global basis (the union of the bases
# selected on all the dependent variables), while the rules of the method are stated for
# bases by group. This script shows what the simplification costs, on the replicates
# already written by analysis/07_full_grid.R (no new data, no test, no decision).
#
# For spatial and temporal data, the combinations without perturbation, and the approaches
# "default" (global basis) and "groups" (one basis per group, union across groups), paired
# by replicate:
#   - error of R against the correlation of the true residual components ("rms"; exact in
#     the null truth, where there are no classes);
#   - error of R against R_true ("rms_vs_R_true");
#   - distance of the PCA subspace to that of the true signal ("subspace_distance_signal").
# The difference global minus groups is averaged over the replicates of each combination
# and then over the combinations, each weighted equally, with the stratified standard error
# of analysis/07f_intervals.R and its normal 95% interval; by data family and group of
# truths (null; structured, crossed and between 0.3 pooled; contiguous).
#
# Output (not tracked): results/global_vs_groups.csv

z <- stats::qnorm(0.975)
truth_group <- function(t) ifelse(t == "null", "null", ifelse(t == "contiguous", "contiguous", "structured"))
strat <- function(value, stratum) {
  ok <- is.finite(value)
  by <- split(value[ok], stratum[ok])
  mu <- vapply(by, mean, 0)
  v <- vapply(by, function(x) if (length(x) > 1) stats::var(x) / length(x) else NA_real_, 0)
  c(estimate = mean(mu), se = sqrt(sum(v, na.rm = TRUE)) / length(mu), combinations = length(mu), replicates = sum(ok))
}

grid <- utils::read.csv(file.path("results", "stage7", "grid.csv"), stringsAsFactors = FALSE)
grid$fam <- ifelse(grid$family == "fields", "spatial", grid$family)
use <- grid[grid$perturbation == "none" & grid$fam %in% c("spatial", "temporal"), ]
metrics <- list(c("correlation", "rms"), c("correlation", "rms_vs_R_true"), c("pca", "subspace_distance_signal"))

rows <- do.call(rbind, lapply(seq_len(nrow(use)), function(i) {
  d <- readRDS(file.path("results", "stage7", sprintf("combo_%03d.rds", use$combo[i])))
  d <- d[d$approach %in% c("default", "groups") & paste(d$method, d$metric) %in% vapply(metrics, paste, "", collapse = " "), ]
  w <- stats::reshape(d[c("replicate", "approach", "method", "metric", "value")], idvar = c("replicate", "method", "metric"),
                      timevar = "approach", direction = "wide")
  data.frame(combo = use$combo[i], data_family = use$fam[i], truth_group = truth_group(use$truth_label[i]),
             method = w$method, metric = w$metric, global = w$value.default, groups = w$value.groups,
             difference = w$value.default - w$value.groups)
}))

out <- do.call(rbind, lapply(split(rows, list(rows$data_family, rows$truth_group, rows$method, rows$metric), drop = TRUE), function(d) {
  g <- strat(d$global, d$combo); b <- strat(d$groups, d$combo); df <- strat(d$difference, d$combo)
  data.frame(data_family = d$data_family[1], truth_group = d$truth_group[1], method = d$method[1], metric = d$metric[1],
             global = g[["estimate"]], groups = b[["estimate"]], difference = df[["estimate"]], se = df[["se"]],
             lower = df[["estimate"]] - z * df[["se"]], upper = df[["estimate"]] + z * df[["se"]],
             relevant = abs(df[["estimate"]]) > 0.05, combinations = df[["combinations"]], replicates = df[["replicates"]])
}))
out <- out[order(out$data_family, out$method, out$metric, match(out$truth_group, c("null", "structured", "contiguous"))), ]
print(out, row.names = FALSE, digits = 3)
utils::write.csv(out, file.path("results", "global_vs_groups.csv"), row.names = FALSE)
