# Amendment protocol-v1.3.2, section 18.5 (decision D36) — weaker classes.
#
# In the stage 7 grid, k-means on the raw data already recovers the classes with an ARI of
# 0.95 to 0.99, so the differences between corrections sit at the ceiling. The structured
# truth (blocks of 0.5 within the regime groups, none between them, three random classes)
# is rerun with a smaller class effect on one base scenario of each family: S n=400 high,
# T T=480 high and ST 50x60 (analysis/d4_scenarios.R).
#
# 1. Pilot. For each scenario and class effect 0.3, 0.4, 0.5, 0.6, 0.7 and 0.8, 10 replicates
#    of the raw data only; the effect of each family is the one whose mean raw ARI is
#    closest to 0.6. Seeds 39000 + 1000 * scenario + 100 * effect index + replicate.
# 2. Main run. 100 replicates (50 in space-time) at the chosen effect. Approaches: none
#    (raw); independent (one basis per variable, the proposal for the data matrix);
#    default (the default correction of the package, data on the union of its bases: the
#    global basis in space and time, the group bases in space-time); groups (one basis per
#    group, data on their union). Read: k-means with the true number of classes
#    (run_downstream(), metric ari_true_k), paired differences with normal 95% intervals,
#    against the relevance threshold of 0.05. Seeds 30000 + 1000 * scenario + replicate.
#
# Runs in parallel (DEPPREP_WORKERS workers, 12 by default) and resumes from the files
# written. Outputs (not tracked): results/weak_classes/pilot.csv,
#   results/weak_classes/scenario_N.rds, results/weak_classes_summary.csv,
#   results/weak_classes_differences.csv

suppressMessages(devtools::load_all(quiet = TRUE))
library(parallel)
source(file.path("analysis", "d4_scenarios.R"))
out_dir <- file.path("results", "weak_classes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "progress.log")
effects <- c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
target_ari <- 0.6
labels <- c("S n=400 high", "T T=480 high", "ST 50x60")
base <- rbind(scenarios, extra_scenarios, d14_scenarios)
scen <- base[match(labels, base$label), ]
scen$index <- seq_len(nrow(scen))
scen$n_rep <- ifelse(scen$family == "spatiotemporal", 50L, 100L)

# the generator of analysis/d4_scenarios.R (truth "structured", between 0), with the class
# effect as an argument instead of 1
sim_weak <- function(sc, seed, effect) {
  g <- switch(sc$family, spatial = spatial_groups(if (sc$heterogeneity == "high") 0.1 else 0.25, sc$smoothness),
              temporal = temporal_groups(if (sc$heterogeneity == "high") 0.3 else 0.6), spatiotemporal = st_groups(sc$smoothness))
  R_true <- make_R_true(g, "blocks", within = 0.5, between = 0)
  classes <- list(k = 3, type = "random", effect = effect)
  switch(sc$family,
    spatial = sim_spatial(sc$n, g, R_true = R_true, classes = classes, seed = seed),
    temporal = sim_temporal(sc$n_times, g, R_true = R_true, classes = classes, seed = seed),
    spatiotemporal = sim_spatiotemporal(sc$n, sc$n_times, g, R_true = R_true, classes = classes, seed = seed))
}
truth_of <- function(s) {
  fam <- s$family
  tt <- truth_table(s$groups)
  latent <- if (!is.null(s$X_latent)) s$X_latent else s$X
  position <- switch(fam, spatial = s$coords, temporal = matrix(s$time),
                     spatiotemporal = cbind(s$coords[s$index$site, ], s$index$time / max(s$index$time)))
  list(R_true = s$R_true, classes = s$classes, signal = latent - sweep(s$components$large, 2, sqrt(tt$share), "*"), position = position)
}
ari_of <- function(X, tr, seed) {
  d <- run_downstream(X, "kmeans", truth = tr, seed = seed, max_n = 3000)
  d$value[d$metric == "ari_true_k"]
}
one_pilot <- function(sc, ei, r) {
  seed <- 39000L + 1000L * sc$index + 100L * ei + r
  s <- sim_weak(sc, seed, effects[ei])
  data.frame(scenario = sc$label, effect = effects[ei], replicate = r, seed = seed, ari_raw = ari_of(s$X, truth_of(s), seed))
}
one_rep <- function(sc, effect, r) {
  seed <- 30000L + 1000L * sc$index + r
  t0 <- Sys.time()
  s <- sim_weak(sc, seed, effect)
  tr <- truth_of(s)
  gr <- group_regimes(diagnose_variables(s))
  X <- list(none = s$X,
            independent = correct(s, gr, seed = seed, data_basis = "own")$X,
            default = correct(s, gr, seed = seed, data_basis = "union")$X,
            groups = correct(s, gr, mode = "conditional", scope = "groups", seed = seed, data_basis = "union")$X)
  data.frame(scenario = sc$label, family = sc$family, effect = effect, replicate = r, seed = seed, approach = names(X),
             ari = vapply(names(X), function(a) ari_of(X[[a]], tr, seed), 0),
             seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), row.names = NULL)
}

Sys.setenv(RENV_CONFIG_SANDBOX_ENABLED = "FALSE")
n_workers <- as.integer(Sys.getenv("DEPPREP_WORKERS", "12"))
cl <- makeCluster(n_workers, setup_timeout = 900)
clusterCall(cl, function(wd) { setwd(wd); suppressMessages(devtools::load_all(quiet = TRUE))
  source(file.path("analysis", "d4_scenarios.R")); NULL }, getwd())
clusterExport(cl, c("sim_weak", "truth_of", "ari_of", "one_pilot", "one_rep", "effects"))

# --- 1. Pilot -------------------------------------------------------------------------------
pilot_file <- file.path(out_dir, "pilot.csv")
if (!file.exists(pilot_file)) {
  tasks <- expand.grid(i = seq_len(nrow(scen)), ei = seq_along(effects), r = 1:10)
  pilot <- do.call(rbind, parLapply(cl, split(tasks, seq_len(nrow(tasks))), function(t, scen) one_pilot(scen[t$i, ], t$ei, t$r), scen = scen))
  utils::write.csv(pilot, pilot_file, row.names = FALSE)
  cat(format(Sys.time()), "pilot done\n", file = log_file, append = TRUE)
}
pilot <- utils::read.csv(pilot_file)
pm <- stats::aggregate(ari_raw ~ scenario + effect, pilot, mean)
chosen <- vapply(scen$label, function(l) { d <- pm[pm$scenario == l, ]; d$effect[which.min(abs(d$ari_raw - target_ari))] }, 0)
print(pm, row.names = FALSE, digits = 3); print(chosen)

# --- 2. Main run ----------------------------------------------------------------------------
for (i in seq_len(nrow(scen))) {
  f <- file.path(out_dir, sprintf("scenario_%d.rds", i))
  if (file.exists(f)) next
  t0 <- Sys.time()
  res <- parLapply(cl, seq_len(scen$n_rep[i]), function(r, sc, effect) tryCatch(one_rep(sc, effect, r),
    error = function(e) data.frame(scenario = sc$label, replicate = r, message = conditionMessage(e))), sc = scen[i, ], effect = chosen[[i]])
  bad <- vapply(res, function(x) "message" %in% names(x), TRUE)
  if (any(bad)) utils::write.csv(do.call(rbind, res[bad]), file.path(out_dir, sprintf("errors_%d.csv", i)), row.names = FALSE)
  saveRDS(do.call(rbind, res[!bad]), f)
  cat(format(Sys.time()), sprintf("%s (effect %.1f) done in %.1f min, %d failed\n", scen$label[i], chosen[[i]],
                                  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(bad)), file = log_file, append = TRUE)
}
stopCluster(cl)

# --- 3. Summary -----------------------------------------------------------------------------
z <- stats::qnorm(0.975)
all <- do.call(rbind, lapply(seq_len(nrow(scen)), function(i) readRDS(file.path(out_dir, sprintf("scenario_%d.rds", i)))))
summ <- do.call(rbind, lapply(split(all, list(all$scenario, all$approach), drop = TRUE), function(d)
  data.frame(scenario = d$scenario[1], family = d$family[1], effect = d$effect[1], approach = d$approach[1],
             ari = mean(d$ari), lower = mean(d$ari) - z * stats::sd(d$ari) / sqrt(nrow(d)),
             upper = mean(d$ari) + z * stats::sd(d$ari) / sqrt(nrow(d)), replicates = nrow(d))))
wide <- stats::reshape(all[c("scenario", "family", "effect", "replicate", "approach", "ari")],
                       idvar = c("scenario", "family", "effect", "replicate"), timevar = "approach", direction = "wide")
contrasts <- list(c("independent", "none"), c("independent", "default"), c("independent", "groups"), c("default", "none"))
diffs <- do.call(rbind, lapply(split(wide, wide$scenario), function(d) do.call(rbind, lapply(contrasts, function(cc) {
  x <- d[[paste0("ari.", cc[1])]] - d[[paste0("ari.", cc[2])]]
  m <- mean(x); se <- stats::sd(x) / sqrt(length(x))
  data.frame(scenario = d$scenario[1], family = d$family[1], effect = d$effect[1], contrast = paste(cc, collapse = " - "),
             difference = m, lower = m - z * se, upper = m + z * se, relevant = abs(m) > 0.05, replicates = length(x))
}))))
summ <- summ[order(match(summ$scenario, labels), match(summ$approach, c("none", "independent", "default", "groups"))), ]
print(summ, row.names = FALSE, digits = 3); print(diffs, row.names = FALSE, digits = 3)
utils::write.csv(summ, file.path("results", "weak_classes_summary.csv"), row.names = FALSE)
utils::write.csv(diffs, file.path("results", "weak_classes_differences.csv"), row.names = FALSE)
