# Amendment protocol-v1.3.2, section 18.2 — sensitivity of the default of R in the Foz.
#
# The sensitivity runs of protocol 16.6 (valid fractions 0 and 0.5; the drivers of D27)
# used whitening for R. This script repeats them with the default of D29 (conditional + AR,
# data matrix on the union of the group bases, as in the conditional_ar run of
# analysis/09d) and reads them as in protocol 16.8: the first axis of PCA against the raw
# data, the three predicted pairs, and the number of pairs that change by 0.2 or more. The
# main run (valid fraction 0.25, no drivers) is analysis/09d's conditional_ar run, read
# here from its outputs for the comparison.
#
# The diagnosis and grouping at each valid fraction are recomputed with the settings of
# 09d (nsim 499, seed 17500) and must give the groups registered in ocean_groups.csv.
# Deterministic; seed 17500 as in protocol 16. Resumes: each correction is saved in
# results/fza/ocean_default_sensitivity_<run>.rds.
#
# Outputs (not tracked), in results/fza/: ocean_default_sensitivity_runs.csv,
#   ocean_default_sensitivity_pca.csv, ocean_default_sensitivity_pairs.csv

suppressMessages(devtools::load_all(quiet = TRUE))
source(file.path("analysis", "fza_ocean_setup.R"))
Sys.setenv(RENV_CONFIG_SANDBOX_ENABLED = "FALSE")      # socket workers of correct(cores =)
p <- fza$params; seed <- p$base_seed
cores <- as.integer(Sys.getenv("DEPPREP_CORES", p$cores))

runs <- data.frame(run = c("fraction_0", "fraction_0.5", "drivers"), min_fraction = c(0, 0.5, 0.25),
                   drivers = c(FALSE, FALSE, TRUE), stringsAsFactors = FALSE)
registered_groups <- utils::read.csv(file.path(fza$out_dir, "ocean_groups.csv"))
comemb <- function(v, g) { o <- order(v); outer(g[o], g[o], "==") }

run_rows <- list(); pca_rows <- list(); pair_rows <- list()
for (i in seq_len(nrow(runs))) {
  r <- runs[i, ]
  X <- fza$ocean_data(r$min_fraction)
  saved <- file.path(fza$out_dir, paste0("ocean_default_sensitivity_", r$run, ".rds"))
  if (file.exists(saved)) {
    sv <- readRDS(saved); cat(r$run, ": resumed\n")
  } else {
    t0 <- Sys.time()
    sig <- diagnose_variables(X, coords = fza$coords, index = fza$index, nsim = 499, perm_seed = seed)
    gr <- group_regimes(sig, seed = seed)
    reg <- registered_groups[registered_groups$min_fraction == r$min_fraction, ]
    same_groups <- identical(comemb(gr$variable, gr$group), comemb(reg$variable, reg$group)) &&
      identical(gr$type[order(gr$variable)], reg$regime[order(reg$variable)])
    t1 <- Sys.time()
    cr <- correct(X, gr, coords = fza$coords, index = fza$index, mode = "conditional_ar", data_basis = "union",
                  seed = seed, cores = cores, covariates = if (r$drivers) fza$covariates else NULL)
    sv <- list(R = cr$R, kn = cr$kn, adjustment = cr$adjustment, warnings = cr$warnings, same_groups = same_groups,
               time_diagnosis = as.numeric(difftime(t1, t0, units = "secs")),
               time_correct = as.numeric(difftime(Sys.time(), t1, units = "secs")))
    saveRDS(sv, saved)
    cat(sprintf("%s: diagnosis %.0f s, correct() %.0f s, same groups as registered: %s\n", r$run,
                sv$time_diagnosis, sv$time_correct, same_groups))
  }
  R_raw <- stats::cor(X, use = "pairwise.complete.obs")
  R_cor <- sv$R[p$variables, p$variables]
  run_rows[[r$run]] <- data.frame(r, mode = "conditional_ar", same_groups_as_registered = sv$same_groups,
    kn_groups = paste(sprintf("%s %.3f", names(sv$kn), sv$kn), collapse = "; "), adjustment = sv$adjustment,
    time_correct = sv$time_correct, warnings = paste(unique(sv$warnings), collapse = " | "))
  pca_rows[[r$run]] <- data.frame(run = r$run, fza$first_axis(R_raw, R_cor))
  pair_rows[[r$run]] <- data.frame(run = r$run, fza$pair_table(R_raw, R_cor))
}

# the main default run of analysis/09d, for the comparison
main_pairs <- utils::read.csv(file.path(fza$out_dir, "ocean_pairs.csv"))
main_pairs <- main_pairs[main_pairs$run == "conditional_ar", ]
main_pca <- utils::read.csv(file.path(fza$out_dir, "ocean_pca.csv"))
main_pca <- main_pca[main_pca$run == "conditional_ar" & main_pca$axis == 1, ]
runs_out <- do.call(rbind, run_rows)
pca_out <- rbind(data.frame(run = "main (09d conditional_ar)", main_pca[c("raw_share", "raw_above_broken_stick", "corrected_axis",
                   "corrected_share", "corrected_above_broken_stick", "congruence", "verdict")]), do.call(rbind, pca_rows))
pairs_out <- rbind(data.frame(run = "main (09d conditional_ar)", main_pairs[c("a", "b", "r_raw", "r_corrected", "delta", "changes",
                     "predicted_sign", "prediction_holds")]), do.call(rbind, pair_rows))
summary_pairs <- stats::aggregate(cbind(changes, prediction_holds) ~ run, pairs_out, function(x) sum(x, na.rm = TRUE), na.action = stats::na.pass)
print(runs_out, row.names = FALSE); print(pca_out, row.names = FALSE, digits = 3); print(summary_pairs, row.names = FALSE)
print(pairs_out[!is.na(pairs_out$predicted_sign), ], row.names = FALSE, digits = 3)
utils::write.csv(runs_out, file.path(fza$out_dir, "ocean_default_sensitivity_runs.csv"), row.names = FALSE)
utils::write.csv(pca_out, file.path(fza$out_dir, "ocean_default_sensitivity_pca.csv"), row.names = FALSE)
utils::write.csv(pairs_out, file.path(fza$out_dir, "ocean_default_sensitivity_pairs.csv"), row.names = FALSE)
