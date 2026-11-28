# Amendment protocol-v1.3.2, section 18.1 — planted signal in the Foz.
#
# The registered reading of the ocean case (protocol 16.8) cannot tell "the cell-months
# form no types beyond the regions" from an over-correction. Here the real cube (valid
# fraction 0.25) is given a known signal and run through the whole pipeline: diagnosis
# (nsim 499), grouping, and correct() with the defaults.
#
# 1. Classes. Every variable is standardised over its observed rows; three classes are
#    drawn at random for every cell-month (balanced, not regions, not periods), and each
#    class shifts every variable by a mean drawn as in the simulation generators
#    (.class_effects(), standard deviation `effect`), with effect 1 (the simulations) and
#    0.5. The data matrix X (one basis per variable, the default) is read with k-means, as
#    in protocol 16.7: on a seeded subsample of 3,000 complete rows, the number of classes
#    by the gap statistic (at most 6) and also k = 3; ARI against the planted classes on
#    the same rows, raw (spiked) against corrected; and whether the modal classes of the
#    cells form regions (the contiguity test of 16.7).
# 2. A correlation. A common white component c * z (z independent standard normal across
#    cell-months) is added to the two standardised variables whose default corrected
#    correlation (analysis/09d, run conditional_ar) is closest to zero. The size c is set
#    before the run so that the planted correlation on the scale of the residuals,
#    c^2 / sqrt((v_a + c^2) (v_b + c^2)), is 0.3, where v is the share of each variable's
#    variance left by its correction (verify(), run main of 09d). The whole pipeline is run
#    with the default of R (conditional + AR).
# 3. Negative control (decision D35). Copies of salinity and of the absorption of dissolved
#    organic matter shifted by 12 months (the value of the same cell a year later; the last
#    12 months are missing) are added to the nine variables, and the pipeline is run with
#    the default of R. The pairs salinity - salinity a year later and salinity - absorption
#    a year later share the seasonal cycle and the spatial pattern but no month-to-month
#    association; the correction should bring them close to zero.
#
# Seeds: 20300 for the planted classes and components (classes: 20300 + 10 * effect;
# correlation: 20300 + 1), 17500 for the pipeline (as in protocol 16). Resumes: each run
# is saved in results/fza/ocean_spike_<run>.rds.
#
# Outputs (not tracked), in results/fza/: ocean_spike_classes.csv, ocean_spike_pairs.csv,
#   ocean_spike_runs.csv

suppressMessages(devtools::load_all(quiet = TRUE))
source(file.path("analysis", "fza_ocean_setup.R"))
Sys.setenv(RENV_CONFIG_SANDBOX_ENABLED = "FALSE")
p <- fza$params; seed <- p$base_seed; spike_seed <- 20300L
cores <- as.integer(Sys.getenv("DEPPREP_CORES", p$cores))
X0 <- fza$ocean_data(p$min_fraction)
Z0 <- scale(X0)                                            # standardised over the observed rows
attr(Z0, "scaled:center") <- NULL; attr(Z0, "scaled:scale") <- NULL
n <- nrow(Z0)

pipeline <- function(name, X, mode, data_basis) {
  saved <- file.path(fza$out_dir, paste0("ocean_spike_", name, ".rds"))
  if (file.exists(saved)) { cat(name, ": resumed\n"); return(readRDS(saved)) }
  t0 <- Sys.time()
  sig <- diagnose_variables(X, coords = fza$coords, index = fza$index, nsim = 499, perm_seed = seed)
  gr <- group_regimes(sig, seed = seed)
  cr <- correct(X, gr, coords = fza$coords, index = fza$index, mode = mode, data_basis = data_basis,
                seed = seed, cores = cores)
  out <- list(R = cr$R, X = if (data_basis == "own") cr$X else NULL, kn = cr$kn, groups = gr[c("variable", "type", "group")],
              seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(out, saved)
  cat(sprintf("%s: %.0f s\n", name, out$seconds))
  out
}

# --- 1. Classes ---------------------------------------------------------------------------
nearest <- function(Z, centres) {
  d <- vapply(seq_len(nrow(centres)), function(j) rowSums(sweep(Z, 2, centres[j, ])^2), numeric(nrow(Z)))
  max.col(-matrix(d, nrow(Z)), ties.method = "first")
}
kmeans_read <- function(Z, labels, sub, k_fixed = 3) {
  Zs <- Z[sub, , drop = FALSE]
  .with_stream(seed, .streams[["downstream"]], {
    km <- function(x, k) stats::kmeans(x, k, nstart = 10, iter.max = 50)
    gap <- cluster::clusGap(Zs, km, K.max = p$k_max, B = p$B_gap, verbose = FALSE)
    k <- cluster::maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method = "firstSEmax")
    fit <- if (k > 1) km(Zs, k) else NULL
    lab_gap <- if (k > 1) fit$cluster else rep(1L, nrow(Zs))
    lab_all <- if (k > 1) nearest(Z, fit$centers) else rep(1L, nrow(Z))   # every complete row, as in 09d
    lab_3 <- km(Zs, k_fixed)$cluster
    list(k = k, lab_gap = lab_gap, lab_all = lab_all, lab_3 = lab_3,
         ari_gap = mclust::adjustedRandIndex(lab_gap, labels[sub]), ari_3 = mclust::adjustedRandIndex(lab_3, labels[sub]))
  })
}
modal_regions <- function(lab, rows) {
  cl <- rep(NA_integer_, nrow(fza$cells))
  md <- tapply(lab, fza$index$site[rows], fza$mode_of)
  cl[as.integer(names(md))] <- md
  cg <- fza$contiguity(cl, seed + 1L)
  c(cg, top_class_share = max(table(cl)) / sum(!is.na(cl)))
}
class_rows <- list()
for (effect in c(1, 0.5)) {
  set.seed(spike_seed + 10 * effect)
  labels <- sample(rep_len(1:3, n))
  mu <- .class_effects(3, ncol(Z0), effect, seq_len(ncol(Z0)))
  Xs <- Z0 + mu[labels, , drop = FALSE]                    # missing values stay missing
  run <- pipeline(paste0("classes_effect_", effect), Xs, mode = "conditional", data_basis = "own")
  Xc <- run$X[, p$variables]
  whole <- which(stats::complete.cases(Xs) & stats::complete.cases(Xc))
  sub <- sort(.with_stream(seed, .streams[["subsample"]], sample(length(whole), min(p$max_n, length(whole)))))
  zs <- function(M) { Z <- scale(M[whole, , drop = FALSE]); Z[!is.finite(Z)] <- 0; Z }
  for (data in c("raw", "corrected")) {
    kr <- kmeans_read(zs(if (data == "raw") Xs else Xc), labels[whole], sub)
    reg <- modal_regions(kr$lab_all, whole)
    class_rows[[paste(effect, data)]] <- data.frame(effect = effect, data = data, complete_rows = length(whole),
      subsample = length(sub), k_gap = kr$k, ari_gap = kr$ari_gap, ari_k3 = kr$ari_3,
      same_share = reg[["same_share"]], p95 = reg[["p95"]], regions = reg[["regions"]] == 1,
      top_class_share = reg[["top_class_share"]], seed_classes = spike_seed + 10 * effect)
  }
}

# --- 2. A planted correlation -----------------------------------------------------------
reg_pairs <- utils::read.csv(file.path(fza$out_dir, "ocean_pairs.csv"))
reg_pairs <- reg_pairs[reg_pairs$run == "conditional_ar", ]
pick <- reg_pairs[which.min(abs(reg_pairs$r_corrected)), ]
fv <- utils::read.csv(file.path(fza$out_dir, "ocean_verify_variables.csv")); fv <- fv[fv$run == "main", ]
v_a <- 1 - fv$removed[fv$variable == pick$a]; v_b <- 1 - fv$removed[fv$variable == pick$b]
planted <- 0.3
c2 <- stats::uniroot(function(c2) c2 / sqrt((v_a + c2) * (v_b + c2)) - planted, c(1e-6, 10))$root
set.seed(spike_seed + 1)
z <- stats::rnorm(n)
Xp <- Z0; Xp[, pick$a] <- Xp[, pick$a] + sqrt(c2) * z; Xp[, pick$b] <- Xp[, pick$b] + sqrt(c2) * z
run_p <- pipeline("correlation", Xp, mode = "conditional_ar", data_basis = "union")
pair_rows <- list(data.frame(test = "planted correlation", a = pick$a, b = pick$b,
  r_raw_before = pick$r_raw, r_corrected_before = pick$r_corrected,
  r_raw_after = stats::cor(Xp[, pick$a], Xp[, pick$b], use = "pairwise.complete.obs"),
  r_corrected_after = run_p$R[pick$a, pick$b], planted = planted, c = sqrt(c2),
  residual_share_a = v_a, residual_share_b = v_b, seed_component = spike_seed + 1))

# --- 3. Negative control: a year later -----------------------------------------------------
shift12 <- function(v) {                                   # value of the same cell 12 months later
  M <- matrix(Z0[, v], nrow(fza$cells)); out <- matrix(NA_real_, nrow(M), ncol(M))
  out[, seq_len(ncol(M) - 12)] <- M[, -seq_len(12)]
  as.vector(out)
}
Xn <- cbind(Z0, salinity_next_year = shift12("salinity"), adg443_next_year = shift12("adg443"))
run_n <- pipeline("negative_control", Xn, mode = "conditional_ar", data_basis = "union")
for (pp in list(c("salinity", "salinity_next_year"), c("salinity", "adg443_next_year"))) {
  pair_rows[[paste(pp, collapse = "-")]] <- data.frame(test = "negative control (12 months apart)", a = pp[1], b = pp[2],
    r_raw_before = NA, r_corrected_before = NA,
    r_raw_after = stats::cor(Xn[, pp[1]], Xn[, pp[2]], use = "pairwise.complete.obs"),
    r_corrected_after = run_n$R[pp[1], pp[2]], planted = 0, c = NA, residual_share_a = NA, residual_share_b = NA,
    seed_component = NA)
}

classes_out <- do.call(rbind, class_rows); pairs_out <- do.call(rbind, pair_rows)
runs_out <- do.call(rbind, lapply(c(paste0("classes_effect_", c(1, 0.5)), "correlation", "negative_control"), function(nm) {
  r <- readRDS(file.path(fza$out_dir, paste0("ocean_spike_", nm, ".rds")))
  data.frame(run = nm, seconds = r$seconds, groups = paste(sprintf("%s:%s", r$groups$variable, r$groups$group), collapse = " "),
             kn = paste(sprintf("%s %.3f", names(r$kn), r$kn), collapse = "; "))
}))
print(classes_out, row.names = FALSE, digits = 3); print(pairs_out, row.names = FALSE, digits = 3)
utils::write.csv(classes_out, file.path(fza$out_dir, "ocean_spike_classes.csv"), row.names = FALSE)
utils::write.csv(pairs_out, file.path(fza$out_dir, "ocean_spike_pairs.csv"), row.names = FALSE)
utils::write.csv(runs_out, file.path(fza$out_dir, "ocean_spike_runs.csv"), row.names = FALSE)
