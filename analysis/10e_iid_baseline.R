# Amendment protocol-v1.3.2, section 18.4 — the broken stick under independence.
#
# The first measure of question 1 is the share of data sets whose first eigenvalue exceeds
# the broken-stick expectation. This script gives that share when there is no dependence
# at all: 30 independent standard normal variables at every sample size of the stage 7 grid
# (sites, times or site-times), 2,000 data sets each. It is the reference against which the
# shares of the raw and corrected data are read.
#
# Seed: 20500 (one stream; the data sets of each size follow one another).
# Output (not tracked): results/iid_broken_stick.csv

base_seed <- 20500L
p <- 30L
n_sets <- 2000L
grid <- utils::read.csv(file.path("results", "stage7", "grid.csv"), stringsAsFactors = FALSE)
grid$fam <- ifelse(grid$family == "fields", "spatial", grid$family)
sizes <- unique(data.frame(data_family = grid$fam,
                           n = ifelse(grid$fam == "spatial", grid$n,
                                      ifelse(grid$fam == "temporal", grid$n_times, grid$n * grid$n_times))))
sizes <- sizes[order(match(sizes$data_family, c("spatial", "temporal", "spatiotemporal")), sizes$n), ]

broken_stick <- rev(cumsum(1 / rev(seq_len(p))))       # expected share of each eigenvalue x p
first_above <- function(n) {
  X <- matrix(stats::rnorm(n * p), n, p)
  e <- eigen(stats::cor(X), symmetric = TRUE, only.values = TRUE)$values
  e[1] > broken_stick[1]
}
set.seed(base_seed)
out <- do.call(rbind, lapply(seq_len(nrow(sizes)), function(i) {
  hits <- vapply(seq_len(n_sets), function(r) first_above(sizes$n[i]), TRUE)
  ci <- stats::binom.test(sum(hits), n_sets)$conf.int
  data.frame(sizes[i, ], variables = p, data_sets = n_sets, share_above = mean(hits),
             lower = ci[1], upper = ci[2], seed = base_seed)
}))
print(out, row.names = FALSE, digits = 3)
utils::write.csv(out, file.path("results", "iid_broken_stick.csv"), row.names = FALSE)
