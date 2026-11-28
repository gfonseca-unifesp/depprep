# Amendment protocol-v1.3.2, section 18.6 — missing values and the partitions of the Foz.
#
# Descriptive (no new correction). The partitions of analysis/09d (k-means, SOM, HDBSCAN,
# DBSCAN) need complete rows, so they use the cell-months observed in every variable. This
# script says how many those are, where and when they are missing, which variables make the
# others incomplete, and how the noise of DBSCAN and HDBSCAN enters the modal class of each
# cell and the contiguity test (Table 4 of the paper).
#
# Inputs: results/fza/ocean_cube.csv, ocean_cells.csv, ocean_classes.csv,
#   ocean_modal_classes.csv (analysis/09a, 09d) and data/raw/fza/etopo1_search_box.csv.
# Outputs (not tracked): results/fza/ocean_missing_rows.csv (complete rows by region and
#   half-year), results/fza/ocean_missing_variables.csv (share missing and share of the
#   incomplete rows each variable alone explains), results/fza/ocean_partition_noise.csv
#   (modal classes of the corrected partitions, with noise as its own value).

out_dir <- file.path("results", "fza")
min_fraction <- 0.25                                    # the main runs (protocol 16.2)
variables <- c("sst_night", "salinity", "precipitation", "wind_u", "wind_v", "par", "kd490", "adg443", "chlorophyll")
cube <- utils::read.csv(file.path(out_dir, "ocean_cube.csv"), stringsAsFactors = FALSE)
cells <- utils::read.csv(file.path(out_dir, "ocean_cells.csv"))
topo <- utils::read.csv(file.path("data", "raw", "fza", "etopo1_search_box.csv"), skip = 2, header = FALSE,
                        col.names = c("lat", "lon", "altitude"))
depth <- tapply(topo$altitude, paste(floor(topo$lon / 0.25), floor(topo$lat / 0.25)), stats::median)
cells$region <- ifelse(as.vector(depth[paste(floor(cells$lon / 0.25), floor(cells$lat / 0.25))]) > -200, "shelf", "slope and deep")
months <- sort(unique(cube$month))

# the data matrix of the main runs, as in analysis/09d: NA where a variable is not observed
ok <- !is.na(cube$value) & cube$valid_pixels > 0 & cube$valid_fraction >= min_fraction
site <- match(cube$cell, cells$cell); time <- match(cube$month, months)
X <- matrix(NA_real_, nrow(cells) * length(months), length(variables), dimnames = list(NULL, variables))
X[cbind((time - 1) * nrow(cells) + site, match(cube$variable, variables))] <- ifelse(ok, cube$value, NA_real_)
index <- data.frame(site = rep(seq_len(nrow(cells)), length(months)), time = rep(seq_along(months), each = nrow(cells)))
region <- cells$region[index$site]
half <- ifelse(as.integer(substr(months, 6, 7)) <= 6, "January-June", "July-December")[index$time]
complete <- stats::complete.cases(X)

by_rows <- do.call(rbind, lapply(list(c("all", "all"), c("region", "shelf"), c("region", "slope and deep"),
                                      c("half", "January-June"), c("half", "July-December")), function(g) {
  keep <- if (g[1] == "all") rep(TRUE, nrow(X)) else if (g[1] == "region") region == g[2] else half == g[2]
  data.frame(group = g[1], level = g[2], rows = sum(keep), complete_rows = sum(complete & keep),
             share_complete = mean(complete[keep]))
}))
# cells with no complete month (grey in the class maps)
no_complete <- tapply(complete, index$site, any)
by_rows$cells_without_complete_month <- NA_integer_
by_rows$cells_without_complete_month[by_rows$level == "all"] <- sum(!no_complete)
by_rows$cells_without_complete_month[by_rows$level == "shelf"] <- sum(!no_complete & cells$region == "shelf")
by_rows$cells_without_complete_month[by_rows$level == "slope and deep"] <- sum(!no_complete & cells$region == "slope and deep")

by_var <- do.call(rbind, lapply(variables, function(v) {
  miss <- is.na(X[, v]); others <- stats::complete.cases(X[, setdiff(variables, v), drop = FALSE])
  data.frame(variable = v, share_missing = mean(miss), share_missing_shelf = mean(miss[region == "shelf"]),
             share_missing_slope = mean(miss[region == "slope and deep"]),
             rows_incomplete_only_because_of_it = sum(miss & others),
             share_of_incomplete_rows = sum(miss & others) / sum(!complete))
}))

# Table 4: how noise (class 0) enters the modal classes of the corrected partitions
cls <- utils::read.csv(file.path(out_dir, "ocean_classes.csv"))
mc <- utils::read.csv(file.path(out_dir, "ocean_modal_classes.csv"))
mc <- mc[mc$run == "main" & mc$season == "all", ]
noise <- do.call(rbind, lapply(unique(mc$method), function(m) {
  d <- mc[mc$method == m, ]; k <- cls[cls$run == "main" & cls$method == m, ]
  tab <- table(factor(d$corrected), useNA = "no")
  data.frame(method = m, k_corrected = k$k_corrected, noise_corrected = k$noise_corrected,
             modal_values = paste(sprintf("%s: %d cells", ifelse(names(tab) == "0", "noise", paste("class", names(tab))), as.integer(tab)), collapse = "; "),
             cells_with_modal_class = sum(!is.na(d$corrected)), same_share_corrected = k$same_share_corrected,
             p95_corrected = k$p95_corrected, regions_corrected = k$regions_corrected,
             noise_counted_as_class = "0" %in% names(tab))
}))

print(by_rows, row.names = FALSE, digits = 3); print(by_var, row.names = FALSE, digits = 3); print(noise, row.names = FALSE, digits = 3)
utils::write.csv(by_rows, file.path(out_dir, "ocean_missing_rows.csv"), row.names = FALSE)
utils::write.csv(by_var, file.path(out_dir, "ocean_missing_variables.csv"), row.names = FALSE)
utils::write.csv(noise, file.path(out_dir, "ocean_partition_noise.csv"), row.names = FALSE)
