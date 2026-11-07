# Compares the tables of two results/ folders: the current one and the one of a clean
# reproduction (pending item R6). For every CSV present in both, it checks the columns,
# the number of rows and, column by column, the largest absolute difference of the numbers
# and the share of text cells that differ. Columns of time (run times, dates) are skipped,
# because they change from run to run by nature.
#
# Usage, from the root of the repository:
#   Rscript analysis/run/compare_results.R <reference results/> <reproduced results/> [tolerance]
# Writes <reproduced results/>/reproduction_comparison.csv and prints the tables whose
# numbers differ by more than the tolerance (default 1e-6). No random numbers.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: compare_results.R <reference results/> <reproduced results/> [tolerance]", call. = FALSE)
ref <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
new <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
tol <- if (length(args) >= 3) as.numeric(args[3]) else 1e-6

skip_dirs <- "^(logs|provenance|history|superseded)/"
time_cols <- "^(time|seconds|elapsed|start|end|date|written)$|^time_|_time$|_seconds$|^seconds_"
csvs <- function(root) {
  f <- list.files(root, pattern = "\\.csv$", recursive = TRUE)
  f[!grepl(skip_dirs, f) & !grepl("\\.Rcheck/", f) & f != "reproduction_comparison.csv"]
}
f_ref <- csvs(ref)
f_new <- csvs(new)
both <- intersect(f_ref, f_new)

read <- function(p) utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
compare_one <- function(f) {
  a <- tryCatch(read(file.path(ref, f)), error = function(e) NULL)
  b <- tryCatch(read(file.path(new, f)), error = function(e) NULL)
  out <- data.frame(file = f, status = "", rows_ref = NA_integer_, rows_new = NA_integer_, max_abs_diff = NA_real_,
                    worst_column = "", text_cells_differ = NA_real_, stringsAsFactors = FALSE)
  if (is.null(a) || is.null(b)) { out$status <- "unreadable"; return(out) }
  out$rows_ref <- nrow(a); out$rows_new <- nrow(b)
  if (!identical(names(a), names(b))) { out$status <- "columns differ"; return(out) }
  if (nrow(a) != nrow(b)) { out$status <- "rows differ"; return(out) }
  cols <- names(a)[!grepl(time_cols, names(a), ignore.case = TRUE)]
  num <- cols[vapply(cols, function(k) is.numeric(a[[k]]) && is.numeric(b[[k]]), TRUE)]
  txt <- setdiff(cols, num)
  d <- vapply(num, function(k) {
    x <- a[[k]]; y <- b[[k]]
    if (!identical(is.na(x), is.na(y))) return(Inf)
    ok <- !is.na(x)
    if (!any(ok)) 0 else max(abs(x[ok] - y[ok]))
  }, 0)
  out$max_abs_diff <- if (length(d)) max(d) else 0
  out$worst_column <- if (length(d) && max(d) > 0) names(d)[which.max(d)] else ""
  out$text_cells_differ <- if (length(txt) && nrow(a)) mean(as.matrix(a[txt]) != as.matrix(b[txt]), na.rm = TRUE) else 0
  out$status <- if (out$max_abs_diff <= tol && out$text_cells_differ == 0) "same" else "differs"
  out
}
res <- do.call(rbind, lapply(both, compare_one))
res <- rbind(res, data.frame(file = c(setdiff(f_ref, f_new), setdiff(f_new, f_ref)),
                             status = c(rep("only in reference", length(setdiff(f_ref, f_new))), rep("only in reproduction", length(setdiff(f_new, f_ref)))),
                             rows_ref = NA_integer_, rows_new = NA_integer_, max_abs_diff = NA_real_, worst_column = "",
                             text_cells_differ = NA_real_, stringsAsFactors = FALSE))
utils::write.csv(res, file.path(new, "reproduction_comparison.csv"), row.names = FALSE)
cat(sprintf("%d tables in both folders (tolerance %g):\n", length(both), tol))
print(table(res$status))
bad <- res[res$status != "same", ]
if (nrow(bad)) print(bad[order(bad$status, -bad$max_abs_diff), ], row.names = FALSE, digits = 3)
