# Input of Figure S.5: pointwise scores of TVGP and TGP from the metrics.csv files written by
# experiments/run.R for zero30, zero70 and noise70 (all test inputs and the zero, positive and
# boundary groups).
#   Rscript figures/extract_figureS5.R [results_dir] [output_dir]
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
results <- if (length(args) >= 1L) args[1] else file.path(root, "results")
output <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figureS5")
columns <- c("experiment", "method", "rep", "prediction_mode", "group", "n_test", "RMSE", "Cover95")
rows <- list()
for (e in c("zero30", "zero70", "noise70")) for (m in c("tvgp", "tgp")) {
  for (f in Sys.glob(file.path(results, e, m, "rep*", "metrics.csv"))) {
    z <- utils::read.csv(f, stringsAsFactors = FALSE)
    z <- z[z$prediction_mode == "pointwise", columns]
    z$method <- toupper(z$method)
    rows[[length(rows) + 1L]] <- z
  }
}
z <- do.call(rbind, rows)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(z, file.path(output, "exact_zero_metrics.csv"), row.names = FALSE)
print(table(z$experiment, z$method, z$group))
