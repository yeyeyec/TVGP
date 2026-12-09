# Inputs of Figure 6: copies smc_diagnostics.csv and collects the final tree weights of
# tree_probabilities.csv from results/<storm_n10000|storm_full>/tvgp/rep001..rep010/, written by
# `Rscript experiments/run.R <storm_n10000|storm_full> tvgp <rep>`.
#   Rscript figures/extract_figure6.R [results_dir (results)] [out_dir (figures/data/figure6)]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
results <- if (length(args) >= 1L) args[1] else file.path(root, "results")
out_dir <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figure6")

weights <- list()
for (experiment in c("storm_n10000", "storm_full")) for (rep in 1:10) {
  fit <- file.path(results, experiment, "tvgp", sprintf("rep%03d", rep))
  dest <- file.path(out_dir, experiment, sprintf("rep%03d", rep))
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(file.path(fit, "smc_diagnostics.csv"), dest, overwrite = TRUE))
    stop("Cannot copy ", file.path(fit, "smc_diagnostics.csv"))
  tp <- read.csv(file.path(fit, "tree_probabilities.csv"))
  weights[[length(weights) + 1L]] <- data.frame(experiment = experiment, rep = rep,
    tp[, c("tree_id", "n_particles", "weight_sum", "n_leaves")])
}
write.csv(do.call(rbind, weights), file.path(out_dir, "storm_final_tree_weights.csv"), row.names = FALSE)
