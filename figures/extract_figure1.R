# Input of figure1.py: checkpoint scores of the SMC runs and RJ-MCMC chains of Section 4.2, from the
# metrics.csv files in runs/<example>/run<NNN>/<method> written by
# `Rscript sampler_comparison/run.R evaluate <sim1|ns10_axis> <run> <smc|rjmcmc>`.
# Usage: Rscript figures/extract_figure1.R [runs] [output_dir]; runs defaults to results/sampler_comparison.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
runs <- if (length(args) >= 1L) args[1] else file.path(root, "results", "sampler_comparison")
output <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figure1")

rows <- list()
for (example in c("sim1", "ns10_axis")) for (method in c("smc", "rjmcmc")) for (run in 1:10) {
  z <- utils::read.csv(file.path(runs, example, sprintf("run%03d", run), method, "metrics.csv"))
  # SMC: the population after each stage. RJ-MCMC: the cumulative estimate at every checkpoint
  # and the post-burn-in estimate after the last iteration.
  keep <- z$estimator %in% c("population", "running") |
    (z$estimator == "post_burn" & z$step == 50000L)
  rows[[length(rows) + 1L]] <- z[keep, c("experiment", "method", "rep", "estimator", "step",
                                         "fit_wall_s", "RMSE", "CRPS")]
}
z <- do.call(rbind, rows)
z <- z[order(z$experiment, z$method, z$rep, z$estimator, z$step), ]
# Times to 0.01 s, scores to seven significant digits.
z$fit_wall_s <- round(z$fit_wall_s, 2)
z$RMSE <- signif(z$RMSE, 7)
z$CRPS <- signif(z$CRPS, 7)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(z, file.path(output, "trajectory_checkpoints.csv"), row.names = FALSE)
cat(nrow(z), "rows:", file.path(output, "trajectory_checkpoints.csv"), "\n")
