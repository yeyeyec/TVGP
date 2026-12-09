# Input of figureS1.R: SMC diagnostics by stage of the ten TVGP fits of the two-dimensional example,
# from the files fits/rep<NNN>/smc_diagnostics.csv written by `Rscript experiments/run.R sim1 tvgp <rep>`.
# Usage: Rscript figures/extract_figureS1.R [fits] [output_dir]; fits defaults to results/sim1/tvgp.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
fits <- if (length(args) >= 1L) args[1] else file.path(root, "results", "sim1", "tvgp")
output <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figureS1")
n_particles <- 5000

# ESS of the importance weights over N and the largest normalized particle weight, both before
# resampling; distinct trees after any resampling; particle-weighted mean log marginal likelihood.
z <- do.call(rbind, lapply(1:10, function(rep) {
  d <- utils::read.csv(file.path(fits, sprintf("rep%03d", rep), "smc_diagnostics.csv"))
  data.frame(rep = rep, step = d$step, ESS_fraction = d$ESS / n_particles,
             Weight = d$max_particle_weight, Trees = d$n_unique_trees_after_resampling,
             LogML = d$weighted_mean_log_tree_marginal_likelihood, resampled = d$resampled)
}))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(z, file.path(output, "smc_diagnostics.csv"), row.names = FALSE)
cat(nrow(z), "rows:", file.path(output, "smc_diagnostics.csv"), "\n")
