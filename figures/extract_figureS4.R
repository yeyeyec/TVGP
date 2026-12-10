# Input of Figure S.4: coverage and mean width of TVGP 95% latent intervals by quintile of pressure
# deficit and of landfall longitude, per replication, from predictions.rds of `Rscript experiments/run.R
# <storm_n10000|storm_full> tvgp <rep>` (rep 1-10) and the test runs in data/stormsurge_location500.rds.
#   Rscript figures/extract_figureS4.R [results_dir (results)] [out_dir (figures/data/figureS4)]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R", "datasets.R"))
results <- if (length(args) >= 1L) args[1] else file.path(root, "results")
out_dir <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figureS4")

storm <- load_storm_location()
regions <- list()
for (experiment in c("storm_n10000", "storm_full")) {
  points <- do.call(rbind, lapply(1:10, function(rep) {
    split <- storm_split(storm, rep, full = experiment == "storm_full")
    fit <- file.path(results, experiment, "tvgp", sprintf("rep%03d", rep))
    pred <- readRDS(file.path(fit, "predictions.rds"))$pointwise
    ci <- t(apply(pred$draws, 1, stats::quantile, probs = c(.025, .975), names = FALSE))
    covered <- split$truth >= ci[, 1] & split$truth <= ci[, 2]
    m <- read.csv(file.path(fit, "metrics.csv"))
    stopifnot(abs(mean(covered) - m$Cover95[m$prediction_mode == "pointwise" & m$group == "all"]) < 1e-10)
    raw <- storm$X[split$test_id, , drop = FALSE]
    data.frame(rep = rep, covered = covered, width = ci[, 2] - ci[, 1],
               longitude = raw[, 6], pressure = raw[, 1])
  }))
  # Quintiles of the test inputs pooled over the ten replications.
  for (v in c("longitude", "pressure")) {
    bins <- cut(points[[v]], unique(stats::quantile(points[[v]], seq(0, 1, .2))),
                include.lowest = TRUE, labels = FALSE)
    a <- aggregate(cbind(coverage = as.numeric(points$covered), width = points$width),
                   list(rep = points$rep, bin = bins), mean)
    regions[[length(regions) + 1L]] <- cbind(experiment, variable = v, a)
  }
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, regions), file.path(out_dir, "regions.csv"), row.names = FALSE)
