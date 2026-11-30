# Predictions of a stored TVGP fit after rescoring its leaves with fits from the default starting
# values (experiments/reoptimize_leaves.R). Every leaf of the final trees takes its re-optimized
# covariance parameters, with the normal-inverse-gamma mean and variance recomputed at them, and
# each final tree's weight is multiplied by exp(sum over its leaves of the change in log score),
# so the reweighted population targets the approximate posterior defined by the new scores.
# Pointwise predictions of the stored and the rescored populations are scored on the test set.
#
#   Rscript experiments/rescore_predict.R <experiment> <rep> --fixed-tree DIR --data-file F \
#     --leaves FILE --out DIR [--cores C]
#
# FILE is the leaves.csv of the replication from reoptimize_leaves.R. Writes metrics.csv (modes
# "stored" and "default_start") and weights.csv (one row per final tree).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript experiments/rescore_predict.R <experiment> <rep> [options]")
experiment <- args[1]; rep <- as.integer(args[2])
option <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1L]
}
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R/datasets.R"))
source(file.path(root, "R/metrics.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
fit_dir <- option("fixed-tree", NA); data_file <- option("data-file", NA); leaves_file <- option("leaves", NA)
if (anyNA(c(fit_dir, data_file, leaves_file))) stop("--fixed-tree, --data-file and --leaves are required.")
cores <- as.integer(option("cores", 8L))
out <- option("out", file.path(root, "results", experiment, "rescore", sprintf("rep%03d", rep)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

if (startsWith(experiment, "storm_")) options(tvgp.parallel_backend = "threads")
source(file.path(root, "tvgp/tvgp_smc.R"))
source(file.path(root, "R/fit_tvgp.R"))
data <- read_dataset(data_file, experiment, rep)
s <- tvgp_settings(experiment, rep, m = data$m, cores = cores)
TVGP_set_compute_threads(if (TVGP_parallel_backend() == "threads") cores else 1L)
ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
lps <- TVGP_leaf_prior_spec(s$leaf_prior_control)

fit <- readRDS(file.path(fit_dir, "fitted_population.rds"))
w <- tail(fit$history_weights, 1)[[1]]; w <- w / sum(w)
lv <- utils::read.csv(leaves_file, stringsAsFactors = FALSE)
if (anyNA(lv$cold)) stop("Some leaves have no default-start fit.")
cold_theta <- setNames(lapply(strsplit(lv$cold_theta, ";", fixed = TRUE), as.numeric), lv$key)
delta <- setNames(lv$cold - lv$stored, lv$key)

refit <- list()
leaf_at <- function(z) {
  if (is.null(refit[[z$key]])) {
    th <- cold_theta[[z$key]]
    nd <- TVGP_prepare_node_data(data$y, data$X, z$indices, s$m, ctx)
    if (!identical(as.integer(nd$ord_indices), as.integer(z$ord_indices))) stop("Leaf order differs from the fit.")
    ps <- TVGP_cov_prior_spec(nd$X_ord, s$cov_prior, s$cov_prior_control)
    g_min <- if (s$cov_prior == "jointly_robust") ps$details$g_min else 0
    if (g_min > 0) stop("Rescoring assumes no lower nugget bound (storm-surge prior).")
    r <- vecchia_nll_grad_counts(th, nd$y_ord, nd$X_ord, nd$nn_mat, nd$nn_count, s$nu, s$m,
      ps$code, ps$params, lps$params, FALSE)
    if (!isTRUE(r$valid)) stop("Invalid leaf evaluation at the default-start mode: ", z$key)
    refit[[z$key]] <<- list(theta_hat = th, gamma_mean = r$gamma_mean, gamma_var_factor = r$gamma_var_factor,
      sigma2_shape = r$sigma2_shape, sigma2_scale = r$sigma2_scale, sigma2_mean = r$sigma2_mean)
  }
  refit[[z$key]]
}
log_factor <- numeric(length(fit$final_particles))
particles <- lapply(seq_along(fit$final_particles), function(i) {
  p <- fit$final_particles[[i]]
  for (id in which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))) {
    z <- p$nodes[[id]]
    if (is.na(delta[z$key])) stop("Leaf missing from leaves.csv: ", z$key)
    f <- leaf_at(z)
    for (nm in names(f)) z[[nm]] <- f[[nm]]
    z$sigma2_hat <- f$sigma2_mean
    z$log_evidence <- z$log_evidence + delta[[z$key]]
    log_factor[i] <<- log_factor[i] + delta[[z$key]]
    p$nodes[[id]] <- z
  }
  p
})
w_new <- w * exp(log_factor - max(log_factor)); w_new <- w_new / sum(w_new)
rescored <- fit; rescored$final_particles <- particles; rescored$history_weights <- list(w_new)
utils::write.csv(data.frame(rep = rep, tree = seq_along(w), weight = w, log_factor = log_factor,
  weight_rescored = w_new), file.path(out, "weights.csv"), row.names = FALSE)

metrics <- do.call(rbind, lapply(c("stored", "default_start"), function(mode) {
  f <- if (mode == "stored") fit else rescored
  pred_s <- system.time(p <- predict_population(f, data, s, "pointwise"))[["elapsed"]]
  data.frame(experiment = experiment, method = "rescore", rep = rep, prediction_mode = mode,
             group_metric_values(data, p), Pred_s = pred_s, n_train = nrow(data$X),
             tv_distance = 0.5 * sum(abs(w_new - w)),
             leaves_changed = sum(abs(lv$cold - lv$stored) > 1e-2))
}))
utils::write.csv(metrics, file.path(out, "metrics.csv"), row.names = FALSE)
print(metrics[metrics$group == "all", ])
