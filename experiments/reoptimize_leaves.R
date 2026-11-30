# Does a leaf's score depend on the starting values of its optimization? For the final trees
# of a stored TVGP fit, every leaf is scored three ways:
#   stored   the Laplace evidence saved with the fit (for storm surge, optimized from the fitted
#            parameters of the node's parent, Supplementary Section B.1);
#   warm     optimized again from the parent's stored parameters with the same settings, which
#            checks that this code reproduces the stored fit;
#   cold     optimized from the default starting values, which depend only on the leaf's data
#            (those of the simulation studies).
# The same region can be reached by different sequences of splits, so leaves are kept per
# sequence (node key) and grouped by region (the set of training inputs).
#
#   Rscript experiments/reoptimize_leaves.R <experiment> <rep> --fixed-tree DIR --data-file F \
#     --out DIR [--cores C]
#
# Writes leaves.csv (one row per node key), regions.csv (one row per region) and trees.csv
# (one row per final tree, with its weight and summed leaf scores).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript experiments/reoptimize_leaves.R <experiment> <rep> [options]")
experiment <- args[1]; rep <- as.integer(args[2])
option <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1L]
}
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R/datasets.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
fit_dir <- option("fixed-tree", NA); data_file <- option("data-file", NA)
if (is.na(fit_dir) || is.na(data_file)) stop("--fixed-tree and --data-file are required.")
cores <- as.integer(option("cores", 8L))
out <- option("out", file.path(root, "results", experiment, "reoptimize", sprintf("rep%03d", rep)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

if (startsWith(experiment, "storm_")) options(tvgp.parallel_backend = "threads")
source(file.path(root, "tvgp/tvgp_smc.R"))
source(file.path(root, "R/fit_tvgp.R"))
data <- read_dataset(data_file, experiment, rep)
s <- tvgp_settings(experiment, rep, m = data$m, cores = cores)
TVGP_set_compute_threads(if (TVGP_parallel_backend() == "threads") cores else 1L)
opt <- function(name, default) if (is.null(s$smc_options[[name]])) default else s$smc_options[[name]]
ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
ctx$optimizer_factr <- opt("optimizer_factr", NULL)
if (isTRUE(opt("zero_fast_start", FALSE))) ctx$zero_fast_start <- TRUE
lps <- TVGP_leaf_prior_spec(s$leaf_prior_control)

fit <- readRDS(file.path(fit_dir, "fitted_population.rds"))
weights <- tail(fit$history_weights, 1)[[1]]
region_id <- function(idx) substr(digest::digest(sort(as.integer(idx)), algo = "sha256"), 1, 12)

# Leaves of the final trees, one entry per node key.
nodes <- list(); trees <- list()
for (i in seq_along(fit$final_particles)) {
  p <- fit$final_particles[[i]]
  ids <- which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))
  parent_of <- function(id) {
    j <- which(vapply(p$nodes, function(z) identical(z$left, id) || identical(z$right, id), logical(1)))
    if (length(j)) p$nodes[[j[1L]]] else NULL
  }
  keys <- character(0)
  for (id in ids) {
    z <- p$nodes[[id]]
    keys <- c(keys, z$key)
    if (is.null(nodes[[z$key]])) {
      par <- parent_of(z$id)
      nodes[[z$key]] <- list(key = z$key, region = region_id(z$indices), indices = z$indices,
        n = length(z$indices), stored = z$log_evidence, stored_theta = z$theta_hat,
        stored_label = if (is.null(z$optimization_attempt_label)) NA_character_ else z$optimization_attempt_label,
        parent_theta = if (is.null(par)) NULL else par$theta_hat, weight = 0, trees = 0L)
    }
    nodes[[z$key]]$weight <- nodes[[z$key]]$weight + weights[i]
    nodes[[z$key]]$trees <- nodes[[z$key]]$trees + 1L
  }
  trees[[i]] <- list(tree = i, weight = weights[i], keys = keys)
}

optimize_leaf <- function(idx, init_theta) {
  started <- proc.time()[["elapsed"]]
  f <- TVGP_optimize_node_with_retries(data$y, data$X, idx, s$nu, s$m, ctx,
    cov_prior = s$cov_prior, cov_prior_control = s$cov_prior_control, leaf_prior_spec = lps,
    maxit = s$full_maxit, hessian = TRUE,
    optimizer_gradient_tol = opt("optimizer_gradient_tol", 1e-3),
    newton_maxit = opt("optimizer_newton_maxit", 20L), init_theta = init_theta)
  list(log_evidence = if (isTRUE(f$optimization_failed)) NA_real_ else f$log_evidence,
       theta = f$theta_hat, label = f$optimization_attempt_label,
       gradient_inf_norm = f$gradient_inf_norm, seconds = proc.time()[["elapsed"]] - started)
}
# Evidence at the stored mode, with the same data, order, priors and Hessian as the fit.
evidence_at <- function(idx, theta) {
  nd <- TVGP_prepare_node_data(data$y, data$X, idx, s$m, ctx)
  ps <- TVGP_cov_prior_spec(nd$X_ord, s$cov_prior, s$cov_prior_control)
  if (s$cov_prior != "inverse_gamma") stop("The stored-mode check assumes the inverse-gamma prior.")
  r <- vecchia_nll_grad_hessian_counts(theta, nd$y_ord, nd$X_ord, nd$nn_mat, nd$nn_count, s$nu,
    s$m, ps$code, ps$params, lps$params)
  TVGP_log_evidence(r$nll, theta, r$hessian, length(nd$y_ord), cov_log_prior_const = ps$log_normalizer,
    leaf_prior_spec = lps)$log_evidence
}

cold <- list()
rows <- lapply(nodes, function(z) {
  cat(sprintf("leaf %s (region %s, n = %d)\n", z$key, z$region, z$n))
  if (is.null(cold[[z$region]])) cold[[z$region]] <<- optimize_leaf(z$indices, NULL)
  c0 <- cold[[z$region]]
  w <- if (is.null(z$parent_theta)) NULL else optimize_leaf(z$indices, z$parent_theta)
  data.frame(rep = rep, key = z$key, region = z$region, n = z$n, trees = z$trees, weight = z$weight,
    stored = z$stored, stored_label = z$stored_label,
    stored_recomputed = evidence_at(z$indices, z$stored_theta),
    warm = if (is.null(w)) NA_real_ else w$log_evidence,
    warm_label = if (is.null(w)) NA_character_ else w$label,
    warm_theta_diff = if (is.null(w)) NA_real_ else max(abs(w$theta - z$stored_theta)),
    warm_s = if (is.null(w)) NA_real_ else w$seconds,
    cold = c0$log_evidence, cold_label = c0$label,
    cold_theta_diff = max(abs(c0$theta - z$stored_theta)), cold_gradient = c0$gradient_inf_norm,
    cold_s = c0$seconds,
    stored_theta = paste(signif(z$stored_theta, 8), collapse = ";"),
    cold_theta = paste(signif(c0$theta, 8), collapse = ";"))
})
leaves <- do.call(rbind, rows)
utils::write.csv(leaves, file.path(out, "leaves.csv"), row.names = FALSE)

regions <- do.call(rbind, lapply(split(leaves, leaves$region), function(d) data.frame(rep = rep,
  region = d$region[1L], n = d$n[1L], node_keys = nrow(d), weight = sum(d$weight),
  stored_min = min(d$stored), stored_max = max(d$stored), cold = d$cold[1L],
  cold_minus_stored_max = d$cold[1L] - max(d$stored))))
utils::write.csv(regions, file.path(out, "regions.csv"), row.names = FALSE)

score <- setNames(leaves$stored, leaves$key); score_cold <- setNames(leaves$cold, leaves$key)
score_warm <- setNames(leaves$warm, leaves$key); reg <- setNames(leaves$region, leaves$key)
tree_rows <- do.call(rbind, lapply(trees, function(t) data.frame(rep = rep, tree = t$tree,
  weight = t$weight, n_leaves = length(t$keys),
  partition = substr(digest::digest(sort(reg[t$keys]), algo = "sha256"), 1, 12),
  stored = sum(score[t$keys]), warm = sum(score_warm[t$keys]), cold = sum(score_cold[t$keys]))))
utils::write.csv(tree_rows, file.path(out, "trees.csv"), row.names = FALSE)
print(leaves[, c("key", "n", "weight", "stored", "stored_recomputed", "warm", "cold", "cold_theta_diff")])
print(tree_rows)
