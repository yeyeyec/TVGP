# Fit TVGP (or the global and dense ablation arms) to one dataset and predict the test set.
# Requires tvgp/tvgp_smc.R, and tvgp/dense_backend.R for the dense arms.

write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")

# Settings used in the paper. Storm surge uses the inverse-gamma covariance prior and the
# optimizer settings of Supplementary Section B.1; all other experiments use the truncated
# jointly robust prior (a = 0.2, b = 1, g_min = 1e-6). The minimum leaf size equals m unless
# it is given separately (the conditioning-set study varies m with the leaf size held at 30).
tvgp_settings <- function(experiment, rep, m = 30L, n_particles = 5000L, cores = 16L,
                          min_leaf_size = NULL) {
  s <- list(n_particles = as.integer(n_particles), m = as.integer(m), nu = 2.5,
    min_leaf_size = as.integer(if (is.null(min_leaf_size)) m else min_leaf_size),
    cores = as.integer(cores), n_draws = 300L,
    seed_fit = 50000L + rep, seed_predict = 21000L + rep,
    n_candidates_per_axis = 10L, root_maxit = 600L, full_maxit = 400L,
    cov_prior = "jointly_robust",
    cov_prior_control = list(jr_a = 0.2, jr_b = 1, g_min = 1e-6,
                             jr_definition = "gu_2019", jr_C_method = "range_scaled"),
    leaf_prior_control = list(m0 = 0, V0 = 100, a0 = 2, b0 = 1),
    smc_options = list(), pointwise_cores = cores, joint_batch_size = 4L)
  if (startsWith(experiment, "storm_")) {
    s$root_maxit <- 300L; s$full_maxit <- 200L
    s$cov_prior <- "inverse_gamma"
    s$cov_prior_control <- list(a_phi = 2.5, b_phi = 1, a_g = 2, b_g = 0.1)
    # At most twelve split rules per node, parent warm starts, a dedicated start for
    # constant-response leaves, and looser optimizer tolerances.
    s$smc_options <- list(candidate_budget = 12L, optimizer_gradient_tol = 1e-2,
      optimizer_factr = 1e6, optimizer_newton_maxit = 20L,
      parent_warm_start = TRUE, zero_fast_start = TRUE)
    s$pointwise_cores <- 1L; s$joint_batch_size <- 1L
  }
  s
}

fit_global_model <- function(data, s) {
  N <- nrow(data$X)
  ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  root <- TVGP_optimize_node_with_retries(data$y, data$X, seq_len(N), s$nu, s$m, ctx,
    cov_prior = s$cov_prior, cov_prior_control = s$cov_prior_control,
    leaf_prior_spec = TVGP_leaf_prior_spec(s$leaf_prior_control), maxit = s$root_maxit, hessian = TRUE)
  if (isTRUE(root$optimization_failed)) stop("Global GP optimization failed: ", root$optimization_failure_reason)
  p <- TVGP_init_particle(root, N, s$min_leaf_size); p$nodes[[1]]$terminal <- TRUE
  list(final_particles = list(p), history_weights = list(1), diagnostics = list(), root_fit_diagnostics = root)
}

# Keep one copy of each distinct particle, with its summed weight.
compact_population <- function(fit) {
  p <- fit$final_particles; w <- tail(fit$history_weights, 1)[[1]]
  keys <- vapply(p, TVGP_tree_signature, character(1), include_params = TRUE)
  groups <- split(seq_along(p), keys)
  fit$original_particle_count <- length(p)
  fit$particle_multiplicities <- vapply(groups, length, integer(1))
  fit$final_particles <- p[vapply(groups, `[`, integer(1), 1L)]
  fit$history_weights <- list(vapply(groups, function(i) sum(w[i]), numeric(1)))
  fit$history_particles <- NULL; fit$particle_diagnostics <- NULL; fit$context <- NULL
  fit
}

predict_population <- function(fit, data, s, mode = "pointwise", Xt = data$Xt, n_draws = s$n_draws) {
  if (mode == "pointwise") {
    chunks <- split(seq_len(nrow(Xt)), ceiling(seq_len(nrow(Xt)) / 250L))
    ans <- lapply(seq_along(chunks), function(k) TVGP_predict(fit, data$X, data$y,
      Xt[chunks[[k]], , drop = FALSE], nu = s$nu, m_vecchia = s$m, predict_obs = FALSE,
      n_draws = n_draws, draw_seed = s$seed_predict + k - 1L, parallel_cores = s$pointwise_cores,
      prediction_mode = "pointwise", return_covariance = FALSE))
    return(list(mean = unlist(lapply(ans, `[[`, "mean")), variance = unlist(lapply(ans, `[[`, "variance")),
                draws = if (n_draws > 0) do.call(rbind, lapply(ans, `[[`, "draws")) else NULL))
  }
  TVGP_predict(fit, data$X, data$y, Xt, nu = s$nu, m_vecchia = s$m, predict_obs = FALSE,
    n_draws = n_draws, draw_seed = s$seed_predict, parallel_cores = s$pointwise_cores,
    prediction_mode = "joint", joint_ordering = "maximin", return_covariance = FALSE,
    joint_batch_size = s$joint_batch_size)
}

# method: "tvgp", or the ablation arms "global_vecchia", "treed_dense", "global_dense".
run_tvgp <- function(method, data, s, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dense <- method %in% c("treed_dense", "global_dense")
  if (dense) { restore_dense <- install_dense_backend(); on.exit(restore_dense(), add = TRUE) }
  set.seed(s$seed_fit)
  fit_s <- system.time({
    fit <- if (method %in% c("global_vecchia", "global_dense")) fit_global_model(data, s) else
      do.call(TVGP_SMC, c(list(data$y, data$X, n_particles = s$n_particles, nu = s$nu,
        m_vecchia = s$m, alpha = 0.95, beta = 0.5, n_candidates_per_axis = s$n_candidates_per_axis,
        min_leaf_size = s$min_leaf_size, root_maxit = s$root_maxit, full_maxit = s$full_maxit, hessian = TRUE,
        ordering = "global", exact_nn_fallback = TRUE, parallel_cores = s$cores,
        store_history_particles = FALSE, store_step_particle_diagnostics = FALSE,
        cov_prior = s$cov_prior, cov_prior_control = s$cov_prior_control,
        leaf_prior_control = s$leaf_prior_control, verbose = FALSE), s$smc_options))
  })[["elapsed"]]
  if (length(fit$diagnostics))
    write_csv(do.call(rbind, lapply(fit$diagnostics, as.data.frame)), file.path(outdir, "smc_diagnostics.csv"))
  fit <- compact_population(fit)
  saveRDS(fit, file.path(outdir, "fitted_population.rds"))
  write_csv(TVGP_tree_signature_summary(fit), file.path(outdir, "tree_probabilities.csv"))
  write_csv(TVGP_leaf_covariance_summary(fit, data$y), file.path(outdir, "leaf_parameters.csv"))
  predictions <- list()
  for (mode in if (dense) "pointwise" else c("pointwise", "joint")) {
    pred <- NULL
    pred_s <- system.time(tryCatch(
      pred <- if (dense) predict_dense_population(fit, data$X, data$y, data$Xt, s) else
        predict_population(fit, data, s, mode),
      error = function(e) {
        # Joint prediction can fail on nearly degenerate covariances; pointwise results are kept.
        if (mode == "pointwise") stop(e)
        warning("Joint prediction failed: ", conditionMessage(e))
      }))[["elapsed"]]
    if (!is.null(pred)) predictions[[mode]] <- c(pred, list(fit_s = fit_s, pred_s = pred_s))
  }
  list(predictions = predictions, fit_s = fit_s, settings = s)
}

# Fixed-partition arm of the conditioning-set study: keep the trees and weights of a fitted
# population and refit every leaf's covariance parameters with the conditioning-set size s$m.
# Each distinct leaf is fitted once, in parallel over s$cores, with the optimizer settings of
# the SMC run. Each tree's new log marginal likelihood is stored in refit_log_marginal; the
# weights are not changed.
refit_fixed_population <- function(fit, data, s) {
  N <- nrow(data$X)
  opt <- function(name, default) if (is.null(s$smc_options[[name]])) default else s$smc_options[[name]]
  ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  ctx$optimizer_factr <- s$smc_options$optimizer_factr
  if (isTRUE(s$smc_options$zero_fast_start)) ctx$zero_fast_start <- TRUE
  leaf_prior_spec <- TVGP_leaf_prior_spec(s$leaf_prior_control)
  is_leaf <- function(p) which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))
  key <- function(indices) digest::digest(sort(as.integer(indices)), algo = "sha256")
  leaves <- list()
  for (p in fit$final_particles) for (i in is_leaf(p)) leaves[[key(p$nodes[[i]]$indices)]] <- p$nodes[[i]]$indices
  fits <- TVGP_parallel_lapply(leaves, function(indices)
    TVGP_optimize_node_with_retries(data$y, data$X, indices, s$nu, s$m, ctx,
      cov_prior = s$cov_prior, cov_prior_control = s$cov_prior_control,
      leaf_prior_spec = leaf_prior_spec,
      maxit = if (length(indices) == N) s$root_maxit else s$full_maxit, hessian = TRUE,
      optimizer_gradient_tol = opt("optimizer_gradient_tol", 1e-3),
      newton_maxit = opt("optimizer_newton_maxit", 20L)), cores = s$cores)
  names(fits) <- names(leaves)
  failed <- vapply(fits, function(f) !is.list(f) || isTRUE(f$optimization_failed), logical(1))
  if (any(failed)) stop(sum(failed), " of ", length(fits), " leaf refits failed")
  fit$final_particles <- lapply(fit$final_particles, function(p) {
    for (i in is_leaf(p)) {
      old <- p$nodes[[i]]
      p$nodes[[i]] <- TVGP_make_node(old$id, old$indices, fits[[key(old$indices)]], old$depth,
        old$key, terminal = old$terminal, terminal_reason = old$terminal_reason)
    }
    p
  })
  fit$refit_log_marginal <- vapply(fit$final_particles, TVGP_tree_log_marginal_likelihood, numeric(1))
  fit$refit_m <- s$m
  fit$refit_unique_leaves <- length(fits)
  fit
}

run_fixed_tree <- function(base_dir, data, s, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  base <- readRDS(file.path(base_dir, "fitted_population.rds"))
  set.seed(s$seed_fit)
  fit_s <- system.time(fit <- refit_fixed_population(base, data, s))[["elapsed"]]
  saveRDS(fit, file.path(outdir, "fitted_population.rds"))
  write_csv(TVGP_leaf_covariance_summary(fit, data$y), file.path(outdir, "leaf_parameters.csv"))
  pred_s <- system.time(pred <- predict_population(fit, data, s, "pointwise"))[["elapsed"]]
  list(predictions = list(pointwise = c(pred, list(fit_s = fit_s, pred_s = pred_s))),
       fit_s = fit_s, settings = s)
}

# Fixed-partition comparison: the highest-weight tree of a fitted population, with separate
# leaf parameters ("separate_leaves": the TVGP leaves, refitted with s$m) or one covariance,
# mean and variance parameter set shared by all leaves ("shared_leaves"). Leaves are
# independent in both, and each point's neighbours are taken from its own leaf in the global
# maximin order, as in TVGP. The global Vecchia GP (method "global_vecchia") completes it.
map_tree <- function(fit) {
  w <- tail(fit$history_weights, 1)[[1]]
  list(final_particles = fit$final_particles[which.max(w)], history_weights = list(1),
       map_weight = max(w))
}

# Stack the leaves' likelihood structures: neighbour positions are shifted by the leaf's
# offset, so each leaf starts a new block and no point conditions on another leaf. The
# Vecchia likelihood of the stack is the product of the leaf likelihoods with one theta, and
# the conjugate mean and variance are integrated over all leaves together.
fit_shared_leaves <- function(tree, data, s) {
  p <- tree$final_particles[[1]]
  ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  ctx$optimizer_factr <- s$smc_options$optimizer_factr
  if (isTRUE(s$smc_options$zero_fast_start)) ctx$zero_fast_start <- TRUE
  opt <- function(name, default) if (is.null(s$smc_options[[name]])) default else s$smc_options[[name]]
  leaf_idx <- which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))
  parts <- lapply(p$nodes[leaf_idx], function(z) TVGP_prepare_node_data(data$y, data$X, z$indices, s$m, ctx))
  sizes <- vapply(parts, function(d) length(d$ord_indices), integer(1))
  offsets <- c(0L, cumsum(sizes))[seq_along(parts)]
  shift <- function(d, o) {
    M <- d$nn_mat
    used <- col(M) <= d$nn_count
    M[used] <- M[used] + o
    M[!used] <- 0
    M
  }
  node_data <- list(y_ord = unlist(lapply(parts, `[[`, "y_ord")),
    X_ord = do.call(rbind, lapply(parts, `[[`, "X_ord")),
    nn_mat = do.call(rbind, Map(shift, parts, offsets)),
    nn_count = as.integer(unlist(lapply(parts, `[[`, "nn_count"))),
    ord_indices = unlist(lapply(parts, `[[`, "ord_indices")))
  shared <- TVGP_optimize_node_with_retries(data$y, data$X, node_data$ord_indices, s$nu, s$m, ctx,
    cov_prior = s$cov_prior, cov_prior_control = s$cov_prior_control,
    leaf_prior_spec = TVGP_leaf_prior_spec(s$leaf_prior_control),
    maxit = s$root_maxit, hessian = TRUE,
    optimizer_gradient_tol = opt("optimizer_gradient_tol", 1e-3),
    newton_maxit = opt("optimizer_newton_maxit", 20L), node_data = node_data)
  if (isTRUE(shared$optimization_failed)) stop("Shared-parameter fit failed: ", shared$optimization_failure_reason)
  for (k in seq_along(leaf_idx)) {
    old <- p$nodes[[leaf_idx[k]]]
    f <- shared
    f$ord_indices <- parts[[k]]$ord_indices
    f$n_train <- sizes[k]
    f$y_mean <- mean(parts[[k]]$y_ord); f$y_sd <- stats::sd(parts[[k]]$y_ord)
    f$y_zero_frac <- mean(abs(parts[[k]]$y_ord) <= 1e-12)
    f$log_evidence <- NA_real_
    p$nodes[[leaf_idx[k]]] <- TVGP_make_node(old$id, old$indices, f, old$depth, old$key,
      terminal = old$terminal, terminal_reason = old$terminal_reason)
  }
  tree$final_particles <- list(p)
  tree$shared_fit <- shared[setdiff(names(shared), "ord_indices")]
  tree
}

run_fixed_partition <- function(method, base_dir, data, s, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  tree <- map_tree(readRDS(file.path(base_dir, "fitted_population.rds")))
  set.seed(s$seed_fit)
  fit_s <- system.time(fit <- if (method == "shared_leaves") fit_shared_leaves(tree, data, s) else
    refit_fixed_population(tree, data, s))[["elapsed"]]
  saveRDS(fit, file.path(outdir, "fitted_population.rds"))
  p <- fit$final_particles[[1]]
  write_csv(data.frame(method = method, map_weight = fit$map_weight,
    n_leaves = sum(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1))),
    log_evidence = if (method == "shared_leaves") fit$shared_fit$log_evidence else
      TVGP_tree_log_marginal_likelihood(p)), file.path(outdir, "partition.csv"))
  write_csv(TVGP_leaf_covariance_summary(fit, data$y), file.path(outdir, "leaf_parameters.csv"))
  pred_s <- system.time(pred <- predict_population(fit, data, s, "pointwise"))[["elapsed"]]
  list(predictions = list(pointwise = c(pred, list(fit_s = fit_s, pred_s = pred_s))),
       fit_s = fit_s, settings = s)
}
