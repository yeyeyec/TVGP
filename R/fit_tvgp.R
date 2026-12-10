# Fit TVGP (or the global and dense ablation arms) to one dataset and predict the test set.
# Requires tvgp/tvgp_smc.R, and tvgp/dense_backend.R for the dense arms.

write_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "")

# Settings used in the paper. Storm surge uses the inverse-gamma covariance prior and the
# optimizer settings of Supplementary Section B.1; the other experiments use the jointly robust
# prior with a = 0.2 and b = 1. By default the nugget g is bounded below by g_min = 1e-6. The
# fits of Sections 4.3 and 4.4 and Supplementary Sections C.2-C.4 used g > 0 without a bound,
# which experiments/run.R selects with --jr 0.2,1,0. The minimum leaf size equals m unless it
# is given separately (the conditioning-set study varies m with the leaf size held at 30).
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

# Leaves of the same tree with one covariance parameter set (ranges and nugget ratio) shared by
# all leaves, but a separate mean and variance in each leaf ("shared_cov_leaves"). The objective
# is the sum over leaves of the integrated Vecchia leaf likelihoods, each leaf integrating its
# own mean and variance under the normal-inverse-gamma prior, plus one covariance prior, that of
# the stacked design as in shared_leaves. It is maximized by L-BFGS-B and damped Newton steps
# from the covariance parameters of the shared_leaves fit and from the default start, and the
# passing fit with the smaller objective is kept. Leaves are independent and each point's
# neighbours come from its own leaf, as in TVGP.
fit_shared_cov_leaves <- function(tree, data, s, gradient_tol = 1e-3) {
  shared <- fit_shared_leaves(tree, data, s)
  p <- shared$final_particles[[1]]
  leaf_idx <- which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))
  ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  parts <- lapply(p$nodes[leaf_idx], function(z) TVGP_prepare_node_data(data$y, data$X, z$indices, s$m, ctx))
  X_all <- do.call(rbind, lapply(parts, `[[`, "X_ord"))
  ps <- TVGP_cov_prior_spec(X_all, s$cov_prior, s$cov_prior_control)
  g_min <- if (s$cov_prior == "jointly_robust") ps$details$g_min else 0
  lps <- TVGP_leaf_prior_spec(s$leaf_prior_control)
  K <- length(parts); q <- ncol(X_all) + 1L
  # Each leaf term carries the covariance prior and the Jacobian once; remove K - 1 copies.
  evaluate <- function(psi, hessian = TRUE) {
    th <- TVGP_to_log_parameters(psi, g_min)
    leaf <- lapply(parts, function(d) TVGP_shifted_nugget_derivatives(if (hessian)
      vecchia_nll_grad_hessian_counts(th, d$y_ord, d$X_ord, d$nn_mat, d$nn_count, s$nu, s$m,
        ps$code, ps$params, lps$params) else
      vecchia_nll_grad_counts(th, d$y_ord, d$X_ord, d$nn_mat, d$nn_count, s$nu, s$m,
        ps$code, ps$params, lps$params, TRUE), psi, g_min))
    prior <- if (hessian) covariance_prior_nll_grad_hessian(th, ps$code, ps$params) else
      covariance_prior_nll_grad(th, ps$code, ps$params)
    prior$valid <- TRUE
    prior <- TVGP_shifted_nugget_derivatives(prior, psi, g_min)
    valid <- all(vapply(leaf, function(r) isTRUE(r$valid) && is.finite(r$nll), logical(1)))
    total <- function(f, shape) Reduce(`+`, lapply(leaf, function(r) shape(r[[f]]))) - (K - 1) * shape(prior[[f]])
    list(valid = valid, nll = if (valid) total("nll", as.numeric) else 1e100,
         grad = total("grad", as.numeric), hessian = if (hessian) total("hessian", as.matrix) else NULL,
         leaf = leaf)
  }
  spans <- apply(X_all, 2, function(z) diff(range(z))); spans[!is.finite(spans) | spans <= 0] <- 1
  lower <- c(log(pmax(spans * 1e-3, 1e-8)), log(1e-8)); upper <- c(log(spans * 10), log(10))
  if (g_min > 0) { lower[q] <- log(g_min) - 25; upper[q] <- log(max(10, 10 * g_min) - g_min) }
  to_psi <- function(theta) {
    if (g_min > 0) theta[q] <- log(max(exp(theta[q]) - g_min, g_min))
    pmin(pmax(theta, lower), upper)
  }
  starts <- list(shared_leaves = to_psi(shared$shared_fit$theta_hat),
                 default = to_psi(TVGP_get_safe_init_theta(X_all)))
  fits <- lapply(names(starts), function(nm) {
    cache <- new.env(parent = emptyenv())
    light <- function(z) {
      if (!identical(as.numeric(z), cache$z)) { cache$v <- evaluate(z, FALSE); cache$z <- as.numeric(z) }
      cache$v
    }
    opt <- tryCatch(stats::optim(starts[[nm]], function(z) light(z)$nll, function(z) light(z)$grad,
      method = "L-BFGS-B", lower = lower, upper = upper,
      control = list(maxit = s$full_maxit, factr = 1e3, pgtol = gradient_tol / 10, lmm = 10L)),
      error = function(e) NULL)
    if (is.null(opt)) return(NULL)
    nw <- TVGP_newton_refine(opt$par, function(z) evaluate(z, TRUE), lower, upper,
      gradient_tol = gradient_tol, maxit = 20L, evaluate_light = light)
    res <- if (!is.null(nw$result)) nw$result else evaluate(nw$par, TRUE)
    eig <- if (isTRUE(res$valid)) min(eigen(0.5 * (res$hessian + t(res$hessian)), symmetric = TRUE,
      only.values = TRUE)$values) else NA_real_
    bound <- min(nw$par - lower, upper - nw$par)
    list(start = nm, psi = nw$par, res = res, gradient_inf_norm = max(abs(res$grad)),
         min_eigen = eig, min_bound_distance = bound,
         passed = isTRUE(res$valid) && max(abs(res$grad)) <= gradient_tol && isTRUE(eig > 0) && bound > 1e-6)
  })
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) stop("Shared-covariance fit failed from every start.")
  pool <- if (any(vapply(fits, `[[`, TRUE, "passed"))) Filter(function(f) f$passed, fits) else fits
  best <- pool[[which.min(vapply(pool, function(f) f$res$nll, 0))]]
  # Constants of each leaf's normal-inverse-gamma integral (those of TVGP_log_evidence).
  log_data_const <- function(n) {
    v <- lps$params
    -(n / 2) * log(2 * pi) + 0.5 * log(1 / v[2L]) + v[3L] * log(v[4L]) - lgamma(v[3L]) + lgamma(v[3L] + n / 2)
  }
  sizes <- vapply(parts, function(d) length(d$y_ord), integer(1))
  ev <- TVGP_log_evidence(best$res$nll, best$psi, best$res$hessian, sizes[1L],
    cov_log_prior_const = ps$log_normalizer, leaf_prior_spec = lps)
  theta_hat <- TVGP_to_log_parameters(best$psi, g_min)
  for (k in seq_along(leaf_idx)) {
    old <- p$nodes[[leaf_idx[k]]]
    f <- shared$shared_fit
    f$theta_hat <- theta_hat
    for (nm in c("gamma_mean", "gamma_var_factor", "sigma2_shape", "sigma2_scale", "sigma2_mean"))
      f[[nm]] <- best$res$leaf[[k]][[nm]]
    f$sigma2_hat <- f$sigma2_mean
    f$ord_indices <- parts[[k]]$ord_indices; f$n_train <- sizes[k]
    f$y_mean <- mean(parts[[k]]$y_ord); f$y_sd <- stats::sd(parts[[k]]$y_ord)
    f$y_zero_frac <- mean(abs(parts[[k]]$y_ord) <= 1e-12)
    f$log_evidence <- NA_real_
    p$nodes[[leaf_idx[k]]] <- TVGP_make_node(old$id, old$indices, f, old$depth, old$key,
      terminal = old$terminal, terminal_reason = old$terminal_reason)
  }
  shared$final_particles <- list(p)
  shared$shared_cov_fit <- list(theta_hat = theta_hat, start = best$start, nll = best$res$nll,
    log_evidence = ev$log_evidence + sum(vapply(sizes[-1L], log_data_const, 0)),
    gradient_inf_norm = best$gradient_inf_norm, passed = best$passed,
    starts = do.call(rbind, lapply(fits, function(f) data.frame(start = f$start, nll = f$res$nll,
      gradient_inf_norm = f$gradient_inf_norm, min_eigen = f$min_eigen,
      min_bound_distance = f$min_bound_distance, passed = f$passed,
      theta = paste(signif(TVGP_to_log_parameters(f$psi, g_min), 8), collapse = ";")))))
  shared
}

run_fixed_partition <- function(method, base_dir, data, s, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  tree <- map_tree(readRDS(file.path(base_dir, "fitted_population.rds")))
  set.seed(s$seed_fit)
  fit_s <- system.time(fit <- if (method == "shared_leaves") fit_shared_leaves(tree, data, s) else
    if (method == "shared_cov_leaves") fit_shared_cov_leaves(tree, data, s) else
    refit_fixed_population(tree, data, s))[["elapsed"]]
  saveRDS(fit, file.path(outdir, "fitted_population.rds"))
  p <- fit$final_particles[[1]]
  if (method == "shared_cov_leaves") write_csv(fit$shared_cov_fit$starts, file.path(outdir, "starts.csv"))
  write_csv(data.frame(method = method, map_weight = fit$map_weight,
    n_leaves = sum(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1))),
    log_evidence = if (method == "shared_leaves") fit$shared_fit$log_evidence else
      if (method == "shared_cov_leaves") fit$shared_cov_fit$log_evidence else
      TVGP_tree_log_marginal_likelihood(p)), file.path(outdir, "partition.csv"))
  write_csv(TVGP_leaf_covariance_summary(fit, data$y), file.path(outdir, "leaf_parameters.csv"))
  pred_s <- system.time(pred <- predict_population(fit, data, s, "pointwise"))[["elapsed"]]
  list(predictions = list(pointwise = c(pred, list(fit_s = fit_s, pred_s = pred_s))),
       fit_s = fit_s, settings = s)
}

# Pointwise prediction with each leaf's covariance parameters integrated over their posterior
# instead of fixed at the mode. psi (log ranges, log shifted nugget) is drawn K times from the
# Laplace approximation N(psi_hat, H^{-1}), H the Hessian of the negative log posterior that
# gives the leaf's Laplace evidence; given psi, the conjugate mean and variance are integrated
# exactly, as in plug-in prediction. "laplace" uses these draws as they are. "importance" draws
# K values from a multivariate t proposal (4 degrees of freedom, same centre and scale) and
# resamples them with weights posterior / proposal, so its mixture targets the leaf's posterior
# of psi. Each tree is repeated K times with weight w/K, copy k using draw k of every leaf.
leaf_parameter_draws <- function(node, data, s, ctx, leaf_prior_spec, Z, Zt, Ut, df = 4) {
  nd <- TVGP_prepare_node_data(data$y, data$X, node$indices, s$m, ctx)
  if (!identical(as.integer(nd$ord_indices), as.integer(node$ord_indices)))
    stop("The leaf order differs from the fitted one.")
  ps <- TVGP_cov_prior_spec(nd$X_ord, s$cov_prior, s$cov_prior_control)
  g_min <- if (s$cov_prior == "jointly_robust") ps$details$g_min else 0
  q <- length(node$theta_hat)
  psi_hat <- node$theta_hat
  if (g_min > 0) psi_hat[q] <- log(exp(psi_hat[q]) - g_min)
  ev <- function(psi, hessian = FALSE) {
    th <- TVGP_to_log_parameters(psi, g_min)
    r <- if (hessian) vecchia_nll_grad_hessian_counts(th, nd$y_ord, nd$X_ord, nd$nn_mat,
        nd$nn_count, s$nu, s$m, ps$code, ps$params, leaf_prior_spec$params) else
      vecchia_nll_grad_counts(th, nd$y_ord, nd$X_ord, nd$nn_mat, nd$nn_count, s$nu, s$m,
        ps$code, ps$params, leaf_prior_spec$params, FALSE)
    TVGP_shifted_nugget_derivatives(r, psi, g_min)
  }
  at_hat <- ev(psi_hat, TRUE)
  e <- eigen(0.5 * (at_hat$hessian + t(at_hat$hessian)), symmetric = TRUE)
  if (!isTRUE(at_hat$valid) || min(e$values) <= 0) stop("The Hessian at the mode is not positive definite.")
  nig <- c("gamma_mean", "gamma_var_factor", "sigma2_shape", "sigma2_scale", "sigma2_mean")
  draw_set <- function(D) {   # D: whitened offsets, q x K
    Psi <- psi_hat + e$vectors %*% (D / sqrt(e$values))
    vals <- vapply(seq_len(ncol(D)), function(k) {
      r <- ev(Psi[, k])
      ok <- isTRUE(r$valid) && is.finite(r$nll) && r$sigma2_shape > 1 && r$gamma_var_factor > 0
      c(nll = if (ok) r$nll else Inf, unlist(r[nig]))
    }, numeric(1L + length(nig)))
    list(theta = apply(Psi, 2L, TVGP_to_log_parameters, g_min = g_min),
         nig = t(vals[nig, , drop = FALSE]), nll = vals["nll", ])
  }
  laplace <- draw_set(Z)
  laplace$log_w <- -(laplace$nll - at_hat$nll) + 0.5 * colSums(Z^2)
  Dt <- Zt * rep(sqrt(df / Ut), each = q)
  importance <- draw_set(Dt)
  importance$log_w <- -(importance$nll - at_hat$nll) + 0.5 * (df + q) * log1p(colSums(Dt^2) / df)
  # The leaf's Laplace evidence recomputed here must equal the stored one: same data, order,
  # priors and Hessian as the fit.
  evidence <- TVGP_log_evidence(at_hat$nll, psi_hat, at_hat$hessian, length(nd$y_ord),
    cov_log_prior_const = ps$log_normalizer, leaf_prior_spec = leaf_prior_spec)$log_evidence
  list(laplace = laplace, importance = importance, min_eigen = min(e$values),
       n = length(node$indices), q = q,
       evidence_check = if (is.null(node$log_evidence)) NA_real_ else abs(evidence - node$log_evidence),
       mode_check = max(vapply(nig, function(f) if (is.null(node[[f]])) NA_real_ else
         abs(at_hat[[f]] - node[[f]]), numeric(1)), na.rm = TRUE))
}

leaf_draws_population <- function(fit, data, s, K, df = 4) {
  ctx <- TVGP_prepare_context(data$X, s$m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  leaf_prior_spec <- TVGP_leaf_prior_spec(s$leaf_prior_control)
  leaves <- list()
  for (p in fit$final_particles) for (z in p$nodes) if (isTRUE(z$is_leaf))
    leaves[[digest::digest(sort(as.integer(z$indices)), algo = "sha256")]] <- z
  q <- length(leaves[[1L]]$theta_hat)
  rnd <- lapply(leaves, function(z) list(Z = matrix(stats::rnorm(q * K), q, K),
    Zt = matrix(stats::rnorm(q * K), q, K), Ut = stats::rchisq(K, df)))
  if (identical(TVGP_parallel_backend(), "threads")) TVGP_set_compute_threads(s$cores)
  draws <- TVGP_parallel_lapply(seq_along(leaves), function(i)
    tryCatch(leaf_parameter_draws(leaves[[i]], data, s, ctx, leaf_prior_spec,
      rnd[[i]]$Z, rnd[[i]]$Zt, rnd[[i]]$Ut, df), error = function(e) conditionMessage(e)),
    cores = s$cores)
  bad <- !vapply(draws, is.list, logical(1))
  if (any(bad)) stop(sum(bad), " leaves failed: ", paste(unique(unlist(draws[bad])), collapse = "; "))
  names(draws) <- names(leaves)
  draws
}

expand_population <- function(fit, draws, set, index) {
  w <- tail(fit$history_weights, 1)[[1]]
  K <- length(index[[1L]])
  nig <- colnames(draws[[1L]][[set]]$nig)
  particles <- list(); weights <- numeric()
  for (i in seq_along(fit$final_particles)) {
    p <- fit$final_particles[[i]]
    ids <- which(vapply(p$nodes, function(z) isTRUE(z$is_leaf), logical(1)))
    keys <- vapply(ids, function(j) digest::digest(sort(as.integer(p$nodes[[j]]$indices)), algo = "sha256"), "")
    for (k in seq_len(K)) {
      pk <- p
      for (a in seq_along(ids)) {
        d <- draws[[keys[a]]][[set]]
        m <- index[[keys[a]]][k]
        pk$nodes[[ids[a]]]$theta_hat <- d$theta[, m]
        pk$nodes[[ids[a]]][nig] <- as.list(d$nig[m, ])
        pk$nodes[[ids[a]]]$sigma2_hat <- d$nig[m, "sigma2_mean"]
      }
      particles[[length(particles) + 1L]] <- pk
      weights <- c(weights, w[i] / K)
    }
  }
  list(final_particles = particles, history_weights = list(weights))
}

run_integrated <- function(base_dir, data, s, outdir, K = 50L) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fit <- readRDS(file.path(base_dir, "fitted_population.rds"))
  set.seed(s$seed_predict)
  draw_s <- system.time(draws <- leaf_draws_population(fit, data, s, K))[["elapsed"]]
  ess <- function(lw) { lw <- lw[is.finite(lw)]; if (!length(lw)) return(0); w <- exp(lw - max(lw)); sum(w)^2 / sum(w^2) }
  write_csv(data.frame(leaf = names(draws), n = vapply(draws, `[[`, 0, "n"), q = vapply(draws, `[[`, 0, "q"),
    ess_gaussian = vapply(draws, function(d) ess(d$laplace$log_w), 0),
    ess_t = vapply(draws, function(d) ess(d$importance$log_w), 0),
    invalid_gaussian = vapply(draws, function(d) sum(!is.finite(d$laplace$log_w)), 0),
    invalid_t = vapply(draws, function(d) sum(!is.finite(d$importance$log_w)), 0),
    hessian_min_eigen = vapply(draws, `[[`, 0, "min_eigen"),
    mode_check = vapply(draws, `[[`, 0, "mode_check"),
    evidence_check = vapply(draws, `[[`, 0, "evidence_check")), file.path(outdir, "leaf_draws.csv"))
  index <- list(
    laplace = lapply(draws, function(d) { ok <- which(is.finite(d$laplace$log_w))
      if (length(ok) == K) ok else ok[sample.int(length(ok), K, replace = TRUE)] }),
    importance = lapply(draws, function(d) { lw <- d$importance$log_w
      sample.int(K, K, replace = TRUE, prob = exp(lw - max(lw[is.finite(lw)]))) }))
  predictions <- list()
  for (mode in c("pointwise", "laplace", "importance")) {
    f <- if (mode == "pointwise") fit else expand_population(fit, draws, mode, index[[mode]])
    pred_s <- system.time(pred <- predict_population(f, data, s, "pointwise"))[["elapsed"]]
    predictions[[mode]] <- c(pred, list(fit_s = if (mode == "pointwise") 0 else draw_s, pred_s = pred_s))
  }
  list(predictions = predictions, fit_s = draw_s, settings = s)
}
