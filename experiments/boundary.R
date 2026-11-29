# Conditioning sets near the boundaries of the highest-weight TVGP tree, and prediction errors
# of TVGP and other methods by boundary class.
#
#   Rscript experiments/boundary.R <experiment> --tvgp TEMPLATE [options]
#
# TEMPLATE is a folder name with one %03d for the replication. The --tvgp folder holds a TVGP
# fit (fitted_population.rds) and its predictions (predictions.rds written by run.R, or
# prediction_pointwise.rds of the paper's runs).
# options  --arms a=T,b=T     run.R output folders of other methods (predictions.rds), e.g.
#                             global_vecchia, shared_leaves, separate_leaves
#          --reps a-b         replications (default 1-10)
#          --data-template F  stored datasets, as run.R --data-file (default: make_dataset)
#          --figure-rep r     replication whose points and conditioning sets are written for
#                             figures (default 1)
#          --out DIR          output folder
#
# A global Vecchia GP predicts at a test input from its m nearest training inputs, and TVGP
# from the m nearest training inputs in the same leaf. A test input is near a split when one
# of its m nearest training inputs lies in another leaf of the highest-weight tree and, in the
# two-dimensional piecewise example, near a discontinuity when one lies in another region of
# the true function. For training inputs, the conditioning set in the global maximin ordering
# is compared with the conditioning set within the leaf, as computed for the fits.

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript experiments/boundary.R <experiment> --tvgp TEMPLATE [options]")
experiment <- args[1]
option <- function(name, default = NA) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1L]
}
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R/datasets.R"))
source(file.path(root, "tvgp/tvgp_smc.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

tvgp_template <- option("tvgp")
if (is.na(tvgp_template)) stop("--tvgp is required")
arms <- list(tvgp = tvgp_template)
for (a in strsplit(option("arms", ""), ",")[[1]]) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || kv[1] %in% names(arms)) stop("--arms takes distinct name=template pairs")
  arms[[kv[1]]] <- kv[2]
}
rr <- as.integer(strsplit(option("reps", "1-10"), "-")[[1]])
reps <- seq(rr[1], rr[length(rr)])
data_template <- option("data-template")
figure_rep <- as.integer(option("figure-rep", "1"))
out <- option("out", file.path(root, "results", experiment, "boundary"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
m <- experiment_design$m[experiment_design$experiment == experiment]
abrupt <- experiment %in% c("sim1", "sampler_sim1") || startsWith(experiment, "ablation_")

# Regions of the two-dimensional piecewise example (Section 4.1); NA otherwise.
true_region <- function(X) {
  if (!abrupt) return(rep(NA_integer_, nrow(X)))
  left <- X[, 1] <= 0.30
  ifelse(X[, 2] > 0.65, ifelse(left, 1L, 2L), ifelse(left, 3L, 4L))
}

# The scores of R/metrics.R for each test input, from 300 predictive draws.
point_scores <- function(truth, mean, draws) {
  qs <- t(apply(draws, 1, stats::quantile, probs = c(.025, .975), names = FALSE))
  ordered <- t(apply(draws, 1, sort)); k <- ncol(draws)
  crps <- rowMeans(abs(draws - truth)) - as.vector(ordered %*% (2 * seq_len(k) - k - 1)) / k^2
  width <- qs[, 2] - qs[, 1]
  data.frame(mean = mean, sqerr = (mean - truth)^2, crps = crps,
             cover = as.numeric(truth >= qs[, 1] & truth <= qs[, 2]), width = width,
             is = width + 40 * pmax(qs[, 1] - truth, 0) + 40 * pmax(truth - qs[, 2], 0))
}

read_predictions <- function(dir) {
  f <- file.path(dir, "predictions.rds")
  p <- if (file.exists(f)) readRDS(f)$pointwise else readRDS(file.path(dir, "prediction_pointwise.rds"))
  if (is.null(p$mean) || !is.matrix(p$draws)) stop("No pointwise predictions in ", dir)
  p
}

stored_scores <- function(dir) {
  f <- file.path(dir, "metrics.csv")
  if (!file.exists(f)) return(c(NA_real_, NA_real_))
  z <- utils::read.csv(f)
  if ("prediction_mode" %in% names(z)) z <- z[z$prediction_mode == "pointwise", , drop = FALSE]
  if ("group" %in% names(z)) z <- z[z$group == "all", , drop = FALSE]
  c(z$RMSE[1], z$CRPS[1])
}

# Rectangle of every node, within the unit cube of the scaled inputs.
node_boxes <- function(nodes, d) {
  boxes <- vector("list", length(nodes))
  boxes[[1]] <- cbind(lower = rep(0, d), upper = rep(1, d))
  todo <- 1L
  while (length(todo)) {
    i <- todo[1]; todo <- todo[-1]; z <- nodes[[i]]
    if (isTRUE(z$is_leaf)) next
    l <- r <- boxes[[i]]
    l[z$split_dim, "upper"] <- z$split_val; r[z$split_dim, "lower"] <- z$split_val
    boxes[[z$left]] <- l; boxes[[z$right]] <- r
    todo <- c(todo, z$left, z$right)
  }
  boxes
}

label_group <- function(cross_split, cross_jump) {
  g <- ifelse(cross_split > 0, "split", "interior")
  if (abrupt) g[cross_jump > 0] <- "discontinuity"
  g
}

points <- scores <- train_summary <- checks <- list()
for (r in reps) {
  data <- if (is.na(data_template)) make_dataset(experiment, r) else
    read_dataset(sprintf(data_template, r), experiment, r)
  X <- data$X; Xt <- data$Xt; N <- nrow(X); nt <- nrow(Xt); d <- ncol(X)
  tdir <- sprintf(tvgp_template, r)
  fit <- readRDS(file.path(tdir, "fitted_population.rds"))
  w <- tail(fit$history_weights, 1)[[1]]
  nodes <- fit$final_particles[[which.max(w)]]$nodes
  leaves <- which(vapply(nodes, function(z) isTRUE(z$is_leaf), logical(1)))
  leaf_of <- function(Z) vapply(seq_len(nrow(Z)), function(k) find_leaf_id(Z[k, ], nodes, 1L), integer(1))
  train_leaf <- integer(N)
  for (l in leaves) train_leaf[nodes[[l]]$indices] <- l
  if (!identical(leaf_of(X), train_leaf)) stop("Leaf indices and training inputs disagree (rep ", r, ")")
  test_leaf <- leaf_of(Xt)
  region <- true_region(X); region_t <- true_region(Xt)

  # Prediction conditioning sets: the m nearest training inputs overall (global Vecchia) and
  # within the test input's leaf (TVGP), by Euclidean distance on the scaled inputs.
  nb <- lapply(seq_len(nt), function(k) {
    d2 <- colSums((t(X) - Xt[k, ])^2)
    g <- order(d2)[seq_len(m)]
    cand <- which(train_leaf == test_leaf[k])
    tr <- cand[order(d2[cand])[seq_len(min(m, length(cand)))]]
    list(global = g, tree = tr, dg = sqrt(d2[g]), dt = sqrt(d2[tr]))
  })
  count <- function(f) vapply(seq_len(nt), f, integer(1))
  pt <- data.frame(experiment = experiment, rep = r, k = seq_len(nt), Xt, leaf = test_leaf,
    region = region_t,
    cross_split = count(function(k) sum(train_leaf[nb[[k]]$global] != test_leaf[k])),
    cross_jump = count(function(k) sum(region[nb[[k]]$global] != region_t[k])),
    cross_jump_tree = count(function(k) sum(region[nb[[k]]$tree] != region_t[k])),
    dist_global = vapply(nb, function(z) mean(z$dg), 0), dist_tree = vapply(nb, function(z) mean(z$dt), 0),
    radius_global = vapply(nb, function(z) max(z$dg), 0), radius_tree = vapply(nb, function(z) max(z$dt), 0),
    map_weight = max(w), n_leaves = length(leaves))
  pt$group <- label_group(pt$cross_split, pt$cross_jump)
  points[[length(points) + 1L]] <- pt

  for (a in names(arms)) {
    dir <- sprintf(arms[[a]], r)
    pr <- read_predictions(dir)
    if (length(pr$mean) != nt || nrow(pr$draws) != nt) stop("Prediction size mismatch in ", dir)
    sc <- point_scores(data$truth, pr$mean, pr$draws)
    scores[[length(scores) + 1L]] <- data.frame(experiment = experiment, rep = r, k = seq_len(nt), arm = a, sc)
    st <- stored_scores(dir)
    checks[[length(checks) + 1L]] <- data.frame(experiment = experiment, rep = r, arm = a,
      RMSE = sqrt(mean(sc$sqerr)), CRPS = mean(sc$crps), stored_RMSE = st[1], stored_CRPS = st[2])
  }

  # Training conditioning sets, from the code that builds them for the fits.
  ctx <- TVGP_prepare_context(X, m, ordering = "global", exact_nn_fallback = TRUE, verbose = FALSE)
  conditioning <- function(indices) {
    nd <- TVGP_prepare_node_data(data$y, X, indices, m, ctx)
    list(order = nd$ord_indices, sets = lapply(seq_along(nd$ord_indices), function(i)
      nd$ord_indices[nd$nn_mat[i, seq_len(nd$nn_count[i])] + 1L]))
  }
  G <- L <- vector("list", N)
  cg <- conditioning(seq_len(N)); G[cg$order] <- cg$sets
  for (l in leaves) {
    cl <- conditioning(nodes[[l]]$indices)
    if (!identical(as.integer(cl$order), as.integer(nodes[[l]]$ord_indices)))
      stop("Leaf ordering differs from the fitted one (rep ", r, ", node ", l, ")")
    L[cl$order] <- cl$sets
  }
  mean_dist <- function(i, s) if (length(s)) mean(sqrt(colSums((t(X[s, , drop = FALSE]) - X[i, ])^2))) else NA_real_
  ix <- seq_len(N)
  tr <- data.frame(i = ix, X, leaf = train_leaf, region = region,
    n_global = lengths(G), n_tree = lengths(L),
    changed = vapply(ix, function(i) !setequal(G[[i]], L[[i]]), logical(1)),
    cross_split = vapply(ix, function(i) sum(train_leaf[G[[i]]] != train_leaf[i]), integer(1)),
    cross_jump = vapply(ix, function(i) sum(region[G[[i]]] != region[i]), integer(1)),
    cross_jump_tree = vapply(ix, function(i) sum(region[L[[i]]] != region[i]), integer(1)),
    dist_global = vapply(ix, function(i) mean_dist(i, G[[i]]), 0),
    dist_tree = vapply(ix, function(i) mean_dist(i, L[[i]]), 0))
  tr$group <- label_group(tr$cross_split, tr$cross_jump)
  train_summary[[length(train_summary) + 1L]] <- do.call(rbind, lapply(c("all", sort(unique(tr$group))), function(g) {
    s <- if (g == "all") tr else tr[tr$group == g, ]
    data.frame(experiment = experiment, rep = r, set = "train", group = g, n = nrow(s),
      share = nrow(s) / N, share_changed = mean(s$changed), mean_cross_split = mean(s$cross_split),
      mean_cross_jump = mean(s$cross_jump), share_tree_crosses_jump = mean(s$cross_jump_tree > 0),
      dist_global = mean(s$dist_global, na.rm = TRUE), dist_tree = mean(s$dist_tree, na.rm = TRUE),
      map_weight = max(w), n_leaves = length(leaves))
  }))

  if (r == figure_rep) {
    fdir <- file.path(out, sprintf("figure_rep%03d", r))
    dir.create(fdir, showWarnings = FALSE)
    utils::write.csv(tr, file.path(fdir, "train.csv"), row.names = FALSE)
    boxes <- node_boxes(nodes, d)
    internal <- setdiff(seq_along(nodes), leaves)
    utils::write.csv(do.call(rbind, lapply(seq_along(nodes), function(i) {
      b <- boxes[[i]]
      data.frame(node = i, leaf = isTRUE(nodes[[i]]$is_leaf),
        split_dim = if (i %in% internal) nodes[[i]]$split_dim else NA,
        split_val = if (i %in% internal) nodes[[i]]$split_val else NA,
        n_train = length(nodes[[i]]$indices),
        t(stats::setNames(b[, "lower"], paste0("lower", seq_len(d)))),
        t(stats::setNames(b[, "upper"], paste0("upper", seq_len(d)))))
    })), file.path(fdir, "nodes.csv"), row.names = FALSE)
    near <- which(pt$group != "interior")
    utils::write.csv(do.call(rbind, lapply(near, function(k) rbind(
      data.frame(k = k, set = "global", rank = seq_len(m), j = nb[[k]]$global),
      data.frame(k = k, set = "tree", rank = seq_along(nb[[k]]$tree), j = nb[[k]]$tree)))),
      file.path(fdir, "test_neighbors.csv"), row.names = FALSE)
    rows <- function(i, set, s) data.frame(i = rep(i, length(s)), set = rep(set, length(s)),
                                           rank = seq_along(s), j = s)
    utils::write.csv(do.call(rbind, lapply(which(tr$changed), function(i)
      rbind(rows(i, "global", G[[i]]), rows(i, "tree", L[[i]])))),
      file.path(fdir, "train_neighbors.csv"), row.names = FALSE)
  }
  cat(sprintf("rep %d: %d leaves (weight %.3f); test inputs near a split %.3f%s; training sets changed %.3f\n",
    r, length(leaves), max(w), mean(pt$cross_split > 0),
    if (abrupt) sprintf(", near a discontinuity %.3f", mean(pt$cross_jump > 0)) else "", mean(tr$changed)))
}

points <- do.call(rbind, points)
scores <- do.call(rbind, scores)
checks <- do.call(rbind, checks)
utils::write.csv(points, file.path(out, "points.csv"), row.names = FALSE)
utils::write.csv(scores, file.path(out, "point_scores.csv"), row.names = FALSE)
utils::write.csv(checks, file.path(out, "checks.csv"), row.names = FALSE)

test_summary <- do.call(rbind, lapply(split(points, points$rep), function(z)
  do.call(rbind, lapply(c("all", sort(unique(z$group))), function(g) {
    s <- if (g == "all") z else z[z$group == g, ]
    data.frame(experiment = experiment, rep = z$rep[1], set = "test", group = g, n = nrow(s),
      share = nrow(s) / nrow(z), share_changed = mean(s$cross_split > 0),
      mean_cross_split = mean(s$cross_split), mean_cross_jump = mean(s$cross_jump),
      share_tree_crosses_jump = mean(s$cross_jump_tree > 0),
      dist_global = mean(s$dist_global), dist_tree = mean(s$dist_tree),
      map_weight = z$map_weight[1], n_leaves = z$n_leaves[1])
  }))))
utils::write.csv(rbind(test_summary, do.call(rbind, train_summary)),
                 file.path(out, "neighbor_summary.csv"), row.names = FALSE)

z <- merge(scores, points[, c("rep", "k", "group")], by = c("rep", "k"))
z <- rbind(z, transform(z, group = "all"))
cells <- split(z, list(z$rep, z$arm, z$group), drop = TRUE)
metrics <- do.call(rbind, lapply(cells, function(s) data.frame(experiment = experiment,
  rep = s$rep[1], arm = s$arm[1], group = s$group[1], n_test = nrow(s),
  RMSE = sqrt(mean(s$sqerr)), CRPS = mean(s$crps), Cover95 = mean(s$cover),
  MeanCI95 = mean(s$width), IntervalScore95 = mean(s$is))))
metrics <- metrics[order(metrics$arm, metrics$group, metrics$rep), ]
utils::write.csv(metrics, file.path(out, "boundary_metrics.csv"), row.names = FALSE)
summary <- do.call(rbind, lapply(split(metrics, list(metrics$arm, metrics$group), drop = TRUE), function(s)
  data.frame(experiment = experiment, arm = s$arm[1], group = s$group[1], reps = nrow(s),
    n_test = mean(s$n_test), RMSE = mean(s$RMSE), CRPS = mean(s$CRPS), Cover95 = mean(s$Cover95),
    MeanCI95 = mean(s$MeanCI95), IntervalScore95 = mean(s$IntervalScore95))))
utils::write.csv(summary, file.path(out, "boundary_summary.csv"), row.names = FALSE)
print(checks, row.names = FALSE)
print(summary, row.names = FALSE, digits = 4)
