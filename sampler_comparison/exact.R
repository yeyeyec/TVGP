# Exact posterior on the finite tree space of the sampler comparison (Section 4.2): all trees
# of depth at most 3 on the quantile cut grid, with the prior and leaf evidences of samplers.R.
# A recursion over regions gives the normalizing constant, the probabilities of the root split
# and of the splits of the root's children, and the distribution of the number of leaves,
# without listing the trees. These are compared with the final SMC populations and the
# post-burn-in RJ-MCMC samples of the runs behind Figure 1 (Supplement C.9).
#
#   Rscript sampler_comparison/exact.R sim1 [--runs DIR] [--cores C] [--out DIR] [--toy] [--smc N]
#
# DIR holds sim1/run001..run010/<smc|rjmcmc>/sampler_result.rds written by
# `sampler_comparison/run.R fit` (results/sampler_comparison by default; folders named
# rep001..rep010 are read as well). --smc N also runs one SMC with N particles on the same target
# (used with --toy, where no saved runs exist). The 10-dimensional tree space is too large to
# enumerate.

args <- commandArgs(trailingOnly = TRUE)
example <- args[1]
if (!identical(example, "sim1")) stop("Usage: Rscript sampler_comparison/exact.R sim1 [options]")
option <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1L]
}
toy <- "--toy" %in% args
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R/datasets.R"))
source(file.path(root, "sampler_comparison/samplers.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Data and target exactly as in sampler_comparison/run.R and trajectory.R.
d <- make_dataset("sampler_sim1", 1L, if (toy) c(300L, 100L) else NULL)
data <- list(X = d$X, y = d$y, X_test = d$Xt, y_test = d$truth, experiment = example,
             function_name = "2-dimensional example",
             seed = 1L, response_center = 0, response_scale = 1, deterministic = FALSE)
cores <- as.integer(option("cores", 16L))
out <- option("out", file.path(root, "results", "sampler_comparison", example, "exact"))
runs <- option("runs", NA)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
s <- .tvgp_samplers
s$load_core()
cfg <- s$config(data$X, cores)
if (toy) { cfg$min_leaf_size <- 15L; cfg$m_vecchia <- 15L }
target <- s$new_target(data$y, data$X, cfg)
started <- proc.time()[["elapsed"]]
write_csv <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE, na = "")
lse <- function(x) { z <- max(x); if (z == -Inf) -Inf else z + log(sum(exp(x - z))) }
rho <- function(depth) cfg$alpha * (1 + depth)^(-cfg$beta)

# 1. Every (region, depth) state reachable from the root, with its admissible splits.
region_key <- function(node) paste(sprintf("%.12g", c(node$lower, node$upper)), collapse = ",")
regions <- new.env(hash = TRUE, parent = emptyenv())
states <- new.env(hash = TRUE, parent = emptyenv())
visit <- function(node) {
  rk <- region_key(node)
  sk <- paste0(rk, "#", node$depth)
  if (exists(sk, states, inherits = FALSE)) return(sk)
  if (!exists(rk, regions, inherits = FALSE)) assign(rk, node, regions)
  tab <- s$SVR_valid_split_table(node, target$X, cfg)
  splittable <- node$depth < cfg$max_depth && nrow(tab) > 0L
  splits <- NULL
  if (splittable) {
    splits <- data.frame(axis = tab$split_dim, cut = tab$split_val, log_prior = tab$log_split_prior,
                         left = NA_character_, right = NA_character_)
    for (i in seq_len(nrow(tab))) {
      child <- s$SVR_split_node_direct(node, tab$split_dim[i], tab$split_val[i], target$X, cfg)
      if (is.null(child)) stop("An admissible split did not give two leaves.")
      splits$left[i] <- visit(child$left)
      splits$right[i] <- visit(child$right)
    }
  }
  assign(sk, list(region = rk, depth = node$depth, splittable = splittable, splits = splits), states)
  sk
}
root_key <- visit(s$SVR_make_root_tree(target$X)$root)
region_keys <- ls(regions)
state_keys <- ls(states)
cat(sprintf("%d regions, %d region-depth states\n", length(region_keys), length(state_keys)))

# 2. Leaf evidence of every region, with the strict checks of the samplers. A region whose fit
# fails the checks is recorded and given zero evidence (the samplers stop on such a region).
t0 <- proc.time()[["elapsed"]]
nodes <- mget(region_keys, envir = regions)
scores_file <- option("scores", NA)
scores <- if (!is.na(scores_file)) {
  saved <- readRDS(scores_file)
  if (!setequal(names(saved), region_keys)) stop("The saved scores belong to other regions.")
  saved[region_keys]
} else s$TVGP_parallel_lapply(nodes, function(node)
  tryCatch(s$fit_record(node, target)[["logPhi"]], error = function(e) conditionMessage(e)),
  cores = cores, mc_preschedule = FALSE)
names(scores) <- region_keys
saveRDS(scores, file.path(out, "region_scores.rds"))
failed <- !vapply(scores, function(z) is.numeric(z) && length(z) == 1L && is.finite(z), logical(1))
PHI <- new.env(hash = TRUE, parent = emptyenv())
for (i in seq_along(region_keys)) assign(region_keys[i], if (failed[i]) -Inf else scores[[i]], envir = PHI)
score_s <- proc.time()[["elapsed"]] - t0
if (any(failed)) write_csv(data.frame(region = region_keys[failed],
  n = vapply(nodes[failed], function(z) length(z$indices), integer(1)),
  message = vapply(scores[failed], function(z) paste(as.character(z), collapse = " "), character(1))),
  "failed_regions.csv")
cat(sprintf("Scored %d regions in %.1f s; %d failed\n", length(region_keys), score_s, sum(failed)))

# 3. Recursion from the deepest states up: log normalizer, number of trees, and the log mass
# by number of leaves.
max_leaves <- 2L^cfg$max_depth
conv <- function(a, b) {
  outv <- rep(-Inf, max_leaves)
  for (i in which(a > -Inf)) for (j in which(b > -Inf)) if (i + j <= max_leaves)
    outv[i + j] <- lse(c(outv[i + j], a[i] + b[j]))
  outv
}
LZ <- new.env(hash = TRUE, parent = emptyenv())   # log normalizer of each state
NT <- new.env(hash = TRUE, parent = emptyenv())   # number of trees below each state
BL <- new.env(hash = TRUE, parent = emptyenv())   # log mass by number of leaves
val <- function(env, keys) vapply(keys, function(k) get(k, envir = env, inherits = FALSE), numeric(1),
                                  USE.NAMES = FALSE)
depths <- vapply(state_keys, function(k) get(k, states)$depth, integer(1))
stay_term <- function(st) (if (st$splittable) log1p(-rho(st$depth)) else 0) + get(st$region, envir = PHI)
split_terms <- function(st) log(rho(st$depth)) + st$splits$log_prior +
  val(LZ, st$splits$left) + val(LZ, st$splits$right)
for (k in state_keys[order(-depths)]) {
  st <- get(k, states)
  stay <- stay_term(st)
  dist <- c(stay, rep(-Inf, max_leaves - 1L))
  if (st$splittable) {
    assign(k, lse(c(stay, split_terms(st))), envir = LZ)
    assign(k, 1 + sum(val(NT, st$splits$left) * val(NT, st$splits$right)), envir = NT)
    for (i in seq_len(nrow(st$splits))) {
      add <- log(rho(st$depth)) + st$splits$log_prior[i] +
        conv(get(st$splits$left[i], envir = BL), get(st$splits$right[i], envir = BL))
      dist <- vapply(seq_len(max_leaves), function(q) lse(c(dist[q], add[q])), numeric(1))
    }
  } else {
    assign(k, stay, envir = LZ)
    assign(k, 1, envir = NT)
  }
  assign(k, dist, envir = BL)
}
Z0 <- get(root_key, envir = LZ)
if (!is.finite(Z0)) stop("The exact normalizer is not finite.")

# 4. Exact probabilities: root split, splits of the root's children given the root split,
# number of leaves.
st0 <- get(root_key, states)
exact_root <- data.frame(axis = c(NA, st0$splits$axis), cut = c(NA, st0$splits$cut),
  prob = exp(c(stay_term(st0), split_terms(st0)) - Z0))
child_rows <- list()
for (i in seq_len(nrow(st0$splits))) for (side in c("left", "right")) {
  ck <- st0$splits[[side]][i]
  st <- get(ck, states)
  child_rows[[length(child_rows) + 1L]] <- data.frame(root_axis = st0$splits$axis[i],
    root_cut = st0$splits$cut[i], side = side,
    axis = c(NA, if (st$splittable) st$splits$axis), cut = c(NA, if (st$splittable) st$splits$cut),
    prob = exp(c(stay_term(st), if (st$splittable) split_terms(st)) - get(ck, envir = LZ)))
}
exact_children <- do.call(rbind, child_rows)
exact_leaves <- data.frame(leaves = seq_len(max_leaves), prob = exp(get(root_key, envir = BL) - Z0))
write_csv(exact_root, "exact_root.csv")
write_csv(exact_children, "exact_children.csv")
write_csv(exact_leaves, "exact_leaves.csv")

# Log posterior of a compact tree (rows node, axis, cut; node ids 1, 2, 3, ... in heap order).
tree_logpost <- function(compact) {
  walk <- function(id, k) {
    st <- get(k, states)
    hit <- if (nrow(compact)) match(id, compact[, "node"]) else NA
    if (is.na(hit)) return(stay_term(st))
    if (!st$splittable) return(NA_real_)
    i <- which(st$splits$axis == compact[hit, "axis"] &
               abs(st$splits$cut - compact[hit, "cut"]) <= cfg$split_tol)
    if (length(i) != 1L) return(NA_real_)
    log(rho(st$depth)) + st$splits$log_prior[i] +
      walk(2L * id, st$splits$left[i]) + walk(2L * id + 1L, st$splits$right[i])
  }
  walk(1L, root_key)
}

# Leaf regions of a compact tree, and the exact posterior probability of a partition (a set of
# leaf regions): the recursion restricted to trees whose leaves are exactly those regions. A
# partition can have several tree representations (the same rectangles reached by splitting
# on x1 and then x2, or on x2 and then x1), so the posterior of the root split can be bimodal
# while the posterior of the partition is not.
tree_leaf_regions <- function(compact) {
  walk <- function(id, k) {
    st <- get(k, states)
    hit <- if (nrow(compact)) match(id, compact[, "node"]) else NA
    if (is.na(hit)) return(st$region)
    i <- which(st$splits$axis == compact[hit, "axis"] &
               abs(st$splits$cut - compact[hit, "cut"]) <= cfg$split_tol)
    if (length(i) != 1L) return(NA_character_)
    c(walk(2L * id, st$splits$left[i]), walk(2L * id + 1L, st$splits$right[i]))
  }
  sort(walk(1L, root_key))
}
partition_log_prob <- function(leaf_regions) {
  rects <- lapply(leaf_regions, function(k) get(k, envir = regions))
  memo <- new.env(hash = TRUE, parent = emptyenv())
  z <- function(k) {
    if (exists(k, memo, inherits = FALSE)) return(get(k, envir = memo))
    st <- get(k, states)
    node <- get(st$region, envir = regions)
    out <- if (st$region %in% leaf_regions) stay_term(st) else {
      inside <- vapply(rects, function(r) all(r$lower >= node$lower - 1e-12 & r$upper <= node$upper + 1e-12), TRUE)
      apart <- vapply(rects, function(r) any(r$upper <= node$lower + 1e-12 | r$lower >= node$upper - 1e-12), TRUE)
      if (!all(inside | apart) || !st$splittable) -Inf else
        lse(log(rho(st$depth)) + st$splits$log_prior + vapply(seq_len(nrow(st$splits)),
          function(i) z(st$splits$left[i]) + z(st$splits$right[i]), numeric(1)))
    }
    assign(k, out, envir = memo)
    out
  }
  z(root_key) - Z0
}
partition_cache <- new.env(hash = TRUE, parent = emptyenv())

# 5. Sampler estimates from saved runs and, optionally, from a new SMC run.
results <- list()
if (!is.na(runs)) for (r in 1:10) for (method in c("smc", "rjmcmc")) {
  f <- file.path(runs, example, sprintf(c("run%03d", "rep%03d"), r), method, "sampler_result.rds")
  f <- f[file.exists(f)][1L]
  if (is.na(f)) next
  rc <- readRDS(file.path(dirname(f), "run_config.rds"))
  same <- c(data = identical(rc$data_hash, digest::digest(data, "sha256")),
            config = identical(rc$config[setdiff(names(cfg), "parallel_cores")],
                               cfg[setdiff(names(cfg), "parallel_cores")]))
  results[[paste(method, r)]] <- list(method = method, run = r, result = readRDS(f), same = same)
}
smc_n <- as.integer(option("smc", 0L))
if (smc_n > 0L) {
  set.seed(1L)
  results[["smc_new 1"]] <- list(method = "smc_new", run = 1L,
    result = s$run_smc(target, smc_n), same = c(data = TRUE, config = TRUE))
}
root_rows <- list(); child_est <- list(); leaf_rows <- list(); tree_rows <- list(); run_rows <- list()
part_rows <- list()
map_root <- exact_root[-1L, ][which.max(exact_root$prob[-1L]), ]
for (nm in names(results)) {
  z <- results[[nm]]
  tc <- z$result$tree_counts
  td <- z$result$tree_dict
  w <- tc$weight / sum(tc$weight)
  rs <- t(vapply(td, function(m) {
    h <- if (nrow(m)) match(1L, m[, "node"]) else NA
    if (is.na(h)) c(NA, NA) else c(m[h, "axis"], m[h, "cut"])
  }, numeric(2)))
  key <- paste(rs[, 1], sprintf("%.12g", rs[, 2]))
  root_rows[[nm]] <- data.frame(method = z$method, run = z$run, axis = rs[, 1], cut = rs[, 2],
    weight = w)
  at_map <- !is.na(rs[, 1]) & rs[, 1] == map_root$axis & abs(rs[, 2] - map_root$cut) <= cfg$split_tol
  if (any(at_map)) for (side in c("left", "right")) {
    child <- t(vapply(td[at_map], function(m) {
      h <- match(if (side == "left") 2L else 3L, m[, "node"])
      if (is.na(h)) c(NA, NA) else c(m[h, "axis"], m[h, "cut"])
    }, numeric(2)))
    child_est[[paste(nm, side)]] <- data.frame(method = z$method, run = z$run, side = side,
      axis = child[, 1], cut = child[, 2], weight = w[at_map] / sum(w[at_map]))
  }
  leaf_rows[[nm]] <- data.frame(method = z$method, run = z$run, leaves = tc$leaves, weight = w)
  pkeys <- vapply(td, function(m) paste(tree_leaf_regions(m), collapse = ";"), "")
  for (pk in unique(pkeys)) if (!exists(pk, partition_cache, inherits = FALSE))
    assign(pk, partition_log_prob(strsplit(pk, ";", fixed = TRUE)[[1]]), envir = partition_cache)
  part_rows[[nm]] <- data.frame(method = z$method, run = z$run,
    partition = substr(vapply(pkeys, digest::digest, "", algo = "sha256", USE.NAMES = FALSE), 1, 10),
    leaves = tc$leaves, weight = w,
    exact_prob = exp(vapply(pkeys, get, 0, envir = partition_cache, USE.NAMES = FALSE)))
  lp <- vapply(td, tree_logpost, numeric(1))
  tree_rows[[nm]] <- data.frame(method = z$method, run = z$run, tree_id = tc$tree_id,
    leaves = tc$leaves, weight = w, saved_logpost = tc$logpost, logpost = lp,
    exact_prob = exp(lp - Z0))
  run_rows[[nm]] <- data.frame(method = z$method, run = z$run, same_data = z$same[["data"]],
    same_config = z$same[["config"]], n_trees = nrow(tc),
    max_abs_logpost_diff = max(abs(lp - tc$logpost)),
    exact_mass_of_listed_trees = sum(exp(lp - Z0)),
    smc_logZ = if (z$method != "rjmcmc") tail(z$result$trace$logZ, 1L) else NA_real_)
}
agg <- function(rows, by) {
  if (!length(rows)) return(NULL)
  x <- do.call(rbind, rows)
  x$key <- do.call(paste, c(x[by], sep = "|"))
  a <- stats::aggregate(weight ~ key, x, sum)
  merge(unique(x[c(by, "key")]), a, by = "key")[c(by, "weight")]
}
if (length(results)) {
  write_csv(agg(root_rows, c("method", "run", "axis", "cut")), "sampler_root.csv")
  write_csv(agg(child_est, c("method", "run", "side", "axis", "cut")), "sampler_children.csv")
  write_csv(agg(leaf_rows, c("method", "run", "leaves")), "sampler_leaves.csv")
  write_csv(do.call(rbind, tree_rows), "sampler_trees.csv")
  write_csv(do.call(rbind, run_rows), "sampler_runs.csv")
  parts <- do.call(rbind, part_rows)
  est <- stats::aggregate(weight ~ method + run + partition + leaves, parts, sum)
  ex <- unique(parts[c("partition", "leaves", "exact_prob")])
  write_csv(merge(est, ex, by = c("partition", "leaves")), "sampler_partitions.csv")
  regions_of <- ls(partition_cache)
  write_csv(data.frame(partition = substr(vapply(regions_of, digest::digest, "", algo = "sha256",
      USE.NAMES = FALSE), 1, 10), exact_prob = exp(vapply(regions_of, get, 0, envir = partition_cache,
      USE.NAMES = FALSE)), leaf_regions = regions_of), "partitions.csv")
}
write_csv(data.frame(example = example, toy = toy, n = nrow(target$X), grid_size = cfg$grid_size,
  max_depth = cfg$max_depth, min_leaf_size = cfg$min_leaf_size, m = cfg$m_vecchia,
  regions = length(region_keys), states = length(state_keys), failed_regions = sum(failed),
  trees = get(root_key, envir = NT), logZ = Z0, map_root_axis = map_root$axis, map_root_cut = map_root$cut,
  map_root_prob = map_root$prob, score_s = score_s,
  total_s = proc.time()[["elapsed"]] - started, cores = cores), "exact_summary.csv")
print(read.csv(file.path(out, "exact_summary.csv")))
