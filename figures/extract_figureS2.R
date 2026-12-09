# Inputs of figureS2.py: partition transitions and the sum of leaf log marginal likelihoods of the
# RJ-MCMC chains of the 10-dimensional example after burn-in, from the sampler_result.rds files in
# runs/ns10_axis/run<NNN>/rjmcmc written by `Rscript sampler_comparison/run.R fit ns10_axis <run> rjmcmc`.
# Usage: Rscript figures/extract_figureS2.R [runs] [output_dir]; runs defaults to results/sampler_comparison.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
runs <- if (length(args) >= 1L) args[1] else file.path(root, "results", "sampler_comparison")
output <- if (length(args) >= 2L) args[2] else file.path(root, "figures", "data", "figureS2")
source(file.path(root, "R", "datasets.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
X <- make_dataset("sampler_ns10_axis", 1L)$X     # training inputs of the fits, as in run.R
burn <- 20000L

# Leaf of each training input under a tree stored as rows (node, axis, cut), where node k has
# children 2k and 2k + 1; leaves are numbered in order of first appearance, so trees that
# split the training inputs alike get the same labels.
allocation <- function(tree, X) {
  id <- rep(1L, nrow(X)); if (!length(tree)) return(id)
  tree <- tree[order(tree[, "node"]), , drop = FALSE]
  for (i in seq_len(nrow(tree))) { use <- which(id == tree[i, "node"])
    id[use] <- 2L * id[use] + as.integer(X[use, tree[i, "axis"]] > tree[i, "cut"]) }
  match(id, unique(id))
}

events <- traces <- list()
for (run in 1:10) {
  fit <- readRDS(file.path(runs, "ns10_axis", sprintf("run%03d", run), "rjmcmc", "sampler_result.rds"))
  keys <- vapply(fit$tree_dict, function(tr) paste(allocation(tr, X), collapse = ","), character(1))
  q <- fit$trace[fit$trace$iteration > burn, ]
  # A transition is a retained iteration whose training partition differs from the one before.
  sig <- keys[q$tree_id]; ii <- which(sig[-1] != sig[-length(sig)]) + 1L
  events[[run]] <- data.frame(experiment = rep("ns10_axis", length(ii)), rep = rep(run, length(ii)),
                              iteration = q$iteration[ii])
  # The trace is constant between changes: keep the first and last states, every change, and
  # the state before it.
  ch <- which(diff(q$logML) != 0) + 1L; pts <- sort(unique(c(1L, nrow(q), ch, ch - 1L)))
  traces[[run]] <- data.frame(experiment = "ns10_axis", rep = run, iteration = q$iteration[pts],
                              logML = q$logML[pts])
}
dir.create(output, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(do.call(rbind, events), file.path(output, "partition_events.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, traces), file.path(output, "rjmcmc_trace_points.csv"), row.names = FALSE)
cat("Written to", output, "\n")
