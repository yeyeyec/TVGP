# Run one method on one replication of one experiment and write metrics.csv.
#
#   Rscript experiments/run.R <experiment> <method> <rep> [options]
#
# experiment  sim1, smooth2d, ns10_axis, ns10_rotated, ablation_n500, ablation_n1000,
#             ablation_n2000, zero30, zero70, noise70, storm_n10000, storm_full
# method      tvgp | global_vecchia | treed_dense | global_dense (TVGP and ablation arms)
#             shared_leaves | shared_cov_leaves | separate_leaves (fixed-partition comparison;
#             need --fixed-tree)
#             integrated (leaf parameters integrated at prediction; needs --fixed-tree)
#             tgp | deepgp | scaled_vecchia | spgp | jumpgp | lagp | sgv (competitors)
# rep         replication 1-10; it sets the data seed and the fitting seeds.
# options     --particles N   number of SMC particles (default 5000; Supplement C.2 varies it)
#             --cores C       CPU cores (default 16)
#             --jr a,b,g_min  jointly robust prior settings (default 0.2,1,1e-6; Supplement C.5);
#                             0.2,1,0 leaves g unbounded below, as in Sections 4.3 and 4.4
#             --out DIR       output folder (default results/<experiment>/<method>/rep<rep>)
#             --size n,nt     smaller training and test sets, for a quick check of the setup
#             --data-rep R    dataset replication, when it differs from rep (Supplement C.2 fits
#                             ten seeds to the dataset of replication 1)
#             --m M           conditioning-set size (default 30, or 70 for storm surge)
#             --min-leaf L    minimum leaf size (default equal to m)
#             --fixed-tree D  a fitted population D/fitted_population.rds. tvgp: keep its trees
#                             and weights and refit every leaf with --m (m study).
#                             shared_leaves, shared_cov_leaves, separate_leaves: use its
#                             highest-weight tree.
#                             integrated: predict with its trees, plug-in and with each leaf's
#                             parameters drawn --draws times from their Laplace approximation.
#             --draws K       parameter draws per leaf for integrated (default 50)
#             --data-file F   read the dataset (X, y, Xt, truth) from the .rds file F instead of
#                             generating it, e.g. the stored storm-surge split of a fitted run
#
# Storm surge reads data/stormsurge_location500.rds (see README); its competitors are in
# storm_surge/.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: Rscript experiments/run.R <experiment> <method> <rep> [options]")
experiment <- args[1]; method <- args[2]; rep <- as.integer(args[3])
option <- function(name, default) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1L]
}
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R/datasets.R"))
source(file.path(root, "R/metrics.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

size <- option("size", NA)
data_file <- option("data-file", NA)
data <- if (is.na(data_file)) make_dataset(experiment, as.integer(option("data-rep", rep)),
                     if (is.na(size)) NULL else as.integer(strsplit(size, ",")[[1]])) else
  read_dataset(data_file, experiment, rep)
cores <- as.integer(option("cores", 16L))
m <- as.integer(option("m", data$m))
min_leaf <- option("min-leaf", NA)
min_leaf <- if (is.na(min_leaf)) NULL else as.integer(min_leaf)
fixed_tree <- option("fixed-tree", NA)
partition_methods <- c("shared_leaves", "shared_cov_leaves", "separate_leaves", "integrated")
if (!is.na(fixed_tree) && !method %in% c("tvgp", partition_methods))
  stop("--fixed-tree applies to tvgp, the fixed-partition methods and integrated")
if (is.na(fixed_tree) && method %in% partition_methods) stop(method, " requires --fixed-tree")
label <- paste0(method, if (m != data$m) paste0("_m", m) else "",
                if (!is.na(fixed_tree) && method == "tvgp") "_fixedtree" else "")
out <- option("out", file.path(root, "results", experiment, label, sprintf("rep%03d", rep)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

if (method %in% c("tvgp", "global_vecchia", "treed_dense", "global_dense", partition_methods)) {
  if (startsWith(experiment, "storm_")) options(tvgp.parallel_backend = "threads")
  source(file.path(root, "tvgp/tvgp_smc.R"))
  if (method %in% c("treed_dense", "global_dense")) source(file.path(root, "tvgp/dense_backend.R"))
  source(file.path(root, "R/fit_tvgp.R"))
  s <- tvgp_settings(experiment, rep, m = m, min_leaf_size = min_leaf,
                     n_particles = as.integer(option("particles", 5000L)), cores = cores)
  jr <- option("jr", NA)
  if (!is.na(jr)) {
    v <- as.numeric(strsplit(jr, ",")[[1]])
    s$cov_prior_control[c("jr_a", "jr_b", "g_min")] <- as.list(v)
  }
  result <- if (method == "integrated") run_integrated(fixed_tree, data, s, out, as.integer(option("draws", 50L))) else
    if (method %in% partition_methods) run_fixed_partition(method, fixed_tree, data, s, out) else
    if (is.na(fixed_tree)) run_tvgp(method, data, s, out) else run_fixed_tree(fixed_tree, data, s, out)
  predictions <- result$predictions
} else {
  source(file.path(root, "R/competitors.R"))
  data$seed_fit <- 50000L + rep; data$seed_predict <- 21000L + rep
  result <- run_baseline(method, data, list(m = m, nu = 2.5, cores = cores), out)
  predictions <- list(pointwise = result[c("mean", "draws", "fit_s", "pred_s")])
}

metrics <- do.call(rbind, lapply(names(predictions), function(mode) {
  p <- predictions[[mode]]
  data.frame(experiment = experiment, method = method, rep = rep, prediction_mode = mode,
             m = m, min_leaf_size = if (is.null(min_leaf)) m else min_leaf,
             fixed_tree = !is.na(fixed_tree),
             group_metric_values(data, p), Fit_s = p$fit_s, Pred_s = p$pred_s,
             Time_s = p$fit_s + p$pred_s, n_train = nrow(data$X))
}))
utils::write.csv(metrics, file.path(out, "metrics.csv"), row.names = FALSE)
saveRDS(predictions, file.path(out, "predictions.rds"))
print(metrics[metrics$group == "all", ])
