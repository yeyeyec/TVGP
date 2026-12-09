# Figure 6: ESS / N and distinct trees by SMC stage, and the final weights of the distinct trees,
# for the twenty TVGP storm-surge fits of Table 3 (smc_diagnostics.csv and tree_probabilities.csv of
# `Rscript experiments/run.R <storm_n10000|storm_full> tvgp <rep>`, collected by extract_figure6.R).
#   Rscript figures/figure6.R [data_dir (figures/data/figure6)] [out_dir (results/figures)]

suppressPackageStartupMessages({
  library(ggplot2)
  library(gridExtra)
})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
data_dir <- if (length(args) >= 1L) args[1] else file.path(root, "figures", "data", "figure6")
out_dir <- if (length(args) >= 2L) args[2] else file.path(root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_particles <- 5000
blue <- "#0072B2"
gray <- "#666666"
theme_panel <- theme_classic(base_size = 8.5) +
  theme(
    axis.title = element_text(size = 8.5),
    axis.text = element_text(size = 7.5),
    plot.title = element_text(size = 9, hjust = 0),
    plot.margin = margin(5, 7, 4, 5)
  )
tree_scale <- scale_y_log10(
  breaks = c(1, 2, 5, 10, 20, 50, 100, 500, 5000),
  labels = c("1", "2", "5", "10", "20", "50", "100", "500", "5,000")
)

load_stages <- function(experiment) {
  do.call(rbind, lapply(seq_len(10L), function(rep) {
    d <- read.csv(file.path(data_dir, experiment, sprintf("rep%03d", rep), "smc_diagnostics.csv"))
    stopifnot(nrow(d) > 0L, !anyDuplicated(d$step), all(is.finite(d$ESS)),
              all(d$n_unique_trees_after_resampling > 0))
    data.frame(experiment = experiment, rep = rep, step = d$step,
               ess = d$ESS / n_particles, trees = d$n_unique_trees_after_resampling,
               final_trees = d$n_unique_trees_after_resampling[nrow(d)], resampled = d$resampled)
  }))
}

# One line per fit; fit 1 in blue. ESS panels mark resampling with open circles.
stage_panel <- function(data, measure, title, y_label, tree_axis = FALSE) {
  data$highlight <- ifelse(data$rep == 1, "first", "other")
  p <- ggplot(data, aes(x = step, y = .data[[measure]], group = rep,
                        color = highlight, size = highlight)) +
    geom_line(alpha = 0.82) +
    scale_color_manual(values = c(first = blue, other = gray), guide = "none") +
    scale_size_manual(values = c(first = 0.75, other = 0.43), guide = "none") +
    labs(title = title, x = "SMC stage", y = y_label) +
    theme_panel
  if (tree_axis) {
    stopifnot(all(data[[measure]] > 0))
    p <- p + tree_scale
  } else {
    p <- p + geom_hline(yintercept = 0.5, linetype = "dashed",
                        color = "#777777", size = 0.35) +
      coord_cartesian(ylim = c(0, 1.04))
    event <- data[as.logical(data$resampled), , drop = FALSE]
    if (nrow(event)) {
      p <- p + geom_point(data = event, shape = 21, size = 1.4,
                          stroke = 0.4, fill = "white", show.legend = FALSE)
    }
  }
  p
}

# Final weights of the distinct trees of each fit in decreasing order; weights below the floor
# are drawn at the floor.
weights <- read.csv(file.path(data_dir, "storm_final_tree_weights.csv"))
weight_floor <- 1e-4
weight_panel <- function(experiment, title, rank_breaks) {
  w <- weights[weights$experiment == experiment, ]
  stopifnot(length(unique(w$rep)) == 10L,
            all(abs(tapply(w$weight_sum, w$rep, sum) - 1) < 1e-8))
  w <- w[order(w$rep, -w$weight_sum), ]
  w$rank <- ave(w$weight_sum, w$rep, FUN = seq_along)
  w$shown <- pmax(w$weight_sum, weight_floor)
  w$highlight <- ifelse(w$rep == 1L, "first", "other")
  first <- w[w$rep == 1L, ]
  ggplot(w, aes(rank, shown, group = rep, color = highlight, size = highlight)) +
    geom_line(alpha = 0.82) +
    geom_point(size = 0.55, alpha = 0.9) +
    geom_line(data = first, color = blue, size = 0.75) +
    geom_point(data = first, color = blue, size = 0.8) +
    scale_color_manual(values = c(first = blue, other = gray), guide = "none") +
    scale_size_manual(values = c(first = 0.75, other = 0.43), guide = "none") +
    scale_y_log10(limits = c(weight_floor, 1),
                  breaks = c(1e-4, 1e-3, 1e-2, 1e-1, 1),
                  labels = c("0.0001", "0.001", "0.01", "0.1", "1")) +
    scale_x_continuous(breaks = rank_breaks) +
    labs(title = title, x = "Rank of distinct tree", y = "Final tree weight") +
    theme_panel
}

small <- load_stages("storm_n10000")
large <- load_stages("storm_full")
# Each fit's number of trees with a final weight equals its number of distinct trees at the last stage.
counts <- table(weights$experiment, weights$rep)
stopifnot(identical(as.integer(counts["storm_n10000", ]),
                    as.integer(tapply(small$final_trees, small$rep, unique))),
          identical(as.integer(counts["storm_full", ]),
                    as.integer(tapply(large$final_trees, large$rep, unique))))

panels <- list(
  stage_panel(small, "ess", "(a)", "ESS / N"),
  stage_panel(small, "trees", "(b)", "Distinct trees", TRUE),
  weight_panel("storm_n10000", "(c)", c(1, 5, 10)),
  stage_panel(large, "ess", "(d)", "ESS / N"),
  stage_panel(large, "trees", "(e)", "Distinct trees", TRUE),
  weight_panel("storm_full", "(f)", c(1, 25, 50))
)
gr <- do.call(arrangeGrob, c(panels, list(ncol = 3)))
path <- file.path(out_dir, "figure6.pdf")
ggsave(path, gr, width = 6.0, height = 4.2, units = "in", device = "pdf")
cat(path, "\n")

for (e in c("storm_n10000", "storm_full")) {
  w <- weights[weights$experiment == e, ]
  top <- tapply(w$weight_sum, w$rep, max)
  cat(e, ": distinct trees", paste(as.integer(table(w$rep)), collapse = ", "),
      "| largest weight", sprintf("%.4f-%.4f", min(top), max(top)),
      "| fits with largest weight > 0.9:", sum(top > 0.9),
      "| weights below the floor:", sum(w$weight_sum < weight_floor), "\n")
}
