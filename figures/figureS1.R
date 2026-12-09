# Figure S.1 (Supplement C.1): SMC diagnostics by stage of the ten TVGP fits of the two-dimensional
# example. Input: smc_diagnostics.csv, the stage diagnostics written by
# `Rscript experiments/run.R sim1 tvgp <rep>`, rep 1-10 (extract_figureS1.R).
# Usage: Rscript figures/figureS1.R [input_dir] [output_dir]

library(ggplot2)
library(gridExtra)

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
input <- if (length(args) >= 1L) args[1] else file.path(root, "figures", "data", "figureS1")
output <- if (length(args) >= 2L) args[2] else file.path(root, "results", "figures")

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

# Dataset 1 is a thicker blue line, the other nine thinner gray lines.
highlight_scales <- list(
  scale_color_manual(values = c(first = blue, other = gray), guide = "none"),
  scale_discrete_manual("linewidth", values = c(first = 0.75, other = 0.43), guide = "none")
)

stage_panel <- function(data, measure, title, y_label, tree_axis = FALSE) {
  data$highlight <- ifelse(data$rep == 1, "first", "other")
  p <- ggplot(data, aes(x = step, y = .data[[measure]], group = rep,
                        color = highlight, linewidth = highlight)) +
    geom_line(alpha = 0.82) +
    highlight_scales +
    labs(title = title, x = "SMC stage", y = y_label) +
    theme_panel
  if (tree_axis) {
    stopifnot(all(data[[measure]] > 0))
    p <- p + tree_scale
  } else {
    p <- p + geom_hline(yintercept = 0.5, linetype = "dashed",
                        color = "#777777", linewidth = 0.35) +
      coord_cartesian(ylim = c(0, 1.04))
    event <- data[as.logical(data$resampled), , drop = FALSE]
    if (nrow(event)) {
      p <- p + geom_point(data = event, shape = 21, size = 1.4,
                          stroke = 0.4, fill = "white", show.legend = FALSE)
    }
  }
  p
}

data <- read.csv(file.path(input, "smc_diagnostics.csv"))
stopifnot(length(unique(data$rep)) == 10)
names(data)[names(data) == "ESS_fraction"] <- "ess"
names(data)[names(data) == "Trees"] <- "trees"
names(data)[names(data) == "Weight"] <- "max_weight"
names(data)[names(data) == "LogML"] <- "log_marginal"
panels <- list(
  stage_panel(data, "ess", "(a)", "ESS / N"),
  ggplot(transform(data, highlight = ifelse(rep == 1, "first", "other")),
         aes(step, max_weight, group = rep, color = highlight,
             linewidth = highlight)) +
    geom_line(alpha = 0.82) + scale_y_log10() +
    highlight_scales +
    labs(title = "(b)", x = "SMC stage", y = "Largest particle weight") + theme_panel,
  stage_panel(data, "trees", "(c)", "Distinct trees", TRUE),
  ggplot(transform(data, highlight = ifelse(rep == 1, "first", "other")),
         aes(step, log_marginal, group = rep, color = highlight,
             linewidth = highlight)) +
    geom_line(alpha = 0.82) +
    highlight_scales +
    labs(title = "(d)", x = "SMC stage", y = "Mean log marginal likelihood") + theme_panel
)

dir.create(output, recursive = TRUE, showWarnings = FALSE)
path <- file.path(output, "figureS1.pdf")
ggsave(path, do.call(arrangeGrob, c(panels, list(ncol = 2))), width = 5.25, height = 4.25,
       units = "in", device = "pdf", bg = "white")
cat(path, "\n")
