# Figure S.5 (Supplement C.7): RMSE and coverage of TVGP and TGP in the exact-zero examples, for all
# test inputs, the inactive region, the active region and the boundary strip, over ten datasets.
# Input: exact_zero_metrics.csv, the pointwise scores of experiments/run.R (extract_figureS5.R).
#   Rscript figures/figureS5.R [input_dir] [output_dir]
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
input <- if (length(args) >= 1L) args[1] else file.path(root, "figures", "data", "figureS5")
output <- if (length(args) >= 2L) args[2] else file.path(root, "results", "figures")

TVGP_WIDTH <- 5.25
TVGP_FONT <- "Helvetica"
TVGP_BLUE <- "#0072B2"
TVGP_GREY <- "#626262"

tvgp_theme <- function(categorical = FALSE, legend = "bottom") {
  theme_bw(base_size = 10, base_family = TVGP_FONT) + theme(
    text = element_text(face = "plain", colour = "black"),
    plot.title = element_blank(), plot.subtitle = element_blank(),
    plot.caption = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#EBEBEB", linewidth = 0.22),
    panel.border = element_rect(colour = "#555555", fill = NA, linewidth = 0.35),
    axis.title = element_text(size = 9, face = "plain"),
    axis.title.x = element_text(margin = margin(t = 3)),
    axis.title.y = element_text(margin = margin(r = 3)),
    axis.text = element_text(size = 9, colour = "black", face = "plain"),
    axis.text.x = element_text(size = if (categorical) 8 else 9,
      angle = if (categorical) 55 else 0,
      hjust = if (categorical) 1 else 0.5, vjust = if (categorical) 1 else 0.5),
    axis.ticks = element_line(colour = "#555555", linewidth = 0.3),
    axis.ticks.length = grid::unit(2, "pt"),
    strip.background = element_rect(fill = "#F4F4F4", colour = "#777777", linewidth = 0.3),
    strip.text = element_text(size = 9, face = "plain", margin = margin(3, 2, 3, 2)),
    legend.position = legend, legend.title = element_text(size = 9.5, face = "plain"),
    legend.text = element_text(size = 9, face = "plain"),
    legend.key.height = grid::unit(10, "pt"),
    legend.key.width = grid::unit(18, "pt"),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "pt"),
    plot.margin = margin(4, 3, 3, 3)
  )
}

tvgp_panels <- function(plots, ncol = 2, labels = NULL, ...) {
  if (is.null(labels)) labels <- paste0("(", letters[seq_along(plots)], ")")
  cowplot::plot_grid(plotlist = plots, ncol = ncol, labels = labels,
    label_size = 10, label_fontfamily = TVGP_FONT, label_fontface = "plain",
    label_x = 0.01, label_y = 0.975, hjust = 0, vjust = 1,
    align = "hv", axis = "tblr", ...)
}

zz <- read.csv(file.path(input, "exact_zero_metrics.csv"), check.names = FALSE, stringsAsFactors = FALSE)
zz <- subset(zz, experiment %in% c("zero30", "zero70", "noise70") & prediction_mode == "pointwise")
zz$Group <- factor(zz$group, levels = c("all", "zero", "positive", "boundary"),
                   labels = c("All", "Inactive", "Active", "Boundary"))
zz$Method <- factor(zz$method, levels = c("TVGP", "TGP"))
plots <- list()
for (k in c("RMSE", "Cover95")) for (e in c("zero30", "zero70", "noise70")) {
  z <- zz[zz$experiment == e, ]
  p <- ggplot(z, aes(Group, .data[[k]], fill = Method)) +
    geom_boxplot(position = position_dodge(.75), width = .65, linewidth = .3, outlier.size = .7, alpha = .3) +
    scale_fill_manual(values = c(TVGP = TVGP_BLUE, TGP = TVGP_GREY)) +
    labs(x = NULL, y = if (k == "Cover95") "Coverage" else "RMSE", fill = NULL) + tvgp_theme(TRUE) +
    scale_x_discrete(labels = LETTERS[1:4]) +
    theme(axis.text.x = element_text(size = 9, angle = 0, hjust = .5, vjust = .5),
          plot.margin = margin(18, 3, 2, 2))
  if (k == "Cover95") p <- p + geom_hline(yintercept = .95, linetype = 2, linewidth = .3)
  plots[[length(plots) + 1L]] <- p
}
leg <- cowplot::get_legend(plots[[1]])
figure <- cowplot::plot_grid(tvgp_panels(lapply(plots, function(p) p + theme(legend.position = "none")), 3),
                             leg, ncol = 1, rel_heights = c(1, .07))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output, "figureS5.pdf"), figure, width = TVGP_WIDTH, height = 3.9, units = "in",
       device = grDevices::pdf, family = TVGP_FONT, bg = "white", useDingbats = FALSE, limitsize = FALSE)
cat(file.path(output, "figureS5.pdf"), "\n")
