# Figure S.6: (a) five bins of landfall locations along a principal curve through the unique landfall
# locations; (b) empirical semivariograms, per bin, of the residuals of an additive model of peak surge
# at location 500 in the seven storm inputs. Both are computed from STORMSURGE_DATA_PATH (see README).
#   Rscript figures/figureS6.R [out_dir (results/figures)]

suppressPackageStartupMessages({
  library(ggplot2)
  library(mgcv)
})
for (p in c("princurve", "maps", "cowplot"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p)
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R", "datasets.R"))
out_dir <- if (length(args) >= 1L) args[1] else file.path(root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

storm <- load_storm_location()
d <- as.data.frame(storm$X)
names(d) <- c("dp", "rp", "Vf", "theta", "B", "XLand", "YLand")
d$y <- storm$y
coast <- paste("Coast", 1:5)

## Coastal bins: unique landfall locations ordered by longitude and latitude, a principal curve
## through them, and five type-8 quantile bins of arc length along the curve.
key <- paste(sprintf("%a", d$XLand), sprintf("%a", d$YLand))
land <- data.frame(XLand = d$XLand, YLand = d$YLand, key = key)[!duplicated(key), ]
land <- land[order(land$XLand, land$YLand), ]
pc <- princurve::principal_curve(as.matrix(land[, c("XLand", "YLand")]))
land$coast_s <- pc$lambda
land$proj_lon <- pc$s[, 1]
land$proj_lat <- pc$s[, 2]
land <- land[order(land$coast_s), ]
breaks <- unique(as.numeric(stats::quantile(land$coast_s, seq(0, 1, length.out = 6), type = 8)))
land$coast_bin <- factor(cut(land$coast_s, breaks, include.lowest = TRUE, labels = FALSE),
                         levels = 1:5, labels = coast)
d$coast_bin <- land$coast_bin[match(key, land$key)]

## Drawn on the map: every 500th landfall location of each bin and every third curve point,
## counted along the curve, with the first and last of each bin.
position <- stats::ave(seq_len(nrow(land)), land$coast_bin, FUN = seq_along)
bin_size <- stats::ave(seq_len(nrow(land)), land$coast_bin, FUN = length)
landfall_plot <- land[position %% 500 == 1 | position == 1 | position == bin_size, ]
curve_plot <- land[position %% 3 == 1 | position == 1 | position == bin_size, ]

## Bin encodings shared by both panels (Okabe-Ito colours).
bin_col <- setNames(c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7"), coast)
bin_pch <- setNames(c(16, 15, 17, 18, 8), coast)
bin_lty <- setNames(c("solid", "dashed", "dotted", "dotdash", "longdash"), coast)

## Panel (a): Web Mercator map, longitude to -79.50 and latitude 24.95 to 29.50, 204 x 204 pt.
merc <- function(lat) log(tan(pi / 4 + lat * pi / 360)) * 180 / pi
lat_lim <- c(24.95, 29.50)
ylim <- merc(lat_lim)
xlim <- c(-79.50 - diff(ylim), -79.50)
col_water <- "#E3EDF4"
col_land <- "#F6F5F1"
col_shore <- "#8C8C8C"

grDevices::pdf(file.path(out_dir, "figureS6_coast.pdf"), width = 204 / 72, height = 204 / 72,
               pointsize = 7, family = "Helvetica", useDingbats = FALSE, bg = "white")
label_pt <- 8
par(mai = rep(0.3 / 72, 4), xaxs = "i", yaxs = "i", lend = "butt", ljoin = "round")
plot.new()
plot.window(xlim, ylim, asp = 1)
rect(xlim[1], ylim[1], xlim[2], ylim[2], col = col_water, border = NA)
fl <- maps::map("state", regions = "florida", fill = TRUE, plot = FALSE)
polygon(fl$x, merc(fl$y), col = col_land, border = col_shore, lwd = 0.45)
lk <- maps::map("lakes", xlim = c(-81.5, -80.3), ylim = c(26.5, 27.4), fill = TRUE, plot = FALSE)
polygon(lk$x, merc(lk$y), col = col_water, border = col_shore, lwd = 0.45)

curve_mid <- list()
for (b in coast) {
  cz <- curve_plot[curve_plot$coast_bin == b, ]
  cz <- cz[order(cz$coast_s), ]
  lines(cz$proj_lon, merc(cz$proj_lat), col = bin_col[[b]], lty = bin_lty[[b]], lwd = 1.25)
  pz <- landfall_plot[landfall_plot$coast_bin == b, ]
  pz <- pz[pz$YLand <= lat_lim[2] & pz$YLand >= lat_lim[1], ]
  points(pz$XLand, merc(pz$YLand), pch = bin_pch[[b]], col = bin_col[[b]],
         cex = switch(as.character(bin_pch[[b]]), "18" = 1.16, "8" = 0.74, 0.83), lwd = 0.75)
  # Leader-line target: the curve point at the middle of the visible part of the bin.
  vis <- cz[cz$proj_lat <= lat_lim[2], ]
  mid <- vis[which.min(abs(vis$coast_s - median(vis$coast_s))), ]
  curve_mid[[b]] <- c(mid$proj_lon, merc(mid$proj_lat))
}

## Bin labels west of their bins, with leader lines to the curve.
label_offset <- rbind(
  "Coast 1" = c(-0.50, -0.05),
  "Coast 2" = c(-0.50, 0.00),
  "Coast 3" = c(-0.50, 0.00),
  "Coast 4" = c(-0.50, 0.00),
  "Coast 5" = c(-0.50, 0.00))
label_cex <- label_pt / 7
label_font <- 2
for (b in coast) {
  tg <- curve_mid[[b]]
  lab_xy <- tg + label_offset[b, ]
  gap <- strwidth(" ", cex = label_cex, font = label_font) * 0.6
  segments(lab_xy[1] + gap, lab_xy[2], tg[1], tg[2], col = bin_col[[b]], lwd = 0.8)
  text(lab_xy[1], lab_xy[2], b, adj = c(1, 0.5), cex = label_cex, font = label_font,
       col = bin_col[[b]])
}

## Selected response location.
rx <- storm$location[1]
ry <- merc(storm$location[2])
sel_xy <- c(rx + 0.32, ry + 0.30)
segments(rx + 0.045, ry + 0.045, sel_xy[1] - 0.02, sel_xy[2] - 0.02, lwd = 0.6)
points(rx, ry, pch = 21, bg = "white", col = "black", cex = 1.45, lwd = 0.65)
points(rx, ry, pch = 4, col = "black", cex = 0.78, lwd = 0.6)
text(sel_xy[1], sel_xy[2], "Selected location", adj = c(0, 0.2), cex = label_cex, font = label_font)

text(xlim[1] + 2.4 / 72 * diff(xlim) / (par("pin")[1]), ylim[2] - 2.4 / 72 * diff(ylim) / (par("pin")[2]),
     "(a)", adj = c(0, 1), cex = 9 / 7, font = 1)
box(lwd = 0.5, col = "#555555")
invisible(grDevices::dev.off())

## Panel (b): residuals of an additive model in the seven inputs; in each bin, 1,200 runs drawn at
## random, distances between their inputs scaled to [0, 1], and the mean of half the squared residual
## differences in 15 type-8 quantile bins of distance, plotted at the median distance of each bin.
fit <- gam(y ~ te(dp, rp, k = c(8, 8)) + s(Vf, k = 8) + s(theta, k = 8) + s(B, k = 8) +
             te(XLand, YLand, k = c(8, 8)), data = d, method = "REML")
resid <- residuals(fit, type = "response")
to_unit <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) <= 1e-6) return(rep(0, length(x)))
  (x - r[1]) / diff(r)
}
X_unit <- sapply(d[, c("dp", "rp", "Vf", "theta", "B", "XLand", "YLand")], to_unit)
semivariogram <- function(X, r, seed, max_n = 1200, nbin = 15L) {
  set.seed(seed)
  if (nrow(X) > max_n) {
    id <- sample(seq_len(nrow(X)), max_n)
    X <- X[id, , drop = FALSE]
    r <- r[id]
  }
  D <- as.matrix(stats::dist(X))
  G <- 0.5 * as.matrix(stats::dist(r))^2
  keep <- upper.tri(D)
  distance <- D[keep]
  half_sq <- G[keep]
  cuts <- unique(as.numeric(stats::quantile(distance, seq(0, 1, length.out = nbin + 1L),
                                            na.rm = TRUE, type = 8)))
  bin <- cut(distance, cuts, include.lowest = TRUE)
  out <- data.frame(distance = as.vector(tapply(distance, bin, stats::median)),
                    semivariance = as.vector(tapply(half_sq, bin, mean)))
  out[!is.na(out$distance), ]
}
z <- do.call(rbind, lapply(seq_along(coast), function(i) {
  id <- which(d$coast_bin == coast[i])
  data.frame(coast = coast[i], semivariogram(X_unit[id, , drop = FALSE], resid[id], 2025 + i))
}))
z$coast <- factor(z$coast, levels = coast)
xr <- range(z$distance)
yr <- range(z$semivariance)
xlim_b <- xr + c(-1, 1) * 0.05 * diff(xr)
ylim_b <- yr + c(-1, 1) * 0.05 * diff(yr)

## 200 x 241 pt; printed at 0.794 of this size, the 9, 10 and 11 pt text prints at 7.1, 7.9 and 8.7 pt.
p <- ggplot(z, aes(distance, semivariance, colour = coast, linetype = coast, shape = coast)) +
  geom_line(linewidth = .48) +
  geom_point(size = 1.25, stroke = .45) +
  scale_colour_manual(values = bin_col) +
  scale_linetype_manual(values = bin_lty) +
  scale_shape_manual(values = bin_pch) +
  scale_x_continuous(breaks = c(.5, 1, 1.5)) +
  scale_y_continuous(breaks = c(.5, 1, 1.5)) +
  coord_cartesian(xlim = xlim_b, ylim = ylim_b, expand = FALSE) +
  labs(x = "Scaled input distance", y = "Semivariance",
       colour = NULL, linetype = NULL, shape = NULL) +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  theme(
    text = element_text(face = "plain", colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#EBEBEB", linewidth = 0.22),
    panel.border = element_rect(colour = "#555555", fill = NA, linewidth = 0.35),
    axis.title = element_text(size = 9, face = "plain"),
    axis.title.x = element_text(margin = margin(t = 3)),
    axis.title.y = element_text(margin = margin(r = 3)),
    axis.text = element_text(size = 9, colour = "black", face = "plain"),
    axis.text.x = element_text(size = 9, angle = 0, hjust = 0.5, vjust = 0.5),
    axis.ticks = element_line(colour = "#555555", linewidth = 0.3),
    axis.ticks.length = grid::unit(2, "pt"),
    legend.position = "bottom", legend.title = element_text(size = 9.5, face = "plain"),
    legend.text = element_text(size = 9, face = "plain"),
    legend.key.height = grid::unit(10, "pt"),
    legend.key.width = grid::unit(18, "pt"),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "pt"),
    plot.margin = margin(4, 3, 3, 3)
  ) +
  theme(aspect.ratio = 1) +
  theme(
    axis.text = element_text(size = 9, colour = "black"),
    axis.text.x = element_text(size = 9),
    axis.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.key.width = grid::unit(24, "pt"),
    legend.key.height = grid::unit(11, "pt"),
    legend.position = "bottom",
    plot.margin = margin(11, 4, 2, 2)
  ) +
  guides(colour = guide_legend(ncol = 2, byrow = TRUE))
pb <- cowplot::ggdraw(p) +
  cowplot::draw_label("(b)", x = 1.2 / 200, y = 1 - 1.0 / 241, hjust = 0, vjust = 1,
                      fontfamily = "Helvetica", fontface = "plain", size = 11)
ggsave(file.path(out_dir, "figureS6_semivariogram.pdf"), pb, width = 200 / 72, height = 241 / 72,
       units = "in", device = grDevices::pdf, family = "Helvetica", bg = "white",
       useDingbats = FALSE, limitsize = FALSE)
cat(file.path(out_dir, c("figureS6_coast.pdf", "figureS6_semivariogram.pdf")), sep = "\n")
