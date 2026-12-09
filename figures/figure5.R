# Figure 5: empirical mean and variance of peak surge elevation at location 500 over 18 x 18 quantile
# bins of pressure deficit and landfall longitude, from all runs in STORMSURGE_DATA_PATH (see README);
# each colour scale spans the bins of both landfall longitude and landfall latitude.
#   Rscript figures/figure5.R [out_dir (results/figures)]

if (!requireNamespace("scales", quietly = TRUE)) stop("Missing R package: scales")
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
source(file.path(root, "R", "datasets.R"))
out_dir <- if (length(args) >= 1L) args[1] else file.path(root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

storm <- load_storm_location()
y <- storm$y
dp <- storm$X[, 1]

# Type-8 quantile bins; bin centres are midpoints of the bin limits.
quantile_bins <- function(x, nbin = 18L) {
  breaks <- unique(as.numeric(stats::quantile(x, seq(0, 1, length.out = nbin + 1L),
                                              na.rm = TRUE, type = 8)))
  list(id = factor(cut(x, breaks, include.lowest = TRUE, labels = FALSE),
                   levels = seq_len(length(breaks) - 1L)),
       centers = (breaks[-1L] + breaks[-length(breaks)]) / 2)
}
# Mean and variance of y in each (pressure-deficit bin, z bin) cell; NA for empty cells.
binned <- function(z) {
  bx <- quantile_bins(dp)
  bz <- quantile_bins(z)
  cells <- list(bx$id, bz$id)
  list(mean = tapply(y, cells, mean, na.rm = TRUE),
       var = tapply(y, cells, stats::var, na.rm = TRUE),
       x_centers = bx$centers, z_centers = bz$centers)
}
lon <- binned(storm$X[, 6])
lat <- binned(storm$X[, 7])
limits <- list(mean = range(lon$mean, lat$mean, na.rm = TRUE),
               var = range(lon$var, lat$var, na.rm = TRUE))

# Fill colour of a value rescaled to [0, 1]: the relative luminance of its ggplot2 viridis "C"
# colour, mapped linearly onto a five-colour blue ramp. Empty cells are gray.
viridis_c <- scales::gradient_n_pal(scales::viridis_pal(option = "C")(6), space = "Lab")
blue_ramp <- rbind(c(245, 245, 245), c(200, 220, 230), c(126, 169, 191),
                   c(52, 118, 152), c(6, 69, 99)) / 255
luminance <- function(colour) {
  v <- t(grDevices::col2rgb(colour)) / 255
  v <- ifelse(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  drop(v %*% c(0.2126, 0.7152, 0.0722))
}
lum_range <- luminance(viridis_c(c(0, 1)))
fill_colour <- function(t) {
  out <- rep(grDevices::rgb(0.87, 0.87, 0.87), length(t))
  ok <- !is.na(t)
  if (any(ok)) {
    f <- pmin(pmax((luminance(viridis_c(t[ok])) - lum_range[1]) / diff(lum_range), 0), 1)
    ramp <- function(j) stats::approx(seq(0, 1, length.out = 5), blue_ramp[, j], f)$y
    out[ok] <- grDevices::rgb(ramp(1), ramp(2), ramp(3))
  }
  out
}

# Coordinates are in points: panels of side 119 with lower-left corner (x0, y0), colour bar of
# 300 strips above each panel.
side <- 119
y0 <- 28.2
frame_colour <- grDevices::rgb(0.33, 0.33, 0.33)
lwd <- 0.5 / 0.75
label <- function(x, y, text, size = 9, hadj = 0.5, srt = 0)
  graphics::text(x, y, text, cex = size / 10, adj = c(hadj, 0), srt = srt)

panel <- function(x0, s, stat, letter, title) {
  values <- s[[stat]]
  limit <- limits[[stat]]
  nx <- nrow(values)
  nz <- ncol(values)
  i <- as.vector(row(values)) - 1
  j <- as.vector(col(values)) - 1
  rect(x0 + side * i / nx, y0 + side * j / nz,
       x0 + side * i / nx + side / nx + 0.03, y0 + side * j / nz + side / nz + 0.03,
       col = fill_colour(scales::rescale(as.vector(values), from = limit)), border = NA)
  rect(x0, y0, x0 + side, y0 + side, border = frame_colour, lwd = lwd)
  xi <- unique(round(seq(1, nx, length.out = 4)))
  zi <- unique(round(seq(1, nz, length.out = 4)))
  xp <- x0 + (xi - 0.5) / nx * side
  zp <- y0 + (zi - 0.5) / nz * side
  segments(xp, y0, xp, y0 - 2, col = frame_colour, lwd = lwd)
  label(xp, y0 - 12, sprintf("%.0f", s$x_centers[xi]))
  segments(x0 - 2, zp, x0, zp, col = frame_colour, lwd = lwd)
  label(x0 - 4, zp - 3, sprintf("%.2f", s$z_centers[zi]), hadj = 1)
  label(x0 + side / 2, y0 - 25, "Pressure deficit", 10)
  label(x0 - 37, y0 + side / 2, "Landfall longitude", 10, srt = 90)
  label(x0 - 45, y0 + 161, letter, 10, hadj = 0)

  k <- 0:299
  rect(x0 + side * k / 300, y0 + 145, x0 + side * k / 300 + side / 300 + 0.02, y0 + 153,
       col = fill_colour(k / 299), border = NA)
  breaks <- scales::extended_breaks()(limit)
  breaks <- breaks[breaks >= limit[1] & breaks <= limit[2]]
  at <- (0.5 + 299 * (breaks - limit[1]) / diff(limit)) / 300
  label(x0 + pmin(pmax(at, 0), 1) * side, y0 + 134, format(breaks, trim = TRUE))
  label(x0 + side / 2, y0 + 161, title, 10)
}

path <- file.path(out_dir, "figure5.pdf")
grDevices::pdf(path, width = 420 / 72, height = 203 / 72, pointsize = 10, family = "Helvetica",
               encoding = "ISOLatin1.enc", useKerning = FALSE, useDingbats = FALSE)
par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", lend = "butt", ljoin = "mitre", xpd = NA)
plot.new()
plot.window(xlim = c(0, 420), ylim = c(0, 203))
panel(70, lon, "mean", "(a)", "Mean surge")
panel(258, lon, "var", "(b)", "Variance")
invisible(grDevices::dev.off())
cat(path, "\n")
