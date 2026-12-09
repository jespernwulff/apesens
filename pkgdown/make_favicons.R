# Draw the favicons from the same shapes as man/figures/logo.svg.
# Run from the package root: Rscript pkgdown/make_favicons.R
dir.create("pkgdown/favicon", recursive = TRUE, showWarnings = FALSE)
draw <- function(file, size) {
  png(file, width = size, height = size, bg = "transparent", type = "cairo")
  op <- par(mar = c(0, 0, 0, 0)); on.exit({par(op); dev.off()})
  plot.new(); plot.window(c(-1, 1), c(-1, 1), asp = 1, xaxs = "i", yaxs = "i")
  a <- pi / 2 + (0:5) * pi / 3
  polygon(0.98 * cos(a), 0.98 * sin(a), col = "#0f4c5c", border = "#0a343f", lwd = max(1, size / 32))
  x <- seq(-0.55, 0.55, length.out = 60)
  y <- 0.42 - 0.75 * ((x + 0.55) / 1.1)^1.6
  lines(c(-0.6, 0.6), c(-0.12, -0.12), col = "#ffffff99", lwd = max(1, size / 48), lty = 2)
  lines(x, y, col = "white", lwd = max(1.5, size / 14), lend = 1)
  points(x[1], y[1], pch = 19, col = "white", cex = size / 60)
}
sizes <- c("favicon-16x16.png" = 16, "favicon-32x32.png" = 32, "apple-touch-icon.png" = 180,
           "apple-touch-icon-120x120.png" = 120, "apple-touch-icon-76x76.png" = 76,
           "apple-touch-icon-60x60.png" = 60)
for (f in names(sizes)) draw(file.path("pkgdown/favicon", f), sizes[[f]])
cat("wrote", length(sizes), "files\n")
