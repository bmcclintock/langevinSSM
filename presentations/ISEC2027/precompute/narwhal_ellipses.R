# Redraws figures/narwhal_error_ellipses.png (slide "Demo 2: estimated Argos error")
# with slide-readable labels. The figure is drawn at the size it is shown on the slide
# (6.3 x 2.8 in), so the font sizes below are the sizes the audience sees.
# Values: median reported Argos KF ellipse vs. median fitted ellipse within each location class (semi-axes, km;
# the error-scaling parameters are shared by all classes, not class-specific),
# from the narwhal fit (narwhal.R). Edit the table if the fit changes.
outDir <- "presentations/ISEC2027/figures"   # same convention as narwhal_figures.R
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

ell <- data.frame(
  class   = c("3",   "2",   "1",   "A",   "B",   "0"),
  n       = c(516,   946,   1400,  1560,  2423,  710),
  rep_maj = c(0.8,   1.5,   4.5,   6.4,   9.0,   22.2),
  rep_min = c(0.05,  0.08,  0.15,  0.13,  0.34,  0.33),
  fit_maj = c(1.5,   2.0,   3.0,   3.5,   4.0,   5.7),
  fit_min = c(1.5,   1.9,   2.4,   2.3,   3.3,   3.2)
)

ellipse <- function(a, b, ...) {
  th <- seq(0, 2 * pi, length.out = 200)
  lines(a * cos(th), b * sin(th), ...)
}

png(file.path(outDir, "narwhal_error_ellipses.png"), width = 6.3, height = 2.8, units = "in",
    res = 300, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.7, 0.6, 1.6, 0.6), mgp = c(1.4, 0.35, 0), tcl = -0.25,
    las = 1, family = "sans")
for (i in seq_len(nrow(ell))) {
  e   <- ell[i, ]
  xl  <- 1.05 * max(e$rep_maj, e$fit_maj)
  yl  <- 1.05 * max(e$rep_min, e$fit_min)   # asp = 1 widens whichever range is needed
  plot(NA, xlim = c(-xl, xl), ylim = c(-yl, yl), asp = 1, axes = FALSE, ann = FALSE)
  abline(h = 0, v = 0, col = "grey90")
  ellipse(e$rep_maj, e$rep_min, lty = 2, lwd = 1.6, col = "grey35")
  ellipse(e$fit_maj, e$fit_min, lwd = 2.2, col = "firebrick")
  axis(1, cex.axis = 1.1, col = "grey50")
  mtext(sprintf("Class %s  (n = %s)", e$class, format(e$n, big.mark = ",")),
        side = 3, line = 0.2, font = 2, cex = 1.05)
  mtext(sprintf("%.1f x %.1f km", e$fit_maj, e$fit_min),
        side = 1, line = 1.45, cex = 0.95, col = "firebrick", adj = 0.98)
  mtext(sprintf("%.1f x %s km", e$rep_maj, format(e$rep_min)),
        side = 1, line = 1.45, cex = 0.95, col = "grey35", adj = 0.02)
}
dev.off()
