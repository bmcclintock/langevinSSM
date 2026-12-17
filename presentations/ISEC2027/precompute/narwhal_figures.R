library(langevinSSM)
library(ggplot2)
dir.create("presentations/ISEC2027/figures", showWarnings = FALSE)
dir.create("presentations/ISEC2027/demo_output", showWarnings = FALSE)

# space for the figure on the slide (inches), matching the frame in langevinSSM_ISEC2027.Rnw:
# right column 0.58\textwidth = 3.2in wide; image height = 0.85\textheight = 2.97in (16:9, 11pt).
# The PNG is made this size, so \includegraphics shows it at ~100% and the point sizes below
# are the sizes you see on the slide (nothing gets shrunk by LaTeX).
maxW <- 3.19
maxH <- 2.95

titleFix <- theme(plot.title        = element_text(hjust = 0.5, size = 11,   # shrunk in slideFig() only as far as needed for ONE line
                                                   margin = margin(0, 0, 4, 0)),
                  plot.title.position = "plot",   # centre over the whole figure: never wider than it
                  axis.text         = element_text(size = 7),
                  axis.title        = element_text(size = 8),
                  legend.text       = element_text(size = 7),
                  legend.title      = element_text(size = 8),
                  legend.key.height = unit(0.8, "lines"),     # also sets the colour-bar length
                  legend.spacing.y  = unit(4, "pt"),
                  legend.margin     = margin(0, 0, 0, 0),
                  legend.box.spacing = unit(3, "pt"),
                  plot.margin       = margin(2, 2, 2, 2))

# save p at the largest size that fits maxW x maxH with no padding around the (fixed-aspect) map
slideFig <- function(p, file, maxW, maxH, dpi = 300) {
  # largest title size (<= the size in titleFix) that keeps the title on one line within maxW
  ttl <- tryCatch(p$labels$title, error = function(e) NULL)
  if (is.character(ttl)) {
    grDevices::pdf(NULL, width = maxW, height = maxH)
    fs <- tryCatch({
      th <- ggplot2::calc_element("plot.title", ggplot2::theme_get() + p$theme)
      fam <- if (is.null(th$family)) "" else th$family
      fs <- if (is.numeric(th$size)) th$size else 14
      tw <- function(fs) grid::convertWidth(grid::grobWidth(grid::textGrob(ttl,
                                                                           gp = grid::gpar(fontsize = fs, fontfamily = fam))), "in", valueOnly = TRUE)
      while (fs > 8 && tw(fs) > maxW - 0.06) fs <- fs - 0.25
      fs
    }, error = function(e) 12)                  # 12 pt fits on one line in 3.19in
    grDevices::dev.off()
    p <- p + theme(plot.title = element_text(size = fs))
  }
  ar <- tryCatch({
    pp <- ggplot_build(p)$layout$panel_params[[1]]
    diff(pp$y.range) / diff(pp$x.range)
  }, error = function(e) NA_real_)
  if (!is.finite(ar)) {                       # aspect unknown: just use the full space
    ggsave(file, p, width = maxW, height = maxH, dpi = dpi, bg = "white")
    return(invisible(c(maxW, maxH)))
  }
  grDevices::pdf(NULL, width = maxW, height = maxH)   # measure on the same device type as the output
  g <- ggplotGrob(p)
  fixedIn <- function(u, conv) {              # total size of everything except the map panel
    keep <- grid::unitType(u) != "null"
    sum(conv(u[keep], "in", valueOnly = TRUE))
  }
  fw <- fixedIn(g$widths,  grid::convertWidth)
  fh <- fixedIn(g$heights, grid::convertHeight)
  # legends sit beside the map, so the map must be at least as tall as them. Only real legend
  # tables count: ggplot2 >= 3.5 also has empty "guide-box-left/top/bottom" placeholders (zeroGrob)
  lh <- 0
  for (x in g$grobs[grepl("guide-box", g$layout$name)]) {
    if (inherits(x, "gtable")) lh <- max(lh, tryCatch(
      grid::convertHeight(sum(x$heights), "in", valueOnly = TRUE), error = function(e) 0))
  }
  grDevices::dev.off()
  pw <- maxW - fw; ph <- pw * ar              # fill the width ...
  if (ph > maxH - fh) { ph <- maxH - fh; pw <- ph / ar }   # ... unless that is too tall
  ph <- max(ph, min(lh, maxH - fh))          # never clip the legends
  W <- fw + pw; H <- fh + ph
  # PDF (vector) for the slide: text is drawn at exactly the point sizes in titleFix, whatever the
  # PNG device does with dpi (ragg/AGG scaling, showtext, retina) -- that is what made the text tiny
  ggsave(sub("\\.png$", ".pdf", file), p, width = W, height = H, device = grDevices::pdf, bg = "white")
  if (requireNamespace("showtext", quietly = TRUE)) showtext::showtext_opts(dpi = dpi)
  ggsave(file, p, width = W, height = H, dpi = dpi, bg = "white")   # PNG copy (not used by the slide)
  invisible(c(W, H))
}

p <- plot(narFit, spatialCovs = covs, data = narFilt, extent = origextent,
          normalize = TRUE, maskRast = mask)
p <- p + labs(title = "Estimated utilization distribution and tracks") + titleFix +
  guides(x = guide_axis(check.overlap = TRUE))   # large tick labels: drop any that would collide
slideFig(p, "presentations/ISEC2027/figures/narwhal_fit.png", maxW, maxH)

if (exists("narSim")) {
  ps <- plot(narSim, spatialCovs = covs["bathy"], extent = origextent, maskRast = mask)
  ps <- ps + titleFix + guides(x = guide_axis(check.overlap = TRUE))
  slideFig(ps, "presentations/ISEC2027/figures/narwhal_sim.png", maxW, maxH)
}

writeLines(capture.output(summary(narFit)),
           "presentations/ISEC2027/demo_output/narwhal_summary.txt")
