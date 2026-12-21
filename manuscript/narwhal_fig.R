# Figure 4 (narwhal_fit.png) for the manuscript: thinner tracks, saved at print size.
# Run after narwhal.R (needs narFit, covs, narFilt, origextent, mask).
library(langevinSSM)
library(ggplot2)

# Printed size: 0.7\textwidth with 3 cm margins on letter paper = 0.7 * 6.14 in = 4.3 in.
# Saving at this size means the line widths and point sizes below are the printed sizes.
figW <- 4.3

p <- plot(narFit, spatialCovs = covs, data = narFilt, extent = origextent,
          normalize = TRUE, maskRast = mask)

# Replace the package's track layers (linewidth 0.5, points size 1) with thinner ones.
# The track data are taken from the existing layers, so nothing needs to be recomputed.
isTrack <- vapply(p$layers, function(l) inherits(l$geom, c("GeomPath", "GeomPoint")), logical(1))
trk <- p$layers[[which(isTrack)[1]]]$data
p$layers <- p$layers[!isTrack]

obs <- trk[trk$type == "Observed", ]
est <- trk[trk$type == "Estimated", ]

p <- p +
  geom_path(data = obs, aes(x = x, y = y, colour = type, linetype = type, group = id),
            linewidth = 0.15, alpha = 0.6, na.rm = TRUE) +
  geom_point(data = obs, aes(x = x, y = y, colour = type, shape = type),
             size = 0.25, stroke = 0, alpha = 0.6, na.rm = TRUE) +
  geom_path(data = est, aes(x = x, y = y, colour = type, linetype = type, group = id),
            linewidth = 0.2, alpha = 0.9, na.rm = TRUE, lineend = "round", linejoin = "round") +
  scale_colour_manual(name = "Tracks", values = c(Observed = "grey70", Estimated = "#E69F00"),
                      breaks = c("Observed", "Estimated")) +
  scale_linetype_manual(name = "Tracks", values = c(Observed = "dashed", Estimated = "solid"),
                        breaks = c("Observed", "Estimated")) +
  scale_shape_manual(name = "Tracks", values = c(Observed = 16, Estimated = 16),
                     breaks = c("Observed", "Estimated")) +
  labs(title = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 0.5, size = 1, alpha = 1,
                                                              shape = c(16, NA))),
         linetype = guide_legend(order = 1), shape = "none",
         x = guide_axis(check.overlap = TRUE)) +
  theme(axis.text = element_text(size = 7), axis.title = element_text(size = 8),
        legend.text = element_text(size = 7), legend.title = element_text(size = 8),
        plot.margin = margin(2, 2, 2, 2))

# same shape as the current figure without its title (897 x 825 px)
figH <- figW * 825 / 897

ggsave("manuscript/narwhal_fit.png", p, width = figW, height = figH, dpi = 600, bg = "white",
       device = ragg::agg_png)
