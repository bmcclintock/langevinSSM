# Run AFTER narwhal.R (objects fits, narHier and popUD in the workspace).
# Writes, for the slide "Demo 2: hierarchical population-level inference":
#   figures/narwhal_hier.png      individual estimates of beta_bathy, sigma and gamma
#                                 (Stage I: open grey; hierLangevin shrunk: filled) with 95% CIs,
#                                 the population mean (line) and the population 95% range (band)
#   figures/narwhal_popUD.png     population-level UD from getUD(fit = narHier)
#   demo_output/narwhal_hier.txt  population means and between-individual SDs (working scale)
# Both figures are drawn at the size shown on the slide (side by side), so the font sizes are what
# the audience sees: narwhal_hier.png 3.9 x 2.45 in, narwhal_popUD.png 2.2 x 2.45 in.
library(ggplot2)
outDir <- "presentations/ISEC2027"          # same convention as the other precompute scripts
dir.create(file.path(outDir, "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outDir, "demo_output"), showWarnings = FALSE, recursive = TRUE)

pars   <- c(beta_bathy = "beta_bathy", sigma = "log_sigma", gamma = "log_gamma")   # name: working-scale name
labs_p <- c(beta_bathy = "beta[bathy]", sigma = "sigma~(speed)", gamma = "gamma~(autocorrelation)")
work   <- narHier$estimates$working
z      <- qnorm(0.975)

ind <- pop <- NULL
for (p in names(pars)) {
  wname <- pars[[p]]
  logp  <- p != "beta_bathy"                                     # sigma, gamma: log scale
  back  <- if (logp) exp else identity

  # hierLangevin (shrunk) individual estimates, natural scale; SE -> CI on the working scale
  r  <- narHier$estimates$random[[p]]
  ids <- as.character(r$est[[1]])
  e  <- r$est$est
  se <- r$se$se
  lo <- if (logp) e * exp(-z * se / e) else e - z * se            # delta method: se(log x) = se(x)/x
  hi <- if (logp) e * exp( z * se / e) else e + z * se
  ind <- rbind(ind, data.frame(par = p, id = ids, est = e, lo = lo, hi = hi, type = "hierLangevin"))

  # Stage I (separate) estimates; sigma is on the coordinates / scaleFactor scale in each fit
  for (a in ids) {
    w  <- fits[[a]]$estimates$working
    sf <- if (p == "sigma" && !is.null(fits[[a]]$conditions$scaleFactor)) log(fits[[a]]$conditions$scaleFactor) else 0
    m  <- w[wname, "Estimate"] + sf
    s  <- w[wname, "Std. Error"]
    ind <- rbind(ind, data.frame(par = p, id = a, est = back(m), lo = back(m - z * s), hi = back(m + z * s),
                                 type = "Stage I"))
  }

  mu <- work[paste0("mu_", wname), "Estimate"]
  sd <- work[paste0("sd_", wname), "Estimate"]
  pop <- rbind(pop, data.frame(par = p, mu = back(mu), lo = back(mu - z * sd), hi = back(mu + z * sd)))
}
ind$par <- factor(ind$par, names(pars), labs_p)
pop$par <- factor(pop$par, names(pars), labs_p)
ind$id  <- factor(ind$id, rev(sort(unique(ind$id))))
dodge   <- position_dodge(width = 0.55)

g <- ggplot(ind, aes(x = est, y = id)) +
  geom_rect(data = pop, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = "steelblue", alpha = 0.18) +
  geom_vline(data = pop, aes(xintercept = mu), colour = "steelblue4", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = type), height = 0, linewidth = 0.5, position = dodge) +
  geom_point(aes(colour = type, shape = type), size = 1.6, position = dodge) +
  scale_colour_manual(values = c("Stage I" = "grey55", "hierLangevin" = "black"), name = NULL) +
  scale_shape_manual(values = c("Stage I" = 1, "hierLangevin" = 16), name = NULL) +
  facet_wrap(~ par, scales = "free_x", labeller = label_parsed) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-6, 0, 0, 0), legend.text = element_text(size = 9),
        strip.text = element_text(size = 9, face = "bold"), axis.text.y = element_text(size = 7),
        axis.text.x = element_text(size = 7), panel.spacing.x = unit(0.6, "lines"),
        plot.margin = margin(2, 4, 2, 2),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank()) +
  scale_x_continuous(n.breaks = 3)
ggsave(file.path(outDir, "figures/narwhal_hier.png"), g, width = 3.9, height = 2.45, dpi = 300)

# Population-level UD (popUD <- getUD(spatialCovs = covs, fit = narHier, nSims = 1000,
#                                     maskRast = mask, extent = origextent) in narwhal.R).
# Same colour scale and legend as plot(narFit, ...) on "Demo 2: pooled fit"; UTM axis labels dropped.
udLayer <- if ("log_UD" %in% names(popUD)) popUD[["log_UD"]] else popUD[[1]]
gUD <- langevinSSM::plotRaster(udLayer, legend.title = expression(log(pi(x)))) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text = element_blank(), panel.grid = element_blank(),
        legend.position = "right", legend.key.width = unit(0.25, "cm"),
        legend.key.height = unit(0.55, "cm"), legend.title = element_text(size = 8),
        legend.text = element_text(size = 7), plot.margin = margin(2, 2, 2, 2))
ggsave(file.path(outDir, "figures/narwhal_popUD.png"), gUD, width = 2.2, height = 2.45, dpi = 300)

# Population means and between-individual SDs (working scale) for the slide's text box
keep <- c(paste0("mu_", c("beta_bathy", "log_sigma", "log_gamma")), paste0("sd_", c("beta_bathy", "log_sigma", "log_gamma")))
out  <- work[intersect(keep, rownames(work)), , drop = FALSE]
writeLines(capture.output(print(round(as.matrix(out), 3))), file.path(outDir, "demo_output/narwhal_hier.txt"))
