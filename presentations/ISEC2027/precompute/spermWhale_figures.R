# Run from ~/presentations (the folder containing langevinSSM_ISEC2027.Rnw): setwd("~/presentations")
# Run AFTER spermWhale.R (objects mod_t, data_prep, cov_list_s, cov_list in the workspace),
# from the ISEC2027 folder (setwd to the folder containing langevinSSM_ISEC2027.Rnw).
# Creates the two figures used on the "Demo 1: UD and relative selection" slide,
# plus the text outputs used on the Demo 1 slides.
library(langevinSSM)
library(ggplot2)
dir.create("presentations/ISEC2027/figures", showWarnings = FALSE)
dir.create("presentations/ISEC2027/demo_output", showWarnings = FALSE)

# fitted UD with estimated paths
p <- plot(mod_t, data = data_prep, spatialCovs = cov_list_s, log = FALSE)
ggsave("presentations/ISEC2027/figures/spermWhale_UD.png", p, width = 5, height = 4.2, dpi = 200)

# relative selection for depth (back-transformed to original units)
png("presentations/ISEC2027/figures/spermWhale_relSel.png", width = 5, height = 4.2, units = "in", res = 200)
relSel <- relativeSelection(mod_t, spatialCovs = cov_list_s, cov = "bathy",
                            orig_spatialCovs = cov_list)
dev.off()

writeLines(capture.output(summary(mod_t)), "presentations/ISEC2027/demo_output/spermWhale_summary.txt")
writeLines(capture.output(print(mod_t$check)), "presentations/ISEC2027/demo_output/spermWhale_check.txt")
