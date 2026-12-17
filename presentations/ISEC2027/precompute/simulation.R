library(langevinSSM)
library(ggplot2)
library(terra)
library(patchwork)

# Simulate an underdamped Langevin diffusion path

par <- list(beta = c(-4, 6, 5, -0.1), # habitat selection coefficients
            sigma = 5, # diffusion (or speed) parameter
            gamma = 0.5) # autocorrelation parameter

# calculate the true utiliziation distribution
## exampleCovs is a list of four spatial covariates (e.g., habitat features) that loads with the package
trueUD <- getUD(spatialCovs = exampleCovs, beta = par$beta)

# Simulate an underdamped Langevin diffusion path with measurement error
measurementError <- list(smaj.sd = 1.5,      # sd of semi-major axis of error ellipse
                         smin.sd = 0.75,     # sd of semi-minor axis of error ellipse
                         eor.lim = c(0,180)) # range of ellipse orientation (in degrees from north)

nbAnimals    <- 5     # number of simulated tracks
obsPerAnimal <- 5000  # observations per track

set.seed(123, kind="Mersenne-Twister", normal.kind="Inversion")
exampleDat <- simLangevin(model = "underdamped",
                          par = par,
                          obs_dist = "t",
                          spatialCovs = exampleCovs,
                          nbAnimals = nbAnimals,
                          obsPerAnimal = obsPerAnimal,
                          measurementError = measurementError)

head(exampleDat)

# Fit the underdamped Langevin diffusion model
fit_under <- fitLangevin(model = "underdamped",
                         data = exampleDat,
                         spatialCovs = exampleCovs,
                         par = list(beta = rep(0,length(exampleCovs)),
                                    sigma = 5,
                                    gamma = 0.5))

fit_under

UD <- getUD(spatialCovs = exampleCovs,
            fit = fit_under,
            nSims = 1000, # Monte Carlo simulation
            show_progress = FALSE)

# plot the estimated (log) UD with the observed and estimated locations
png("presentations/ISEC2027/figures/sim.png")
plot(fit_under, spatialCovs = exampleCovs, data = exampleDat)
dev.off()

BA <- rasterOverlap(exp(UD), exp(trueUD))  # Bhattacharyya affinity
BA

# save the numbers shown on slide 7 (read by langevinSSM_ISEC2027.Rnw when knitting)
w <- fit_under$estimates$working
simResults <- list(nbAnimals    = nbAnimals,
                   obsPerAnimal = obsPerAnimal,
                   beta_true    = par$beta,
                   beta_hat     = w[grep("^beta", rownames(w)), "Estimate"],
                   beta_se      = w[grep("^beta", rownames(w)), "Std. Error"],
                   BA           = BA)
dir.create("presentations/ISEC2027/demo_output", showWarnings = FALSE, recursive = TRUE)
saveRDS(simResults, "presentations/ISEC2027/demo_output/simulation_results.rds")
