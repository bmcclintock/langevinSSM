library(langevinSSM)
library(terra)
library(ggplot2)
library(dplyr)

model <- "underdamped"

sca <- 600
set.seed(1, kind="Mersenne-Twister", normal.kind="Inversion")
timeStep <- 0.01
samplingRate <- 1
propMissing <- 0.4
nbAnimals <- 5
obsPerAnimal <- 5000 / (1-propMissing)
covRange <- c(0.1, 0.5)
includeBarrier <- FALSE  # simulate (and fit) with a hard barrier at the coastline?

measurementError = list(smaj.sd = 1.5, smin.sd = 0.75)

sim_pars <- list(
  beta = c(4, -1, -0.2 , -0.1),
  sigma = 5,
  psi = 1
)
if(model=="underdamped") sim_pars$gamma <- 0.5

nSims <- 100
startBand <- 25     # animals start in water within this distance of the coastline (map units)
minBandMass <- 0.01 # redraw the landscape until the true UD has at least this mass within startBand of the coast
maxBandMass <- 0.5  # ... and at most this mass (excludes landscapes where animals are hemmed in by the coast)
maxTries <- 100     # give up on a simulation after this many landscapes
nearCoast <- 10   # true locations within this distance of the coastline are "near" (map units)
plotFits <- TRUE  # print the estimated tracks for each fit
outDir <- file.path("simulation/simulation_predLangevin_results", if(includeBarrier) "with_barrier" else "without_barrier")
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

# Two ways of estimating the locations at the missing times:
#   "posthoc": fit to the observed times only, then predLangevin at all times
#   "full":    fit to all times (missing locations are latent states in the fit)
# Without a barrier, both use no barrier. With a barrier (simulated with a tied, hard wall),
# each method is fitted with a tied barrier, an estimated barrier strength, and no barrier.
# All fits include the distance-to-coast covariate, so "none" only drops the physical constraint.
models <- if(includeBarrier) c("tied", "estimate", "none") else "none"
methods <- c("posthoc", "full")

# Console output, as before: one matrix per model and method (rows = simulations).
# Rows are filled only for converged fits. RMSE and coverage are for the missing (interior) locations.
covNames <- c("cov1", "cov2", "d2c", "d2coast")
truth <- c(setNames(sim_pars$beta, paste0("beta_", covNames)), sigma = sim_pars$sigma)
if(model=="underdamped") truth["gamma"] <- sim_pars$gamma

labels <- paste(rep(models, each = length(methods)), methods)
parMat <- list()
for(label in labels){
  parMat[[label]] <- matrix(NA, nSims, length(truth) + 5)
  colnames(parMat[[label]]) <- c(names(truth), "lambda", "BA", "landUD", "muRMSE", "muCov")
}

# ----------------------------------------------------------------------------------------
# Helper functions
# ----------------------------------------------------------------------------------------

# Match locations by animal and time, not by row number.
key <- function(dat){
  paste(dat$id, sprintf("%.17g", as.numeric(dat$date)), sep = ":")
}

# Signed distance to the coastline (positive in water). Missing locations give NA.
distanceToCoast <- function(x, y){
  ok <- is.finite(x) & is.finite(y)
  d <- rep(NA_real_, length(x))
  if(any(ok)){
    pts <- cbind(x[ok], y[ok])
    d[ok] <- terra::extract(coast, pts, method = "bilinear")[, 1]
  }
  d
}

# Mean of the finite values (NA if there are none).
avg <- function(x){
  if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
}

# Location error, marginal 95% coverage, and barrier crossings for the estimated track.
# Returns one row for each combination of location subset ("group") and distance to coast ("zone").
scoreTrack <- function(fit, dat){
  mu <- fitted(fit, parm = "mu")
  se <- fit$estimates$random$mu$se
  stopifnot(!anyDuplicated(key(dat)), !anyDuplicated(key(mu)), !anyDuplicated(key(se)))
  i <- match(key(dat), key(mu))
  j <- match(key(dat), key(se))
  stopifnot(!anyNA(i), !anyNA(j))
  mu <- mu[i, ]
  se <- se[j, ]

  dx <- mu$mu.x - dat$mu.x
  dy <- mu$mu.y - dat$mu.y
  stopifnot(all(is.finite(dx)), all(is.finite(dy)))
  error <- sqrt(dx^2 + dy^2)

  trueDist <- distanceToCoast(dat$mu.x, dat$mu.y)
  estDist <- distanceToCoast(mu$mu.x, mu$mu.y)
  obsDist <- distanceToCoast(dat$x, dat$y)
  near <- abs(trueDist) <= nearCoast

  # Error in the direction perpendicular to the coastline (positive = towards water).
  x <- dat$mu.x
  y <- dat$mu.y
  h <- min(terra::res(coast)) / 2
  gx <- distanceToCoast(x+h, y) - distanceToCoast(x-h, y)
  gy <- distanceToCoast(x, y+h) - distanceToCoast(x, y-h)
  norm <- sqrt(gx^2 + gy^2)
  normalError <- ifelse(is.finite(norm) & norm > 1e-8, (dx*gx + dy*gy)/norm, NA_real_)

  # Marginal 95% intervals for each coordinate (not a joint region).
  z <- qnorm(0.975)
  sx <- se$mu.x
  sy <- se$mu.y
  sx[!is.finite(sx) | sx <= 0] <- NA
  sy[!is.finite(sy) | sy <= 0] <- NA
  coveredX <- abs(dx) <= z*sx
  coveredY <- abs(dy) <= z*sy

  # Proportion on land, and depth on land given a crossing (NA if no crossings).
  penetration <- function(d){
    depth <- -d[which(d < 0)]
    c(nMapped = sum(is.finite(d)), land = avg(d < 0), meanDepth = avg(depth),
      maxDepth = if(length(depth)) max(depth) else NA_real_)
  }

  # Missing locations after the last observation of a track are extrapolated, not interpolated.
  # (subSampleData never removes the first location of a track.)
  missingFix <- is.na(dat$x) | is.na(dat$y)
  row <- seq_len(nrow(dat))
  lastObs <- ave(row, dat$id, FUN = function(i) max(i[!missingFix[i]]))
  subsets <- list(all = rep(TRUE, nrow(dat)),
                  observed = !missingFix,
                  missing = missingFix,
                  interior = missingFix & row < lastObs,
                  trailing = missingFix & row > lastObs)
  zones <- list(all = rep(TRUE, nrow(dat)), near = near & !is.na(near), far = !near & !is.na(near))

  ans <- list()
  for(group in names(subsets)){
    for(zone in names(zones)){
      k <- which(subsets[[group]] & zones[[zone]])
      if(!length(k)) next
      depths <- c(obs = penetration(obsDist[k]), truth = penetration(trueDist[k]),
                  fitted = penetration(estDist[k]))
      ans[[length(ans)+1]] <- data.frame(group, zone, n = length(k),
                                         biasX = avg(dx[k]), biasY = avg(dy[k]), normalBias = avg(normalError[k]),
                                         meanDistanceError = avg(error[k]), RMSE = sqrt(avg(error[k]^2)),
                                         meanSE_X = avg(sx[k]), meanSE_Y = avg(sy[k]),
                                         nCI_X = sum(!is.na(sx[k])), nCI_Y = sum(!is.na(sy[k])),
                                         coverageX = avg(coveredX[k]), coverageY = avg(coveredY[k]), as.list(depths))
    }
  }
  bind_rows(ans)
}

# Parameter estimates with 95% Wald intervals (log scale for positive parameters).
# An estimated lambda has no finite true value under a hard wall, so it is not scored here.
scorePars <- function(fit){
  a <- fit$estimates$natural
  stopifnot(all(names(truth) %in% rownames(a)))
  a <- a[names(truth), , drop = FALSE]
  est <- a[, "Estimate"]
  se <- a[, "Std. Error"]
  se[!is.finite(se) | se <= 0] <- NA
  z <- qnorm(0.975)
  lo <- est - z*se
  hi <- est + z*se
  pos <- !startsWith(names(truth), "beta_")
  lo[pos] <- est[pos] * exp(-z*se[pos]/est[pos])
  hi[pos] <- est[pos] * exp( z*se[pos]/est[pos])
  covered <- lo <= truth & truth <= hi
  covered[!is.finite(lo) | !is.finite(hi)] <- NA
  data.frame(parameter = names(truth), truth = unname(truth), estimate = est, se, lo, hi,
             covered, estError = est - truth, row.names = NULL)
}

# ----------------------------------------------------------------------------------------
# Simulations
# ----------------------------------------------------------------------------------------

fits <- list()
tracks <- list()
parameters <- list()

for(isim in 1:nSims){
  cat("\n============================================\n")
  cat("Simulation", isim, "\n")
  cat("============================================\n")
  set.seed(isim)

  # Contact with the coastline is ensured by the design, not by rejecting simulated tracks:
  #   1. Landscapes are redrawn until the true UD puts between minBandMass and maxBandMass in the band of
  #      water within startBand of the coast. This uses only the covariates and true parameters, which the likelihood
  #      conditions on, so it does not bias the estimators.
  #   2. Animals start in that band, at locations drawn from the true UD restricted to it. The likelihood
  #      also conditions on the first location of each track (only the initial velocity has a prior).
  # The simulated tracks are then kept whether or not they reach land.
  nTries <- 0
  bandMass <- 0
  while((bandMass < minBandMass || bandMass > maxBandMass) && nTries < maxTries){
    nTries <- nTries + 1

    cov1 <- simCov(sca = sca, irange = runif(1, covRange[1], covRange[2]), sigma2 = 0.1, kappa = 0.5)
    cov2 <- simCov(sca = sca, irange = runif(1, covRange[1], covRange[2]), sigma2 = 0.1, kappa = 0.5)
    coords <- terra::crds(cov1)

    # simulate complex coastline and islands
    r <- terra::rast(nrows = 1200, ncols = 1200, ext = ext(cov1))
    terra::values(r) <- runif(terra::ncell(r))
    w_size <- sample(seq(11, 21, by = 2), 1)
    w <- matrix(1, nrow = w_size, ncol = w_size)
    noise <- r
    for (i in 1:4) {
      noise <- terra::focal(noise, w = w, fun = mean, na.policy = "omit", expand=TRUE)
    }
    n_min <- terra::global(noise, "min", na.rm = TRUE)[[1]]
    n_max <- terra::global(noise, "max", na.rm = TRUE)[[1]]
    noise <- (noise - n_min) / (n_max - n_min)
    x_coords <- terra::init(noise, "x")
    base_width <- runif(1, 0.10, 0.25)
    wiggle_amp <- runif(1, 0.15, 0.35)
    x_min <- terra::xmin(r)
    x_range <- terra::xmax(r) - x_min
    mainland <- x_coords < (x_min + x_range * base_width + noise * x_range * wiggle_amp)
    isl_thresh <- runif(1, 0.65, 0.85)
    islands <- noise > isl_thresh
    land_mask <- mainland | islands
    water_mask <- terra::ifel(land_mask, 0, 1)
    names(water_mask) <- "coast_barrier"

    dist2 <- ((coords[, "x"])^2 + coords[, "y"]^2) / sca
    d2c <- terra::setValues(cov1, dist2)
    names(d2c) <- "d2c"

    # Signed distance to the coastline (positive in water): a habitat covariate (divided by 100)
    # in both experiments, and the barrier only if includeBarrier = TRUE.
    coast <- suppressMessages(prepBarrier(water_mask))
    if(includeBarrier){
      barrier <- coast
    } else {
      barrier <- NULL
    }

    covs <- list(cov1 = cov1, cov2 = cov2, d2c = d2c, d2coast = coast/100)
    names(covs$d2coast) <- "d2coast"

    # True UD: the equilibrium distribution (with a hard wall if includeBarrier = TRUE).
    trueUD <- getUD(covs, beta = sim_pars$beta, barrier = barrier,
                    lambda = if(includeBarrier) "tied" else NULL, log = FALSE, plot = FALSE)[["UD"]]

    # True UD mass in the band of water near the coast.
    ud <- terra::values(trueUD, mat = FALSE)
    d <- terra::values(coast, mat = FALSE)
    band <- which(is.finite(ud) & is.finite(d) & d > 0 & d <= startBand)
    bandMass <- sum(ud[band]) / sum(ud, na.rm = TRUE)
    message("  landscape ", nTries, ": true UD mass within ", startBand, " of the coast = ", round(bandMass, 4))
  }

  simError <- tryCatch({
    if(bandMass < minBandMass || bandMass > maxBandMass) stop("no suitable landscape after ", nTries, " attempts")

    # Starting locations: cells in the band, drawn in proportion to the true UD.
    cells <- band[sample.int(length(band), nbAnimals, replace = TRUE, prob = ud[band])]
    initialPosition <- lapply(cells, function(i) as.numeric(terra::xyFromCell(trueUD, i)))

    # No rejection: these data are kept whether or not any locations are on land.
    sim_data <- suppressMessages(simLangevin(
      model = model,
      par = sim_pars,
      spatialCovs = covs,
      nbAnimals = nbAnimals,
      obsPerAnimal = obsPerAnimal,
      initialPosition = initialPosition,
      barrier = barrier,
      lambda = "tied",
      timeStep = timeStep,
      measurementError = measurementError,
      subSample = list(samplingRate = samplingRate, propMissing = propMissing)
    ))

    # Observed times only, for the "posthoc" method (as in the original script).
    missDat <- sim_data %>% filter(!is.na(x))
    missDat$eor <- missDat$eor * 180 / pi
    class(missDat) <- "data.frame"
    missDat <- suppressWarnings(formatData(missDat))
    stopifnot(all(key(missDat) %in% key(sim_data)))
    NULL
  }, error = function(e) conditionMessage(e))
  if(!is.null(simError)) message("Simulation failed: ", simError)

  for(wall in models){
    for(method in methods){
      label <- paste(wall, method)
      id <- data.frame(sim = isim, wall, method)
      result <- data.frame(id, landscapes = nTries, bandMass = bandMass, obsOnLand = NA_real_, convergence = NA_integer_, predConvergence = NA_integer_,
                           checkOK = NA, issues = "", lambdaReport = NA_real_, lambdaRef = NA_real_,
                           BA = NA_real_, landUD = NA_real_, scored = FALSE, error = "")

      problem <- tryCatch({
        if(!is.null(simError)) stop(simError)
        result$obsOnLand <- mean(distanceToCoast(sim_data$x, sim_data$y) < 0, na.rm = TRUE)
        fitBarrier <- if(wall == "none") NULL else barrier
        lambda <- if(wall == "estimate") "estimate" else "tied"
        dat <- if(method == "posthoc") missDat else sim_data

        fit <- suppressMessages(fitLangevin(
          data = dat,
          model = model,
          spatialCovs = covs,
          barrier = fitBarrier,
          lambda = lambda,
          silent = TRUE
        ))
        result$convergence <- fit$convergence
        if(fit$convergence != 0) message(label, ": did not converge (convergence = ", fit$convergence, ")")

        # lambda_report is the finite lambda at the median time step (conditions$lambda is Inf when tied).
        if(wall != "none"){
          stopifnot(identical(fit$conditions$lambda_mode, wall))
          result$lambdaReport <- fit$conditions$lambda_report
          result$lambdaRef <- attr(sim_data, "lambda_tied")
        }

        check <- tryCatch(suppressMessages(checkFit(fit, dat, covs, verbose = FALSE)), error = function(e) e)
        if(inherits(check, "error")){
          result$issues <- conditionMessage(check)
        } else {
          result$checkOK <- check$ok
          result$issues <- paste(check$issues, collapse = "; ")
        }

        pars <- scorePars(fit)
        parameters[[length(parameters)+1]] <- data.frame(id, pars)

        # getUD also returns SE and CV layers when parameter SEs are available; keep the UD layer.
        estUD <- suppressMessages(getUD(covs, fit = fit, log = FALSE, plot = FALSE))
        estUD <- estUD[["UD"]]
        result$BA <- rasterOverlap(estUD, trueUD)
        p <- terra::values(estUD, mat = FALSE)
        land <- terra::values(water_mask, mat = FALSE) == 0
        stopifnot(length(p) == length(land), sum(p, na.rm = TRUE) > 0)
        result$landUD <- sum(p[land], na.rm = TRUE) / sum(p, na.rm = TRUE)

        # Post-hoc prediction at all times (inherits the barrier and lambda rule of the fit).
        trackFit <- fit
        if(method == "posthoc"){
          trackFit <- suppressMessages(predLangevin(fit, data = sim_data, spatialCovs = covs, silent = TRUE))
          result$predConvergence <- trackFit$convergence
          if(trackFit$convergence != 0) stop("predLangevin did not converge")
        }

        trackScore <- scoreTrack(trackFit, sim_data)
        tracks[[length(tracks)+1]] <- data.frame(id, trackScore)
        result$scored <- TRUE

        if(fit$convergence == 0){
          interior <- trackScore[trackScore$group == "interior" & trackScore$zone == "all", ]
          parMat[[label]][isim, names(truth)] <- pars$estimate
          parMat[[label]][isim, "lambda"] <- result$lambdaReport
          parMat[[label]][isim, "BA"] <- result$BA
          parMat[[label]][isim, "landUD"] <- result$landUD
          if(nrow(interior)){
            parMat[[label]][isim, "muRMSE"] <- interior$RMSE
            parMat[[label]][isim, "muCov"] <- mean(c(interior$coverageX, interior$coverageY))
          }
        }

        if(plotFits){
          if(includeBarrier) maskRast <- water_mask else maskRast <- NULL
          print(plot(trackFit, data = sim_data, spatialCovs = covs, maskRast = maskRast, log = TRUE) +
                  labs(title = paste0(label, " Sim ", isim)))
        }
        NULL
      }, error = function(e) conditionMessage(e))

      if(!is.null(problem)){
        result$error <- problem
        message(label, ": ", problem)
      }
      fits[[length(fits)+1]] <- result
    }
  }

  for(label in labels){
    message(" ", label, " ")
    print(paste0("            ",paste0(colnames(parMat[[label]]),collapse="    ")))
    print(paste0("current ",paste0(round(parMat[[label]][isim,],6),collapse=" ")))
    print(paste0("overall ", paste0(round(apply(parMat[[label]][1:isim,,drop=FALSE], 2, mean, na.rm=TRUE), 6), collapse=" ")))
  }

  # Save after every simulation, so results are kept if the run is interrupted.
  write.csv(bind_rows(fits), file.path(outDir, "fits.csv"), row.names = FALSE)
  if(length(parameters)) write.csv(bind_rows(parameters), file.path(outDir, "parameters.csv"), row.names = FALSE)
  if(length(tracks)) write.csv(bind_rows(tracks), file.path(outDir, "tracks.csv"), row.names = FALSE)
}

# ----------------------------------------------------------------------------------------
# Summaries (fits.csv keeps every attempt, including failures; summaries use converged fits)
# ----------------------------------------------------------------------------------------

fitResults <- bind_rows(fits)
performance <- fitResults %>%
  group_by(wall, method) %>%
  summarise(attempts = n(),
            converged = sum(convergence == 0, na.rm = TRUE),
            passedCheck = sum(checkOK & convergence == 0, na.rm = TRUE),
            scored = sum(scored & convergence == 0, na.rm = TRUE),
            meanBA = avg(BA[which(convergence == 0)]),
            meanLandUD = avg(landUD[which(convergence == 0)]),
            .groups = "drop")
print(as.data.frame(performance))
write.csv(performance, file.path(outDir, "performance.csv"), row.names = FALSE)

keys <- c("sim", "wall", "method")
if(length(parameters)){
  parResults <- left_join(bind_rows(parameters), fitResults, by = keys)
  parSummary <- parResults %>%
    filter(convergence == 0, is.finite(estimate)) %>%
    group_by(wall, method, parameter) %>%
    summarise(nFits = n(), truth = first(truth), bias = avg(estError), RMSE = sqrt(avg(estError^2)),
              empiricalSD = sd(estimate), meanSE = avg(se), nCI = sum(!is.na(covered)),
              coverage = avg(covered), .groups = "drop")
  print(as.data.frame(parSummary))
  write.csv(parSummary, file.path(outDir, "parameter_summary.csv"), row.names = FALSE)
}

# Each simulation gets equal weight (averages of per-simulation values).
if(length(tracks)){
  trackResults <- left_join(bind_rows(tracks), fitResults, by = keys)
  trackSummary <- trackResults %>%
    filter(convergence == 0, scored) %>%
    group_by(wall, method, group, zone) %>%
    summarise(nFits = n(), locations = sum(n), across(biasX:fitted.maxDepth, avg), .groups = "drop")
  write.csv(trackSummary, file.path(outDir, "track_summary.csv"), row.names = FALSE)
}
