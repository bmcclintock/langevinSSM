# --- habitat formula and the forms of 'spatialCovs' ---

make_f_covs <- function() {
  r <- terra::rast(nrows = 60, ncols = 60, ext = c(-3000, 3000, -3000, 3000))
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- ifelse(xy[, 1] >= -2000, 1, 0)                       # land west of x = -2000
  bar <- suppressMessages(prepBarrier(r))
  a <- r; terra::values(a) <- xy[, 2] / 1000; names(a) <- "a"
  b <- r; terra::values(b) <- exp(xy[, 1] / 3000); names(b) <- "b"
  list(a = a, b = b, sdf = bar)   # sdf: the barrier (given with 'barrier', not in 'spatialCovs')
}

make_f_data <- function(covs, n = 40, seed = 1) {
  set.seed(seed)
  suppressMessages(simLangevin(model = "underdamped", spatialCovs = covs[c("a", "b")], barrier = covs$sdf, formula = ~ a + a^2,
                               par = list(beta = c(0.5, -0.3), sigma = 30, gamma = 0.5), timeStep = 1,
                               obsPerAnimal = n, nbAnimals = 2,
                               measurementError = list(smaj.sd = 30, smin.sd = 10, eor.lim = c(0, 180)),
                               initialPosition = list(c(0, 0), c(500, 0))))
}

test_that("spatialCovs must be a named list of SpatRaster objects (a multi-layer element is a dynamic covariate)", {
  covs <- make_f_covs()
  hab <- covs[c("a", "b")]
  expect_identical(langevinSSM:::.as_cov_list(hab), hab)
  d <- c(covs$a, covs$a * 2); terra::time(d) <- c(0, 10)
  expect_identical(terra::nlyr(langevinSSM:::.as_cov_list(list(a = d, b = covs$b))$a), 2)
  expect_error(langevinSSM:::.as_cov_list(c(covs$a, covs$b)), "not a single SpatRaster")
  expect_error(langevinSSM:::.as_cov_list(list(covs$a, b = covs$b)), "must be named")
  expect_error(langevinSSM:::.as_cov_list(list(a = covs$a, a = covs$b)), "Duplicated")
  expect_error(langevinSSM:::.as_cov_list(list(a = covs$a, b = 1)), "named list of SpatRaster")
})

test_that("formula terms: functions, powers and interactions; barrier() is not a term", {
  covs <- make_f_covs()[c("a", "b")]
  mc <- langevinSSM:::.model_covs(covs, ~ a + a^2 + log(b) + a:b)
  expect_identical(names(mc), c("a", "a^2", "log(b)", "a:b"))
  expect_equal(terra::values(mc[["a^2"]]), terra::values(covs$a)^2, ignore_attr = TRUE)
  expect_equal(terra::values(mc[["log(b)"]]), log(terra::values(covs$b)), ignore_attr = TRUE)
  expect_equal(terra::values(mc[["a:b"]]), terra::values(covs$a) * terra::values(covs$b), ignore_attr = TRUE)
  # I() and a power of a single term are the same; (a + b)^2 keeps its usual meaning
  expect_equal(terra::values(langevinSSM:::.model_covs(covs, ~ I(a^2))[[1]]), terra::values(mc[["a^2"]]), ignore_attr = TRUE)
  expect_identical(names(langevinSSM:::.model_covs(covs, ~ (a + b)^2)), c("a", "b", "a:b"))
  # poly() gives one term per column
  expect_length(langevinSSM:::.model_covs(covs, ~ poly(a, 2)), 2)
  # '.': all layers
  expect_identical(names(langevinSSM:::.model_covs(covs, ~ .)), c("a", "b"))
  # no formula: all layers as they are
  expect_identical(langevinSSM:::.model_covs(covs), covs)
  expect_error(langevinSSM:::.model_covs(covs, ~ a + barrier(sdf)), "'barrier' argument")
  expect_error(suppressWarnings(langevinSSM:::.model_covs(covs, ~ log(a))), "not finite")
  expect_error(langevinSSM:::.model_covs(covs, ~ a + zz), "zz")
})

test_that("dynamic covariates in formula terms keep their time layers", {
  covs <- make_f_covs()
  d <- c(covs$a, covs$a * 2); names(d) <- c("a", "a"); terra::time(d) <- c(0, 10)
  mc <- langevinSSM:::.model_covs(list(a = d, b = covs$b), ~ a + a:b)
  expect_equal(terra::nlyr(mc[["a:b"]]), 2)
  expect_equal(terra::time(mc[["a:b"]]), c(0, 10))
  expect_equal(terra::values(mc[["a:b"]][[2]]), 2 * terra::values(covs$a) * terra::values(covs$b), ignore_attr = TRUE)
})

test_that("fitLangevin with a formula matches the fit to precomputed covariates", {
  covs <- make_f_covs(); dat <- make_f_data(covs)
  sdf <- covs$sdf
  raw <- covs[c("a", "b")]
  expect_identical(deparse(attr(dat, "formula")), "~a + a^2")
  expect_null(attr(dat, "barrier", exact = TRUE))                          # the barrier is not stored in the data
  a2 <- covs$a^2; names(a2) <- "a2"
  pre <- list(a = covs$a, a2 = a2)
  par <- list(beta = c(0.5, -0.3), sigma = 30, gamma = 0.5)
  ff <- suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = raw, barrier = sdf,
                                                      formula = ~ a + a^2, par = par,
                                                      scaleFactor = 100, lambda = 0.01)))
  fp <- suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = pre, barrier = sdf,
                                                      formula = ~ a + a2, par = par,
                                                      scaleFactor = 100, lambda = 0.01)))
  expect_equal(ff$objective, fp$objective, tolerance = 1e-8)
  expect_equal(unname(ff$par), unname(fp$par), tolerance = 1e-6)
  expect_true(all(c("beta_a", "beta_a^2") %in% rownames(ff$estimates$natural)))
  expect_true(isTRUE(ff$conditions$barrier))
  expect_identical(deparse(ff$conditions$formula), "~a + a^2")
  expect_output(print(ff), "Habitat formula")
  # without 'barrier' the model has no barrier, even for data simulated with one
  fd <- suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = raw, formula = ~ a + a^2, par = par,
                                                      scaleFactor = 100, calcSE = FALSE)))
  expect_null(fd$conditions$barrier)
  expect_null(fd$barrier)
  expect_null(fd$conditions$lambda)

  # downstream functions take the habitat covariates only, and the formula and barrier of the fit
  ud_f <- suppressMessages(getUD(raw, fit = ff, plot = FALSE))
  ud_p <- suppressMessages(getUD(pre, fit = fp, plot = FALSE))
  expect_equal(terra::values(ud_f), terra::values(ud_p), tolerance = 1e-6, ignore_attr = TRUE)
  ud_b <- suppressMessages(getUD(raw, beta = getPar(ff)$beta, formula = ~ a + a^2, barrier = sdf,
                                 lambda = ff$conditions$lambda, plot = FALSE))
  expect_equal(terra::values(ud_b[[1]]), terra::values(ud_f[[1]]), tolerance = 1e-8, ignore_attr = TRUE)
  expect_error(getUD(raw, fit = ff, formula = ~ a, plot = FALSE), "taken from 'fit'")
  expect_error(getUD(raw, fit = ff, barrier = sdf, plot = FALSE), "taken from 'fit'")

  obj <- langevinSSM:::.make_obj(ff, dat, raw)
  expect_equal(as.numeric(obj$fn(ff$par)), ff$objective, tolerance = 1e-6)
  pr <- suppressWarnings(suppressMessages(predLangevin(ff, dat, raw)))
  expect_equal(pr$estimates$random$mu$est$mu.x, ff$estimates$random$mu$est$mu.x, tolerance = 1e-4)
  sim <- suppressMessages(simLangevin(ff, data = dat, spatialCovs = raw, timeStep = 1))
  expect_identical(attr(sim, "formula"), ff$conditions$formula)
  expect_null(attr(sim, "barrier", exact = TRUE))
  rf <- langevinSSM:::.refit(ff, dat, raw, getPar(ff))
  expect_equal(rf$objective, ff$objective, tolerance = 1e-6)
  expect_error(suppressWarnings(checkFit(ff, dat, raw, verbose = FALSE)), NA)
  m <- terra::rast(covs$a); terra::values(m) <- as.numeric(terra::xyFromCell(m, seq_len(terra::ncell(m)))[, 2] > 0)
  expect_error(regionProb(ff, raw, m), NA)
  expect_s3_class(plot(ff, spatialCovs = raw), "ggplot")
  # plot.simLangevin: the barrier is given with 'barrier' (lambda and onset are those of the simulation)
  ex <- c(-3000, 3000, -3000, 3000)                                           # includes the restricted side
  pb <- plot(dat, spatialCovs = raw, beta = c(0.5, -0.3), barrier = sdf, extent = ex)
  p0 <- plot(dat, spatialCovs = raw, beta = c(0.5, -0.3), extent = ex)
  expect_s3_class(pb, "ggplot")
  expect_false(isTRUE(all.equal(ggplot2::ggplot_build(pb)$data, ggplot2::ggplot_build(p0)$data)))   # the barrier changes the UD
  expect_error(plot(dat, spatialCovs = raw, beta = c(0.5, -0.3), barrier = covs$a), "prepBarrier")
})

test_that("simLangevin with a formula matches simulation from precomputed covariates", {
  covs <- make_f_covs()
  a2 <- covs$a^2; names(a2) <- "a2"
  s1 <- make_f_data(covs, n = 20, seed = 3)
  set.seed(3)
  s2 <- suppressMessages(simLangevin(model = "underdamped", spatialCovs = list(a = covs$a, a2 = a2), barrier = covs$sdf,
                                     par = list(beta = c(0.5, -0.3), sigma = 30, gamma = 0.5), timeStep = 1,
                                     obsPerAnimal = 20, nbAnimals = 2,
                                     measurementError = list(smaj.sd = 30, smin.sd = 10, eor.lim = c(0, 180)),
                                     initialPosition = list(c(0, 0), c(500, 0))))
  expect_equal(s1$mu.x, s2$mu.x)
  expect_equal(s1$y, s2$y)
})

test_that("'barrier' is the prepBarrier() raster on the grid of the covariates", {
  covs <- make_f_covs(); raw <- covs[c("a", "b")]
  par <- list(beta = 0.5, sigma = 30, gamma = 0.5)
  sim <- function(...) simLangevin(model = "underdamped", spatialCovs = raw["a"], par = par, timeStep = 1,
                                   obsPerAnimal = 5, initialPosition = list(c(0, 0)), ...)
  expect_error(sim(barrier = "sdf"), "not the name of a layer")
  expect_error(sim(barrier = covs$a), "prepBarrier")                     # not a prepBarrier() raster
  other <- terra::rast(nrows = 30, ncols = 30, ext = c(-3000, 3000, -3000, 3000)); terra::values(other) <- 1
  terra::values(other)[1:100] <- 0
  expect_error(sim(barrier = suppressMessages(prepBarrier(other))), "grid of 'spatialCovs'")
  expect_error(getUD(raw["a"], beta = 0.5, barrier = "sdf", lambda = 0.01, plot = FALSE), "not the name of a layer")
  expect_error(suppressMessages(simLangevin(model = "underdamped", spatialCovs = raw["a"], formula = ~ a + barrier(sdf),
                                            par = par, timeStep = 1, obsPerAnimal = 5, initialPosition = list(c(0, 0)))),
               "'barrier' argument")
})

test_that("the barrier is stored in the fit and survives saveRDS()", {
  covs <- make_f_covs(); dat <- make_f_data(covs, n = 20)
  raw <- covs[c("a", "b")]
  ff <- suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = raw, barrier = covs$sdf, formula = ~ a + a^2,
                                                      par = list(beta = c(0.5, -0.3), sigma = 30, gamma = 0.5),
                                                      scaleFactor = 100, lambda = 0.01, calcSE = FALSE)))
  f <- tempfile(fileext = ".rds"); saveRDS(ff, f); f2 <- readRDS(f); unlink(f)
  b <- langevinSSM:::.fit_barrier(f2)
  expect_true(isTRUE(attr(b, "barLangevin")))
  expect_equal(terra::values(b), terra::values(covs$sdf), ignore_attr = TRUE)
  expect_equal(f2$signatures$barrier, langevinSSM:::.barrier_signature(covs$sdf))
  rf <- langevinSSM:::.refit(f2, dat, raw, getPar(f2))
  expect_equal(rf$objective, ff$objective, tolerance = 1e-6)
  # a fit without the stored barrier (earlier versions) asks for a refit
  old <- ff; old$barrier <- NULL
  expect_error(langevinSSM:::.fit_barrier(old), "refit")
})
