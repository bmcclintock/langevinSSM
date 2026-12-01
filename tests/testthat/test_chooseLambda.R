# --- chooseLambda, checkRounding, and the variogram start values with nominal (too large) errors ---

make_cl_covs <- function() {
  r <- terra::rast(nrows = 60, ncols = 60, ext = c(-3000, 3000, -3000, 3000))
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- ifelse(xy[, 1] >= -2000, 1, 0)                       # land west of x = -2000
  bar <- suppressMessages(prepBarrier(r))
  cov1 <- r
  terra::values(cov1) <- xy[, 2] / 1000
  cov1 <- terra::scale(cov1); names(cov1) <- "cov1"
  list(cov1 = cov1)
}
make_cl_bar <- function() {
  r <- terra::rast(nrows = 60, ncols = 60, ext = c(-3000, 3000, -3000, 3000))
  terra::values(r) <- ifelse(terra::xFromCell(r, seq_len(terra::ncell(r))) >= -2000, 1, 0)
  suppressMessages(prepBarrier(r))
}
cl_bar <- make_cl_bar()

make_cl_data <- function(covs, n = 40, seed = 1) {
  set.seed(seed)
  suppressMessages(simLangevin(model = "underdamped", spatialCovs = covs, barrier = cl_bar,
                               par = list(beta = 0.5, sigma = 30, gamma = 0.5), timeStep = 1,
                               obsPerAnimal = n, nbAnimals = 2,
                               measurementError = list(smaj.sd = 30, smin.sd = 10, eor.lim = c(0, 180)),
                               initialPosition = list(c(0, 0), c(500, 0))))
}

fit_cl <- function(dat, covs, lambda, ...) {
  suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = covs, barrier = cl_bar, lambda = lambda,
                                                par = list(beta = 0.5, sigma = 30, gamma = 0.5), scaleFactor = 100, ...)))
}

test_that("chooseLambda returns the largest repeatable grid value below the stability limit", {
  covs <- make_cl_covs(); dat <- make_cl_data(covs)
  pilot <- fit_cl(dat, covs, 0, calcSE = FALSE)
  cl <- chooseLambda(pilot, dat, covs, ncores = 2, verbose = FALSE)
  p <- getPar(pilot)
  lim <- langevinSSM:::.stability_limit("underdamped", p$sigma, p$gamma, max(dat$dt[dat$dt > 0]))
  expect_equal(cl$limit, lim)
  expect_equal(cl$grid$lambda, signif(c(0.8, 0.4, 0.2, 0.1, 0.05) * lim, 3))
  expect_true(all(cl$grid$repeatable))
  expect_equal(cl$lambda, max(cl$grid$lambda))
  expect_true(all(c("f", "f_alt", "path_diff", "deepest", "repeatable") %in% names(cl$grid)))
  # maxDepth: values whose starting path goes deeper into the barrier are passed over
  cl2 <- chooseLambda(pilot, dat, covs, ncores = 2, maxDepth = -Inf, verbose = FALSE)
  expect_equal(cl2$lambda, cl$lambda)                                     # none shallow enough: the largest repeatable
  nobar <- suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = covs, calcSE = FALSE,
                                                          par = list(beta = 0.5, sigma = 30, gamma = 0.5), scaleFactor = 100)))
  expect_error(chooseLambda(nobar, dat, covs, verbose = FALSE), "no barrier")
})

test_that("checkRounding refits with the terms of the likelihood added in another order", {
  covs <- make_cl_covs(); dat <- make_cl_data(covs)
  fit <- fit_cl(dat, covs, 0.01)
  ct <- checkRounding(fit, dat, covs, verbose = FALSE)
  expect_true(ct$ok)
  expect_identical(names(ct$checks), c("converged", "same_objective", "same_path"))
  expect_identical(ct$fit$conditions$add_order, 2L)
  expect_lt(ct$objective_diff, 1e-3)
  expect_lt(ct$path_diff, 1)
  expect_s3_class(ct$fit, "fitLangevin")
})

test_that("variogram start values stay sensible when the nominal errors are much larger than the movement", {
  covs <- make_cl_covs(); dat <- make_cl_data(covs, n = 200)
  iv <- suppressMessages(initialValues(dat, "underdamped", "Gaussian", spatialCovs = covs["cov1"]))
  big <- dat; big$smaj <- big$smaj * 30; big$smin <- big$smin * 30    # error trace now far above the location variance
  ivb <- suppressMessages(initialValues(big, "underdamped", "Gaussian", spatialCovs = covs["cov1"]))
  expect_true(is.finite(ivb$sigma) && is.finite(ivb$gamma))
  expect_lt(ivb$sigma / iv$sigma, 10)
  expect_lt(ivb$gamma / iv$gamma, 10)
})

test_that("variogram start values do not trade the measurement error for an unresolvable oscillation", {
  covs <- make_cl_covs()
  set.seed(105)
  dat <- suppressMessages(simLangevin(model = "underdamped", spatialCovs = covs, barrier = cl_bar,
                                      par = list(beta = 0.5, sigma = 30, gamma = 0.5), timeStep = 1,
                                      obsPerAnimal = 200, nbAnimals = 2,
                                      measurementError = list(smaj.sd = 30, smin.sd = 10, eor.lim = c(0, 180)),
                                      initialPosition = list(c(0, 0), c(500, 0))))
  iv <- suppressMessages(initialValues(dat, "underdamped", "Gaussian", spatialCovs = covs["cov1"]))
  big <- dat; big$smaj <- big$smaj * 100; big$smin <- big$smin * 100   # error ~30x the location variance
  ivb <- suppressMessages(initialValues(big, "underdamped", "Gaussian", spatialCovs = covs["cov1"]))
  expect_equal(ivb$sigma, iv$sigma, tolerance = 1e-3)
  expect_equal(ivb$gamma, iv$gamma, tolerance = 1e-3)
})
