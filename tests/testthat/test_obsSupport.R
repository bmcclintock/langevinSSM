# --- obsError, obsSupport and maskLeakage ---

# straight coast: signed distance = x (allowed x > 0), 50 m cells
make_coast <- function() {
  r <- terra::rast(nrows = 200, ncols = 200, ext = c(-5000, 5000, -5000, 5000), crs = "local")
  terra::values(r) <- terra::xFromCell(r, seq_len(terra::ncell(r)))
  attr(r, "barLangevin") <- TRUE
  r
}

# observations at x = -c with isotropic x.err = y.err = s (and one ellipse row)
make_obs <- function(cs, s = 500) {
  n <- length(cs)
  d <- data.frame(id = factor("a"), date = as.POSIXct("2020-01-01", tz = "UTC") + seq_len(n) * 3600,
                  dt = c(0, rep(1, n - 1)), x = -cs, y = 0, lc = "G",
                  smaj = NA_real_, smin = NA_real_, eor = NA_real_, x.err = s, y.err = s)
  class(d) <- c("dataLangevin", "data.frame")
  d
}

test_that("obsError collects parameters, defaults and obs_dist", {
  oe <- obsError()
  expect_s3_class(oe, "obsError")
  expect_identical(oe$obs_dist, "Gaussian")
  expect_false(oe$ell_power)
  oe <- obsError(par = list(psi = 2, b_maj = 0.5, tau = c(0.1, 0.2), df = 4, beta = 1), obs_dist = "t")
  expect_true(oe$ell_power)
  expect_equal(oe$psi, 2); expect_equal(oe$df, 4); expect_equal(oe$psi_maj, 1)
  expect_null(oe$beta)
  expect_error(obsError(par = list(psi = -1)), "psi")
  expect_error(obsError(par = list(rho_o = 1)), "rho_o")
  expect_error(obsError(obs_dist = "Cauchy"), "should be one of|Invalid")
})

test_that("obsSupport matches the exact half-plane probability for Gaussian, t and Huber errors", {
  bar <- make_coast()
  cs <- c(0, 250, 500, 1000, 1500)
  s <- 500
  d <- make_obs(cs, s)
  g <- obsSupport(d, bar)
  expect_equal(g$depth, cs, tolerance = 1e-6)
  expect_equal(g$support, stats::pnorm(-cs / s), tolerance = 0.03)
  # the x-margin of a bivariate t is a univariate t with the same df
  t3 <- obsSupport(d, bar, obsError(obs_dist = "t", par = list(df = 3)))
  expect_equal(t3$support, stats::pt(-cs / s, 3), tolerance = 0.03)
  expect_true(all(t3$support[-1] > g$support[-1]))                 # heavier tails reach further
  # Huber: exact by numerical integration of the bivariate density exp(-k sqrt(k^2 + d^2))
  k <- 1
  f <- function(x, y) exp(-k * sqrt(k^2 + x^2 + y^2))
  Z <- stats::integrate(function(r) 2 * pi * r * exp(-k * sqrt(k^2 + r^2)), 0, Inf)$value
  marg <- function(x) sapply(x, function(xx) stats::integrate(function(y) f(xx, y), -Inf, Inf)$value) / Z
  ex <- sapply(cs / s, function(c) stats::integrate(marg, c, Inf)$value)
  h <- obsSupport(d, bar, obsError(obs_dist = "Huber", par = list(k = k)))
  expect_equal(h$support, ex, tolerance = 0.03)
  # tau scales x.err: a nominal 50 km error with tau 0.01 is the 500 m error above
  d50 <- d; d50$x.err <- d50$y.err <- 50000
  expect_equal(obsSupport(d50, bar, list(tau = c(0.01, 0.01)))$support, g$support, tolerance = 1e-8)
  # obs_dist and df by location class
  oe <- obsError(obs_dist = c(G = "t", epar = "Gaussian"), par = list(df = c(G = 3)))
  expect_equal(obsSupport(d, bar, oe)$support, t3$support, tolerance = 1e-8)
  # tolerance: allowed within 500 m of the barrier
  expect_equal(obsSupport(d, bar, tolerance = 500)$support, stats::pnorm((500 - cs) / s), tolerance = 0.03)
})

test_that("obsSupport resolves the far tail and handles rows without error", {
  bar <- make_coast()
  d <- make_obs(c(1500, 2000), 500)                                  # 3 and 4 sd inland
  p <- obsSupport(d, bar)$support
  expect_equal(p, stats::pnorm(-c(3, 4)), tolerance = 0.05)
  d0 <- make_obs(c(-100, 100, 200), 500)
  d0$x.err[2:3] <- NA; d0$y.err[2:3] <- NA; d0$x[3] <- NA         # point inside, no observation
  s <- obsSupport(d0, bar)
  expect_equal(s$support[2], 0)
  expect_true(is.na(s$support[3]) && is.na(s$depth[3]))
  expect_gt(s$support[1], 0.5)
})

test_that("obsSupport uses the error ellipse model (psi, power law) of fitLangevin", {
  bar <- make_coast()
  d <- make_obs(c(500, 500), 500)
  d$x.err <- d$y.err <- NA
  d$lc <- c("A", "B")
  d$smaj <- 2000; d$smin <- 200
  d$eor <- c(pi / 2, 0)                                              # major axis east-west / north-south
  s <- obsSupport(d, bar)$support
  # x-variance: (smaj / sqrt 2)^2 for eor = 90 degrees, (smin / sqrt 2)^2 for eor = 0
  expect_equal(s, stats::pnorm(-500 / (c(2000, 200) / sqrt(2))), tolerance = 0.03)
  s2 <- obsSupport(d, bar, list(psi = 5))$support                    # psi scales the semi-minor axis
  expect_equal(s2[2], stats::pnorm(-500 / (1000 / sqrt(2))), tolerance = 0.03)
  s3 <- obsSupport(d, bar, list(psi_maj = 0.5))$support              # power law: semi-major axis halved
  expect_equal(s3[1], stats::pnorm(-500 / (1000 / sqrt(2))), tolerance = 0.03)
})

test_that("maskLeakage uses the observation error model and agrees with obsSupport", {
  bar <- make_coast()
  d <- make_obs(c(0, 500, 1000, 1500, 2000), 500)
  oe <- obsError(obs_dist = "t", par = list(df = 3))
  s <- obsSupport(d, bar, oe)
  lk <- suppressMessages(maskLeakage(d, bar, level = 0.95, obsError = oe))   # t(3): 1500 m and 2000 m inland
  expect_equal(sort(lk$leaked_data$obs_index), which(1 - s$support >= 0.95))
  expect_equal(sort(lk$leaked_data$obs_index), 4:5)
  expect_equal(sort(suppressMessages(maskLeakage(d, bar, level = 0.95))$leaked_data$obs_index), 3:5)   # Gaussian: 2 sd and deeper
  expect_equal(lk$leaked_data$restricted_density, 1 - s$support[lk$leaked_data$obs_index])
  lk3 <- suppressMessages(maskLeakage(d, bar, level = 0.99))
  expect_identical(lk$leaked_data$obs_index, lk3$leaked_data$obs_index)
  # other coordinates are points without error (x = 0 is on the boundary, which is restricted: barrier > 0 is allowed)
  d$mu.x_pr <- d$x + 1; d$mu.y_pr <- d$y
  lp <- suppressMessages(maskLeakage(d, bar, level = 1, coord = c("mu.x_pr", "mu.y_pr")))
  expect_equal(sort(lp$leaked_data$obs_index), 2:5)
})
