# --- checkFit, smoothCovs, trimTracks, dropFixes, fixFolds and fitLangevin(foldGuard, check) ---

make_check_covs <- function(rough = FALSE) {
  r <- terra::rast(nrows = 60, ncols = 60, ext = c(-3000, 3000, -3000, 3000))
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- ifelse(xy[, 1] >= -2000, 1, 0)                       # land west of x = -2000
  bar <- suppressMessages(prepBarrier(r))
  cov1 <- r
  set.seed(4)
  terra::values(cov1) <- xy[, 2] / 1000 + if (rough) stats::rnorm(nrow(xy), 0, 0.5) else 0
  cov1 <- terra::scale(cov1); names(cov1) <- "cov1"
  list(cov1 = cov1)
}
make_check_bar <- function() {
  r <- terra::rast(nrows = 60, ncols = 60, ext = c(-3000, 3000, -3000, 3000))
  terra::values(r) <- ifelse(terra::xFromCell(r, seq_len(terra::ncell(r))) >= -2000, 1, 0)
  suppressMessages(prepBarrier(r))
}
ck_bar <- make_check_bar()

# Argos-like error ellipses (no x.err), location classes from the ellipse size
make_check_data <- function(covs, n = 40, seed = 1) {
  set.seed(seed)
  d <- suppressMessages(simLangevin(model = "underdamped", spatialCovs = covs, barrier = ck_bar,
                                    par = list(beta = 0.5, sigma = 30, gamma = 0.5), timeStep = 1,
                                    obsPerAnimal = n, nbAnimals = 2,
                                    measurementError = list(smaj.sd = 30, smin.sd = 10, eor.lim = c(0, 180)),
                                    initialPosition = list(c(0, 0), c(500, 0))))
  d$lc <- cut(d$smaj, c(-Inf, stats::quantile(d$smaj, c(.2, .4, .6, .8)), Inf), labels = c("3", "2", "1", "A", "B"))
  d
}

# scaleFactor 100: working units of 100 m, so error ellipses are O(1) and eigTol = 1e-3 applies
fit_check <- function(dat, covs, ...) {
  suppressWarnings(suppressMessages(fitLangevin(dat, spatialCovs = covs, barrier = ck_bar, lambda = 1e-4,
                                                par = list(beta = 0.5, sigma = 30, gamma = 0.5), scaleFactor = 100, ...)))
}

# the fix placed inside the barrier near the raster edge makes prepareRaster warn that it is close to the edge (by
# design here); muffle only that warning and the row indices message that goes with it
quiet_edge <- function(expr) {
  withCallingHandlers(expr,
                      warning = function(w) if (grepl("dangerously close to the edge", conditionMessage(w))) invokeRestart("muffleWarning"),
                      message = function(m) if (grepl("close to the boundary relative to measurement error", conditionMessage(m))) invokeRestart("muffleMessage"))
}

test_that("smoothCovs smooths the habitat layers with the kernel given", {
  rc <- make_check_covs(rough = TRUE)
  sc <- smoothCovs(rc, sd = 300)
  expect_identical(attr(sc, "smooth_sd"), 300)
  expect_identical(names(sc), "cov1")
  expect_identical(names(sc$cov1), "cov1")
  d1 <- function(r) stats::sd(diff(terra::as.matrix(r, wide = TRUE)[30, ]), na.rm = TRUE)   # cell-to-cell variation
  expect_lt(d1(sc$cov1), d1(rc$cov1) / 3)
  expect_equal(stats::sd(terra::values(sc$cov1), na.rm = TRUE), 1, tolerance = 1e-6)    # re-scaled
  expect_error(smoothCovs(rc), "'sd'")
  expect_error(smoothCovs(rc, sd = -1), "'sd'")
  expect_error(smoothCovs(rc, sd = 300, barrier = ck_bar), "unused argument")
})

test_that("trimTracks does nothing with the defaults", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  out <- trimTracks(dat, verbose = FALSE)
  expect_equal(nrow(out), nrow(dat))
  expect_identical(as.character(out$id), as.character(dat$id))
  expect_equal(nrow(attr(out, "trimmed")), 0)
  expect_equal(nrow(attr(out, "inside")), 0)
  expect_identical(nrow(trimTracks(dat, minSupport = 0.5, verbose = FALSE)), nrow(dat))   # no barrier: nothing removed
  expect_error(trimTracks(dat, barrier = ck_bar, minSupport = 2, verbose = FALSE), "'minSupport'")
})

test_that("trimTracks trims segment ends to anchor fixes", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  k <- which(dat$id == dat$id[1])
  dat$lc <- factor(as.character(dat$lc), levels = c("3", "2", "1", "0", "A", "B", "G", "Z"))
  dat$lc[k[1:2]] <- "B"; dat$smaj[k[1:2]] <- 1e6                           # poor fixes at the start
  out <- trimTracks(dat, anchorQuantile = 0.75, verbose = FALSE)
  expect_s3_class(out, "dataLangevin")
  expect_true(is.factor(out$id))
  expect_true(all(out$dt[!duplicated(out$id)] == 0))
  expect_gte(nrow(attr(out, "trimmed")), 2)
  expect_false(any(out$smaj == 1e6, na.rm = TRUE))
})

test_that("trimTracks removes observations inside the barrier that their error cannot explain", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  k <- which(dat$id == dat$id[1]); ko <- k[!is.na(dat$x[k])]
  bad <- ko[10]
  dat$x[bad] <- -2900; dat$y[bad] <- 0                                     # 900 m inside
  dat$smaj[bad] <- 100; dat$smin[bad] <- 50; dat$eor[bad] <- 0
  out <- trimTracks(dat, barrier = ck_bar, verbose = FALSE)
  expect_equal(nrow(attr(out, "inside")), 1)
  expect_lt(attr(out, "inside")$support, 0.01)
  expect_equal(attr(out, "inside")$depth, 900, tolerance = 0.05)
  expect_identical(attr(out, "inside")$how, "set to missing")
  expect_equal(nrow(out), nrow(dat))                                       # set to missing: the track is not split
  expect_identical(as.character(out$id), as.character(dat$id))
  expect_true(is.na(out$x[bad]))
  # within the tolerance (the barrier onset of a fit, at least one cell) the fix counts as consistent
  expect_identical(nrow(attr(trimTracks(dat, barrier = ck_bar, tolerance = 1000, verbose = FALSE), "inside")), 0L)

  # the same fix with a 3 km error ellipse (east-west axis, eor = 90 degrees) reaches the water: kept
  wide <- dat; wide$smaj[bad] <- 3000; wide$smin[bad] <- 1000; wide$eor[bad] <- pi / 2
  expect_identical(nrow(attr(trimTracks(wide, barrier = ck_bar, verbose = FALSE), "inside")), 0L)
  # ... unless the fitted error scale is small (power law scale psi_maj = 0.1)
  expect_identical(nrow(attr(trimTracks(wide, barrier = ck_bar, obsError = list(psi_maj = 0.1, psi = 0.1),
                                        verbose = FALSE), "inside")), 1L)

  # GPS-like fix with a nominal x.err: removed or kept according to tau
  gps <- dat; gps$smaj[bad] <- gps$smin[bad] <- gps$eor[bad] <- NA; gps$x.err[bad] <- gps$y.err[bad] <- 50000
  expect_identical(nrow(attr(trimTracks(gps, barrier = ck_bar, verbose = FALSE), "inside")), 0L)
  expect_identical(nrow(attr(trimTracks(gps, barrier = ck_bar, obsError = list(tau = c(0.002, 0.002)),
                                        verbose = FALSE), "inside")), 1L)
  expect_identical(nrow(attr(trimTracks(gps, barrier = ck_bar, obsError = list(tau = c(0.002, 0.002)),
                                        minSupport = 0, verbose = FALSE), "inside")), 0L)
})

test_that("formatData(max_dt) splits at gaps between observed locations, also with predTimes", {
  t0 <- as.POSIXct("2020-01-01", tz = "UTC")
  d <- data.frame(id = "a", date = t0 + c(0, 1, 2, 12, 13) * 3600, x = (0:4) * 1000, y = 0,
                  lc = "G", x.err = 50, y.err = 50)
  pt <- data.frame(id = "a", date = t0 + (0:12) * 3600 + 1800)
  f1 <- formatData(d, max_dt = "4 hours")
  f2 <- formatData(d, max_dt = "4 hours", predTimes = pt)
  expect_identical(nlevels(f1$id), 2L)
  expect_identical(nlevels(f2$id), 2L)
  expect_true(all(f2$dt[!duplicated(f2$id)] == 0))
  expect_true(all(f2$date[f2$id == "a_1"] < t0 + 12 * 3600))             # padding in the gap stays with segment 1
  expect_identical(nlevels(formatData(d, predTimes = pt)$id), 1L)
})

test_that("dropFixes sets inner fixes to missing and trims segment ends", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  k <- which(dat$id == dat$id[1]); ko <- k[!is.na(dat$x[k])]
  inner <- ko[5]
  out <- dropFixes(dat, inner, keepGPS = FALSE)
  expect_equal(nrow(out), nrow(dat))
  expect_true(is.na(out$x[inner]))
  expect_identical(attr(out, "dropped")$how, "set to missing")

  out2 <- dropFixes(dat, ko[1], keepGPS = FALSE)
  expect_equal(nrow(out2), nrow(dat) - (ko[1] - k[1] + 1))
  expect_identical(attr(out2, "dropped")$how, "segment start trimmed")
  expect_equal(attr(out2, "kept_rows"), setdiff(seq_len(nrow(dat)), k[k <= ko[1]]))
  expect_true(all(out2$dt[!duplicated(out2$id)] == 0))

  # several fixes of one segment at once; prediction rows between a removed end fix and the next fix stay
  pr <- dat; pr$x[ko[2]] <- pr$y[ko[2]] <- NA                               # an unobserved (prediction) row
  out4 <- dropFixes(pr, c(ko[1], ko[5], ko[length(ko)]), keepGPS = FALSE)
  expect_identical(attr(out4, "dropped")$how, c("segment start trimmed", "set to missing", "segment end trimmed"))
  expect_equal(attr(out4, "kept_rows")[1], ko[2])
  expect_false(ko[length(ko)] %in% attr(out4, "kept_rows"))
  # a segment left with fewer than minObs observations is dropped, and recorded
  out5 <- dropFixes(dat, ko[-1], keepGPS = FALSE)
  expect_false(as.character(dat$id[1]) %in% as.character(out5$id))
  expect_true(any(grepl("minObs", attr(out5, "dropped")$how)))

  sg <- as.character(dat$id[1])
  out3 <- dropFixes(dat, segments = sg)
  expect_false(sg %in% as.character(out3$id))
  expect_equal(attr(out3, "kept_rows"), which(as.character(dat$id) != sg))
  expect_match(attr(out3, "dropped")$how, "segment dropped")
})

test_that("checkFit passes a well-behaved fit and reports its parts", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  chk <- checkFit(fit, dat, covs, verbose = FALSE)
  expect_s3_class(chk, "checkLangevin")
  expect_true(chk$checks[["no_fold"]])
  expect_false("smooth_covariates" %in% names(chk$checks))
  expect_null(chk$rough)
  expect_true(all(is.na(chk$folds$habitat)))                       # no fold: no attribution
  expect_true(chk$checks[["interpolation"]])
  expect_equal(nrow(chk$folds), length(unique(dat$id)))
  expect_true(all(chk$folds$min_eig > 0))
  expect_equal(nrow(chk$jumps), length(fit$par))
  expect_equal(chk$objective, fit$objective, tolerance = 1e-6)
  expect_true(chk$checks[["no_inside"]])
  expect_false(any(chk$folds$edge))
  expect_output(print(chk), "Langevin fit check")

  # a fit stopped by the fold guard (blocks > 0, not converged) with a segment at eigTol: that segment is a fold
  f2 <- fit; f2$convergence <- 1L; f2$message <- "false convergence (8)"; f2$guard_blocks <- 3L
  e <- chk$folds$min_eig[1]
  chk2 <- checkFit(f2, dat, covs, jumps = FALSE, eigTol = e / 1.01, verbose = FALSE)
  expect_true(chk2$folds$edge[1])
  expect_false(chk2$checks[["no_fold"]])
  expect_true(chk$folds$row[1] %in% chk2$suspects$row)
  expect_equal(chk2$suspects$cause[chk2$suspects$row == chk$folds$row[1]], "fold")
  expect_true(any(grepl("edge of a possible fold", chk2$issues)))

  # "false convergence" at the optimum (tiny gradient) counts as converged; with gradTol = 0 it does not
  f3 <- fit; f3$convergence <- 1L; f3$message <- "false convergence (8)"
  expect_true(checkFit(f3, dat, covs, jumps = FALSE, verbose = FALSE)$checks[["converged"]])
  expect_false(checkFit(f3, dat, covs, jumps = FALSE, gradTol = 0, verbose = FALSE)$checks[["converged"]])
  f4 <- fit; f4$convergence <- 1L; f4$message <- "iteration limit reached"
  expect_false(checkFit(f4, dat, covs, jumps = FALSE, verbose = FALSE)$checks[["converged"]])

  # the checks use the ncores given (no 1 vs ncores comparison)
  expect_false("repeatable" %in% names(chk$checks))
  expect_null(chk$repeat_check)
  chk_n <- checkFit(fit, dat, covs, jumps = FALSE, ncores = 2, verbose = FALSE)
  expect_identical(chk_n$objective, chk$objective)            # the parts are the animals, not the threads
})

test_that("checkFit flags cubic interpolation and non-convergence", {
  covs <- make_check_covs(rough = TRUE)
  dat <- make_check_data(make_check_covs())
  fit <- fit_check(dat, covs, grad = "cubic", control = list(iter.max = 1))
  chk <- checkFit(fit, dat, covs, jumps = FALSE, verbose = FALSE)
  expect_false(chk$checks[["interpolation"]])
  expect_true(is.na(chk$checks[["no_jump"]]))
  expect_true(any(grepl("quintic", chk$notes)))
  expect_false(any(grepl("4th difference|rough|sharp local", c(chk$notes, chk$issues))))
  expect_output(print(chk), "potentially unreliable")
})

test_that("checkFit attributes a fold to the habitat force only when it folds because of it", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  obj <- langevinSSM:::.make_obj(fit, dat, covs)
  ids <- unique(as.character(dat$id))
  tab <- langevinSSM:::.fold_scan(obj, dat)
  nh <- langevinSSM:::.habitat_eig(obj, fit, dat, covs, ids)
  # the same blocks without the habitat force
  expect_equal(names(nh), ids)
  expect_true(all(is.finite(nh)))
  ee <- obj$env
  p0 <- ee$last.par; b <- which(names(p0) == "beta")
  H0 <- ee$spHess(p0, random = TRUE); H0@x <- H0@x + 0
  p0[b] <- 0; H1 <- ee$spHess(p0, random = TRUE); H1@x <- H1@x + 0
  expect_gt(max(abs(H1@x - H0@x)), 0)                              # beta enters the inner Hessian
  TMB::FreeADFun(obj)
  # a segment is "habitat" when its block folds with the habitat force and not without it: eigTol between the two
  s1 <- tab$id[1]; lo <- min(tab$min_eig[1], nh[[s1]]); hi <- max(tab$min_eig[1], nh[[s1]])
  chk <- checkFit(fit, dat, covs, jumps = FALSE, eigTol = sqrt(lo * hi), verbose = FALSE)
  r <- chk$folds[chk$folds$id == s1, ]
  expect_equal(r$min_eig_nohab, nh[[s1]], tolerance = 1e-6)
  if (nh[[s1]] > tab$min_eig[1]) {                                 # folds with the habitat force only
    expect_true(r$habitat)
    expect_true(any(grepl("curvature of the habitat force", chk$issues)))
  } else expect_true(is.na(r$habitat))                              # the segment does not fold
  expect_identical(chk$suspects$cause[chk$suspects$row == r$row], if (r$min_eig < sqrt(lo * hi)) "fold" else character(0))
  # every segment folds at a huge eigTol, with and without the habitat force: never attributed to it
  chk2 <- checkFit(fit, dat, covs, jumps = FALSE, eigTol = 1e6, verbose = FALSE)
  expect_true(all(chk2$folds$habitat %in% FALSE))
  expect_false(any(grepl("curvature of the habitat force", chk2$issues)))
  expect_output(print(chk), "Folds")
})

test_that("the fold scan finds a singular segment block", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  obj <- langevinSSM:::.make_obj(fit, dat, covs)
  tab <- langevinSSM:::.fold_scan(obj, dat)
  # with a huge eigTol every segment is a "fold", and the suspect row belongs to that segment
  expect_true(all(tab$min_eig < 1e6))
  expect_true(all(as.character(dat$id[tab$row]) == tab$id))
  TMB::FreeADFun(obj)
})

test_that("foldGuard gives the same optimum on a well-behaved fit; check = TRUE stores the check", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  f0 <- fit_check(dat, covs)
  f1 <- fit_check(dat, covs, foldGuard = TRUE, check = TRUE)
  expect_equal(f1$objective, f0$objective, tolerance = 1e-4)
  expect_equal(unname(f1$par), unname(f0$par), tolerance = 1e-3)
  expect_s3_class(f1$check, "checkLangevin")
  expect_true(f1$conditions$foldGuard)
})

test_that("foldGuard works with optMethod = \"nloptr\" and gives the same optimum", {
  skip_if_not_installed("nloptr")
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  f0 <- fit_check(dat, covs)
  f2 <- fit_check(dat, covs, foldGuard = TRUE, optMethod = "nloptr")
  expect_equal(f2$objective, f0$objective, tolerance = 1e-4)
  expect_equal(unname(f2$par), unname(f0$par), tolerance = 1e-3)
  expect_identical(names(f2$par), names(f0$par))
  expect_true(f2$conditions$foldGuard)
  expect_identical(f2$conditions$optMethod, "nloptr")
  expect_true(is.numeric(f2$guard_blocks) && is.numeric(f2$restarts))
  # a margin larger than the smallest eigenvalue at the optimum: the guard keeps the optimizer away from it, and
  # the stop is not reported as convergence
  me <- min(checkFit(f0, dat, covs, jumps = FALSE, verbose = FALSE)$folds$min_eig)
  f3 <- fit_check(dat, covs, foldGuard = 2 * me, optMethod = "nloptr")
  expect_gt(f3$guard_blocks, 0)
  expect_false(f3$convergence == 0)
  expect_gte(f3$objective, f0$objective - 1e-6)
})

test_that("the fold guard (any optimizer) restarts after a failed run within the total budget", {
  skip_if_not_installed("Matrix")
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  obj <- langevinSSM:::.make_obj(fit, dat, covs)
  n <- 0
  run <- function(x, fn, gr, left) {          # a fake optimizer: fails once, then converges at the start point
    n <<- n + 1; fn(x)
    if (n == 1) { fn(x * 0.9); list(convergence = -1, message = "fail", iterations = 3, evaluations = c("function" = 2, gradient = 0)) }
    else list(convergence = 0, message = "ok", iterations = 2, evaluations = c("function" = 1, gradient = 0))
  }
  r <- langevinSSM:::.guarded_opt(obj, run, budget = 100)
  expect_identical(names(r$par), names(obj$par))
  expect_equal(r$restarts, 1)                 # the failed run made progress (first finite point), so one restart
  expect_equal(r$iterations, 5)               # iterations summed over both runs
  expect_equal(r$convergence, 0)
  TMB::FreeADFun(obj)
})

test_that("fixFolds returns at once when there is nothing to fix", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  res <- fixFolds(fit, dat, covs, verbose = FALSE)
  expect_null(res$dropped)
  expect_identical(res$fit, fit)
})

# replace checkFit and .refit by stubs, so fixFolds' rules can be tested without real folds
with_fixfolds_stubs <- function(fit, chk, suspects_by_round, code) {
  n <- 0
  ns <- asNamespace("langevinSSM")
  orig <- list(checkFit = get("checkFit", ns), .refit = get(".refit", ns))
  on.exit(for (f in names(orig)) utils::assignInNamespace(f, orig[[f]], ns = "langevinSSM"), add = TRUE)
  utils::assignInNamespace("checkFit", function(fit, data, ...) {
    n <<- n + 1
    out <- chk
    if (n <= length(suspects_by_round)) {
      out$ok <- FALSE
      out$suspects <- suspects_by_round[[n]](data)
    }
    out
  }, ns = "langevinSSM")
  utils::assignInNamespace(".refit", function(...) fit, ns = "langevinSSM")
  code
}

test_that("fixFolds removes a GPS fix carrying a fold (not its segment), and GPS fixes deep inside", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  chk <- checkFit(fit, dat, covs, jumps = FALSE, verbose = FALSE)
  ids <- unique(as.character(dat$id))
  r_fold <- which(as.character(dat$id) == ids[1])[3]                # GPS fix carrying a fold
  r_in <- which(as.character(dat$id) == ids[2])[3]                  # GPS fix inside the barrier beyond its error
  dat$x.err <- dat$y.err <- NA
  dat$x.err[c(r_fold, r_in)] <- dat$y.err[c(r_fold, r_in)] <- 50
  res <- with_fixfolds_stubs(fit, chk, list(function(d) data.frame(row = c(r_fold, r_in), id = ids, cause = c("fold", "inside"))),
                             fixFolds(fit, dat, covs, maxDropFrac = 1, verbose = FALSE))
  expect_true(all(ids %in% as.character(res$data$id)))              # no segment dropped
  expect_identical(res$dropped$how, c("set to missing", "set to missing"))
  expect_identical(res$dropped$cause, c("fold", "inside"))
  expect_true(all(is.na(res$data$x[c(r_fold, r_in)])))
  expect_true(res$ok)
})

test_that("fixFolds drops a segment only when it folds again after maxPerSegment removals for a fold or jump", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  fit <- fit_check(dat, covs)
  chk <- checkFit(fit, dat, covs, jumps = FALSE, verbose = FALSE)
  id1 <- as.character(dat$id[1])
  k <- which(as.character(dat$id) == id1)
  sus <- function(r, cause) function(d) data.frame(row = r, id = id1, cause = cause)
  # an "inside" removal does not count; two fold/jump removals do; the next fold drops the segment
  rounds <- list(sus(k[5], "inside"), sus(k[10], "fold"), sus(k[15], "jump"), sus(k[20], "fold"))
  res <- with_fixfolds_stubs(fit, chk, rounds, fixFolds(fit, dat, covs, maxDropFrac = 1, verbose = FALSE))
  expect_identical(res$dropped$cause, c("inside", "fold", "jump", "fold or jump again"))
  expect_false(id1 %in% as.character(res$data$id))
  # with maxPerSegment = 3 the segment is kept
  res3 <- with_fixfolds_stubs(fit, chk, rounds, fixFolds(fit, dat, covs, maxDropFrac = 1, maxPerSegment = 3, verbose = FALSE))
  expect_true(id1 %in% as.character(res3$data$id))
  expect_identical(sum(res3$dropped$how == "set to missing"), 4L)
  # removals that would exceed maxDropFrac are not made
  res0 <- with_fixfolds_stubs(fit, chk, rounds, fixFolds(fit, dat, covs, maxDropFrac = 0, verbose = FALSE))
  expect_null(res0$dropped)
  expect_identical(nrow(res0$data), nrow(dat))
})

test_that("checkFit separates observations the path is held next to from outliers the path does not follow", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  k <- which(dat$id == dat$id[1]); ko <- k[!is.na(dat$x[k])]
  bad <- ko[10]
  dat$x[bad] <- -2900                                                       # 900 m inside the barrier

  # small error and a soft wall: the path is pulled into the barrier towards the fix (held): a potential problem
  held <- dat; held$smaj[bad] <- 100; held$smin[bad] <- 50; held$eor[bad] <- 0
  fit <- fit_check(held, covs)
  chk <- quiet_edge(checkFit(fit, held, covs, jumps = FALSE, verbose = FALSE))
  expect_false(chk$checks[["no_inside"]])
  expect_false(chk$ok)
  expect_identical(chk$suspects$row[chk$suspects$cause == "inside"], bad)
  expect_equal(nrow(chk$outliers), 0)
  expect_true(chk$inside$held)
  expect_gt(chk$inside$path_depth, terra::res(ck_bar)[1])
  expect_true(any(grepl("held inside the barrier", chk$issues)))
  expect_output(print(chk), "1 held inside")

  # larger error and the tied wall: the path stays in the water and the fix is an outlier: a note, not a problem
  out <- dat; out$smaj[bad] <- 300; out$smin[bad] <- 200; out$eor[bad] <- 0
  fit2 <- suppressWarnings(suppressMessages(fitLangevin(out, spatialCovs = covs, barrier = ck_bar, lambda = "tied",
                                                        par = list(beta = 0.5, sigma = 30, gamma = 0.5), scaleFactor = 100)))
  chk2 <- quiet_edge(checkFit(fit2, out, covs, jumps = FALSE, verbose = FALSE))
  expect_true(chk2$checks[["no_inside"]])
  expect_false(any(chk2$suspects$cause == "inside"))
  expect_identical(chk2$outliers$row, bad)
  expect_lt(chk2$outliers$path_depth, 0)                                    # the path is in the allowed area
  expect_lt(chk2$outliers$support, 0.01)
  # the residual in error units, by hand
  S <- langevinSSM:::.obs_cov(out[bad, ], obsError(fit2)); mu <- fit2$estimates$random$mu$est[bad, ]
  r <- c(out$x[bad] - mu$mu.x, out$y[bad] - mu$mu.y); Sm <- matrix(c(S[1], S[3], S[3], S[2]), 2)
  expect_equal(chk2$outliers$mahal, sqrt(drop(r %*% solve(Sm, r))), tolerance = 1e-3)
  expect_true(any(grepl("outliers", chk2$notes)))
  expect_false(any(grepl("inside the barrier", chk2$issues)))
  expect_output(print(chk2), "Outliers inside the barrier")
  expect_output(print(chk2), "do not affect the result")
  # trimTracks still finds it (it removes both kinds)
  expect_identical(nrow(attr(trimTracks(out, barrier = ck_bar, obsError = fit2, verbose = FALSE), "inside")), 1L)
})

test_that("fitLangevin(check = TRUE) prints the report as a message and warns briefly", {
  covs <- make_check_covs()
  dat <- make_check_data(covs)
  k <- which(dat$id == dat$id[1]); ko <- k[!is.na(dat$x[k])]
  dat$x[ko[10]] <- -2900; dat$smaj[ko[10]] <- 100; dat$smin[ko[10]] <- 50; dat$eor[ko[10]] <- 0
  msgs <- character(0); warns <- character(0)
  fit <- withCallingHandlers(
    fitLangevin(dat, spatialCovs = covs, barrier = ck_bar, lambda = 1e-4, par = list(beta = 0.5, sigma = 30, gamma = 0.5),
                scaleFactor = 100, check = TRUE),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  rep <- paste(msgs, collapse = "")
  expect_match(rep, "Langevin fit check")
  expect_match(rep, "Observations in the barrier +PROBLEM")
  w <- grep("checkFit found", warns, value = TRUE)
  expect_length(w, 1)
  expect_match(w, "held inside the barrier")
  expect_lt(nchar(w), 250)                                                  # a headline, not the whole report
  expect_output(print(fit), "Fit check: +potential problems found")
})

test_that("fixFolds restarts the path at an observation set to missing", {
  dat <- data.frame(id = factor(rep("a", 5)), dt = c(0, 1, 1, 2, 1), x = c(0, 1, NA, 3, 4), y = 0)
  par <- list(mu = cbind(c(0, 1, 50, 3, 4), c(0, 0, 50, 0, 0)), vel = matrix(9, 5, 2))
  out <- langevinSSM:::.restart_rows(par, dat, 3L)
  # gap between rows 2 (t = 1) and 4 (t = 4): row 3 (t = 2) is a third of the way
  expect_equal(out$mu[3, ], c(1 + 2 / 3, 0))
  expect_equal(out$vel[3, ], c(2 / 3, 0))
  expect_equal(out$mu[-3, ], par$mu[-3, ])
  expect_equal(out$vel[-3, ], par$vel[-3, ])
  # line inside the barrier (land: x > 0, signed distance -x): moved to half a cell on the allowed side
  bar <- terra::rast(xmin = -10, xmax = 10, ymin = -10, ymax = 10, resolution = 1)
  terra::values(bar) <- -terra::xFromCell(bar, seq_len(terra::ncell(bar)))
  dat2 <- data.frame(id = factor(rep("a", 3)), dt = c(0, 1, 1), x = c(-1, NA, -1), y = c(-2, NA, 2))
  par2 <- list(mu = cbind(c(-1, 5, -1), c(-2, 0, 2)))
  par2$mu[c(1, 3), 1] <- c(3, 3)                                     # the line between them is on land (x = 3)
  out2 <- langevinSSM:::.restart_rows(par2, dat2, 2L, bar)
  expect_equal(out2$mu[2, ], c(-0.5, 0), tolerance = 1e-6)
  expect_equal(langevinSSM:::.restart_rows(par2, dat2, 2L)$mu[2, ], c(3, 0))   # no barrier: the line
  # rows not inside a segment (no observation after them) are left alone
  expect_equal(langevinSSM:::.restart_rows(par, dat[1:3, ], 3L)$mu, par$mu)
})
