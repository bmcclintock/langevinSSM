# tests/testthat/test_ncores.R
# Multi-threading via 'ncores' (at most 2 threads here, CRAN policy).  The likelihood is taped in one part per animal
# and the parts are always added in the same order, so fits are identical for any ncores.

test_that("ncores is validated", {
  expect_error(langevinSSM:::.check_ncores(0), "positive integer")
  expect_error(langevinSSM:::.check_ncores(1.5), "positive integer")
  expect_error(langevinSSM:::.check_ncores(c(1, 2)), "positive integer")
  expect_identical(langevinSSM:::.check_ncores(1), 1L)
  expect_identical(suppressMessages(langevinSSM:::.check_ncores(2, has_openmp = FALSE)), 1L)
  expect_true(langevinSSM:::.check_ncores(2) %in% 1:2)
})

test_that("has_omp reports the OpenMP support of both compiled parts", {
  h <- has_omp()
  expect_type(h, "logical")
  expect_length(h, 1L)
  expect_identical(as.logical(h), attr(h, "likelihood") && attr(h, "simulator"))
  expect_identical(attr(h, "likelihood"), langevinSSM:::.tmb_has_openmp())
  expect_identical(attr(h, "simulator"), langevinSSM:::.rcpp_has_openmp())
  if (attr(h, "simulator")) expect_true(attr(h, "nprocs") >= 1L) else expect_true(is.na(attr(h, "nprocs")))
  expect_message(has_omp(verbose = TRUE), "OpenMP support")
})

test_that("simLangevin gives identical tracks for any ncores", {
  par <- list(beta = c(-4, 6, 5, -0.1), sigma = 5, gamma = 0.5)
  for (m in c("underdamped", "overdamped")) {
    p <- if (m == "overdamped") par[c("beta", "sigma")] else par
    set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion")
    s1 <- suppressMessages(simLangevin(m, spatialCovs = exampleCovs, par = p, nbAnimals = 3, obsPerAnimal = 200, ncores = 1))
    set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion")
    s2 <- suppressMessages(simLangevin(m, spatialCovs = exampleCovs, par = p, nbAnimals = 3, obsPerAnimal = 200, ncores = 2))
    expect_identical(s1, s2)
  }
})

test_that("fitLangevin, predLangevin and simLangevin.fitLangevin are identical for ncores = 1 and 2", {
  skip_on_cran()
  par <- list(beta = c(-4, 6, 5, -0.1), sigma = 5, gamma = 0.5)
  set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion")
  sim <- suppressMessages(simLangevin(spatialCovs = exampleCovs, par = par, nbAnimals = 2, obsPerAnimal = 150,
                                      timeStep = 0.05,
                                      measurementError = list(smaj.sd = 1.5, smin.sd = 0.75, eor.lim = c(0, 180))))
  f1 <- suppressMessages(fitLangevin(sim, spatialCovs = exampleCovs, ncores = 1))
  f2 <- suppressMessages(fitLangevin(sim, spatialCovs = exampleCovs, ncores = 2))
  # the parts are the animals, not the threads, so ncores cannot change the result
  expect_identical(f1$objective, f2$objective)
  expect_identical(f1$par, f2$par)
  expect_identical(f1$estimates$natural, f2$estimates$natural)
  expect_identical(f1$conditions$add_order, 1L)
  # the number of threads of the TMB library is restored on exit
  expect_equal(as.integer(TMB::openmp(DLL = "langevinSSM_TMBExports")), 1L)

  p1 <- suppressMessages(predLangevin(f1, data = sim, spatialCovs = exampleCovs, calcSE = FALSE, ncores = 1))
  p2 <- suppressMessages(predLangevin(f1, data = sim, spatialCovs = exampleCovs, calcSE = FALSE, ncores = 2))
  expect_identical(p1$objective, p2$objective)

  set.seed(2, kind = "Mersenne-Twister", normal.kind = "Inversion")
  s1 <- suppressMessages(simLangevin(f1, data = sim, spatialCovs = exampleCovs, ncores = 1))
  set.seed(2, kind = "Mersenne-Twister", normal.kind = "Inversion")
  s2 <- suppressMessages(simLangevin(f1, data = sim, spatialCovs = exampleCovs, ncores = 2))
  expect_equal(s1, s2, tolerance = 1e-6)
  expect_equal(nlevels(s1$id), 2L)
})

test_that("the likelihood is taped in one part per animal, whatever ncores", {
  skip_on_cran()
  par <- list(beta = c(-4, 6, 5, -0.1), sigma = 5, gamma = 0.5)
  set.seed(1, kind = "Mersenne-Twister", normal.kind = "Inversion")
  sim <- suppressMessages(simLangevin(spatialCovs = exampleCovs, par = par, nbAnimals = 3, obsPerAnimal = 100,
                                      timeStep = 0.05,
                                      measurementError = list(smaj.sd = 1.5, smin.sd = 0.75, eor.lim = c(0, 180))))
  expect_identical(langevinSSM:::.lik_parts(sim), as.integer(sim$id) - 1L)
  # segments of an animal (formatData(max_dt = ...) adds 'animal') are one part
  seg <- sim; seg$animal <- seg$id; seg$id <- factor(paste0(seg$id, "_", 1 + (seq_len(nrow(seg)) %% 300 > 150)))
  expect_identical(langevinSSM:::.lik_parts(seg), as.integer(sim$id) - 1L)
  f1 <- suppressMessages(fitLangevin(sim, spatialCovs = exampleCovs, ncores = 1, calcSE = FALSE))
  f2 <- suppressMessages(fitLangevin(sim, spatialCovs = exampleCovs, ncores = 2, calcSE = FALSE))
  expect_identical(f1$objective, f2$objective)
  expect_identical(f1$estimates$random$mu$est, f2$estimates$random$mu$est)
  # the same value and gradient with 1 and 2 threads
  if (langevinSSM:::.tmb_has_openmp()) {
    old <- TMB::openmp(DLL = "langevinSSM_TMBExports"); on.exit(langevinSSM:::.restore_tmb_threads(old))
    vals <- lapply(1:2, function(nt) {
      TMB::openmp(nt, autopar = FALSE, DLL = "langevinSSM_TMBExports")
      obj <- langevinSSM:::.make_obj(f1, sim, exampleCovs)
      list(f = obj$fn(f1$par), g = obj$gr(f1$par))
    })
    expect_identical(vals[[1]]$f, vals[[2]]$f)
    expect_identical(vals[[1]]$g, vals[[2]]$g)
    expect_identical(as.numeric(vals[[1]]$f), f1$objective)
  }
  # the diagnostics' other order of the additions gives the same likelihood up to rounding
  f_alt <- langevinSSM:::.refit(f1, sim, exampleCovs, getPar(f1), add_order = 2L, calcSE = FALSE)
  expect_identical(f_alt$conditions$add_order, 2L)
  expect_equal(f_alt$objective, f1$objective, tolerance = 1e-8)
})
