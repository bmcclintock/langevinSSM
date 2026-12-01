#' Choose a fixed barrier strength
#'
#' Evaluates a grid of fixed barrier strengths (\code{lambda}) below the stability limit of the longest time step at
#' the start values, and returns the largest one at which the objective and the path are not sensitive to rounding.
#'
#' @param fit A \code{fitLangevin} object that gives \code{sigma}, \code{gamma} and the observation parameters, usually
#'   a pilot fit without the barrier (\code{lambda = 0}). Its other settings (barrier, barrier onset, interpolation,
#'   \code{scaleFactor}, \code{inner.control}, ...) are used for the evaluations.
#' @param data The \code{dataLangevin} object to be fitted (e.g. after \code{\link{trimTracks}}).
#' @param spatialCovs The spatial covariates used to fit \code{fit} (the barrier is taken from \code{fit}).
#' @param mult Multiples of the stability limit of the longest time step to evaluate. Default:
#'   \code{c(0.8, 0.4, 0.2, 0.1, 0.05)}.
#' @param ncores Threads (OpenMP) for the evaluations (the result does not depend on it). Default:
#'   \code{getOption("langevinSSM.ncores", 1)}.
#' @param maxDepth Largest distance inside the barrier (map units) of the starting path that is accepted. Default:
#'   \code{Inf} (not used).
#' @param objTol,pathTol A lambda is repeatable when the objectives with the two splits of the sums (see Details)
#'   differ by less than \code{objTol} and the paths by less than \code{pathTol} (map units). Defaults: \code{1e-4}
#'   and one thousandth of a cell of the barrier raster.
#' @param verbose Print the grid? Default: \code{TRUE}.
#'
#' @details
#' The explicit discretization of the barrier force is stable only for \code{lambda} below the stability limit
#' of a time step (see \code{lambda = "tied"} in \code{\link{fitLangevin}}). The limit falls with the length of the step,
#' so one fixed value is stable for all steps if it is below the limit of the longest step: that is the upper end of
#' the grid. Within that range, a stiff barrier with short steps can still make the path problem badly conditioned.
#' The objective is then the result of an inner optimization that is sensitive to rounding. This is tested by
#' evaluating each lambda twice: with the likelihood as used for fitting (one part per animal), and with the same
#' terms added in another order (the time steps alternately in two parts). The two give the same likelihood and differ only by
#' rounding. A lambda at which both
#' give the same objective and path is numerically well posed at the start values. The largest such lambda is the
#' stiffest wall the data can be fitted with reliably. \code{mult = 0.8} is only the first grid point below the limit.
#' The evaluations use the start values (one inner optimization each, no outer iterations): beta = 0, the path
#' \code{mu.x_pr}/\code{mu.y_pr} of \code{\link{routeTracks}} if present, and \code{sigma}, \code{gamma} and the
#' observation parameters of \code{fit}. Take this lambda before the barrier is fitted, not after: the
#' estimates of sigma and gamma change with lambda.
#'
#' @return A list with \code{lambda} (the chosen value), \code{limit} (the stability limit of the longest step) and
#'   \code{grid} (one row per value: objectives \code{f} with the sum used for fitting and \code{f_alt} added in another order,
#'   largest path difference, deepest path location inside the barrier, \code{repeatable}).
#' @seealso \code{\link{fitLangevin}}, \code{\link{checkFit}}, \code{\link{fixFolds}}, \code{\link{checkRounding}}
#' @export
chooseLambda <- function(fit, data, spatialCovs, mult = c(0.8, 0.4, 0.2, 0.1, 0.05), ncores = getOption("langevinSSM.ncores", 1L), maxDepth = Inf,
                         objTol = 1e-4, pathTol = NULL, verbose = TRUE) {
  if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
  cd <- fit$conditions
  spatialCovs <- .as_cov_list(spatialCovs)
  if (is.null(cd$barrier)) stop("'fit' has no barrier.")
  data <- class_dataLangevin(data)
  bar <- .fit_barrier(fit)
  if (is.null(pathTol)) pathTol <- 1e-3 * terra::res(bar)[1]
  p <- getPar(fit)
  limit <- .stability_limit(cd$model, p$sigma, p$gamma, max(data$dt[data$dt > 0]))
  par <- p[setdiff(names(p), c("mu", "vel", "lambda"))]
  if (!is.null(par$beta)) par$beta[] <- 0
  if (all(c("mu.x_pr", "mu.y_pr") %in% names(data))) par$mu <- cbind(data$mu.x_pr, data$mu.y_pr)
  fit0 <- fit[c("conditions", "par", "barrier")]
  at_start <- function(lam, order) {
    r <- try(.refit(fit0, data, spatialCovs, par, ncores = ncores, add_order = order, lambda = lam, foldGuard = FALSE,
                    calcSE = FALSE, control = list(iter.max = 0, eval.max = 1)), silent = TRUE)
    invisible(gc(verbose = FALSE))
    if (inherits(r, "try-error") || !is.finite(r$objective)) return(NULL)
    list(f = r$objective, mu = as.matrix(r$estimates$random$mu$est[, c("mu.x", "mu.y")]))
  }
  grid <- do.call(rbind, lapply(signif(mult * limit, 3), function(lam) {
    a <- at_start(lam, 1L); b <- at_start(lam, 2L)
    r <- data.frame(lambda = lam, f = NA_real_, f_alt = NA_real_, path_diff = NA_real_, deepest = NA_real_)
    if (!is.null(a) && !is.null(b)) {
      dep <- terra::extract(bar, a$mu)[, 1]
      r$f <- a$f; r$f_alt <- b$f; r$path_diff <- max(sqrt(rowSums((a$mu - b$mu)^2)))
      r$deepest <- max(-dep, na.rm = TRUE)                           # distance inside the barrier (barrier < 0)
    }
    r
  }))
  grid$repeatable <- is.finite(grid$f) & abs(grid$f - grid$f_alt) < objTol & grid$path_diff < pathTol
  ok <- grid[grid$repeatable, , drop = FALSE]
  if (!nrow(ok)) stop("No lambda in the grid gives the same objective and path when the sums are split ",
                      "differently at the start values; check the start values (sigma, gamma) and the data.")
  shallow <- ok[ok$deepest <= maxDepth, , drop = FALSE]
  lam <- if (nrow(shallow)) max(shallow$lambda) else max(ok$lambda)
  if (verbose) {
    cat(sprintf("chooseLambda: lambda = %g (stability limit of the longest step: %.3g; f_alt: the sum added in another order)\n",
                lam, limit))
    print(grid, row.names = FALSE)
  }
  list(lambda = lam, limit = limit, grid = grid)
}
