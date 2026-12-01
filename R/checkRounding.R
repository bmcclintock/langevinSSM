#' Check that the optimum of a fit is not sensitive to rounding
#'
#' Refits the model, starting at the estimate of \code{fit}, with the terms of the likelihood added in another
#' order, and compares the objective and the path.
#'
#' @param fit A \code{fitLangevin} object (e.g. \code{fixFolds(...)$fit}).
#' @param data The \code{dataLangevin} object used to fit the model.
#' @param spatialCovs The covariates used to fit the model.
#' @param ncores Threads (OpenMP) for the refit and the gradients (the result does not depend on it). Default:
#'   \code{getOption("langevinSSM.ncores", 1)}.
#' @param objTol,pathTol The fits agree when the objectives differ by less than \code{objTol} and the paths by less
#'   than \code{pathTol} (map units). Defaults: \code{1e-3} and 1.
#' @param gradTol As in \code{\link{checkFit}}: "false convergence" with every gradient at most \code{gradTol} counts
#'   as converged (\code{nlminb} started at an optimum often cannot improve on it and says so). Default: 0.05.
#' @param verbose Print the comparison? Default: \code{TRUE}.
#'
#' @details
#' A fit does not depend on the number of threads: the likelihood is taped in one part per animal and the parts are
#' always added in the same order (see \code{\link{fitLangevin}}). What can still matter is rounding (e.g. another
#' machine, compiler or BLAS). The refit adds the same terms in another order (the time steps alternately in two
#' parts), so its objective differs from that of \code{fit} by rounding only. Where the
#' latent path has a single, well-defined optimum this changes nothing. If the path has two optima close together (a
#' fold, see \code{\link{checkFit}}), rounding can be enough to put the inner optimization on the other one: the refit
#' then moves to another objective or path, and the fit is not reliable even though it is reproducible. The refit
#' starts at the estimate, so it tests the optimum itself, not the route the optimizer took to it.
#'
#' @return A list with \code{ok} (all checks passed), \code{fit} (the refit), \code{objective_diff}, \code{path_diff}
#'   (largest distance between the paths, map units) and \code{checks} (named logical vector: \code{converged},
#'   \code{same_objective}, \code{same_path}).
#' @seealso \code{\link{checkFit}}, \code{\link{fixFolds}}, \code{\link{chooseLambda}}
#' @export
checkRounding <- function(fit, data, spatialCovs, ncores = getOption("langevinSSM.ncores", 1L), objTol = 1e-3, pathTol = 1, gradTol = 0.05,
                          verbose = TRUE) {
  if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
  data <- class_dataLangevin(data)
  ord <- .cond_add_order(fit$conditions); alt <- if (ord == 1L) 2L else 1L
  at_opt <- function(f) {
    g <- f$max_gradient
    isTRUE(f$convergence == 0) || (isTRUE(grepl("false convergence", f$message)) && is.finite(g) && g <= gradTol)
  }
  m1 <- as.matrix(fit$estimates$random$mu$est[, c("mu.x", "mu.y")])
  f1 <- fit$objective
  g1 <- .fit_max_grad(fit, data, spatialCovs, ncores)
  fn <- .refit(fit[c("conditions", "par", "barrier")], data, spatialCovs, getPar(fit), ncores = ncores, add_order = alt,
               foldGuard = if (is.null(fit$conditions$foldGuard)) TRUE else fit$conditions$foldGuard)
  m2 <- as.matrix(fn$estimates$random$mu$est[, c("mu.x", "mu.y")])
  gn <- .fit_max_grad(fn, data, spatialCovs, ncores)
  od <- abs(f1 - fn$objective); pd <- max(sqrt(rowSums((m1 - m2)^2)))
  chk <- c(converged = at_opt(list(convergence = fit$convergence, message = fit$message, max_gradient = g1)) &&
             at_opt(list(convergence = fn$convergence, message = fn$message, max_gradient = gn)),
           same_objective = od < objTol, same_path = pd < pathTol)
  if (verbose) {
    cat(sprintf("checkRounding: fit %.4f (code %d, largest gradient %.2g) | terms added in another order, started there: %.4f (code %d, largest gradient %.2g)\n",
                f1, fit$convergence, g1, fn$objective, fn$convergence, gn))
    cat(sprintf("  objective difference %.2e | largest path difference %.3g\n", od, pd))
    print(chk)
  }
  list(ok = all(chk), fit = fn, objective_diff = od, path_diff = pd, checks = chk)
}

# objective and gradient of the objective at the estimate of 'fit' (with the parts of 'fit')
.fit_fn_grad <- function(fit, data, spatialCovs, ncores = 1L) {
  old <- .set_tmb_threads(.check_ncores(ncores)); on.exit(.restore_tmb_threads(old), add = TRUE)
  obj <- .make_obj(fit, data, spatialCovs)
  on.exit(try(TMB::FreeADFun(obj), silent = TRUE), add = TRUE)
  x <- fit$par[names(fit$par) %in% unique(names(obj$par))]
  f <- try(as.numeric(obj$fn(x)), silent = TRUE)
  g <- try(as.numeric(obj$gr(x)), silent = TRUE)
  list(fn = if (inherits(f, "try-error")) NaN else f, gr = if (inherits(g, "try-error")) NaN else g)
}

# largest absolute gradient of the objective at the estimate of 'fit'
.fit_max_grad <- function(fit, data, spatialCovs, ncores = 1L) {
  g <- .fit_fn_grad(fit, data, spatialCovs, ncores)$gr
  if (!length(g)) 0 else if (any(!is.finite(g))) NaN else max(abs(g))
}
