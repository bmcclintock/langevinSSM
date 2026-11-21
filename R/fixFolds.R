#' Remove folds and jumps from a fit
#'
#' Repeats \code{\link{checkFit}} -> \code{\link{dropFixes}} -> refit until no folds or jumps remain, starting each
#' refit from the previous estimates (path included). The model settings (barrier, lambda, interpolation, priors,
#' map, ...) are taken from \code{fit}.
#'
#' @param fit A \code{fitLangevin} object.
#' @param data The \code{dataLangevin} object used to fit the model.
#' @param spatialCovs The covariates used to fit the model.
#' @param maxRounds Largest number of refits. Default: 10.
#' @param maxDropFrac Stop when more than this fraction of the observations has been removed. Default: 0.02.
#' @param maxPerSegment Number of observations removed for a fold or jump from one segment after which a further
#'   fold or jump in that segment drops the segment as a whole. Default: 2.
#' @param minObs Segments left with fewer observed locations are dropped, see \code{\link{dropFixes}}. Default: 2.
#' @param ncores Threads (OpenMP) for the refits and the checks (the result does not depend on it). Default: the
#'   value used for \code{fit}, \code{fit$conditions$ncores}.
#' @param minSupport Smallest probability in the allowed area for the barrier check, passed to \code{\link{checkFit}}.
#'   Default: 0.01.
#' @param verbose Logical. Print progress? Default: \code{TRUE}.
#'
#' @details
#' Refits use \code{foldGuard = TRUE}. Each round removes, for every segment with a potential fold or jump, the one
#' observation \code{\link{checkFit}} reports as carrying it (set to missing inside a segment, see
#' \code{\link{dropFixes}}), and every observation inside the barrier beyond its error. GPS fixes (with \code{x.err})
#' are treated like other fixes: a fold or jump at a precise fix is a failure of the path approximation there, not a
#' location error, but removing that one fix is a far smaller loss than dropping its segment. A segment that folds or
#' jumps again after \code{maxPerSegment} observations were removed from it for a fold or jump is dropped as a whole:
#' some segments (a poor tag, or a track along a fjord narrower than the covariates resolve) keep folding wherever the
#' next fix is. Observations removed because they lie inside the barrier do not count towards \code{maxPerSegment}:
#' they say nothing about whether the segment folds. A typical run removes a handful of observations; if many are
#' needed, the barrier may be too stiff (see \code{lambdaSuggested} in \code{\link{checkFit}}) or, less often, the
#' habitat force may make the segments fold (column \code{habitat} of \code{$folds} in \code{\link{checkFit}};
#' see \code{\link{smoothCovs}}), and the loop stops with a message.
#'
#' Removing a few influential, poorly located observations and refitting is the usual remedy when a
#' state-space model of tracking data fails to converge or gives a non-positive-definite Hessian. Starting each refit at the previous estimates is a continuation
#' strategy: the optimum moves little when a few observations are removed.
#'
#' All checks and refits use \code{ncores} threads. The likelihood is taped in one part per animal and the parts are
#' always added in the same order (see \code{\link{fitLangevin}}), so the fixes removed and the final fit do not depend
#' on \code{ncores}.
#'
#' @return A list with \code{fit} (the final \code{fitLangevin} object), \code{data} (the data it was fitted to),
#'   \code{check} (its \code{\link{checkFit}} result), \code{dropped} (the observations removed, by round, with how
#'   and why: \code{cause} \code{"fold"}, \code{"jump"}, \code{"inside"}, \code{"fold or jump again"} or \code{"too short"}) and
#'   \code{ok}.
#'
#' @seealso \code{\link{checkFit}}, \code{\link{dropFixes}}
#' @export
fixFolds <- function(fit, data, spatialCovs, maxRounds = 10, maxDropFrac = 0.02, maxPerSegment = 2, minObs = 2,
                     ncores = fit$conditions$ncores, minSupport = 0.01, verbose = TRUE) {
  if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
  data <- class_dataLangevin(data)
  n_obs <- sum(!is.na(data$x))
  dropped <- NULL
  for (round in 0:maxRounds) {
    chk <- checkFit(fit, data, spatialCovs, ncores = ncores, minSupport = minSupport, verbose = FALSE)
    if (verbose) cat(sprintf("round %d: objective %.4f | code %d | folds %d | jumps %d | suspects %d | %.0f s\n", round,
                             fit$objective, fit$convergence, sum(chk$folds$min_eig < 1e-3 | chk$folds$edge),
                             if (is.null(chk$jumps)) 0 else sum(chk$jumps$jump), nrow(chk$suspects), chk$time))
    if (chk$ok) break
    if (!nrow(chk$suspects)) {
      if (verbose) cat("No observation to remove: the potential problem does not seem to be caused by single observations (see the check).\n")
      break
    }
    if (round == maxRounds) break
    sus <- chk$suspects
    sus_id <- as.character(sus$id)
    fj <- sus$cause != "inside"                                      # fold or jump (not a fix inside the barrier)
    n_before <- table(factor(dropped$id[dropped$cause != "inside"], levels = unique(sus_id)))[sus_id]   # earlier fold/jump removals
    again <- unique(sus_id[fj & n_before >= maxPerSegment])          # keeps folding wherever the next fix is: drop the segment
    rows <- sus$row[!sus_id %in% again]
    new <- dropFixes(data, rows, minObs = minObs, keepGPS = FALSE, segments = again)
    rec <- attr(new, "dropped")
    if (is.null(rec) || !nrow(rec)) { if (verbose) cat("Nothing could be removed (see the check).\n"); break }
    rec$cause <- ifelse(rec$id %in% again, "fold or jump again", sus$cause[match(rec$row, sus$row)])
    rec$cause[is.na(rec$cause)] <- "too short"                         # segment left with < minObs observations
    rec$round <- round + 1
    if (n_obs - sum(!is.na(new$x)) > maxDropFrac * n_obs) {              # observations removed (whole segments included)
      if (verbose) { cat("Not removed (the limit would be exceeded):\n"); print(rec, row.names = FALSE)
        cat(sprintf(paste0("More than %.0f%% of the observations would be removed: stopping. A softer barrier, or ",
                           "if checkFit attributes the folds to the habitat force, smoothed covariates (smoothCovs), may help.\n"), 100 * maxDropFrac)) }
      break
    }
    dropped <- rbind(dropped, rec)
    if (verbose) print(rec, row.names = FALSE)
    par <- getPar(fit)
    fit0 <- fit[c("conditions", "par")]                              # .refit needs only the settings
    kept <- attr(new, "kept_rows")
    par$mu <- par$mu[kept, , drop = FALSE]
    if (!is.null(par$vel)) par$vel <- par$vel[kept, , drop = FALSE]
    data <- new
    fit <- NULL; invisible(gc(verbose = FALSE))                     # free the previous fit's model memory first
    fit <- .refit(fit0, data, spatialCovs, par, ncores = if (is.null(ncores)) 1L else ncores)
    invisible(gc(verbose = FALSE))
  }
  if (verbose) print(chk)
  list(fit = fit, data = data, check = chk, dropped = dropped, ok = chk$ok)
}

# refit with the settings of 'fit' (fold guard on)
.refit <- function(fit, data, spatialCovs, par, ncores = 1L, add_order = .cond_add_order(fit$conditions), ...) {
  cd <- fit$conditions
  lam <- switch(if (is.null(cd$lambda_mode)) "none" else cd$lambda_mode,
                tied = "tied", estimate = "estimate", fixed = cd$lambda_report, none = NULL)
  args <- list(data = data, model = cd$model, obs_dist = cd$obs_dist, spatialCovs = spatialCovs, barrier = cd$barrier,
               par = par, lambda = lam, barrierOnset = cd$barrierOnset, prior = cd$prior, map = cd$map, coord = cd$coord,
               scaleFactor = cd$scaleFactor, grad = .cond_grad(cd), smoothGradient = cd$smoothGradient,
               npoints = cd$npoints, curweight = cd$curweight, zetaScale = cd$zetaScale, hessian = cd$hessian,
               silent = cd$silent, method = cd$method, optMethod = if (is.null(cd$optMethod)) "nlminb" else cd$optMethod, inner.control = cd$inner.control, control = cd$control,
               calcSE = isTRUE(cd$calcSE), ncores = ncores, foldGuard = TRUE)
  args <- utils::modifyList(args, list(...))
  .with_add_order(add_order, suppressMessages(suppressWarnings(do.call(fitLangevin, args))))
}
