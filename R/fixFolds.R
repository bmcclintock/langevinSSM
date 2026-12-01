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
#' strategy: the optimum moves little when a few observations are removed. The exception is the path near a removed
#' observation, which was pulled towards it (for an outlier inside the barrier, possibly far inside, where the refit
#' can stay when nothing pulls it out). For an observation set to missing, the path between the nearest observations
#' that stay restarts on the straight line between the current estimates there (velocity: its slope), with the
#' points of the line inside the barrier moved to the nearest location half a cell from the boundary on the allowed
#' side (along the gradient of the signed distance field).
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
    reset <- match(rec$row[rec$how == "set to missing"], kept)   # their path was pulled by the removed fix
    par <- .restart_rows(par, data, reset[!is.na(reset)],
                         if (is.null(fit0$conditions$barrier)) NULL else spatialCovs[[fit0$conditions$barrier]])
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

# Starting path at the observations set to missing: their latent locations were pulled towards the removed fix
# (possibly far inside the barrier, where the refit can stay when nothing pulls them out). For each one, the rows
# between the nearest observed rows of its segment (the gap the removal leaves) restart on the straight line, in
# time, between the current estimates there, with its slope as velocity. With a barrier, the points of that line
# inside it are moved to the allowed side (.push_out).
.restart_rows <- function(par, data, rows, bar = NULL) {
  if (!length(rows) || is.null(par$mu)) return(par)
  idc <- as.character(data$id)
  tt <- stats::ave(data$dt, idc, FUN = cumsum)
  obs <- !is.na(data$x) & !is.na(data$y)
  done <- integer(0)
  for (r in sort(unique(rows))) {
    if (r %in% done) next
    k <- which(idc == idc[r])
    p <- max(k[obs[k] & k < r], -Inf); n <- min(k[obs[k] & k > r], Inf)
    if (!is.finite(p) || !is.finite(n)) next                         # not inside the segment (trimmed ends)
    g <- seq.int(p + 1L, n - 1L)
    w <- (tt[g] - tt[p]) / (tt[n] - tt[p])
    if (!all(is.finite(w))) w <- seq_along(g) / (length(g) + 1)
    mu <- cbind(par$mu[p, 1] + w * (par$mu[n, 1] - par$mu[p, 1]), par$mu[p, 2] + w * (par$mu[n, 2] - par$mu[p, 2]))
    if (!is.null(bar)) mu <- .push_out(mu, bar)
    par$mu[g, ] <- mu
    if (!is.null(par$vel) && tt[n] > tt[p]) par$vel[g, ] <- matrix((par$mu[n, ] - par$mu[p, ]) / (tt[n] - tt[p]),
                                                                    length(g), 2, byrow = TRUE)
    done <- c(done, g)
  }
  par
}

# Move points inside the barrier to the allowed side: Newton steps on the signed distance field d (positive on the
# allowed side), x <- x + (margin - d(x)) * grad d / |grad d|^2, which for an exact distance (|grad d| = 1) moves a
# point to the nearest location 'margin' (half a cell) from the boundary. Points outside the raster are left alone.
.push_out <- function(xy, bar, margin = min(terra::res(bar)) / 2, maxit = 20) {
  h <- min(terra::res(bar))
  sdf <- function(z) terra::extract(bar, z, method = "bilinear")[, 1]
  for (it in seq_len(maxit)) {
    d <- sdf(xy)
    i <- which(!is.na(d) & d < margin / 2)
    if (!length(i)) break
    z <- xy[i, , drop = FALSE]
    gx <- (sdf(cbind(z[, 1] + h, z[, 2])) - sdf(cbind(z[, 1] - h, z[, 2]))) / (2 * h)
    gy <- (sdf(cbind(z[, 1], z[, 2] + h)) - sdf(cbind(z[, 1], z[, 2] - h))) / (2 * h)
    g2 <- gx^2 + gy^2
    ok <- is.finite(g2) & g2 > 1e-8
    if (!any(ok)) break
    step <- (margin - d[i[ok]]) / g2[ok]
    xy[i[ok], ] <- z[ok, , drop = FALSE] + cbind(step * gx[ok], step * gy[ok])
  }
  xy
}
