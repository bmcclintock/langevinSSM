#' Smooth habitat covariates
#'
#' Smooths every habitat layer of \code{spatialCovs} with a Gaussian kernel of standard
#' deviation \code{sd} and re-scales the layers. Smoothing is a modelling choice (the spatial scale at which
#' animals respond to the habitat), not a routine step: it is usually not needed for a stable fit, and it changes
#' the meaning of the habitat coefficients.
#'
#' @param spatialCovs Covariates, as for \code{\link{fitLangevin}} (a named list of \code{SpatRaster} objects).
#' @param sd Standard deviation of the Gaussian kernel (map units), the same for all habitat layers.
#' @param rescale Logical. Center and scale each smoothed layer (\code{terra::scale})? Default: \code{TRUE}.
#'
#' @details
#' The habitat force in a Langevin model is the gradient of the covariates, and the Laplace approximation of the
#' latent path depends on its curvature. Strong local curvature (e.g. depth along a steep shelf break) can
#' contribute to the latent path of a track segment having two optima (a fold, see \code{\link{checkFit}}).
#' Whether it does depends on the model at the estimate (the habitat coefficients, the movement parameters, the
#' time steps and the observation errors), not on the covariate rasters alone, so there is no general threshold
#' on how smooth a covariate has to be. \code{\link{checkFit}} reports for every segment that folds whether the
#' habitat force is what makes it fold (column \code{habitat} of \code{$folds}).
#'
#' In practice folds are usually caused by a few poorly located observations near the barrier, and removing them
#' (\code{\link{fixFolds}}) is enough. Smoothing may help when folds remain after that and \code{checkFit}
#' attributes them to the habitat force, or when a smoothed covariate is wanted for ecological reasons (smoothing
#' with a Gaussian kernel is a common way to represent the spatial scale at which animals respond to a
#' covariate). Choose \code{sd} as that scale, a few raster cells or more; compare the fits with and without
#' smoothing before relying on it.
#'
#' A common kernel is used for all layers, which keeps the layers comparable. Smoothing changes the covariates
#' and therefore the meaning of their coefficients (e.g. depth averaged over several km instead of depth at the
#' location), which can change the estimates considerably: report the kernel (\code{attr(, "smooth_sd")}) with
#' the results.
#'
#' @return \code{spatialCovs} with smoothed layers (names kept), with attribute \code{"smooth_sd"}
#'   (the kernel sd).
#' @seealso \code{\link{checkFit}}
#' @export
smoothCovs <- function(spatialCovs, sd, rescale = TRUE) {
  spatialCovs <- .as_cov_list(spatialCovs)
  if (missing(sd) || !is.numeric(sd) || length(sd) != 1 || !is.finite(sd) || sd <= 0)
    stop("'sd' (the kernel standard deviation, map units) must be a single positive number.")
  for (nm in names(spatialCovs)) {
    r <- spatialCovs[[nm]]
    k <- terra::focalMat(r, sd, "Gauss")
    out <- terra::focal(r, k, fun = "sum", na.rm = TRUE) / terra::focal(r * 0 + 1, k, fun = "sum", na.rm = TRUE)
    if (rescale) out <- terra::scale(out)
    names(out) <- nm
    spatialCovs[[nm]] <- out
  }
  attr(spatialCovs, "smooth_sd") <- sd
  spatialCovs
}

#' Remove observations inside the barrier that the error distribution cannot explain, and (optionally) trim poorly located track ends
#'
#' @param data A \code{dataLangevin} object.
#' @param barrier Optional barrier: the signed distance field of \code{\link{prepBarrier}} (positive = allowed).
#'   If given, observations inside the barrier whose error distribution puts less than \code{minSupport} within
#'   \code{tolerance} of the allowed area are removed (see Details). Default: \code{NULL} (none removed).
#' @param minSupport Smallest probability that the observation error distribution of an observation inside the
#'   barrier may put in the allowed area (\code{barrier > 0}); observations with less are removed. A probability, so
#'   it does not depend on the map units. Used only with \code{barrier}. Default: 0.01.
#' @param obsError The observation error model: a \code{fitLangevin} object (its \code{obs_dist} and observation
#'   parameters, e.g. of a pilot fit), an \code{\link{obsError}} object (e.g. \code{obsError(par = getPar(pilot),
#'   obs_dist = "t")}), or a list of observation parameters (Gaussian errors). Default: \code{NULL} (Gaussian, the
#'   reported errors as they are).
#' @param tolerance Distance (map units) into the barrier that still counts as allowed when the support is computed.
#'   Default: \code{NULL}, i.e. the barrier onset of \code{obsError} if it is a fit (\code{barrierOnset} of
#'   \code{\link{fitLangevin}}), and at least one cell of \code{barrier}.
#' @param anchorQuantile Trim each segment to start and end at an anchor fix (see Details): error ellipses with a
#'   semi-major axis up to this quantile of all semi-major axes count as anchors. Default: \code{NULL} (no trimming).
#' @param anchorLC Location classes that count as anchor fixes when trimming. Default: \code{c("G", "3", "2", "1")}.
#' @param minObs Segments left with fewer observed locations are dropped. Default: 2.
#' @param verbose Logical. Print a summary? Default: \code{TRUE}.
#'
#' @details
#' With the defaults nothing is removed (except segments with fewer than \code{minObs} observed locations).
#' Both steps are case-dependent and have to be switched on: the first with \code{barrier}, the second with
#' \code{anchorQuantile}. To split tracks at long gaps, use \code{max_dt} in \code{\link{formatData}}.
#'
#' \strong{Observations inside the barrier} (\code{barrier}). The model explains an observation by a latent location
#' in the allowed area plus an observation error. An observation inside the barrier is consistent with the model as
#' long as its error distribution reaches the allowed area: a fix 3 km inland with a 10 km error ellipse is fine,
#' a fix 3 km inland with a 50 m GPS error is not. When the error distribution puts (almost) nothing in the allowed
#' area (a lake or river that is land in the coastline polygons, or a gross location error), the path cannot reach
#' the observation without crossing the wall; it is held deep inside next to it at any barrier strength and the
#' neighboring segments fold (see \code{\link{checkFit}}). Such observations are removed as in
#' \code{\link{dropFixes}}: set to missing inside a segment (the time step stays and the path is estimated there
#' from the neighboring observations, which are in or near the allowed area), trimmed at a segment end. The track is
#' not split: splitting would discard the information the movement model carries across the removed fix, and every
#' new segment end is held by a single observation, the most common place for a fold.
#'
#' The model itself allows the latent location some way into the barrier: with an onset length \eqn{\ell}
#' (\code{barrierOnset}) the barrier force rises from zero over the first \eqn{\ell}, and the barrier raster is only
#' accurate to about a cell. The support is therefore computed for the area within \code{tolerance} of the allowed
#' area (by default the onset of the fit, at least one cell), and only observations more than \code{tolerance}
#' inside are candidates. Without it, precise fixes (GPS) a few hundred metres inside a coarse coastline are
#' removed in large numbers (narwhal example: 940 observations, 852 of them GPS fixes with a median depth of 420 m
#' at 820 m cells, against 7 with the 5 km onset of the fit).
#'
#' The support in the allowed area is computed by \code{\link{obsSupport}}: the probability, under the observation
#' error model of \code{\link{fitLangevin}} (error ellipse or \code{x.err}/\code{y.err}; Gaussian, t or pseudo-Huber
#' distribution, \code{obs_dist}; parameters from \code{obsError}), that the true location lies where
#' \code{barrier > 0}. It is the complement of \code{restricted_density} in \code{\link{maskLeakage}}: the
#' observations removed are those \code{maskLeakage(data, barrier, level = 1 - minSupport, coord = c("x", "y"),
#' obsError = )} reports inside the barrier.
#'
#' The error model matters: \code{x.err}/\code{y.err} are often nominal (e.g. a GPS error of 50 km scaled by an
#' estimated \code{tau} of 0.01), and with the reported values no such fix would ever be removed; a t or pseudo-Huber
#' error has heavier tails than the Gaussian and reaches further. Pass a pilot fit as \code{obsError} to use the
#' error model that will be fitted.
#'
#' \strong{Poorly located track ends} (\code{anchorQuantile}). The first and last latent locations of a track segment
#' are held by their own observation only. A poor Argos fix there (class A, B or 0 with a large error ellipse), next
#' to the barrier, lets the start or end of the path sit on either side of the barrier, which is the most common cause of a
#' fold (see \code{\link{checkFit}}). Each segment is then trimmed to start and end at an anchor fix: a fix with
#' \code{x.err} (e.g. GPS), a location class in \code{anchorLC}, or an error ellipse with semi-major axis at most
#' the \code{anchorQuantile} quantile.
#'
#' Anchor trimming removes observations before any problem is seen, and can remove many (several per cent of the
#' observations in tracks split at short gaps). \code{\link{fixFolds}} trims a segment end only where a fold or
#' jump is actually found, so \code{anchorQuantile} is best left off unless the same ends keep folding.
#'
#' Argos locations of class A, B and 0 have errors of several kilometres, and implausible locations, e.g. on land for a marine animal, are routinely removed before fitting.
#'
#' @return The trimmed \code{dataLangevin} object, with attributes \code{"trimmed"} (observations trimmed from
#'   segment ends) and \code{"inside"} (observations removed inside the barrier, with columns \code{depth}, the
#'   distance inside the barrier in map units, \code{support}, the probability within \code{tolerance} of the
#'   allowed area, and \code{how}, as in \code{\link{dropFixes}}).
#' @seealso \code{\link{formatData}} (\code{max_dt}), \code{\link{obsSupport}}, \code{\link{maskLeakage}},
#'   \code{\link{checkFit}}, \code{\link{dropFixes}}
#' @export
trimTracks <- function(data, barrier = NULL, minSupport = 0.01, obsError = NULL, tolerance = NULL, anchorQuantile = NULL,
                       anchorLC = c("G", "3", "2", "1"), minObs = 2, verbose = TRUE) {
  data <- class_dataLangevin(data)
  if (!is.numeric(minSupport) || length(minSupport) != 1 || minSupport < 0 || minSupport > 1)
    stop("'minSupport' must be a probability (a number between 0 and 1).")
  if (!is.null(anchorQuantile) && (!is.numeric(anchorQuantile) || anchorQuantile < 0 || anchorQuantile > 1))
    stop("'anchorQuantile' must be a number between 0 and 1.")
  n0 <- nrow(data); s0 <- length(unique(data$id))
  removed_inside <- data[0, , drop = FALSE]
  if (!is.null(barrier)) {
    inl <- .inside_rows(data, barrier, minSupport, obsError, tolerance)
    if (length(inl)) {
      removed_inside <- data[inl, , drop = FALSE]
      removed_inside$depth <- attr(inl, "depth"); removed_inside$support <- attr(inl, "support")
      data <- dropFixes(data, inl, minObs = minObs, keepGPS = FALSE)
      removed_inside$how <- attr(data, "dropped")$how[match(as.integer(inl), attr(data, "dropped")$row)]
      attr(data, "dropped") <- NULL; attr(data, "kept_rows") <- NULL
    }
    if (verbose) cat(sprintf(paste0("trimTracks: %d observations more than %g inside the barrier with < %g of their error ",
                                    "distribution within %g of the allowed area removed\n"),
                             nrow(removed_inside), attr(inl, "tolerance"), minSupport, attr(inl, "tolerance")))
  }
  removed <- data[0, , drop = FALSE]
  if (!is.null(anchorQuantile)) {
    obs <- !is.na(data$x) & !is.na(data$y)
    ell <- obs & !is.na(data$smaj)
    cut <- if (any(ell)) unname(stats::quantile(data$smaj[ell], anchorQuantile)) else Inf
    good_lc <- if ("lc" %in% names(data)) as.character(data$lc) %in% anchorLC else FALSE
    anchor <- obs & (!is.na(data$x.err) | good_lc | (ell & data$smaj <= cut))
    keep <- rep(FALSE, nrow(data))
    for (k in split(seq_len(nrow(data)), as.character(data$id))) {
      a <- which(anchor[k]); if (length(a)) keep[k[min(a):max(a)]] <- TRUE
    }
    removed <- data[!keep & obs, , drop = FALSE]
    data <- .reset_ids(.keep_rows(data, keep))
  }
  nobs <- stats::ave(as.integer(!is.na(data$x)), as.character(data$id), FUN = sum)
  data <- .reset_ids(.keep_rows(data, nobs >= minObs))
  if (verbose) cat(sprintf("trimTracks: %d rows, %d tracks -> %d rows, %d segments (%d observations trimmed from segment ends)\n",
                           n0, s0, nrow(data), length(unique(data$id)), nrow(removed)))
  attr(data, "trimmed") <- removed
  attr(data, "inside") <- removed_inside
  data
}

#' Remove the observations that cause folds or jumps
#'
#' @param data A \code{dataLangevin} object.
#' @param x A \code{checkLangevin} object from \code{\link{checkFit}} (its \code{suspects} are removed), or row
#'   numbers of \code{data}.
#' @param minObs Segments left with fewer observations are dropped. Default: 2.
#' @param keepGPS Logical. Never remove fixes with \code{x.err} (GPS)? Default: \code{TRUE}.
#' @param segments Character vector of segment ids to drop as a whole (used by \code{\link{fixFolds}} for a
#'   segment that folds again after a fix was removed from it). Default: none.
#'
#' @details
#' An observation inside a segment is set to missing (its time step stays, so the path is still estimated
#' there). An observation that is the first or last of its segment is removed together with the rows beyond it
#' (an unobserved end is held by nothing and would only move the fold); prediction times between it and the next
#' observation stay. Several observations of one segment can be removed at once.
#'
#' Removing the few observations that make a state-space fit fail, and refitting, is standard practice for
#' error-prone tracking data.
#'
#' @return \code{data} without the observations, with attributes \code{"dropped"} (what was removed and how) and
#'   \code{"kept_rows"} (rows of the input that remain).
#' @seealso \code{\link{checkFit}}
#' @export
dropFixes <- function(data, x = integer(0), minObs = 2, keepGPS = TRUE, segments = NULL) {
  data <- class_dataLangevin(data)
  rows <- if (inherits(x, "checkLangevin")) x$suspects$row else as.integer(x)
  if (keepGPS && "x.err" %in% names(data)) rows <- rows[is.na(data$x.err[rows])]
  rows <- sort(unique(rows[rows >= 1 & rows <= nrow(data)]))
  idc <- as.character(data$id)
  obs <- !is.na(data$x) & !is.na(data$y)
  rows <- rows[obs[rows]]
  rec <- NULL
  keep <- !(idc %in% segments)
  for (sg in intersect(segments, idc)) {
    k <- which(idc == sg)
    rec <- rbind(rec, data.frame(row = k[1], id = sg, date = data$date[k[1]], lc = NA,
                                 how = sprintf("segment dropped (%d observations)", sum(obs[k]))))
  }
  rows <- rows[keep[rows]]
  for (sg in unique(idc[rows])) {
    k <- which(idc == sg)
    r <- intersect(rows, k)
    o <- setdiff(k[obs[k]], r)                                      # the observations that stay
    how <- if (!length(o)) rep("segment dropped (no observations left)", length(r))
           else ifelse(r < min(o), "segment start trimmed", ifelse(r > max(o), "segment end trimmed", "set to missing"))
    if (!length(o)) keep[k] <- FALSE
    if (any(r < min(o, Inf))) keep[k[k <= max(r[r < min(o)])]] <- FALSE   # the start up to the last removed fix before the first kept one
    if (any(r > max(o, -Inf))) keep[k[k >= min(r[r > max(o)])]] <- FALSE  # the end from the first removed fix after the last kept one
    inner <- r[how == "set to missing"]
    for (cl in intersect(c("x", "y", "smaj", "smin", "eor", "x.err", "y.err"), names(data))) data[inner, cl] <- NA
    rec <- rbind(rec, data.frame(row = r, id = sg, date = data$date[r],
                                 lc = if ("lc" %in% names(data)) as.character(data$lc[r]) else NA, how = how))
  }
  kept <- which(keep)
  data <- .reset_ids(.keep_rows(data, keep))
  nobs <- stats::ave(as.integer(!is.na(data$x)), as.character(data$id), FUN = sum)
  for (sg in unique(as.character(data$id[nobs < minObs]))) {         # too short to estimate a path: recorded too
    k <- which(as.character(data$id) == sg)
    rec <- rbind(rec, data.frame(row = kept[k[1]], id = sg, date = data$date[k[1]], lc = NA,
                                 how = sprintf("segment dropped (%d observation(s) left, minObs = %d)", nobs[k[1]], minObs)))
  }
  kept <- kept[nobs >= minObs]
  data <- .reset_ids(.keep_rows(data, nobs >= minObs))
  attr(data, "dropped") <- rec
  attr(data, "kept_rows") <- kept     # rows of the input that remain (to subset a starting path)
  data
}

# keep rows while preserving the dataLangevin attributes
.keep_rows <- function(d, keep) {
  att <- attributes(d)
  out <- d[keep, , drop = FALSE]
  for (a in setdiff(names(att), c("names", "row.names"))) attr(out, a) <- att[[a]]
  rownames(out) <- NULL
  out
}

# id as a factor in order of appearance, unused levels dropped, dt = 0 at the first row of each track
.reset_ids <- function(d) {
  idc <- as.character(d$id)
  d$id <- factor(idc, levels = unique(idc))
  d$dt[!duplicated(idc)] <- 0
  d
}

# Outer optimization with a fold guard: points where the inner Hessian is not positive definite (margin eigTol) are
# rejected (objective Inf), so the line search shortens the step instead of following the Laplace approximation
# to a fold edge. The best finite point is kept, and the optimizer restarts from it after an error or a failure
# (nlminb: false convergence; nloptr: negative status), or after a stop next to rejected points with a gradient
# above gradTol (the threshold of checkFit's large-gradient check). 'run(x, fn, gr, left)' runs one optimization from x with at
# most 'left' iterations (nlminb) or evaluations (nloptr) and returns list(convergence, message, iterations,
# evaluations); 'budget' is the total over restarts.
.guarded_opt <- function(obj, run, budget, eigTol = 1e-3, maxRestarts = 5, gradTol = 0.1) {
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Package 'Matrix' is required for foldGuard = TRUE.")
  ee <- obj$env
  best <- new.env(); best$f <- Inf; best$x <- obj$par; best$blocked <- 0L; best$armed <- FALSE; best$rejected <- NULL
  # One Cholesky factor of the inner Hessian's pattern, analysed once and refactorized in place (as TMB's own inner
  # Newton does) at every point: H - eigTol * I is positive definite iff the factorization succeeds. Not
  # Matrix::Cholesky(H - eigTol * I): when that fails (every rejected point) Matrix (<= 1.7-x) signals the error
  # before freeing the CHOLMOD factor it has just computed, so each rejected point leaked a whole factor (C memory,
  # invisible to gc(); hundreds of MB per fit in loops of fits with fixFolds / foldGuard).
  chol_L <- NULL
  pd_ok <- function() {
    if (!length(ee$random)) return(TRUE)
    H <- try(ee$spHess(ee$last.par, random = TRUE), silent = TRUE)
    if (inherits(H, "try-error")) return(FALSE)
    .pd_margin(H, eigTol, chol_L, function(L) chol_L <<- L)
  }
  # the guard is armed at the first point that passes it: with poor start values the path problem can be
  # indefinite everywhere at first, and rejecting every point would leave nothing to start from
  fn <- function(x) {
    kb <- ee$last.par.best; kv <- ee$value.best
    v <- suppressWarnings(as.numeric(obj$fn(x)))
    ok <- !is.finite(v) || pd_ok()
    if (is.finite(v) && ok && !best$armed) { best$armed <- TRUE; best$f <- Inf }   # keep only guarded points from here
    if (is.finite(v) && !ok && best$armed) {
      ee$last.par.best <- kb; ee$value.best <- kv     # TMB starts the next inner solve here: keep it off the fold
      best$blocked <- best$blocked + 1L; best$rejected <- x
      return(Inf)
    }
    best$rejected <- NULL
    if (is.finite(v) && v < best$f) { best$f <- v; best$x <- x }
    v
  }
  # nloptr asks for the gradient at every point, also at a rejected one (nlminb does not). Computing it there would
  # redo the inner optimization on the fold and move TMB's next inner start onto it, so 0 is returned instead (the
  # objective, Inf, already makes the line search shorten the step)
  gr <- function(x) {
    if (!is.null(best$rejected) && identical(x, best$rejected)) return(numeric(length(x)))
    g <- suppressWarnings(obj$gr(x))
    if (!all(is.finite(g))) stop("non-finite gradient")
    g
  }
  x <- obj$par; it <- 0; ev <- c("function" = 0, gradient = 0); restarts <- 0; f_last <- Inf; r <- NULL
  repeat {
    blocked0 <- best$blocked
    r <- try(run(x, fn, gr, max(budget - it, 1)), silent = TRUE)
    if (inherits(r, "try-error")) {
      r <- list(convergence = 1, message = paste("error:", conditionMessage(attr(r, "condition"))), iterations = 0,
                evaluations = c("function" = 0, gradient = 0))
    }
    it <- it + r$iterations; ev <- ev + r$evaluations
    # a "successful" stop right after rejected points with a large gradient is a stop at the guard, not an optimum
    # (NLopt then reports e.g. xtol_rel reached; nlminb usually reports false convergence)
    if (r$convergence == 0 && best$blocked > blocked0) {
      g <- try(suppressWarnings(obj$gr(best$x)), silent = TRUE)
      mg <- if (inherits(g, "try-error")) NaN else max(abs(g))
      if (!is.finite(mg) || mg > gradTol) {
        r$convergence <- 1
        r$message <- sprintf("stopped at the fold guard (largest absolute gradient %.3g); last message: %s", mg, r$message)
      }
    }
    if (r$convergence == 0 || it >= budget) break
    if (!(f_last - best$f > 1e-6) || restarts >= maxRestarts) break      # no progress since the last restart
    f_last <- best$f; restarts <- restarts + 1; x <- best$x
  }
  if (!is.finite(best$f)) stop("No finite objective value found with foldGuard = TRUE.")
  obj$fn(best$x)                                                           # leave the object at the best point
  par <- best$x; names(par) <- names(obj$par)
  list(par = par, objective = best$f, convergence = r$convergence, message = r$message, iterations = it,
       evaluations = ev, restarts = restarts, guard_blocks = best$blocked)
}

# Is H - eigTol * I positive definite? One Cholesky factor of the pattern of H (built from a positive definite
# matrix with that pattern) is analysed once and then refactorized in place with H by TMB's updateCholesky, which
# returns FALSE instead of erroring when the matrix is not positive definite and allocates nothing new.
# Matrix::Cholesky(H - eigTol * I) cannot be used here: on failure (every rejected point of the fold guard) Matrix
# (<= 1.7-x) signals the error before freeing the CHOLMOD factor it has just computed, so each call leaked a whole
# factor -- C memory, invisible to gc(), hundreds of MB per fit in loops of fits with foldGuard / fixFolds.
.pd_margin <- function(H, eigTol, L = NULL, keep = function(L) NULL) {
  H <- methods::as(methods::as(H, "symmetricMatrix"), "CsparseMatrix")
  if (is.null(L) || !identical(dim(L), dim(H)) || !isTRUE(attr(L, "lssm_nnz") == length(H@x))) {
    hp <- H; hp@x[] <- 0; Matrix::diag(hp) <- 1      # positive definite, same pattern (as TMB's newton())
    L <- Matrix::Cholesky(hp, super = TRUE, LDL = FALSE)
    attr(L, "lssm_nnz") <- length(H@x)
    keep(L)
  }
  upd <- utils::getFromNamespace("updateCholesky", "TMB")
  ok <- tryCatch(upd(L, H, t = -eigTol), error = function(e) FALSE)
  isTRUE(as.logical(ok))
}

# nlminb with the fold guard (iter.max is the total over restarts)
.guarded_nlminb <- function(obj, control, eigTol = 1e-3, maxRestarts = 5) {
  run <- function(x, fn, gr, left) {
    ctl <- control; ctl$iter.max <- left
    stats::nlminb(x, fn, gr, control = ctl)
  }
  .guarded_opt(obj, run, budget = if (is.null(control$iter.max)) 1000 else control$iter.max,
               eigTol = eigTol, maxRestarts = maxRestarts)
}
