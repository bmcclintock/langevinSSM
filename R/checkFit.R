#' Check a fitted Langevin model for folds, jumps, and other potential numerical problems
#'
#' Runs a set of fast checks on a \code{\link{fitLangevin}} fit and reports potential problems with the estimate,
#' what may be causing them (a few observations, the barrier strength, the optimizer or, less often, the spatial
#' covariates) and what can be done about them. The checks are diagnostics, not proof: a fit that passes them is
#' not guaranteed to be correct, and a flagged fit is not necessarily wrong.
#'
#' @param fit A \code{fitLangevin} object.
#' @param data The \code{dataLangevin} object used to fit the model.
#' @param spatialCovs The spatial covariates used to fit the model (the barrier is taken from \code{fit}).
#' @param jumps Logical. Run the jump test (two extra objective evaluations per parameter)? Default: \code{TRUE}.
#' @param ncores Number of threads (OpenMP) used to evaluate the objective for the checks (the result does not
#'   depend on it). Default: the value used for the fit, \code{fit$conditions$ncores}.
#' @param eigTol Smallest eigenvalue of a track segment's block of the inner Hessian below which the segment
#'   is called a fold. Default: the \code{foldGuard} margin of the fit, else \code{1e-3}. When the fit used \code{foldGuard} (with the same value), did not
#'   converge and the guard blocked steps, a segment \emph{at} \code{eigTol} (within 5\%) is also a fold: the
#'   guard held the optimizer at the edge of that fold.
#' @param minSupport Observations inside the barrier whose observation error distribution (the error model of
#'   \code{fit}: its \code{obs_dist} and observation parameters, see \code{\link{obsError}}) puts less than this
#'   probability within the barrier onset of the fit (at least one cell) of the allowed area are reported, see
#'   \code{\link{obsSupport}} and \code{\link{trimTracks}}.
#'   Default: 0.01.
#' @param gradTol A fit that reports "false convergence" counts as converged when every gradient at the estimate is
#'   at most \code{gradTol}: \code{nlminb} restarted at an optimum often cannot improve on it and says so.
#'   Default: 0.05.
#' @param verbose Print the report? Default: \code{TRUE}.
#'
#' @details
#' The latent path of a Langevin state-space model is integrated out with the Laplace approximation, which
#' requires the path to have a single, well-defined optimum for given parameters. With a strong barrier, a poorly
#' located observation and (sometimes) strong local curvature of the habitat force, the path of one segment can have
#' two optima, one on either side of an obstacle. Where they meet the segment \emph{folds}: the inner Hessian becomes singular, the
#' Laplace approximation breaks down and the objective jumps when the path switches side. The outer optimizer
#' is drawn to such points, which shows up as false convergence, \code{NaN} standard errors, results that
#' depend on the starting values or on rounding, or a fit that "converges" to different values each run.
#'
#' Whether the optimum is sensitive to rounding can be checked with \code{\link{checkRounding}}.
#'
#' The checks are:
#' \describe{
#'   \item{convergence}{optimizer code, largest absolute gradient and finite standard errors. A fit that reports
#'     \code{nlminb}'s "false convergence" counts as converged when every gradient is at most \code{gradTol}:
#'     the PORT routines also give this message when "the stopping tolerances are too tight for the accuracy to
#'     which f(x) is computed", as for a Laplace objective, whose value carries the error of the inner
#'     optimization, at (or very near) its optimum, e.g. after a restart there. A near-zero gradient is the
#'     first-order condition for an optimum.}
#'   \item{folds}{the smallest eigenvalue of each track segment's block of the inner Hessian (path and
#'     velocity) at the estimate. Segments are independent, so the inner Hessian is block diagonal. A segment
#'     with a smallest eigenvalue below \code{eigTol} is a fold. The observation carrying most of the weight
#'     of the corresponding eigenvector is reported as the likely cause. One Hessian evaluation. The Laplace
#'     approximation assumes a unique inner mode with a positive definite Hessian; a near-singular block means that assumption fails
#'     for that segment. For a segment that folds, the block is evaluated again on the same path with the habitat
#'     coefficients (\code{beta}) set to 0, i.e. without the habitat force; the barrier, the movement and the
#'     observations are unchanged. If the segment does not fold without it (smallest eigenvalue at least
#'     \code{eigTol}), the curvature of the habitat force is what makes it fold (column \code{habitat}), and
#'     smoothing the covariates (\code{\link{smoothCovs}}) may help where removing observations does not.
#'     Otherwise the fold comes from the barrier and the observations, and smoothing the covariates will not
#'     remove it. This attribution is made on the model at the estimate, so it accounts for the coefficients,
#'     the movement parameters, the time steps and the observation errors, which no measure computed from the
#'     covariate rasters alone can do.}
#'   \item{jumps}{each parameter is moved by \code{1e-3} and \code{1e-5} on the working scale. For a smooth
#'     objective the change shrinks with the step. A change that does not (larger than 0.01 at \code{1e-5} and
#'     larger than 10\% of the change at \code{1e-3}) means the path switched between optima: a jump. The
#'     observation whose path location moves most is reported. Comparing finite differences at two step
#'     sizes is a standard test for a noisy or non-smooth objective.}
#'   \item{inside}{observations inside the barrier whose observation error distribution, with the
#'     \code{obs_dist} and observation parameters of \code{fit}, puts less than \code{minSupport} within the barrier
#'     onset of the fit (\code{barrierOnset}, at least one cell) of the allowed area: the model lets the path that far
#'     into the barrier, so only observations beyond it are candidates. The model explains such an observation in one
#'     of two ways, and the fitted path at its time step shows which. Either the path is pulled into the barrier
#'     towards it (more than one cell inside): it is \emph{held} there, the neighboring segments may fold, and the
#'     observation is a potential problem (listed in \code{$suspects}, cause \code{"inside"}). Or the path stays in
#'     the allowed area and the observation gets a large residual: the model treats it as an \emph{outlier} and
#'     the path does not follow it. That is a note only (listed in \code{$outliers}, it does not affect \code{ok});
#'     Many large residuals
#'     suggest an error distribution with heavier tails (\code{obs_dist = "t"}). \code{\link{trimTracks}(..., barrier = ,
#'     minSupport = , obsError = fit)} removes both kinds. Removing implausible locations before fitting is standard
#'     practice for satellite tracking data.}
#'   \item{interpolation}{\code{grad = "cubic"} or \code{"bilinear"} have a third derivative that jumps at
#'     every grid line, which puts small steps into the Laplace objective; the optimizer can stop on one.}
#'   \item{barrier}{with \code{lambda = "tied"} the wall strength at every step is the stability limit of that
#'     step, which makes the barrier extremely stiff for short steps. If potential problems are found, a fixed value
#'     below the stability limit of the longest step (\code{lambdaSuggested}, or better \code{\link{chooseLambda}})
#'     is a better-behaved choice. A
#'     stiff restoring force combined with an explicit discretization is the classic source of instability.}
#' }
#' Each check takes about as long as one to two outer iterations of the fit (the jump test: 2 objective
#' evaluations per parameter).
#'
#' Folds and jumps can usually be resolved by removing the offending observations with \code{\link{dropFixes}} and
#' refitting; starting the refit from the current estimates (\code{getPar(fit)}) is usually fastest.
#' \code{fitLangevin(..., foldGuard = TRUE)} keeps the optimizer away from folds while fitting. Checking the
#' gradient, the Hessian and the sensitivity of the estimate to the data and starting values is recommended
#' practice for fitting nonlinear and state-space models.
#'
#' @return An object of class \code{checkLangevin}: a list with
#' \describe{
#'   \item{ok}{\code{TRUE} if no potential problem was found (convergence, standard errors, folds, jumps, and
#'     observations inside the barrier; the notes do not count).}
#'   \item{checks}{named logical vector, one element per check (\code{NA} = not run).}
#'   \item{issues}{character vector describing each potential problem and what can be done.}
#'   \item{notes}{character vector of notes that do not affect \code{ok}: outliers inside the barrier, a
#'     large gradient at a converged optimum, and interpolation.}
#'   \item{folds}{data frame, one row per track segment with its smallest eigenvalue (sorted), the row of
#'     \code{data} carrying the fold, its location class and error ellipse, and whether it is the first or last
#'     observation of the segment. For segments that fold also \code{min_eig_nohab} (smallest eigenvalue
#'     without the habitat force, see Details) and \code{habitat} (\code{TRUE}: the habitat force makes the
#'     segment fold); \code{NA} for the other segments.}
#'   \item{jumps}{data frame, one row per parameter with the change of the objective at both steps.}
#'   \item{suspects}{rows of \code{data} identified as causing folds or jumps (input for \code{\link{dropFixes}}), with
#'     their \code{cause} (\code{"fold"}, \code{"jump"} or \code{"inside"}: inside the barrier beyond their error,
#'     with the path held inside the barrier next to them).}
#'   \item{outliers}{observations inside the barrier beyond their error that the path does not follow (see
#'     \code{inside} in Details): \code{depth} and \code{support} as in \code{\link{trimTracks}}, \code{path_depth}
#'     (distance of the fitted path inside the barrier at that time step, map units; negative = in the allowed
#'     area) and \code{mahal} (the residual in units of the fitted error, \eqn{\sqrt{r^\top S^{-1} r}}).}
#'   \item{inside}{all observations inside the barrier beyond their error, with \code{path_depth}, \code{mahal} and
#'     \code{held}, or \code{NULL}.}
#'   \item{lambdaSuggested}{a fixed barrier strength: 0.8 x the stability limit of the longest time step at the
#'     estimated sigma and gamma (the first value of the grid of \code{\link{chooseLambda}}, which also checks
#'     that it gives the same objective and path when the sums are split differently), or \code{NULL}.}
#'   \item{time}{elapsed time in seconds.}
#' }
#'
#' @seealso \code{\link{dropFixes}}, \code{\link{smoothCovs}}, \code{\link{trimTracks}}, \code{\link{fitLangevin}},
#'   \code{\link{chooseLambda}}, \code{\link{checkRounding}}
#' @importFrom utils head
#' @importFrom methods as
#' @export
checkFit <- function(fit, data, spatialCovs, jumps = TRUE, ncores = fit$conditions$ncores,
                     eigTol = if (is.numeric(fit$conditions$foldGuard)) fit$conditions$foldGuard else 1e-3,
                     minSupport = 0.01, gradTol = 0.05, verbose = TRUE) {
  if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Package 'Matrix' is required for checkFit.")
  t0 <- proc.time()[["elapsed"]]
  cond <- fit$conditions
  data <- class_dataLangevin(data)
  issues <- character(0); notes <- character(0)
  checks <- c(converged = NA, finite_SE = NA, no_fold = NA, no_jump = NA,
              no_inside = NA, interpolation = NA)

  # --- standard errors --------------------------------------------------------------------------------
  se <- .fit_working_se(fit)
  if (!is.null(se)) {
    checks[["finite_SE"]] <- all(is.finite(se))
    if (!checks[["finite_SE"]])
      issues <- c(issues, sprintf("%d of %d standard errors are not finite (%s); the Hessian may be singular at the estimate.", sum(!is.finite(se)), length(se),
                                  paste(unique(names(se)[!is.finite(se)]), collapse = ", ")))
  }

  # --- rebuild the objective at the estimate ---------------------------------------------------------
  ncores <- if (is.null(ncores)) 1L else .check_ncores(ncores)
  old <- .set_tmb_threads(ncores); on.exit(.restore_tmb_threads(old), add = TRUE)
  spatialCovs <- .as_cov_list(spatialCovs)
  obj <- .make_obj(fit, data, spatialCovs)
  on.exit(try(TMB::FreeADFun(obj), silent = TRUE), add = TRUE)
  x <- fit$par[names(fit$par) %in% unique(names(obj$par))]
  f0 <- as.numeric(obj$fn(x))
  g <- try(obj$gr(x), silent = TRUE)
  max_grad <- if (inherits(g, "try-error")) NaN else if (!length(g)) 0 else max(abs(g))

  # --- convergence ------------------------------------------------------------------------------------
  ## nlminb restarted at (or very near) an optimum often cannot improve on it and reports "false convergence";
  ## that is an optimum when every gradient is tiny (real false convergence next to a fold: gradients 1e5-1e7)
  at_opt <- isTRUE(fit$convergence == 0) ||
            (isTRUE(grepl("false convergence", fit$message)) && is.finite(max_grad) && max_grad <= gradTol)
  checks[["converged"]] <- at_opt
  if (!at_opt)
    issues <- c(issues, sprintf("The optimizer may not have converged (code %s: %s).", fit$convergence, fit$message))
  ## a largest gradient above 0.1 is a problem when the optimizer did not converge, a note when it did (nlminb's
  ## relative function convergence can stop with gradients of this size on a flat optimum of a large objective)
  if (is.finite(max_grad) && max_grad > 0.1) {
    msg <- sprintf("The largest absolute gradient at the estimate is %.3g; at an optimum it should be close to 0.", max_grad)
    if (at_opt) notes <- c(notes, paste(msg, "The optimizer reports convergence, so this is usually a flat optimum; refitting from getPar(fit) confirms it."))
    else issues <- c(issues, msg)
  }

  # --- folds ------------------------------------------------------------------------------------------
  folds <- .fold_scan(obj, data, eigTol)
  ## stopped by the fold guard: the optimizer is held at the edge of a fold, where the smallest eigenvalue equals
  ## the guard's margin. That segment is the fold (strictly below eigTol is never reached with the guard on).
  pinned <- isTRUE(fit$guard_blocks > 0) && !isTRUE(fit$convergence == 0)
  folds$edge <- pinned & folds$min_eig >= eigTol & folds$min_eig <= 1.05 * eigTol
  fl <- folds[folds$min_eig < eigTol | folds$edge, , drop = FALSE]
  checks[["no_fold"]] <- nrow(fl) == 0
  folds$min_eig_nohab <- NA_real_; folds$habitat <- NA
  if (nrow(fl)) {
    ## the same blocks on the same path without the habitat force (beta = 0): does the segment still fold?
    nh <- .habitat_eig(obj, fit, data, spatialCovs, fl$id)
    k <- match(fl$id, folds$id)
    folds$min_eig_nohab[k] <- nh[fl$id]
    folds$habitat[k] <- !is.na(nh[fl$id]) & nh[fl$id] >= eigTol & (fl$min_eig < eigTol | nh[fl$id] > 1.05 * eigTol)
    fl <- folds[k, , drop = FALSE]
    issues <- c(issues, sprintf(paste0("%d track segment(s) appear to fold (the latent path may have no unique optimum): %s. ",
                                       "The observation most likely carrying the fold is listed in $suspects; %d of them ",
                                       "are the first or last observation of their segment."),
                                nrow(fl), paste(utils::head(fl$id, 5), collapse = ", "), sum(fl$at_end, na.rm = TRUE)))
    if (any(fl$edge)) issues <- c(issues, sprintf(paste0("The fold guard stopped the optimizer at the edge of a possible fold in %s ",
                                                         "(smallest eigenvalue = eigTol)."), paste(utils::head(fl$id[fl$edge], 5), collapse = ", ")))
    hb <- fl[fl$habitat %in% TRUE, , drop = FALSE]
    if (nrow(hb))
      issues <- c(issues, sprintf(paste0("In %d of the folding segment(s) (%s) the curvature of the habitat force is what makes the ",
                                         "segment fold: without it (beta = 0, same path) the smallest eigenvalue is %s instead of %s. ",
                                         "If removing the observation listed in $suspects does not help, smoothing the covariates ",
                                         "(smoothCovs) may; it changes the covariates and the meaning of their coefficients."),
                                  nrow(hb), paste(utils::head(hb$id, 5), collapse = ", "),
                                  paste(signif(utils::head(hb$min_eig_nohab, 5), 3), collapse = ", "),
                                  paste(signif(utils::head(hb$min_eig, 5), 3), collapse = ", ")))
  }

  # --- jumps ------------------------------------------------------------------------------------------
  jt <- NULL; jump_rows <- integer(0)
  if (jumps) {
    js <- .jump_scan(obj, x, data, cond$scaleFactor)
    jt <- js$table
    checks[["no_jump"]] <- !any(jt$jump)
    if (any(jt$jump)) {
      jump_rows <- js$rows
      issues <- c(issues, sprintf(paste0("The objective jumps when %s change(s) by 1e-5 (largest jump %.3g): ",
                                         "the path may switch between two optima. Rows moving most: %s."),
                                  paste(unique(jt$par[jt$jump]), collapse = ", "), max(abs(jt$delta_1e5[jt$jump])),
                                  if (length(jump_rows)) paste(jump_rows, collapse = ", ") else "none"))
    }
  }
  obj$fn(x)

  # --- observations deep inside the barrier ----------------------------------------------------------
  ## An observation whose error distribution (almost) cannot reach the allowed area is explained by the model in
  ## one of two ways: the path is pulled into the barrier towards it (held: the neighboring segments may fold), or
  ## the path stays in the allowed area and the observation gets a large residual (rejected as an outlier). Only
  ## the first is a problem; which one happened shows in the fitted path at that time step.
  inside <- NULL; outliers <- NULL; inside_tab <- NULL
  if (!is.null(cond$barrier)) {
    bar <- .fit_barrier(fit)
    inside <- .inside_rows(data, bar, minSupport, fit)
    tol <- attr(inside, "tolerance")
    if (length(inside)) {
      tab <- .inside_path(data, inside, bar, fit, t(.obj_path(obj)) * cond$scaleFactor)
      cell <- terra::res(bar)[1]
      held <- inside[tab$held]
      attributes(held) <- NULL
      outliers <- cbind(.row_info(data, inside[!tab$held]), tab[!tab$held, c("depth", "support", "path_depth", "mahal")])
      inside_tab <- cbind(.row_info(data, inside), tab)
      rownames(outliers) <- NULL
      if (length(held)) {
        h <- tab[tab$held, , drop = FALSE]; w <- which.min(h$support)
        issues <- c(issues, sprintf(paste0("%d observation(s) lie inside the barrier with < %g of their error distribution within %g of ",
                                           "the allowed area, and the fitted path is held inside the barrier next to them (more than one cell, %g, inside; ",
                                           "deepest path location %.0f; least support %.2g, observation %.0f inside, track %s). ",
                                           "Remove them with trimTracks(data, barrier = , minSupport = %g, obsError = fit) (set to missing); ",
                                           "they are listed in $suspects."),
                                    length(held), minSupport, tol, cell, max(h$path_depth), h$support[w], h$depth[w],
                                    as.character(data$id[held[w]]), minSupport))
      }
      if (nrow(outliers)) {
        notes <- c(notes, sprintf(paste0("%d observation(s) lie inside the barrier with < %g of their error distribution within %g of ",
                                         "the allowed area, but the fitted path stays in the allowed area (within one cell, %g) next to them ",
                                         "(residuals of %.1f to %.1f in units of their fitted error): ",
                                         "the model treats them as outliers and the path does not follow them. They are listed in ",
                                         "$outliers and are not removed; Many large residuals suggest an error distribution with ",
                                         "heavier tails (obs_dist = \"t\")."),
                                  nrow(outliers), minSupport, tol, cell, min(outliers$mahal), max(outliers$mahal)))
      }
      inside <- held
    }
    checks[["no_inside"]] <- !length(inside)
  }

  # --- interpolation ----------------------------------------------------------------------------------
  grad <- .cond_grad(cond)
  checks[["interpolation"]] <- identical(grad, "quintic")
  problems <- !all(na.omit(checks[c("converged", "finite_SE", "no_fold", "no_jump", "no_inside")]))
  if (!checks[["interpolation"]])
    notes <- c(notes, sprintf(paste0("grad = \"%s\": its third derivative jumps at every grid line, which can put small ",
                                       "steps into the objective (false convergence). grad = \"quintic\" avoids this."), grad))

  # --- barrier strength --------------------------------------------------------------------------------
  lam_sug <- NULL
  if (!is.null(cond$barrier) && cond$model == "underdamped") {
    p <- getPar(fit)
    lam_sug <- signif(0.8 * .stability_limit("underdamped", p$sigma, p$gamma, max(data$dt[data$dt > 0])), 3)
    if (identical(cond$lambda_mode, "tied") && problems)
      issues <- c(issues, sprintf(paste0("lambda = \"tied\" makes the wall very stiff for short time steps. A fixed ",
                                         "lambda below the stability limit of the longest step, e.g. lambda = %g, ",
                                         "may be better behaved; chooseLambda() checks that it is repeatable."), lam_sug))
  }

  # --- suspects ----------------------------------------------------------------------------------------
  rows <- unique(c(fl$row[!is.na(fl$row)], jump_rows, as.integer(inside)))
  suspects <- .row_info(data, rows)
  suspects$cause <- ifelse(suspects$row %in% fl$row, "fold", ifelse(suspects$row %in% jump_rows, "jump", "inside"))
  ok <- !problems
  out <- list(ok = ok, checks = checks, issues = issues, notes = notes, folds = folds, jumps = jt, suspects = suspects,
              outliers = if (is.null(outliers)) .row_info(data, integer(0)) else outliers, inside = inside_tab,
              lambdaSuggested = lam_sug, objective = f0, max_gradient = max_grad,
              convergence = fit$convergence, message = fit$message, eigTol = eigTol, grad = grad,
              time = proc.time()[["elapsed"]] - t0)
  class(out) <- "checkLangevin"
  if (verbose) print(out)
  invisible(out)
}

#' @export
print.checkLangevin <- function(x, ...) {
  ch <- x$checks
  st <- function(n, note = FALSE) { v <- ch[[n]]; if (is.na(v)) "not run" else if (v) "ok" else if (note) "note" else "PROBLEM" }
  nf <- if (is.null(x$folds) || !nrow(x$folds)) 0 else sum(x$folds$min_eig < x$eigTol | x$folds$edge %in% TRUE)
  nj <- if (is.null(x$jumps)) NA else sum(x$jumps$jump)
  no <- if (is.null(x$outliers)) 0 else nrow(x$outliers)
  ni <- sum(x$suspects$cause == "inside")
  conv <- if (is.null(x$convergence)) "" else sprintf("code %s, ", x$convergence)
  det <- c(
    converged         = sprintf("%slargest gradient %.2g", conv, x$max_gradient),
    finite_SE         = "",
    no_fold           = if (is.null(x$folds) || !nrow(x$folds)) "" else
                          paste0(sprintf("%s; smallest segment eigenvalue %.3g (%s)",
                                         if (nf) sprintf("%d segment(s) fold", nf) else "none", x$folds$min_eig[1], x$folds$id[1]),
                                 if (sum(x$folds$habitat %in% TRUE)) sprintf("; %d made by the habitat force", sum(x$folds$habitat %in% TRUE)) else ""),
    no_jump           = if (is.na(nj)) "" else if (nj) sprintf("%d parameter(s)", nj) else "none",
    no_inside         = if (is.na(ch[["no_inside"]])) "no barrier" else
                          paste0(if (ni) sprintf("%d held inside", ni) else "none held",
                                 if (no) sprintf("; %d outlier(s) the path does not follow", no) else ""),
    interpolation     = if (is.null(x$grad)) "" else x$grad)
  lab <- c(converged = "Convergence", finite_SE = "Standard errors", no_fold = "Folds", no_jump = "Jumps",
           no_inside = "Observations in the barrier", interpolation = "Interpolation")
  note <- c(interpolation = TRUE)
  cat(sprintf("Langevin fit check (%.0f s)\n", x$time))
  for (n in intersect(names(lab), names(ch))) {
    s <- st(n, isTRUE(note[n]))
    if (n == "no_inside" && s == "ok" && no) s <- "note"
    if (n == "converged" && s == "ok" && is.finite(x$max_gradient) && x$max_gradient > 0.1) s <- "note"
    cat(sprintf("  %-28s %-8s %s\n", lab[[n]], s, det[[n]]))
  }
  cat(if (x$ok) "\nNo potential problems found: the estimate appears to be a proper optimum.\n"
      else "\nPotential problems found: the estimate is potentially unreliable.\n")
  wrap <- function(v, title) {
    if (!length(v)) return(invisible())
    cat("\n", title, "\n", sep = "")
    for (i in seq_along(v)) cat(strwrap(v[i], width = 100, exdent = 3, prefix = "  ", initial = sprintf("  %d. ", i)), sep = "\n")
  }
  wrap(x$issues, "Potential problems:")
  wrap(x$notes, "Notes (do not affect the result of the check):")
  if (nrow(x$suspects)) {
    cat("\nObservations that may cause the problems (remove with dropFixes(data, check) or fixFolds):\n")
    sp <- x$suspects; sp <- sp[, !vapply(sp, function(v) all(is.na(v)), logical(1)), drop = FALSE]
    print(sp, row.names = FALSE)
  }
  if (no) {
    cat("\nOutliers inside the barrier (not removed; depth and path_depth in map units, mahal = residual in error units):\n")
    o <- x$outliers
    o <- o[, !vapply(o, function(v) all(is.na(v)), logical(1)), drop = FALSE]     # e.g. x.err for Argos fixes
    o$position <- NULL                                                          # (first/last/inside the segment)
    o$depth <- round(o$depth); o$path_depth <- round(o$path_depth); o$support <- signif(o$support, 2); o$mahal <- round(o$mahal, 1)
    print(o, row.names = FALSE)
  }
  invisible(x)
}

# ------------------------------------------------------------------------------------------------------
# internal helpers
# ------------------------------------------------------------------------------------------------------

# one-line summary of a check with potential problems (for warnings)
.check_headline <- function(x) {
  lab <- c(converged = "the optimizer may not have converged", finite_SE = "non-finite standard errors",
           no_fold = "folded segments", no_jump = "jumps in the objective",
           no_inside = "the path held inside the barrier next to observations")
  bad <- names(lab)[names(lab) %in% names(x$checks) & sapply(names(lab), function(n) isFALSE(x$checks[[n]]))]
  sprintf("checkFit found potential problems: %s%s. See fit$check (print(fit$check) for the report).",
          paste(lab[bad], collapse = ", "),
          if (nrow(x$suspects)) sprintf(" (%d suspect observation(s) in fit$check$suspects)", nrow(x$suspects)) else "")
}

.fit_working_se <- function(fit) {
  cv <- fit$covariance$working
  if (is.null(cv)) return(NULL)
  s <- suppressWarnings(sqrt(diag(as.matrix(cv))))
  names(s) <- names(fit$par)[seq_along(s)]
  s
}

# position (1-based) of every mu / vel element of the random-effect vector, as 2 x n matrices (NA = not random)
.re_index <- function(obj) {
  ee <- obj$env; rnd <- ee$random; P <- ee$last.par.best
  Q1 <- P; Q1[rnd] <- seq_along(rnd); Q0 <- P; Q0[rnd] <- 0
  a <- ee$parList(par = Q1); b <- ee$parList(par = Q0)
  idx <- function(nm) { if (is.null(a[[nm]])) return(NULL); m <- round(a[[nm]] - b[[nm]]); m[m < 1] <- NA; m }
  list(mu = idx("mu"), vel = idx("vel"))
}

.obj_path <- function(obj) obj$env$parList(par = obj$env$last.par)$mu

# per-segment smallest eigenvalue of the inner Hessian (block diagonal by track)
.fold_scan <- function(obj, data, eigTol = 1e-3, maxDense = 1200) {
  ee <- obj$env; N <- length(ee$random)
  H <- ee$spHess(ee$last.par, random = TRUE); H@x <- H@x + 0      # copy: TMB reuses this buffer
  ix <- .re_index(obj)
  ids <- as.character(data$id); grp <- split(seq_along(ids), factor(ids, levels = unique(ids)))
  obs <- !is.na(data$x) & !is.na(data$y)
  res <- lapply(names(grp), function(s) {
    k <- grp[[s]]
    pos <- unique(na.omit(c(ix$mu[, k], if (!is.null(ix$vel)) ix$vel[, k])))
    if (!length(pos)) return(NULL)
    e <- .block_min_eig(H, pos, maxDense); lam <- e$value; v <- e$vector
    w <- sapply(k, function(r) sum(v[match(na.omit(c(ix$mu[, r], if (!is.null(ix$vel)) ix$vel[, r])), pos)]^2))
    wo <- w; wo[!obs[k]] <- 0                                       # the observation, not an interpolated step
    r <- if (any(wo > 0)) k[which.max(wo)] else NA_integer_
    ko <- k[obs[k]]
    data.frame(id = s, n = length(k), min_eig = lam, row = r, weight = if (is.na(r)) NA else max(wo),
               at_end = if (is.na(r)) NA else r %in% c(min(ko), max(ko)), stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, res)
  tab <- tab[order(tab$min_eig), ]
  rownames(tab) <- NULL
  tab
}

# smallest eigenvalue (and its eigenvector) of the block 'pos' of the sparse Hessian H; inverse iteration on
# the Cholesky factor for large blocks (a block that is not positive definite: -Inf)
.block_min_eig <- function(H, pos, maxDense = 1200) {
  B <- as.matrix(H[pos, pos])
  if (length(pos) <= maxDense) {
    e <- eigen(B, symmetric = TRUE)
    return(list(value = e$values[length(pos)], vector = e$vectors[, length(pos)]))
  }
  # factor of the block's pattern, refactorized in place with the block by TMB (as in its inner Newton), which fails
  # cleanly when the block is not positive definite. Matrix::Cholesky() of such a block signals the error without
  # freeing the CHOLMOD factor it has just computed (C memory, invisible to gc(), leaked at every such block).
  Hb <- methods::as(Matrix::forceSymmetric(H[pos, pos]), "CsparseMatrix")
  hp <- Hb; hp@x[] <- 0; Matrix::diag(hp) <- 1                       # positive definite, same pattern
  L <- Matrix::Cholesky(hp, perm = TRUE, super = TRUE, LDL = FALSE)
  ok <- tryCatch(isTRUE(as.logical(utils::getFromNamespace("updateCholesky", "TMB")(L, Hb))), error = function(e) FALSE)
  if (!ok) return(list(value = -Inf, vector = rep(1, length(pos))))
  v <- stats::rnorm(length(pos))
  for (i in 1:50) { v <- as.numeric(Matrix::solve(L, v, system = "A")); v <- v / sqrt(sum(v^2)) }
  list(value = as.numeric(crossprod(v, B %*% v)), vector = v)
}

# smallest eigenvalue of the segments 'ids' with the habitat force switched off (beta = 0) on the same path and
# with the same other parameters: the inner Hessian is the sum of the movement, barrier, observation and habitat
# terms, and this removes only the last. The objective is rebuilt with beta = 0 (so this also works when beta is
# fixed through map) and the path, velocities and all other parameters at their values in 'obj'.
.habitat_eig <- function(obj, fit, data, spatialCovs, ids, maxDense = 1200) {
  ee <- obj$env; out <- stats::setNames(rep(NA_real_, length(ids)), ids)
  if (!length(ee$random)) return(out)
  pl <- ee$parList(par = ee$last.par)
  if (is.null(pl$beta) || !length(pl$beta)) return(out)
  pl$beta[] <- 0
  dat <- .fit_tmb_data(fit, data, spatialCovs)
  o2 <- try(TMB::MakeADFun(c(model = "langevinSSM", dat), pl, map = fit$tmb_setup$map, random = fit$tmb_setup$random,
                           DLL = "langevinSSM_TMBExports", silent = TRUE), silent = TRUE)
  if (inherits(o2, "try-error")) return(out)
  on.exit(try(TMB::FreeADFun(o2), silent = TRUE), add = TRUE)
  H <- try(o2$env$spHess(o2$env$par, random = TRUE), silent = TRUE)
  if (inherits(H, "try-error")) return(out)
  H@x <- H@x + 0
  ix <- .re_index(o2)
  k_all <- split(seq_len(nrow(data)), factor(as.character(data$id), levels = unique(as.character(data$id))))
  for (s in ids) {
    k <- k_all[[s]]
    pos <- unique(na.omit(c(ix$mu[, k], if (!is.null(ix$vel)) ix$vel[, k])))
    if (length(pos)) out[[s]] <- .block_min_eig(H, pos, maxDense)$value
  }
  out
}

# nudge every parameter; a change that does not shrink with the step is a jump
.jump_scan <- function(obj, x, data, scaleFactor, hs = c(1e-3, 1e-5)) {
  ee <- obj$env; f0 <- as.numeric(obj$fn(x)); base <- ee$last.par.best; vb <- ee$value.best
  mu0 <- .obj_path(obj)
  obs <- !is.na(data$x) & !is.na(data$y)
  moves <- matrix(0, ncol(mu0), length(x))
  tab <- do.call(rbind, lapply(seq_along(x), function(j) {
    df <- sapply(hs, function(h) {
      u <- x; u[j] <- u[j] + h
      f1 <- suppressWarnings(as.numeric(obj$fn(u)))
      if (h == hs[2]) moves[, j] <<- sqrt(colSums((.obj_path(obj) - mu0)^2)) * scaleFactor
      ee$last.par.best <- base; ee$value.best <- vb
      f1 - f0
    })
    data.frame(par = names(x)[j], delta_1e3 = df[1], delta_1e5 = df[2])
  }))
  ## a non-finite change at 1e-3 (the inner solve failed there) cannot shrink with the step: it must not give NA
  tab$jump <- !is.finite(tab$delta_1e5) |
    (abs(tab$delta_1e5) > 1e-2 & (!is.finite(tab$delta_1e3) | abs(tab$delta_1e5) > 0.1 * abs(tab$delta_1e3)))
  rows <- integer(0)
  for (j in which(tab$jump)) {
    mv <- moves[, j]; mv[!obs | !is.finite(mv)] <- 0
    if (max(mv) > 10) {
      r <- which.max(mv)
      if (!any(as.character(data$id[rows]) == as.character(data$id[r]))) rows <- c(rows, r)   # one per segment
    }
  }
  list(table = tab, rows = rows)
}

# rows of observations inside the barrier whose error distribution (obsError: a fit, an obsError object, a list of
# parameters or NULL) puts less than minSupport within 'tolerance' of the allowed area; attributes "depth" (map
# units), "support" and "tolerance". tolerance NULL: the barrier onset of the fit (the positional uncertainty of the
# boundary in the model), at least one cell of the barrier raster
.inside_rows <- function(data, bar, minSupport, obsError = NULL, tolerance = NULL) {
  if (is.null(tolerance)) tolerance <- .inside_tolerance(obsError, bar)
  obs <- !is.na(data$x) & !is.na(data$y)
  depth <- rep(NA_real_, nrow(data))
  depth[obs] <- -.bilinear_fun(bar)(data$x[obs], data$y[obs])
  cand <- which(obs & !is.na(depth) & depth > tolerance)
  s <- .obs_support(data, bar, .as_obsError(obsError), tolerance, rows = cand)
  r <- which(!is.na(s$support) & s$support < minSupport)
  attr(r, "depth") <- s$depth[r]
  attr(r, "support") <- s$support[r]
  attr(r, "tolerance") <- tolerance
  r
}

# The fitted path at observations flagged by .inside_rows: path_depth (distance of the path location at that time step
# inside the barrier, map units; negative = in the allowed area), mahal (the residual observation - path in units of
# the fitted error ellipse or x.err/y.err, sqrt of r' S^-1 r) and held (the path is more than one cell inside the barrier,
# the accuracy of the barrier raster: pulled towards the observation; otherwise the observation is an outlier the path
# does not follow). mu: n x 2 path (map units)
.inside_path <- function(data, rows, bar, fit, mu) {
  depth <- attr(rows, "depth"); support <- attr(rows, "support")
  rows <- as.integer(rows)
  at <- .bilinear_fun(bar)
  pd <- -at(mu[rows, 1], mu[rows, 2])
  S <- .obs_cov(data[rows, , drop = FALSE], obsError(fit))
  rx <- data$x[rows] - mu[rows, 1]; ry <- data$y[rows] - mu[rows, 2]
  det <- S[, 1] * S[, 2] - S[, 3]^2
  mahal <- sqrt((S[, 2] * rx^2 - 2 * S[, 3] * rx * ry + S[, 1] * ry^2) / det)
  if (is.null(depth)) depth <- -at(data$x[rows], data$y[rows])
  if (is.null(support)) support <- rep(NA_real_, length(rows))
  cell <- terra::res(bar)[1]
  data.frame(depth = unname(depth), support = unname(support), path_depth = unname(pd), mahal = unname(mahal),
             held = unname(!is.na(pd) & pd > cell), row.names = NULL)
}

.inside_tolerance <- function(obsError, bar) {
  onset <- if (inherits(obsError, "fitLangevin")) .cond_onset(obsError$conditions) else 0
  max(onset, terra::res(bar)[1])
}

.row_info <- function(data, rows) {
  cols <- intersect(c("id", "date", "lc", "smaj", "x.err"), names(data))
  if (!length(rows)) { out <- data[0, cols, drop = FALSE]; out <- data.frame(row = integer(0), out, position = character(0)); return(out) }
  rows <- sort(unique(rows))
  pos <- sapply(rows, function(r) {
    k <- which(as.character(data$id) == as.character(data$id[r]) & !is.na(data$x))
    if (r == min(k)) "first" else if (r == max(k)) "last" else "inside"
  })
  out <- data.frame(row = rows, as.data.frame(data)[rows, cols, drop = FALSE], position = pos, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
