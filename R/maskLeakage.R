#' Assess mask leakage for a fitted Langevin model or tracking data
#'
#' Evaluates the proportion and severity of track locations that cross into restricted spatial boundaries,
#' based on the probability distribution of the observation error (the observation error model of
#' \code{\link{fitLangevin}}, see \code{\link{obsError}}) or of the estimated uncertainty of the true locations.
#'
#' @param x A \code{fitLangevin}, \code{simLangevin}, or \code{dataLangevin} object.
#' @param maskRast The barrier, supplied as for \code{\link{prepBarrier}}: either a \code{\link[terra]{SpatRaster-class}} binary mask (1 = allowed, 0 = restricted), or polygons (an \code{sf}, \code{sfc} or \code{\link[terra]{SpatVector-class}} object; see \code{restricted} and \code{template}). The signed distance field returned by \code{\link{prepBarrier}} (identified by its \code{"barLangevin"} attribute) is also accepted, which avoids recomputing it.
#' @param level Numeric between 0 and 1. The proportion of the observation's spatial density that must fall within the restricted area to be considered a leak. Default is 0.999 (meaning 99.9\% of the density must be restricted).
#' @param tolerance Numeric. A buffer distance (in the spatial units of the raster or polygons). Density falling within this distance of the allowed area is not flagged as a leakage. Default is 0.
#' @param coord Character vector of length 2: the coordinate columns to assess. Default: \code{NULL}, i.e. the
#'   estimated locations (\code{c("mu.x", "mu.y")}) of a \code{fitLangevin} object, the true locations
#'   (\code{c("mu.x", "mu.y")}) of a \code{simLangevin} object, and the observed locations (\code{c("x", "y")}) of a
#'   \code{dataLangevin} object. Other columns (e.g. \code{c("mu.x_pr", "mu.y_pr")} from \code{\link{routeTracks}})
#'   are assessed as points without error.
#' @param obsError The observation error model, used for the observed locations (\code{coord = c("x", "y")}) of a
#'   \code{dataLangevin} or \code{simLangevin} object: a \code{fitLangevin} object (its \code{obs_dist} and observation
#'   parameters), an \code{\link{obsError}} object, or a list of observation parameters (Gaussian errors). Default:
#'   \code{NULL} (Gaussian, the reported errors as they are).
#' @param template A \code{\link[terra]{SpatRaster-class}} defining the grid on which the density is evaluated when \code{maskRast} is polygons (see \code{\link{prepBarrier}}). Required for polygons and ignored otherwise.
#' @param restricted Logical. When \code{maskRast} is polygons, do they delimit the allowed area (\code{FALSE}, default) or the restricted area (\code{TRUE}; e.g. land polygons for a marine animal)? As in \code{\link{prepBarrier}}.
#'
#' @details
#' The barrier is converted to a signed distance field (SDF) \eqn{d} by \code{\link{prepBarrier}} (positive in the
#' allowed area). A point is restricted if \eqn{d < -}\code{tolerance} (bilinear interpolation of \eqn{d}). The leakage
#' depth is \eqn{-d} at the location. For polygons, \eqn{d} is the exact distance from each cell center of
#' \code{template} to the polygon boundary. Computing it for a large \code{template} can take a long time, so when
#' calling \code{maskLeakage} repeatedly, compute \code{prepBarrier(polygons, template)} once and pass the result.
#'
#' The restricted probability of each location is \code{1 - support} of \code{\link{obsSupport}}, integrated over the
#' distribution of the location:
#' \itemize{
#'   \item \strong{Observed locations} (\code{dataLangevin} or \code{simLangevin}, \code{coord = c("x", "y")}): the
#'     observation error model of \code{\link{fitLangevin}}, i.e. the error ellipse (with \code{psi} or the power law)
#'     or \code{x.err}/\code{y.err} (with \code{tau} and \code{rho_o}), and the Gaussian, t or pseudo-Huber distribution
#'     (\code{obs_dist}, with \code{df} or \code{k}), all from \code{obsError}. Passing the fit as \code{obsError} gives
#'     the errors as the model sees them.
#'   \item \strong{Estimated locations} (\code{fitLangevin}): the Laplace approximation of the posterior of the
#'     latent locations, Gaussian with the standard errors of \code{mu}. If the fit was optimized with
#'     \code{getJointPrecision = TRUE}, the covariance between the latent x and y coordinates is extracted by solving
#'     the sparse Cholesky factorization of the joint precision matrix; otherwise they are taken as independent.
#'   \item Locations without error (no error columns, or other \code{coord}) are points: restricted or not.
#' }
#' The integration is stratified over the radial probability of the distribution and is accurate in the far tail,
#' so \code{level} can be close to 1 and \code{1 - level} small (see \code{\link{obsSupport}}).
#'
#' @return A list containing two data frames:
#' \describe{
#'   \item{summary}{A single-row data frame containing overall leakage metrics:
#'     \itemize{
#'       \item \code{Total_Locations}: The total number of valid locations evaluated.
#'       \item \code{Leaked_Locations}: The number of locations meeting the threshold.
#'       \item \code{Percent_Leaked}: The percentage of evaluated locations classified as leaked.
#'       \item \code{Max_Restricted_Density} & \code{Mean_Restricted_Density}: Restricted area density metrics.
#'       \item \code{Max_Leak_Depth} & \code{Mean_Leak_Depth}: Penetration distance metrics.
#'     }
#'   }
#'   \item{leaked_data}{A data frame containing only the offending locations, with columns:
#'     \itemize{
#'       \item \code{obs_index}: The row index of the location.
#'       \item \code{restricted_density}: The proportion of the error distribution in the restricted area
#'         (\code{1 - support} of \code{\link{obsSupport}}).
#'       \item \code{leak_depth}: The distance the point penetrated into the restricted area.
#'     }
#'   }
#' }
#'
#' @importFrom terra as.matrix xFromCol yFromRow res extract ifel
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @export
maskLeakage <- function(x, maskRast, level = 0.999, tolerance = 0, coord = NULL, obsError = NULL, template = NULL,
                        restricted = FALSE) {

  if (!inherits(x, c("fitLangevin", "simLangevin", "dataLangevin"))) {
    stop("'x' must be a fitLangevin, simLangevin, or dataLangevin object.")
  }

  if (missing(maskRast)) stop("'maskRast' must be provided.")
  if (!inherits(maskRast, c("SpatRaster", "sf", "sfc", "SpatVector"))) stop("'maskRast' must be a terra::SpatRaster mask, polygons (sf, sfc or terra::SpatVector), or the output of prepBarrier().")

  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level > 1) {
    stop("'level' must be a numeric value between 0 and 1 (e.g., 0.999).")
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1 || tolerance < 0) {
    stop("'tolerance' must be a single non-negative numeric value.")
  }
  oe <- .as_obsError(obsError)

  is_fit <- inherits(x, "fitLangevin")
  if (is.null(coord)) coord <- if (is_fit || inherits(x, "simLangevin")) c("mu.x", "mu.y") else c("x", "y")

  # Extract the coordinates and the covariance of each location
  if (is_fit) {
    if (all(coord == c("x", "y"))) stop("'coord' must be the estimated true locations ('mu.x', 'mu.y') for 'fitLangevin' objects. For the observations, use maskLeakage(data, maskRast, obsError = fit).")
    pts_df <- x$estimates$random$mu$est
    se_df <- x$estimates$random$mu$se
    if (!all(coord %in% names(pts_df))) stop(sprintf("'coord' columns '%s' not found.", paste(coord, collapse = ", ")))
    n_pts <- nrow(pts_df)
    S <- matrix(NA_real_, n_pts, 3)
    if (!is.null(se_df)) {
      S[, 1] <- se_df[[coord[1]]]^2; S[, 2] <- se_df[[coord[2]]]^2; S[, 3] <- 0
      # attempt to extract exact covariances using sparse Cholesky factorization
      if (!is.null(x$covariance$random$jointPrecision)) {
        if (!requireNamespace("Matrix", quietly = TRUE)) stop("Package 'Matrix' is required by maskLeakage. Please install it.")
        message("   Extracting exact X-Y covariances from sparse precision matrix...")
        Q <- x$covariance$random$jointPrecision
        L <- tryCatch(Matrix::Cholesky(Q, super = TRUE), error = function(e) {
          warning("Could not compute Cholesky factorization. Falling back to independent marginal variances.", call. = FALSE)
          NULL
        })
        if (!is.null(L)) {
          y_indices <- seq(2, 2 * n_pts, by = 2)
          E <- Matrix::sparseMatrix(i = y_indices, j = 1:n_pts, x = 1, dims = c(nrow(Q), n_pts))
          C <- Matrix::solve(L, E)
          S[, 3] <- C[cbind(seq(1, 2 * n_pts - 1, by = 2), 1:n_pts)]
        }
      }
      S[!(S[, 1] > 0 & S[, 2] > 0), ] <- NA     # zero (or missing) variance: a point
    }
    dist <- rep(0L, n_pts); shape <- rep(NA_real_, n_pts)
  } else {
    pts_df <- as.data.frame(x)
    if (!all(coord %in% names(pts_df))) stop(sprintf("'coord' columns '%s' not found.", paste(coord, collapse = ", ")))
    n_pts <- nrow(pts_df)
    if (all(coord == c("x", "y"))) {
      # observation error model, only for the observed coordinates
      S <- .obs_cov(x, oe)
      sh <- .obs_shape(x, oe)
      dist <- sh$dist; shape <- sh$shape
    } else {
      S <- matrix(NA_real_, n_pts, 3); dist <- rep(0L, n_pts); shape <- rep(NA_real_, n_pts)
    }
  }

  pts_x <- pts_df[[coord[1]]]
  pts_y <- pts_df[[coord[2]]]

  # Signed distance field (from a raster mask, polygons, or a prepBarrier() result) and leakage depth
  sdf_rast <- suppressMessages(.barrier_sdf(maskRast, template, restricted, argname = "maskRast"))$sdf
  dist_vals <- .bilinear_fun(sdf_rast)(pts_x, pts_y)
  leak_depth <- ifelse(!is.na(dist_vals) & dist_vals < 0, abs(dist_vals), 0)

  # restricted probability: 1 - the probability in the allowed area (NA without a location)
  p_restricted <- 1 - .support_prob(pts_x, pts_y, S, dist, shape, sdf_rast, tolerance)

  # ==============================================================================
  # SUMMARIZE RESULTS
  # ==============================================================================
  is_leaked <- !is.na(p_restricted) & (p_restricted >= level)

  total_pts <- sum(!is.na(p_restricted))
  n_leaked <- sum(is_leaked, na.rm = TRUE)
  pct_leaked <- if (total_pts > 0) (n_leaked / total_pts) * 100 else 0

  max_leak <- if (n_leaked > 0) max(p_restricted[is_leaked], na.rm = TRUE) else 0
  mean_leak <- if (n_leaked > 0) mean(p_restricted[is_leaked], na.rm = TRUE) else 0

  max_depth <- if (n_leaked > 0) max(leak_depth[is_leaked], na.rm = TRUE) else 0
  mean_depth <- if (n_leaked > 0) mean(leak_depth[is_leaked], na.rm = TRUE) else 0

  summary_df <- data.frame(
    Total_Locations = total_pts,
    Leaked_Locations = n_leaked,
    Percent_Leaked = round(pct_leaked, 3),
    Max_Restricted_Density = max_leak,
    Mean_Restricted_Density = mean_leak,
    Max_Leak_Depth = max_depth,
    Mean_Leak_Depth = mean_depth
  )

  # Isolate and sort the offending locations
  leaked_df <- pts_df[is_leaked, , drop = FALSE]
  if (n_leaked > 0) {
    leaked_df$obs_index <- which(is_leaked)
    leaked_df$restricted_density <- p_restricted[is_leaked]
    leaked_df$leak_depth <- leak_depth[is_leaked]

    # Reorder columns to place obs_index first
    leaked_df <- leaked_df[, c("obs_index", setdiff(names(leaked_df), "obs_index"))]

    leaked_df <- leaked_df[order(-leaked_df$restricted_density), , drop = FALSE]
    rownames(leaked_df) <- NULL
  }

  message("\n   --- Barrier Leakage Assessment ---")
  if (n_leaked == 0) {
    message(sprintf("      0 locations leaked beyond the %.1f%% density threshold (tolerance: %g).", level * 100, tolerance))
  } else {
    message(sprintf("      %d locations (%.2f%%) leaked beyond the %.1f%% density threshold (tolerance: %g).",
                    n_leaked, pct_leaked, level * 100, tolerance))
    message(sprintf("      Maximum restricted density: %.4f", max_leak))
    message(sprintf("      Maximum leakage depth: %g", max_depth))
  }
  message("   ----------------------------------\n")

  return(list(
    summary = summary_df,
    leaked_data = leaked_df
  ))
}
