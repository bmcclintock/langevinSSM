#' Observation error model
#'
#' Collects the observation error distribution of the model (\code{\link{fitLangevin}}) and its parameters, so that
#' the error of each observation can be evaluated outside a fit (\code{\link{obsSupport}}, \code{\link{maskLeakage}},
#' \code{\link{trimTracks}}).
#'
#' @param fit Optional \code{fitLangevin} object. If given, every observation parameter of the fit (estimated or
#'   fixed), its \code{obs_dist}, its parameter groups (e.g. \code{tau} or \code{df} by location class) and the
#'   reference lengths of the error ellipse power law are used, and \code{par}, \code{obs_dist} and \code{ell_ref}
#'   are ignored.
#' @param par Observation parameters on the natural scale, as given to \code{par} of \code{\link{fitLangevin}} or
#'   returned by \code{\link{getPar}}: \code{psi}, \code{psi_maj}, \code{b_maj}, \code{b_min}, \code{tau} (a 2-vector,
#'   or by location class and/or error type as a 2-row matrix or named list), \code{rho_o}, \code{df} and \code{k}
#'   (a single value or a named vector by location class and/or error type). Other entries (e.g. \code{beta},
#'   \code{mu}) are ignored. Missing entries take the \code{fitLangevin} defaults (\code{psi = psi_maj = b_maj =
#'   b_min = 1}, \code{tau = c(1, 1)}, \code{rho_o = 0}, \code{df = 5}, \code{k = 2}). Giving any of \code{psi_maj},
#'   \code{b_maj} or \code{b_min} switches on the error ellipse power law, as in \code{fitLangevin}. Default:
#'   \code{NULL} (all defaults, i.e. the reported errors as they are).
#' @param obs_dist The observation error distribution, as in \code{\link{fitLangevin}}: \code{"Gaussian"},
#'   \code{"t"} or \code{"Huber"}, or a named vector by error type (\code{"epar"}, \code{"sderr"}) and/or location
#'   class. Default: \code{"Gaussian"}.
#' @param ell_ref Reference lengths \code{c(maj = , min = )} of the error ellipse power law (natural units). Default:
#'   \code{NULL}, i.e. the geometric means of the reported axes of the data it is applied to, as \code{fitLangevin}
#'   does. Pass a fit instead to use the reference lengths of that fit.
#'
#' @return An object of class \code{"obsError"}: a list with the parameters, \code{obs_dist}, \code{ell_power} and
#'   \code{ell_ref}.
#' @seealso \code{\link{obsSupport}}, \code{\link{maskLeakage}}, \code{\link{trimTracks}}
#' @examples
#' # Argos ellipses with a t-distribution (df 4) and GPS errors scaled by tau
#' oe <- obsError(par = list(psi = 2, tau = c(0.01, 0.01), df = 4),
#'                obs_dist = c(epar = "t", sderr = "Gaussian"))
#' @export
obsError <- function(fit = NULL, par = NULL, obs_dist = "Gaussian", ell_ref = NULL) {
  if (!is.null(fit)) {
    if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
    pl <- fit$tmb_setup$parList
    spec <- .cond_obs_spec(fit$conditions)
    out <- list(psi = exp(pl$l_psi), psi_maj = exp(pl$l_psi_maj), b_maj = exp(pl$l_b_maj), b_min = exp(pl$l_b_min),
                tau = .label_obs_par("tau", exp(pl$l_tau), spec), rho_o = 2 / (1 + exp(-pl$l_rho_o)) - 1,
                df = .label_obs_par("df", exp(pl$l_df), spec), k = .label_obs_par("k", exp(pl$l_k), spec),
                obs_dist = .norm_obs_dist(fit$conditions$obs_dist), ell_power = isTRUE(spec$ell_power),
                ell_ref = if (isTRUE(spec$ell_power)) spec$ell_ref else NULL)
    return(structure(out, class = "obsError"))
  }
  if (is.null(par)) par <- list()
  if (!is.list(par)) stop("'par' must be a list of observation parameters (e.g. getPar(fit)).")
  def <- list(psi = 1, psi_maj = 1, b_maj = 1, b_min = 1, tau = c(1, 1), rho_o = 0, df = 5, k = 2)
  out <- utils::modifyList(def, par[intersect(names(def), names(par))])
  for (nm in c("psi", "psi_maj", "b_maj", "b_min"))
    if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 1 || out[[nm]] <= 0) stop("'par$", nm, "' must be a single positive number.")
  out$tau <- .norm_tau(out$tau)
  if (any(out$tau <= 0)) stop("'par$tau' must be positive.")
  if (!is.numeric(out$rho_o) || length(out$rho_o) != 1 || abs(out$rho_o) >= 1) stop("'par$rho_o' must be a single number between -1 and 1.")
  for (nm in c("df", "k")) {
    if (is.list(out[[nm]])) out[[nm]] <- unlist(out[[nm]])
    if (!is.numeric(out[[nm]]) || any(out[[nm]] <= 0)) stop("'par$", nm, "' must be positive.")
    if (length(out[[nm]]) > 1 && is.null(names(out[[nm]]))) stop("'par$", nm, "' must be a single value or named by location class and/or error type.")
  }
  out$obs_dist <- .norm_obs_dist(obs_dist)
  out$ell_power <- any(.ell_par_names %in% names(par))
  if (!is.null(ell_ref) && (!is.numeric(ell_ref) || length(ell_ref) != 2 || any(ell_ref <= 0)))
    stop("'ell_ref' must be two positive numbers c(maj = , min = ).")
  out$ell_ref <- if (is.null(ell_ref)) NULL else stats::setNames(as.numeric(ell_ref), c("maj", "min"))
  structure(out, class = "obsError")
}

# obsError from a fit, an obsError object, a list of parameters (Gaussian) or NULL (defaults)
.as_obsError <- function(x) {
  if (is.null(x)) return(obsError())
  if (inherits(x, "obsError")) return(x)
  if (inherits(x, "fitLangevin")) return(obsError(x))
  if (is.list(x)) return(obsError(par = x))
  stop("'obsError' must be a fitLangevin object, an obsError() object or a list of observation parameters.")
}

# Observation error covariance (scale matrix for t and Huber) of each row as in the model:
# columns vx, vy, cxy; NA for rows without an observation or without error
.obs_cov <- function(data, oe) {
  n <- nrow(data)
  type <- .obs_type(data)
  out <- matrix(NA_real_, n, 3, dimnames = list(NULL, c("vx", "vy", "cxy")))
  sd <- which(type %in% "sderr")
  if (length(sd)) {
    tau <- oe$tau
    g <- if (is.matrix(tau)) .group_index(colnames(tau), .data_lc(data), type)[sd] else rep(1L, length(sd))
    if (anyNA(g)) stop("'tau' has no entry for some 'sderr' observations (location classes ",
                       paste(unique(.data_lc(data)[sd][is.na(g)]), collapse = ", "), ").", call. = FALSE)
    tm <- matrix(tau, nrow = 2)
    s <- tm[1, g] * data$x.err[sd]; q <- tm[2, g] * data$y.err[sd]
    out[sd, ] <- cbind(s^2, q^2, s * q * oe$rho_o)
  }
  ep <- which(type %in% "epar")
  if (length(ep)) {
    Ma <- data$smaj[ep]; ma <- data$smin[ep] * oe$psi
    if (isTRUE(oe$ell_power)) {
      ref <- if (is.null(oe$ell_ref)) .ell_ref(data, ep) else oe$ell_ref
      Ma <- oe$psi_maj * ref[["maj"]] * (data$smaj[ep] / ref[["maj"]])^oe$b_maj
      ma <- oe$psi * ref[["min"]] * (data$smin[ep] / ref[["min"]])^oe$b_min
    }
    e <- data$eor[ep]
    M2 <- Ma^2 / 2; m2 <- ma^2 / 2
    out[ep, ] <- cbind(M2 * sin(e)^2 + m2 * cos(e)^2, M2 * cos(e)^2 + m2 * sin(e)^2,
                       0.5 * (Ma^2 - ma^2) * cos(e) * sin(e))
  }
  out
}

# Distribution code (0 Gaussian, 1 t, 2 Huber) and shape (df or k) of each row
.obs_shape <- function(data, oe) {
  n <- nrow(data)
  type <- .obs_type(data)
  dist <- .dist_per_obs(oe$obs_dist, data)
  shape <- rep(NA_real_, n)
  for (d in 1:2) {
    rows <- which(dist == d & !is.na(type))
    if (!length(rows)) next
    v <- if (d == 1) oe$df else oe$k
    if (length(v) == 1 && is.null(names(v))) { shape[rows] <- v; next }
    g <- .group_index(names(v), .data_lc(data)[rows], type[rows])
    if (anyNA(g)) stop("'", if (d == 1) "df" else "k", "' has no entry for some observations with obs_dist = \"",
                       .dist_choices[d + 1], "\".", call. = FALSE)
    shape[rows] <- unname(v)[g]
  }
  list(dist = dist, shape = shape)
}

# Mahalanobis radius at probability u of the bivariate error distribution (d2 = r' Sigma^-1 r):
#   Gaussian  d2 ~ chi-square(2)
#   t (df)    P(d2 > x) = (1 + x / df)^(-df / 2)
#   Huber (k) d = k sqrt(s^2 - 1), P(s - 1 > a / k^2) = exp(-a) (1 + a / (k^2 + 1))   (see rmvhyp in simulateLangevin.cpp)
.radial_quantile <- function(u, dist, shape) {
  q <- 1 - u
  if (dist == 0) return(sqrt(-2 * log(q)))
  if (dist == 1) return(sqrt(shape * (q^(-2 / shape) - 1)))
  k2 <- shape^2
  a <- -log(q)
  for (i in 1:50) {                                  # Newton: -a + log(1 + a / (k2 + 1)) = log(q), decreasing in a
    f <- -a + log1p(a / (k2 + 1)) - log(q)
    a <- a + f / (1 - 1 / (k2 + 1 + a))
  }
  s <- 1 + a / k2
  shape * sqrt(s^2 - 1)
}

# Bilinear interpolation of a single-layer raster at cell centers (as terra::extract(method = "bilinear")), as a
# function of x and y; points beyond the outer cell centers take the value at the edge
.bilinear_fun <- function(r) {
  m <- terra::as.matrix(r[[1]], wide = TRUE)                 # row 1 = top
  e <- as.vector(terra::ext(r)); res <- terra::res(r)
  nr <- nrow(m); nc <- ncol(m)
  function(x, y) {
    fc <- pmin(pmax((x - e[[1]]) / res[1] + 0.5, 1), nc)     # column position (1 = first cell center)
    fr <- pmin(pmax((e[[4]] - y) / res[2] + 0.5, 1), nr)     # row position from the top
    c0 <- pmin(floor(fc), nc - 1L); r0 <- pmin(floor(fr), nr - 1L)
    if (nc == 1) c0 <- rep(1L, length(x)); if (nr == 1) r0 <- rep(1L, length(x))
    tc <- fc - c0; tr <- fr - r0
    c1 <- pmin(c0 + 1L, nc); r1 <- pmin(r0 + 1L, nr)
    v00 <- m[cbind(r0, c0)]; v01 <- m[cbind(r0, c1)]; v10 <- m[cbind(r1, c0)]; v11 <- m[cbind(r1, c1)]
    out <- (1 - tr) * ((1 - tc) * v00 + tc * v01) + tr * ((1 - tc) * v10 + tc * v11)
    out[is.na(x) | is.na(y)] <- NA
    out
  }
}

# Strata of the radial probability: width 0.02 up to 0.98, then down the tail to 1 - 1e-9 in steps of a quarter
# decade, and the rest; each stratum is represented by the radius at its probability midpoint in 'nAngles' directions,
# rotated from stratum to stratum (golden ratio) so that the directions of the strata do not line up
.support_design <- function(nAngles = 48) {
  b <- c(seq(0, 0.98, by = 0.02), 1 - 10^-seq(1.75, 9, by = 0.25), 1)
  list(u = (b[-1] + b[-length(b)]) / 2, w = diff(b), nAngles = nAngles,
       phase = (seq_len(length(b) - 1) * 0.6180339887) %% 1)
}

# Probability that the error distribution of each row puts where sdf > -tolerance.
# x, y: locations; S: n x 3 covariances (vx, vy, cxy; NA = no error, the location counts as a point);
# dist, shape: distribution of each row; sdf: signed distance raster (positive = allowed).
# Only the strata that can reach the other side of the boundary (radius x largest axis >= |sdf| - one cell) are
# evaluated; points beyond the raster take the value at its edge.
.support_prob <- function(x, y, S, dist, shape, sdf, tolerance = 0) {
  n <- length(x)
  p <- rep(NA_real_, n)
  ok <- which(!is.na(x) & !is.na(y))
  if (!length(ok)) return(p)
  res <- terra::res(sdf)
  at <- .bilinear_fun(sdf)
  allowed <- function(px, py) { v <- at(px, py); !is.na(v) & v > -tolerance }
  s0 <- at(x[ok], y[ok]) + tolerance
  inside <- !is.na(s0) & s0 > 0
  p[ok] <- ifelse(is.na(s0), NA_real_, as.numeric(inside))     # NA: location off the barrier raster (or in an NA cell)
  err <- ok[stats::complete.cases(S[ok, , drop = FALSE]) & !is.na(s0)]
  if (!length(err)) return(p)
  des <- .support_design()
  ns <- length(des$u)
  dist[is.na(dist)] <- 0L
  # Mahalanobis radii of every stratum for every row (one evaluation per distinct distribution)
  R <- matrix(NA_real_, n, ns)
  key <- paste(dist[err], ifelse(dist[err] == 0, 0, shape[err]))
  for (kk in unique(key)) {
    r <- err[key == kk]
    R[r, ] <- rep(.radial_quantile(des$u, dist[r[1]], shape[r[1]]), each = length(r))
  }
  smax <- sqrt((S[, 1] + S[, 2]) / 2 + sqrt(((S[, 1] - S[, 2]) / 2)^2 + S[, 3]^2))   # largest axis (sd)
  s0f <- rep(NA_real_, n); s0f[ok] <- s0
  need <- R[err, , drop = FALSE] * smax[err] >= pmax(abs(s0f[err]) - max(res), 0)
  if (!any(need)) return(p)
  # Cholesky factor of each covariance: dx = l11 z1, dy = l21 z1 + l22 z2
  l11 <- sqrt(S[, 1]); l21 <- S[, 3] / l11; l22 <- sqrt(pmax(S[, 2] - l21^2, 0))
  frac <- matrix(rep(as.numeric(inside[match(err, ok)]), ns), length(err))   # strata that cannot cross: center's side
  pairs <- which(need, arr.ind = TRUE)                                           # (row in err, stratum)
  na <- des$nAngles
  for (blk in split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / 20000))) {   # 20000 x 48 points at a time
    i <- err[pairs[blk, 1]]; j <- pairs[blk, 2]
    th <- 2 * pi * (outer(des$phase[j], 0:(na - 1), "+") / na)
    rr <- R[cbind(i, j)]
    z1 <- rr * cos(th); z2 <- rr * sin(th)
    px <- x[i] + l11[i] * z1
    py <- y[i] + l21[i] * z1 + l22[i] * z2
    frac[pairs[blk, , drop = FALSE]] <- rowMeans(matrix(allowed(c(px), c(py)), length(blk)))
  }
  p[err] <- as.vector(frac %*% des$w)
  pmin(pmax(p, 0), 1)
}

#' Probability of each observation's error distribution in the allowed area
#'
#' For each observation, the probability that the true location lies in the allowed area (\code{barrier > 0}, or
#' within \code{tolerance} of it) under the observation error model of \code{\link{fitLangevin}}: the error ellipse
#' (with \code{psi} or the power law) or \code{x.err}/\code{y.err} (with \code{tau} and \code{rho_o}), and the
#' Gaussian, t or pseudo-Huber distribution (\code{obs_dist}) with its \code{df} or \code{k}.
#'
#' @param data A \code{dataLangevin} object.
#' @param barrier The barrier: the signed distance raster of \code{\link{prepBarrier}} (e.g.
#'   \code{spatialCovs$barrier}), a binary mask (1 = allowed) or polygons (with \code{template} and
#'   \code{restricted}), as for \code{\link{prepBarrier}}.
#' @param obsError The observation error model: a \code{fitLangevin} object (its estimates), an \code{\link{obsError}}
#'   object, or a list of observation parameters (Gaussian errors). Default: \code{NULL} (Gaussian, the reported errors
#'   as they are).
#' @param tolerance Distance (map units) into the barrier that still counts as allowed. Default: 0.
#' @param template,restricted Used when \code{barrier} is polygons, see \code{\link{prepBarrier}}.
#'
#' @details
#' The probability is computed by stratified integration over the error distribution: the radial (Mahalanobis)
#' probability is cut into 79 strata, 49 of width 0.02 up to 0.98 and then quarter-decades down the tail to
#' \eqn{10^{-9}}, each evaluated in 48 directions with bilinear interpolation of the signed distance. The result is
#' deterministic, resolves probabilities far below 1\% (the tail strata are what matters for an observation deep
#' inside the barrier) and is exact for an error that is small compared with the cells. Only the strata that can
#' reach the other side of the boundary are evaluated, so observations far from it cost nothing. Points beyond the
#' raster take the value at its edge.
#'
#' The probability is about the observation, not the animal: it says how plausible it is that the observation came
#' from the allowed area. An observation with (almost) none is inconsistent with the model's barrier.
#'
#' @return A data frame with one row per row of \code{data}: \code{depth} (distance inside the barrier, map units;
#'   negative in the allowed area) and \code{support} (the probability in the allowed area; 0 or 1 for an observation
#'   without error). Both are \code{NA} for rows without an observation and for observations off the barrier raster.
#' @seealso \code{\link{obsError}}, \code{\link{trimTracks}}, \code{\link{maskLeakage}}
#' @export
obsSupport <- function(data, barrier, obsError = NULL, tolerance = 0, template = NULL, restricted = FALSE) {
  data <- class_dataLangevin(data)
  if (!is.numeric(tolerance) || length(tolerance) != 1 || tolerance < 0) stop("'tolerance' must be a single non-negative number.")
  sdf <- suppressMessages(.barrier_sdf(barrier, template, restricted, argname = "barrier"))$sdf
  .obs_support(data, sdf, .as_obsError(obsError), tolerance)
}

.obs_support <- function(data, sdf, oe, tolerance = 0, rows = NULL) {
  n <- nrow(data)
  obs <- !is.na(data$x) & !is.na(data$y)
  if (!is.null(rows)) obs <- obs & seq_len(n) %in% rows
  depth <- rep(NA_real_, n)
  depth[obs] <- -.bilinear_fun(sdf)(data$x[obs], data$y[obs])
  S <- .obs_cov(data, oe)
  sh <- .obs_shape(data, oe)
  x <- ifelse(obs, data$x, NA_real_)
  data.frame(depth = depth, support = .support_prob(x, data$y, S, sh$dist, sh$shape, sdf, tolerance))
}
