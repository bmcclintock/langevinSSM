#' Calculate and plot relative habitat selection
#'
#' Computes a relative habitat selection curve (proportional to \eqn{\exp(X\beta)})
#' across the range of a focal spatial covariate from a fitted \code{\link{fitLangevin}}
#' model, holding all other covariates at their raster mean or median. Optionally
#' computes pointwise confidence intervals and back-transforms the x-axis to the original
#' covariate units when \code{spatialCovs} were rescaled with \code{\link{smoothCovs}}.
#'
#' @param fit A \code{fitLangevin} object returned by \code{\link{fitLangevin}}.
#' @param spatialCovs Named list of \code{\link[terra]{SpatRaster-class}} objects used
#'   to fit \code{fit} (the same list passed to \code{\link{fitLangevin}}).
#' @param cov Character string naming the focal covariate in \code{spatialCovs} for
#'   which to compute relative selection.
#' @param orig_spatialCovs Optional named list of unscaled
#'   \code{\link[terra]{SpatRaster-class}} objects containing \code{cov}. When provided,
#'   the x-axis is back-transformed from the scaled model units to the original units of
#'   \code{orig_spatialCovs[[cov]]}. If \code{spatialCovs} was produced by
#'   \code{\link{smoothCovs}} (carrying attribute \code{"smooth_sd"}), the focal layer
#'   is smoothed with \code{rescale = FALSE} before extracting its mean and standard
#'   deviation so the back-transformation matches \code{terra::scale()} exactly.
#'   Default: \code{NULL} (no back-transformation).
#' @param normalize Character string specifying how to normalize the selection curve:
#'   \code{"rss"} (default) computes Relative Selection Strength (Avgar et al. 2017)
#'   relative to the focal covariate's \code{ref} value,
#'   \eqn{\exp((X - X_0)\beta)};
#'   \code{"area"} normalizes the curve to integrate to 1 over the plotted covariate
#'   range (in original units if \code{orig_spatialCovs} is provided, or model units
#'   otherwise);
#'   \code{"max"} scales the curve so its maximum value is 1;
#'   \code{"none"} returns unnormalized \eqn{\exp(X\beta)} (or \eqn{X\beta} when
#'   \code{log = TRUE}).
#' @param log Logical. If \code{TRUE} (default), returns and plots selection on the
#'   natural log scale (e.g., log-RSS, \eqn{(X - X_0)\beta}, when
#'   \code{normalize = "rss"}).
#' @param n Integer. Number of evenly spaced points at which to evaluate the focal
#'   covariate across its raster range. Default: \code{100}.
#' @param ref Character string specifying the summary statistic at which non-focal
#'   covariates are held constant (and the baseline \eqn{x_0} used when
#'   \code{normalize = "rss"}): \code{"mean"} (default) or \code{"median"}.
#' @param level Numeric between 0 and 1. Confidence level for the pointwise confidence
#'   intervals. Default: \code{0.95}.
#' @param nsim Integer. Number of Monte Carlo draws from the asymptotic normal
#'   distribution of \eqn{\hat{\beta}} used to compute confidence intervals when
#'   \code{normalize} is \code{"area"} or \code{"max"}. Ignored when
#'   \code{normalize} is \code{"rss"} or \code{"none"}. Default: \code{5000}.
#' @param plot Logical. If \code{TRUE} (default), draws a base R line plot of relative
#'   selection (with a shaded confidence band when available) against \code{x_orig}.
#'
#' @details
#' The habitat formula is extracted from \code{fit$conditions$formula} (if \code{NULL},
#' all layers of \code{spatialCovs} are included as main effects). Single-term powers
#' such as \code{bathy^2} are rewritten as \code{I(bathy^2)} and the intercept is
#' dropped, matching the internal design matrix construction of
#' \code{\link{fitLangevin}}.
#'
#' When \code{normalize = "rss"} or \code{"none"}, exact pointwise Wald confidence
#' intervals are computed on the linear predictor \eqn{\eta = X_{\text{eval}}\hat{\beta}}
#' (where \eqn{X_{\text{eval}} = X - X_0} for \code{"rss"} and \eqn{X_{\text{eval}} = X}
#' for \code{"none"}) with variance
#' \eqn{\mathrm{Var}(\hat{\eta}) = \mathrm{diag}(X_{\text{eval}}\hat{\Sigma}_\beta X_{\text{eval}}^\top)},
#' where \eqn{\hat{\Sigma}_\beta} is extracted from \code{fit$covariance$natural}, and
#' exponentiated when \code{log = FALSE}. When \code{normalize = "area"} or
#' \code{"max"}, pointwise confidence intervals are computed by drawing \code{nsim}
#' parameter vectors from \eqn{\mathcal{N}(\hat{\beta}, \hat{\Sigma}_\beta)},
#' normalizing each simulated curve, and taking pointwise quantiles. If standard errors
#' were not computed during fitting (\code{calcSE = FALSE}) or the covariance matrix is
#' not finite (or not positive definite for Monte Carlo draws), confidence bounds are
#' omitted.
#'
#' When \code{plot = TRUE}, a dashed horizontal reference line is drawn at the null
#' (no-selection) baseline for \code{normalize = "rss"} (0 on the log scale, 1 on the
#' natural scale) and \code{normalize = "area"} (the uniform density
#' \eqn{1 / (\max(x) - \min(x))}, or its log).
#'
#' @return Invisibly returns a \code{data.frame} with \code{n} rows and columns:
#' \describe{
#'   \item{x_model}{Focal covariate values on the scale used in \code{fit}.}
#'   \item{x_orig}{Focal covariate values on the original scale (identical to
#'     \code{x_model} if \code{orig_spatialCovs = NULL}).}
#'   \item{rel_sel}{Estimated relative selection (normalized according to
#'     \code{normalize}, and log-transformed if \code{log = TRUE}).}
#'   \item{lower}{Lower confidence bound (included if \code{fit$covariance$natural}
#'     is available and valid).}
#'   \item{upper}{Upper confidence bound (included if \code{fit$covariance$natural}
#'     is available and valid).}
#' }
#'
#' @references
#' Avgar, T., Lele, S. R., Keim, J. L., & Boyce, M. S. (2017). Relative Selection
#' Strength: Quantifying effect size in habitat- and step-selection inference.
#' \emph{Ecology and Evolution}, 7(14), 5322--5330.
#'
#' Fieberg, J., Signer, J., Smith, B., & Avgar, T. (2021). A 'How to' guide for
#' interpreting parameters in habitat-selection analyses. \emph{Journal of Animal
#' Ecology}, 90(5), 1027--1043.
#'
#' @seealso \code{\link{fitLangevin}}, \code{\link{smoothCovs}}, \code{\link{getUD}}
#'
#' @examples
#' \donttest{
#' fit <- fitLangevin(data = exampleDat,
#'                    spatialCovs = exampleCovs,
#'                    formula = ~ cov1 + cov2 + cov3 + d2c)
#'
#' # Plot log-RSS for cov1
#' rs <- relativeSelection(fit = fit,
#'                         spatialCovs = exampleCovs,
#'                         cov = "cov1")
#' head(rs)
#' }
#'
#' @export
relativeSelection <- function(fit,
                              spatialCovs,
                              cov,
                              orig_spatialCovs = NULL,
                              normalize = c("rss", "area", "max", "none"),
                              log = TRUE,
                              n = 100,
                              ref = c("mean", "median"),
                              level = 0.95,
                              nsim = 5000,
                              plot = TRUE) {
  if (!inherits(fit, "fitLangevin")) stop("'fit' must be a fitLangevin object.")
  if (!cov %in% names(spatialCovs)) {
    stop("Covariate '", cov, "' not found in 'spatialCovs'.")
  }
  normalize <- match.arg(normalize)
  ref <- match.arg(ref)

  # 1. Extract formula from fit (NULL means all covariates in spatialCovs)
  fml <- fit$conditions$formula
  if (is.null(fml)) {
    fml <- stats::reformulate(names(spatialCovs), intercept = FALSE)
  } else {
    # Match langevinSSM's power handling: rewrite single-term powers (e.g. bathy^2 -> I(bathy^2))
    rewrite_powers <- function(e) {
      if (!is.call(e)) return(e)
      op <- as.character(e[[1]])
      if (op == "^" && !(is.call(e[[2]]) && as.character(e[[2]][[1]]) == "(")) {
        return(call("I", e))
      }
      if (op %in% c("+", "-", "*", ":", "/", "(", "%in%", "^") && length(e) > 1L) {
        for (k in 2:length(e)) e[[k]] <- rewrite_powers(e[[k]])
      }
      e
    }
    fml <- stats::as.formula(call("~", rewrite_powers(fml[[2]])), env = environment(fml))
  }

  # 2. Build prediction grid and reference row on the model's covariate scale
  ref_vals <- lapply(names(spatialCovs), function(nm) {
    r <- spatialCovs[[nm]]
    if (ref == "mean") {
      terra::global(r, "mean", na.rm = TRUE)$mean[1]
    } else {
      stats::median(terra::values(r), na.rm = TRUE)
    }
  })
  names(ref_vals) <- names(spatialCovs)

  newdata <- lapply(names(spatialCovs), function(nm) {
    if (nm == cov) {
      rng <- range(terra::values(spatialCovs[[nm]]), na.rm = TRUE)
      seq(rng[1], rng[2], length.out = n)
    } else {
      rep(ref_vals[[nm]], n)
    }
  })
  names(newdata) <- names(spatialCovs)
  newdata <- as.data.frame(newdata, check.names = FALSE)
  ref_df  <- as.data.frame(ref_vals, check.names = FALSE)

  # 3. Back-transform x-axis to original units if orig_spatialCovs is provided
  x_model <- newdata[[cov]]
  x_orig  <- x_model
  if (!is.null(orig_spatialCovs)) {
    if (!cov %in% names(orig_spatialCovs)) {
      stop("Covariate '", cov, "' not found in 'orig_spatialCovs'.")
    }
    smooth_sd <- attr(spatialCovs, "smooth_sd")
    r_unscaled <- if (!is.null(smooth_sd)) {
      langevinSSM::smoothCovs(orig_spatialCovs[cov], sd = smooth_sd, rescale = FALSE)[[1]]
    } else {
      orig_spatialCovs[[cov]]
    }
    stats_orig <- terra::global(r_unscaled, c("mean", "sd"), na.rm = TRUE)
    x_orig <- x_model * stats_orig$sd[1] + stats_orig$mean[1]
  }

  # 4. Build design matrix (no intercept, matching langevinSSM)
  all_data <- rbind(newdata, ref_df)
  tt <- stats::terms(fml, data = all_data)
  attr(tt, "intercept") <- 0L
  X_all <- stats::model.matrix(tt, data = all_data)
  X  <- X_all[seq_len(n), , drop = FALSE]
  X0 <- X_all[n + 1L, , drop = FALSE]

  # 5. Extract habitat selection coefficients and compute selection curve
  nat_est  <- fit$estimates$natural
  beta_idx <- grep("^beta", rownames(nat_est))
  beta     <- nat_est[beta_idx, "Estimate"]

  if (length(beta) != ncol(X)) {
    stop(sprintf(
      "Mismatch between number of beta estimates (%d) and design matrix columns (%d).",
      length(beta), ncol(X)
    ))
  }

  res <- data.frame(
    x_model = x_model,
    x_orig  = x_orig
  )

  if (normalize %in% c("rss", "none")) {
    X_eval <- if (normalize == "rss") sweep(X, 2, X0[1, ], "-") else X
    eta    <- as.numeric(X_eval %*% beta)
    res$rel_sel <- if (log) eta else exp(eta)

    if (!is.null(fit$covariance$natural)) {
      V <- fit$covariance$natural[beta_idx, beta_idx, drop = FALSE]
      if (all(is.finite(V))) {
        se_eta <- sqrt(rowSums((X_eval %*% V) * X_eval))
        z <- stats::qnorm(1 - (1 - level) / 2)
        res$lower <- if (log) eta - z * se_eta else exp(eta - z * se_eta)
        res$upper <- if (log) eta + z * se_eta else exp(eta + z * se_eta)
      }
    }
  } else {
    dx <- mean(diff(x_orig))
    transform_curve <- if (normalize == "area") {
      function(e) {
        w <- exp(e - max(e))
        val <- w / sum(w * dx)
        if (log) log(val) else val
      }
    } else {
      function(e) {
        val <- e - max(e)
        if (log) val else exp(val)
      }
    }

    eta <- as.numeric(X %*% beta)
    res$rel_sel <- transform_curve(eta)

    if (!is.null(fit$covariance$natural)) {
      V <- fit$covariance$natural[beta_idx, beta_idx, drop = FALSE]
      if (all(is.finite(V))) {
        L <- tryCatch(chol(V), error = function(e) NULL)
        if (!is.null(L)) {
          Z <- matrix(stats::rnorm(length(beta) * nsim), nrow = length(beta), ncol = nsim)
          beta_sim <- beta + t(L) %*% Z
          eta_sim  <- X %*% beta_sim
          sel_sim  <- apply(eta_sim, 2, transform_curve)

          alpha <- (1 - level) / 2
          res$lower <- apply(sel_sim, 1, stats::quantile, probs = alpha, na.rm = TRUE)
          res$upper <- apply(sel_sim, 1, stats::quantile, probs = 1 - alpha, na.rm = TRUE)
        }
      }
    }
  }

  # 6. Plot
  if (plot) {
    y_lab <- switch(
      normalize,
      rss  = if (log) "log(RSS)" else "Relative selection strength (RSS)",
      area = if (log) "log(Relative selection density)" else "Relative selection density",
      max  = if (log) "log(Relative selection, max = 1)" else "Relative selection (max = 1)",
      none = if (log) "log(Relative selection)" else "Relative selection"
    )

    y_lim <- if ("upper" %in% names(res)) {
      range(c(res$lower, res$upper), na.rm = TRUE)
    } else {
      range(res$rel_sel, na.rm = TRUE)
    }

    plot(res$x_orig, res$rel_sel, type = "n", ylim = y_lim,
         xlab = cov, ylab = y_lab)
    if ("upper" %in% names(res)) {
      graphics::polygon(
        c(res$x_orig, rev(res$x_orig)),
        c(res$lower, rev(res$upper)),
        col = grDevices::adjustcolor("grey70", alpha.f = 0.45),
        border = NA
      )
    }
    if (normalize == "rss") {
      graphics::abline(h = if (log) 0 else 1, lty = 2, col = "grey40")
    } else if (normalize == "area") {
      unif_val <- 1 / diff(range(res$x_orig))
      graphics::abline(h = if (log) log(unif_val) else unif_val, lty = 2, col = "grey40")
    }
    graphics::lines(res$x_orig, res$rel_sel, lwd = 2)
  }

  invisible(res)
}
