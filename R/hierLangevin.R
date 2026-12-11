# --- Helper: Constructor/validator for hierLangevin class ---
class_hierLangevin <- function(x) {
  if (!is.list(x)) stop("x must be a list to be a 'hierLangevin' object.")
  req_elements <- c("par", "objective", "convergence", "estimates", "covariance", "conditions", "signatures")
  missing_elements <- setdiff(req_elements, names(x))
  if (length(missing_elements) > 0) {
    stop("Missing required list elements for 'hierLangevin': ", paste(missing_elements, collapse = ", "))
  }
  class(x) <- unique(c("hierLangevin", class(x)))
  return(x)
}

#' Stage II of the two-stage hierarchical fitting approach
#'
#' @description
#' Combines the per-individual point estimates and covariance matrices from a
#' list of separate \code{\link{fitLangevin}} models into a multivariate linear
#' mixed model, fit via TMB. This follows Stage II of the multistage
#' Conditionally Independent Hierarchical Model (CIHM) approach of Johnson,
#' Brost & Hooten (2022, \emph{JABES} 27:382-400). It yields population-level
#' estimates of the habitat-selection coefficients (\code{mu_beta}), movement
#' parameters (\code{mu_sigma}, and for the underdamped model, \code{mu_gamma}),
#' and their corresponding between-individual standard deviations (\code{sd_beta},
#' \code{sd_sigma}, \code{sd_gamma}).
#'
#' @details
#' Writing \eqn{\hat\theta_i} for individual \eqn{i}'s Stage I working-scale
#' point estimate and \eqn{\hat S_i} for its Hessian-based covariance matrix,
#' Stage II fits the model:
#' \deqn{\hat\theta_i \sim \mathrm{MVN}(\mu + u_i, \hat S_i), \quad u_i \sim \mathrm{N}(0, D)}
#' with \eqn{\hat S_i} treated as \strong{fixed/known} and \eqn{D} a diagonal
#' matrix of between-individual variances.
#'
#' \strong{Observation models:} by default (\code{params = "movement"}) only the movement
#' and habitat selection parameters are pooled, so each individual's observation (measurement error)
#' parameters can be estimated separately, and with a different observation model if needed.
#'
#' \strong{Barriers:} if the Stage I fits include a \code{barrier}, all
#' individuals must have been fitted with the same barrier and the same
#' \code{lambda} mode. With \code{lambda = "tied"} (hard wall) or a common fixed
#' \code{lambda}, the barrier strength is known and is not part of Stage II.
#' With \code{lambda = "estimate"}, \eqn{\log\lambda} (natural scale, i.e.
#' independent of \code{scaleFactor}) is pooled like the other parameters,
#' giving \code{mu_log_lambda}/\code{sd_log_lambda} (working scale),
#' \code{mu_lambda} (natural scale) and individual predictions
#' \code{estimates$random$lambda}. Because the barrier term of the stationary
#' density, \eqn{-\lambda\min(d,0)^2/2}, is linear in \eqn{\lambda},
#' \code{\link{getUD}} and \code{\link{regionProb}} then treat \eqn{\lambda}
#' like a habitat selection coefficient (population-level: integrated over
#' \eqn{\log\lambda \sim N(\mu_{\log\lambda}, sd_{\log\lambda}^2)}; individual-level:
#' each individual's \eqn{\lambda}). Every individual must have a finite Stage I
#' standard error for \code{log_lambda}; if an individual rarely enters the
#' restricted zone, \eqn{\lambda} is not identifiable and hierLangevin stops.
#'
#' \strong{Maximum Penalized Likelihood (MPL):} Optional penalty
#' (Chung, Rabe-Hesketh, Dorie, Gelman & Liu 2013, Psychometrika) can be
#' applied to the population-level log standard deviations via the \code{mpl} argument to
#' help avoid boundary (zero-variance) collapse when a covariate's
#' between-individual signal is weak.
#'
#' @param fit_list A list of \code{fitLangevin} objects (one per individual).
#' Elements that are not valid \code{fitLangevin} objects (e.g., failed fits
#' returning \code{NULL} or \code{try-error}) are automatically dropped with a warning.
#' If the list is named, the names are used as individual IDs; otherwise, generic
#' IDs ("ind_1", "ind_2", etc.) are generated.
#' @param mpl Logical or numeric. Controls an optional maximum penalized likelihood
#' (MPL) penalty on the population-level log standard deviations
#' (Chung et al. 2013). The term added to the log-likelihood is
#' \code{(alpha - 1) * log(sd_j)} for each parameter \code{j}.
#' \itemize{
#'   \item \code{FALSE} (default): no penalty. Unbiased MLE, but risks boundary collapse.
#'   \item \code{1}: numerically identical to \code{FALSE} (zero penalty).
#'   \item \code{TRUE}: uses Chung et al.'s recommended default \code{alpha = 2}.
#'   \item Numeric scalar or vector of length \code{p}: sets \code{alpha} directly. Values \code{> 1} counteract boundary collapse.
#' }
#' @param id_col_name Character string. The column name to use for the individual IDs in the
#' returned \code{estimates$random} data frames. Default: \code{"id"}. Note this controls the
#' \emph{name} of the column. The \emph{values} within this column are populated by the names of
#' \code{fit_list} (if provided), or generated automatically (e.g., "ind_1", "ind_2").
#' @param silent Logical indicating whether or not to disable TMB tracing
#' information. Default: \code{TRUE}.
#' @param control List controlling the outer \code{\link[stats]{nlminb}}
#' optimization. Default: \code{list(trace = 0, iter.max = 1000, eval.max = 1000)}.
#'
#' @param params Which Stage I working-scale parameters to pool. \code{"movement"} (default): the
#' habitat selection coefficients (\code{beta_*}), \code{log_sigma}, \code{log_gamma} and, if estimated,
#' \code{log_lambda}. Observation process parameters (\code{l_psi}, \code{l_tau}, \code{l_df}, etc.)
#' are then treated as individual-specific nuisance parameters: they are not pooled, and individuals
#' may be fitted with different observation models (e.g. a simpler one for short tracks). The pooled
#' parameters' marginal Stage I covariance (the corresponding block of the Hessian-based covariance)
#' is used, so their uncertainty includes that of the individual's observation parameters.
#' \code{"all"}: pool every working-scale parameter (all individuals must then have identical
#' working-scale parameter names). A character vector of working-scale parameter names
#' (e.g. \code{c("beta_bathy", "log_sigma")}) pools just those, which every individual must have.
#' @return An object of class \code{hierLangevin}, a list containing:
#' \item{par}{The optimized outer (fixed-effect) parameter vector.}
#' \item{objective}{The negative log-likelihood at the optimum.}
#' \item{convergence}{Convergence code from \code{\link[stats]{nlminb}} (0 = converged).}
#' \item{estimates}{A list with elements \code{working} (population-level
#' means and SDs on the working/log scale), \code{natural} (population-level
#' means on the natural scale, i.e. \code{mu_sigma}, \code{mu_gamma}
#' exponentiated, with delta-method SEs), and \code{random} (per-individual
#' natural-scale predictions/BLUPs and their SEs).}
#' \item{covariance}{A list with elements \code{working} and \code{natural} containing the Hessian-based covariance matrices for the population-level parameters. It also includes the sparse \code{jointPrecision} matrix of the random effects.}
#' \item{conditions}{A list recording the call's arguments for reproducibility.}
#' \item{signatures}{A list containing the spatial covariate signature shared by all individuals in the model.}
#'
#' @references
#' Johnson DS, Brost BM, Hooten MB (2022). Greater Than the Sum of its Parts:
#' Computationally Flexible Bayesian Hierarchical Modeling. \emph{Journal of
#' Agricultural, Biological and Environmental Statistics}, 27, 382-400.
#'
#' Lele SR, Glen K, Ponciano JM (2025). Practical Consequences of the Bias in
#' the Laplace Approximation to Marginal Likelihood for Hierarchical Models.
#' \emph{Entropy}, 27(3), 289.
#'
#' Chung Y, Rabe-Hesketh S, Dorie V, Gelman A, Liu J (2013). A nondegenerate
#' penalized likelihood estimator for variance parameters in multilevel
#' models. \emph{Psychometrika}, 78(4), 685-709.
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb sd
#' @export
hierLangevin <- function(fit_list, mpl = FALSE, id_col_name = "id", silent = TRUE,
                         control = list(trace = 0, iter.max = 1000, eval.max = 1000), params = "movement") {

  if (!is.list(fit_list) || length(fit_list) == 0 || inherits(fit_list, "fitLangevin")) {
    stop("'fit_list' must be a list containing fitted 'fitLangevin' objects.")
  }

  # Filter out failed fits (e.g., try-errors or NULLs from lapply loops)
  valid_idx <- vapply(fit_list, inherits, logical(1), "fitLangevin")
  if (!all(valid_idx)) {
    warning(sprintf("Dropped %d element(s) from 'fit_list' that were not valid 'fitLangevin' objects.",
                    sum(!valid_idx)))
    fit_list <- fit_list[valid_idx]
  }

  n <- length(fit_list)
  if (n < 2) stop("hierLangevin requires at least 2 successful individual fits.")

  # Assign IDs
  ids <- names(fit_list)
  if (is.null(ids)) {
    ids <- paste0("ind_", seq_len(n))
  }

  # Extract parameter names and configuration from the first fit
  .pooled_names <- function(f) {
    nm <- rownames(f$estimates$working)
    if (identical(params, "all")) return(nm)
    if (identical(params, "movement")) return(nm[grepl("^beta", nm) | nm %in% c("log_sigma", "log_gamma", "log_lambda")])
    params
  }
  if (!is.character(params) || length(params) == 0 || anyNA(params)) {
    stop("'params' must be \"movement\", \"all\", or a character vector of working-scale parameter names.")
  }
  param_names <- .pooled_names(fit_list[[1]])
  p <- length(param_names)
  if (p == 0) stop("No working-scale parameters to pool.")
  model_type <- fit_list[[1]]$conditions$model # Assuming fitLangevin stores the model type

  # Extract barrier and scaling metadata to pass downstream
  base_barrier <- fit_list[[1]]$conditions$barrier
  base_lambda <- fit_list[[1]]$conditions$lambda
  # Barrier-strength mode of each fit. All individuals must share it:
  #  - "tied":     lambda = Inf (hard wall) for everyone; nothing to pool.
  #  - "fixed":    a known constant, so it must be the same for everyone.
  #  - "estimate": log(lambda) is pooled like any other working-scale parameter (random effect).
  .lambda_mode_of <- function(f) {
    if (is.null(f$conditions$barrier)) return("none")
    m <- f$conditions$lambda_mode
    if (is.null(m)) m <- if (is.numeric(f$conditions$lambda) && is.infinite(f$conditions$lambda)) "tied" else "fixed"
    # lambda = "estimate" with map = list(lambda = factor(NA)) leaves lambda at a known value
    if (identical(m, "estimate") && !("log_lambda" %in% rownames(f$estimates$working))) m <- "fixed"
    m
  }
  base_lambda_mode <- .lambda_mode_of(fit_list[[1]])
  base_sf <- if (!is.null(fit_list[[1]]$conditions$scaleFactor)) fit_list[[1]]$conditions$scaleFactor else 1
  base_covs_sig <- fit_list[[1]]$signatures$covs
  base_onset <- .cond_onset(fit_list[[1]]$conditions)

  # Initialize structures
  theta_hat <- matrix(NA_real_, n, p, dimnames = list(ids, param_names))
  Shat <- array(NA_real_, dim = c(p, p, n), dimnames = list(param_names, param_names, ids))

  # Populate Stage I estimates and covariance matrices
  for (i in seq_len(n)) {
    est_all_i <- fit_list[[i]]$estimates$working
    # (checked before the parameter names, which differ when only some fits estimate lambda)
    mode_i <- .lambda_mode_of(fit_list[[i]])
    if (!identical(mode_i, base_lambda_mode)) {
      stop(sprintf("Individual '%s' was fitted with lambda mode \"%s\" but individual '%s' with \"%s\". All individuals must use the same lambda mode (all \"tied\", all \"estimate\", or all the same fixed value).",
                   ids[i], mode_i, ids[1], base_lambda_mode))
    }
    if (!identical(.pooled_names(fit_list[[i]]), param_names) || !all(param_names %in% rownames(est_all_i))) {
      stop(sprintf("Working-scale parameter names for individual '%s' do not match individual '%s'. ",
                   ids[i], ids[1]),
           if (identical(params, "all")) "With params = \"all\", all individuals must be fitted with the exact same model and spatial covariates."
           else "All individuals must be fitted with the same movement model and spatial covariates (and have every parameter in 'params').")
    }
    sel_i <- match(param_names, rownames(est_all_i))
    est_i <- est_all_i[sel_i, , drop = FALSE]

    # Check for identical structural arguments
    if (!identical(fit_list[[i]]$conditions$barrier, base_barrier) ||
        !isTRUE(all.equal(fit_list[[i]]$signatures$barrier, fit_list[[1]]$signatures$barrier, tolerance = 1e-5))) {
      stop(sprintf("The barrier of individual '%s' does not match individual '%s'. All individuals must be fitted with the same barrier.", ids[i], ids[1]))
    }
    if (base_lambda_mode != "estimate" && !identical(fit_list[[i]]$conditions$lambda, base_lambda)) {
      stop(sprintf("Lambda penalty for individual '%s' does not match individual '%s'. All individuals fitted with a fixed lambda must use the same value.", ids[i], ids[1]))
    }
    if (!identical(.fmt_formula(fit_list[[i]]$conditions$formula), .fmt_formula(fit_list[[1]]$conditions$formula))) {
      stop(sprintf("The habitat formula of individual '%s' does not match individual '%s'. All individuals must be fitted with the same formula.", ids[i], ids[1]))
    }
    if (!isTRUE(all.equal(.cond_onset(fit_list[[i]]$conditions), base_onset))) {
      stop(sprintf("barrierOnset for individual '%s' does not match individual '%s'. All individuals must be fitted with the same barrier potential.", ids[i], ids[1]))
    }
    if (!identical(fit_list[[i]]$signatures$covs, base_covs_sig)) {
      if (!isTRUE(all.equal(fit_list[[i]]$signatures$covs, base_covs_sig, tolerance = 1e-5))) {
        stop(sprintf("spatialCovs signature for individual '%s' does not match individual '%s'. All individuals must be fitted with the exact same spatial covariates.", ids[i], ids[1]))
      }
    }
    sf_i <- if (!is.null(fit_list[[i]]$conditions$scaleFactor)) fit_list[[i]]$conditions$scaleFactor else 1
    if (!identical(sf_i, base_sf)) {
      stop(sprintf("scaleFactor argument for individual '%s' does not match individual '%s'. All individuals must be fitted with the same scaleFactor.", ids[i], ids[1]))
    }

    sigma_idx <- which(rownames(est_i) == "log_sigma")
    if (length(sigma_idx) == 1 && sf_i != 1) {
      est_i[sigma_idx, "Estimate"] <- est_i[sigma_idx, "Estimate"] + log(sf_i)
    }

    # log_lambda is on the working scale (coordinates / scaleFactor): lambda has units 1/distance^2,
    # so lambda_w = lambda * scaleFactor^2. Put it on the natural scale, as for log_sigma (units distance).
    # The beta's need no shift: covariates are not rescaled, so beta is dimensionless w.r.t. coordinates.
    lambda_idx <- which(rownames(est_i) == "log_lambda")
    if (length(lambda_idx) == 1 && sf_i != 1) {
      est_i[lambda_idx, "Estimate"] <- est_i[lambda_idx, "Estimate"] - 2 * log(sf_i)
    }

    theta_hat[i, ] <- est_i$Estimate

    cov_i <- fit_list[[i]]$covariance$working
    if (!is.null(cov_i) && all(dim(cov_i) == nrow(est_all_i))) cov_i <- as.matrix(cov_i)[sel_i, sel_i, drop = FALSE]
    if (is.null(cov_i) || any(dim(cov_i) != c(p, p))) {
      stop(sprintf("Working-scale covariance matrix unavailable for individual '%s'. ", ids[i]),
           "Ensure calcSE = TRUE was used for every individual fit in Stage I.")
    }
    Shat[, , i] <- as.matrix(cov_i)
    if (length(lambda_idx) == 1 && !all(is.finite(Shat[lambda_idx, , i]))) {
      stop(sprintf("The Stage I standard error of log_lambda is not finite for individual '%s'; the barrier strength is not identifiable for this individual (e.g. too few locations on the restricted side of the barrier). ", ids[i]),
           "Refit all individuals with lambda = \"tied\" or a common fixed lambda, or drop this individual.")
    }
    if (!all(is.finite(Shat[, , i]))) {
      stop(sprintf("The Stage I covariance matrix of the pooled parameters is not finite for individual '%s' (e.g. non-converged fit or singular Hessian). Refit or drop this individual.", ids[i]))
    }
  }

  # MPL alpha handling
  if (is.numeric(mpl) && length(mpl) >= 1 && any(mpl < 1, na.rm = TRUE)) {
    warning("'mpl' alpha < 1 applies a penalty of (alpha - 1) * log(sd), which pushes the ",
            "between-individual standard deviations TOWARDS zero and makes boundary collapse ",
            "more likely. Use mpl = 1 (or FALSE) for no penalty, and mpl > 1 to counteract ",
            "boundary collapse.", call. = FALSE)
  }
  if (isFALSE(mpl)) {
    use_mpl <- 0L
    mpl_alpha <- rep(2, p)
  } else if (isTRUE(mpl)) {
    use_mpl <- 1L
    mpl_alpha <- rep(2, p)
  } else if (is.numeric(mpl)) {
    use_mpl <- 1L
    if (length(mpl) == 1) {
      mpl_alpha <- rep(mpl[1], p)
    } else if (length(mpl) == p) {
      mpl_alpha <- as.numeric(mpl)
    } else {
      stop(sprintf("'mpl' must be a scalar or a vector of length %d (number of working-scale parameters), got length %d", p, length(mpl)))
    }
  } else {
    stop("'mpl' must be FALSE, TRUE, or a numeric scalar/vector of alpha values.")
  }

  # Determine which columns are log-scale parameters (sigma/gamma, and lambda when estimated)
  col_type <- as.integer(param_names %in% c("log_sigma", "log_gamma", "log_lambda"))

  # data_list matches the TMB template exactly
  data_list <- list(theta_hat = theta_hat, Shat = Shat,
                    use_mpl = use_mpl, mpl_alpha = mpl_alpha,
                    col_type = col_type)

  par_list <- list(
    mu = as.numeric(colMeans(theta_hat)),
    log_sd = log(pmax(apply(theta_hat, 2, sd), 1e-3)),
    u = matrix(0, n, p)
  )

  obj <- TMB::MakeADFun(c(model = "hierLangevin", data_list), par_list,
                        random = "u", DLL = "langevinSSM_TMBExports", silent = silent)
  on.exit(try(TMB::FreeADFun(obj), silent = TRUE), add = TRUE)   # C++ memory, invisible to R's gc()

  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = control)

  if (opt$convergence != 0) {
    warning(sprintf("hierLangevin outer optimization failed to converge (nlminb code: %s, message: %s)",
                    opt$convergence, opt$message))
  }

  # Ensure getJointPrecision = TRUE is called here so we don't need to rebuild tapes later
  sdr <- try(TMB::sdreport(obj, getJointPrecision = TRUE), silent = TRUE)

  estimates <- list()
  covariance <- list()

  if (inherits(sdr, "try-error")) {
    warning("TMB::sdreport failed to calculate standard errors for hierLangevin. Point estimates are available, but SEs are unavailable.")
    obj$fn(opt$par)
    rep_vals <- obj$report()
    working_names <- c(paste0("mu_", param_names), paste0("sd_", param_names))
    estimates$working <- data.frame(Estimate = c(rep_vals$mu, rep_vals$sd),
                                    "Std. Error" = NA_real_, check.names = FALSE,
                                    row.names = working_names)
    nat_names <- paste0("mu_", ifelse(col_type == 1, sub("^log_", "", param_names), param_names))
    estimates$natural <- data.frame(Estimate = rep_vals$mu_nat, "Std. Error" = NA_real_,
                                    check.names = FALSE, row.names = nat_names)
    ind_names <- ifelse(col_type == 1, sub("^log_", "", param_names), param_names)
    estimates$random <- list()
    for (j in seq_len(p)) {
      estimates$random[[ind_names[j]]] <- list(
        est = data.frame(id = ids, est = rep_vals$ind_nat[, j]),
        se = NULL
      )
      names(estimates$random[[ind_names[j]]]$est)[1] <- id_col_name
    }
  } else {
    rep_summary <- summary(sdr, "report")

    mu_rows <- rep_summary[rownames(rep_summary) == "mu", , drop = FALSE]
    sd_rows <- rep_summary[rownames(rep_summary) == "sd", , drop = FALSE]
    rownames(mu_rows) <- paste0("mu_", param_names)
    rownames(sd_rows) <- paste0("sd_", param_names)
    estimates$working <- as.data.frame(rbind(mu_rows, sd_rows))

    mu_nat_rows <- rep_summary[rownames(rep_summary) == "mu_nat", , drop = FALSE]
    nat_names <- paste0("mu_", ifelse(col_type == 1, sub("^log_", "", param_names), param_names))
    rownames(mu_nat_rows) <- nat_names
    estimates$natural <- as.data.frame(mu_nat_rows)

    ind_nat_rows <- rep_summary[rownames(rep_summary) == "ind_nat", , drop = FALSE]
    ind_names <- ifelse(col_type == 1, sub("^log_", "", param_names), param_names)
    estimates$random <- list()

    # NOTE: TMB's ADREPORT of a matrix flattens in column-major order
    for (j in seq_len(p)) {
      idx <- ((j - 1) * n + 1):(j * n)
      estimates$random[[ind_names[j]]] <- list(
        est = data.frame(id = ids, est = ind_nat_rows[idx, "Estimate"]),
        se  = data.frame(id = ids, se  = ind_nat_rows[idx, "Std. Error"])
      )
      names(estimates$random[[ind_names[j]]]$est)[1] <- id_col_name
      names(estimates$random[[ind_names[j]]]$se)[1]  <- id_col_name
    }

    # Store covariance matrices
    covariance$natural <- sdr$cov
    covariance$working <- sdr$cov.fixed
    if (!is.null(sdr$jointPrecision)) {
      covariance$random <- list(jointPrecision = sdr$jointPrecision)
    }

    # Ensure working covariance matrix carries exact dimension names matching estimates
    working_names <- c(paste0("mu_", param_names), paste0("sd_", param_names))
    rownames(covariance$working) <- working_names
    colnames(covariance$working) <- working_names
  }

  tmb_setup <- list(
    parList = obj$env$parList(opt$par),
    data = list(theta_hat = theta_hat, Shat = Shat)
  )

  out <- list(
    par = opt$par,
    objective = opt$objective,
    convergence = opt$convergence,
    message = opt$message,
    iterations = opt$iterations,
    evaluations = opt$evaluations,
    estimates = estimates,
    covariance = covariance,
    conditions = list(params = params, mpl = mpl, silent = silent, control = control,
                      model = model_type, param_names = param_names, ids = ids,
                      formula = fit_list[[1]]$conditions$formula, barrier = base_barrier,
                      lambda = if (identical(base_lambda_mode, "estimate")) "estimate" else base_lambda,
                      lambda_mode = if (identical(base_lambda_mode, "none")) NULL else base_lambda_mode,
                      barrierOnset = if (is.null(base_barrier)) NULL else base_onset,
                      scaleFactor = base_sf),
    signatures = list(covs = base_covs_sig, barrier = fit_list[[1]]$signatures$barrier),
    barrier = fit_list[[1]]$barrier,
    tmb_setup = tmb_setup,
    sdreport = if (!inherits(sdr, "try-error")) sdr else NULL
  )

  class_hierLangevin(out)
}

# Exact marginal negative log-likelihood of Stage II model:
#   theta_hat_i ~ MVN(mu, Shat_i + diag(sd^2))
# with closed-form GLS mu_hat(sd) profiled out. Exact because Stage II is linear Gaussian.
.hier_marginal_nll <- function(sd_vec, theta_hat, Shat) {
  n <- nrow(theta_hat)
  p <- ncol(theta_hat)
  D <- diag(sd_vec^2, nrow = p, ncol = p)
  W_sum <- matrix(0, p, p)
  Wt_sum <- numeric(p)
  logdet_sum <- 0
  inv_list <- vector("list", n)
  for (i in seq_len(n)) {
    V <- Shat[, , i] + D
    L <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(L)) return(1e30)
    logdet_sum <- logdet_sum + 2 * sum(log(diag(L)))
    Vi <- chol2inv(L)
    inv_list[[i]] <- Vi
    W_sum <- W_sum + Vi
    Wt_sum <- Wt_sum + as.numeric(Vi %*% theta_hat[i, ])
  }
  mu_hat <- tryCatch(as.numeric(solve(W_sum, Wt_sum)), error = function(e) NULL)
  if (is.null(mu_hat)) return(1e30)
  quad <- 0
  for (i in seq_len(n)) {
    r <- theta_hat[i, ] - mu_hat
    quad <- quad + as.numeric(crossprod(r, inv_list[[i]] %*% r))
  }
  0.5 * (n * p * log(2 * pi) + logdet_sum + quad)
}

# Fit unpenalized Stage II marginal NLL optimizing sd[free_idx] >= 0 with sd[-free_idx] fixed at 0.
.hier_fit_marginal_sub <- function(free_idx, init_sd, theta_hat, Shat) {
  p <- ncol(theta_hat)
  if (length(free_idx) == 0L) {
    return(list(nll = .hier_marginal_nll(numeric(p), theta_hat, Shat), sd = numeric(p)))
  }
  obj_fn <- function(lsd_free) {
    sd_v <- numeric(p)
    sd_v[free_idx] <- exp(lsd_free)
    .hier_marginal_nll(sd_v, theta_hat, Shat)
  }
  start_lsd <- log(pmax(init_sd[free_idx], 1e-4))
  start_lsd <- pmin(pmax(start_lsd, -20), 10)
  opt <- stats::nlminb(start_lsd, obj_fn,
                       lower = rep(-25, length(free_idx)),
                       upper = rep(10, length(free_idx)))
  best_nll <- opt$objective
  best_sd <- numeric(p)
  best_sd[free_idx] <- exp(opt$par)
  # Check exact zero boundary for any tiny component (or all zero)
  nll_zero <- .hier_marginal_nll(numeric(p), theta_hat, Shat)
  if (nll_zero < best_nll) {
    best_nll <- nll_zero
    best_sd <- numeric(p)
  } else if (any(best_sd[free_idx] < 1e-5)) {
    cand_sd <- best_sd
    cand_sd[cand_sd < 1e-5] <- 0
    nll_cand <- .hier_marginal_nll(cand_sd, theta_hat, Shat)
    if (nll_cand <= best_nll) {
      best_nll <- nll_cand
      best_sd <- cand_sd
    }
  }
  list(nll = best_nll, sd = best_sd)
}

#' Summarize a hierLangevin object
#'
#' @description
#' Summarizes a Stage II hierarchical Langevin fit (\code{\link{hierLangevin}}),
#' reporting significance tests for population-level habitat selection effects
#' (\eqn{H_0: \mu_{\beta_j} = 0}) and for between-individual heterogeneity in
#' every pooled parameter (\eqn{H_0: \sigma_j = 0}, e.g., habitat selection
#' coefficients, \code{log_sigma}, \code{log_gamma}, and \code{log_lambda}).
#'
#' @details
#' \strong{Population-level habitat selection:} Each pooled habitat selection
#' coefficient \eqn{\mu_{\beta_j}} is tested against zero with a two-sided Wald
#' \eqn{z}-test. When two or more habitat covariates are pooled, an omnibus
#' multivariate Wald \eqn{\chi^2} test of \eqn{H_0: \mu_\beta = 0} is also
#' computed.
#'
#' \strong{Between-individual differences (heterogeneity):} Because the null
#' hypothesis \eqn{H_0: \sigma_j = 0} lies on the boundary of the parameter
#' space (\eqn{\sigma_j \ge 0}), a standard Wald test is unreliable. For each
#' pooled parameter \eqn{j}, \code{summary.hierLangevin} fits the exact reduced
#' Stage II marginal Gaussian model with \eqn{\sigma_j = 0} (leaving all other
#' between-individual SDs free) and computes the likelihood ratio statistic
#' \eqn{\Lambda_j = 2(\ell_{\text{full}} - \ell_{\text{reduced}, j})}. Its
#' \eqn{p}-value uses the boundary-corrected 50:50 mixture null distribution
#' \eqn{\frac{1}{2}\chi^2_0 + \frac{1}{2}\chi^2_1} (Self & Liang 1987; Stram &
#' Lee 1994). When MPL penalization (\code{mpl}) was used during estimation, the
#' LRTs are evaluated on the unpenalized Stage II marginal likelihood. An
#' omnibus multivariate Cochran's \eqn{Q} test (\eqn{\chi^2_{p(n-1)}}) of
#' \eqn{H_0: \sigma_1 = \dots = \sigma_p = 0} (no between-individual differences
#' in any pooled parameter) is also reported.
#'
#' Note that a habitat covariate can have a non-significant population mean
#' (\eqn{\mu_{\beta_j} \approx 0}) alongside significant between-individual
#' heterogeneity (\eqn{\sigma_{\beta_j} > 0}) when individuals differ in the
#' direction of their selection.
#'
#' @param object A \code{hierLangevin} object returned by \code{\link{hierLangevin}}.
#' @param ... Currently ignored.
#' @return An object of class \code{summary.hierLangevin} containing:
#' \item{coef_beta}{Matrix of population-level habitat selection coefficients with Wald \eqn{z}-statistics and two-sided \eqn{p}-values (or \code{NULL} if no \code{beta} parameters were pooled).}
#' \item{beta_omnibus}{List (\code{stat}, \code{df}, \code{p.value}) for the omnibus Wald test of \eqn{H_0: \mu_\beta = 0} when two or more habitat covariates are pooled, otherwise \code{NULL}.}
#' \item{coef_process}{Matrix of natural-scale population-level movement/process parameters and standard errors (or \code{NULL} if none).}
#' \item{coef_sd}{Matrix of between-individual standard deviations (working scale) with boundary-corrected LRT statistics and \eqn{p}-values (or one-sided Wald fallback for legacy objects without stored Stage I data).}
#' \item{heterogeneity_method}{\code{"LRT"} or \code{"Wald"}.}
#' \item{heterogeneity_omnibus}{List (\code{Q}, \code{df}, \code{p.value}) for the omnibus multivariate Cochran's \eqn{Q} test of no individual differences across all pooled parameters (or \code{NULL} if Stage I data are unavailable).}
#'
#' @references
#' Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood
#' estimators and likelihood ratio tests under nonstandard conditions.
#' \emph{Journal of the American Statistical Association}, 82(398), 605-610.
#'
#' Stram DO, Lee JW (1994). Variance components testing in the longitudinal
#' mixed effects model. \emph{Biometrics}, 50(4), 1171-1177.
#'
#' @seealso \code{\link{hierLangevin}}, \code{\link{print.summary.hierLangevin}}.
#' @importFrom stats pnorm pchisq nlminb
#' @export
summary.hierLangevin <- function(object, ...) {
  if (!inherits(object, "hierLangevin")) {
    stop("'object' must be a 'hierLangevin' object.")
  }

  work_est <- object$estimates$working
  nat_est <- object$estimates$natural
  param_names <- object$conditions$param_names
  if (is.null(param_names)) {
    mu_rn <- rownames(work_est)[grepl("^mu_", rownames(work_est))]
    param_names <- sub("^mu_", "", mu_rn)
  }
  p <- length(param_names)
  n <- length(object$conditions$ids)

  # 1. Population-level habitat selection coefficients (mu_beta_*)
  beta_idx <- grepl("^mu_beta", rownames(nat_est))
  coef_beta <- NULL
  beta_omnibus <- NULL
  if (any(beta_idx)) {
    cb <- nat_est[beta_idx, , drop = FALSE]
    se <- cb[, "Std. Error"]
    valid_se <- is.finite(se) & se > 0
    z_val <- ifelse(valid_se, cb[, "Estimate"] / se, NA_real_)
    p_val <- ifelse(valid_se, 2 * stats::pnorm(abs(z_val), lower.tail = FALSE), NA_real_)
    cb$`z value` <- z_val
    cb$`Pr(>|z|)` <- p_val
    coef_beta <- as.matrix(cb)

    # Omnibus Wald test H0: mu_beta = 0 when >= 2 habitat covariates
    n_beta <- sum(beta_idx)
    if (n_beta >= 2L && !is.null(object$covariance$working)) {
      beta_work_names <- rownames(work_est)[grepl("^mu_beta", rownames(work_est))]
      if (length(beta_work_names) == n_beta && all(beta_work_names %in% rownames(object$covariance$working))) {
        V_b <- object$covariance$working[beta_work_names, beta_work_names, drop = FALSE]
        b_hat <- work_est[beta_work_names, "Estimate"]
        if (all(is.finite(b_hat)) && all(is.finite(V_b))) {
          stat <- tryCatch(as.numeric(crossprod(b_hat, solve(V_b, b_hat))), error = function(e) NA_real_)
          if (is.finite(stat) && stat >= 0) {
            beta_omnibus <- list(
              stat = stat,
              df = n_beta,
              p.value = stats::pchisq(stat, df = n_beta, lower.tail = FALSE)
            )
          }
        }
      }
    }
  }

  # 2. Population-level movement / process parameters (natural scale)
  coef_process <- NULL
  if (any(!beta_idx)) {
    coef_process <- as.matrix(nat_est[!beta_idx, , drop = FALSE])
  }

  # 3. Between-individual heterogeneity (sd_*)
  sd_rows <- paste0("sd_", param_names)
  sd_df <- work_est[sd_rows, , drop = FALSE]
  sd_est <- sd_df[, "Estimate"]
  sd_se <- sd_df[, "Std. Error"]

  mpl_opt <- object$conditions$mpl
  mpl_active <- !isFALSE(mpl_opt) && !(is.numeric(mpl_opt) && all(mpl_opt == 1))

  stage1_data <- object$tmb_setup$data
  heterogeneity_omnibus <- NULL

  if (!is.null(stage1_data) && !is.null(stage1_data$theta_hat) && !is.null(stage1_data$Shat)) {
    theta_hat <- stage1_data$theta_hat
    Shat <- stage1_data$Shat
    heterogeneity_method <- "LRT"

    # Unpenalized full-model marginal NLL
    if (mpl_active) {
      full_fit <- .hier_fit_marginal_sub(seq_len(p), sd_est, theta_hat, Shat)
      nll_full <- full_fit$nll
      sd_mle <- full_fit$sd
    } else {
      nll_full <- .hier_marginal_nll(sd_est, theta_hat, Shat)
      sd_mle <- sd_est
    }

    lrt_stat <- numeric(p)
    lrt_pval <- numeric(p)
    for (j in seq_len(p)) {
      free_idx <- setdiff(seq_len(p), j)
      sub_fit <- .hier_fit_marginal_sub(free_idx, sd_mle, theta_hat, Shat)
      # If sub-model achieved a lower NLL than the stored fit, refine full MLE
      if (sub_fit$nll < nll_full - 1e-6) {
        ref_fit <- .hier_fit_marginal_sub(seq_len(p), sub_fit$sd, theta_hat, Shat)
        if (ref_fit$nll < nll_full) {
          nll_full <- ref_fit$nll
          sd_mle <- ref_fit$sd
        }
      }
      stat_j <- max(0, 2 * (sub_fit$nll - nll_full))
      lrt_stat[j] <- stat_j
      # Self & Liang (1987) / Stram & Lee (1994) 50:50 chi-bar-squared mixture
      lrt_pval[j] <- if (stat_j <= 0) 1.0 else 0.5 * stats::pchisq(stat_j, df = 1, lower.tail = FALSE)
    }

    sd_df$LRT <- lrt_stat
    sd_df$`Pr(>Chisq)` <- lrt_pval
    coef_sd <- as.matrix(sd_df)

    # Omnibus multivariate Cochran's Q test for H0: D = 0 (all individuals identical)
    W_sum <- matrix(0, p, p)
    Wt_sum <- numeric(p)
    inv_S <- vector("list", n)
    q_ok <- TRUE
    for (i in seq_len(n)) {
      Vi <- tryCatch(solve(Shat[, , i]), error = function(e) NULL)
      if (is.null(Vi)) { q_ok <- FALSE; break }
      inv_S[[i]] <- Vi
      W_sum <- W_sum + Vi
      Wt_sum <- Wt_sum + as.numeric(Vi %*% theta_hat[i, ])
    }
    if (q_ok) {
      mu0 <- tryCatch(as.numeric(solve(W_sum, Wt_sum)), error = function(e) NULL)
      if (!is.null(mu0)) {
        Q_all <- sum(vapply(seq_len(n), function(i) {
          r <- theta_hat[i, ] - mu0
          as.numeric(crossprod(r, inv_S[[i]] %*% r))
        }, numeric(1)))
        df_q <- p * (n - 1L)
        heterogeneity_omnibus <- list(
          Q = Q_all,
          df = df_q,
          p.value = stats::pchisq(Q_all, df = df_q, lower.tail = FALSE)
        )
      }
    }
  } else {
    # Legacy hierLangevin objects without stored Stage I theta_hat / Shat
    heterogeneity_method <- "Wald"
    valid_se <- is.finite(sd_se) & sd_se > 0
    z_sd <- ifelse(valid_se, sd_est / sd_se, NA_real_)
    p_sd <- ifelse(valid_se, stats::pnorm(z_sd, lower.tail = FALSE), NA_real_)
    sd_df$`z value` <- z_sd
    sd_df$`Pr(>z)` <- p_sd
    coef_sd <- as.matrix(sd_df)
  }

  res <- list(
    model_type = object$conditions$model,
    n_individuals = n,
    ids = object$conditions$ids,
    convergence = object$convergence,
    message = object$message,
    loglik = -object$objective,
    formula = object$conditions$formula,
    barrier = object$conditions$barrier,
    lambda = object$conditions$lambda,
    lambda_mode = object$conditions$lambda_mode,
    mpl = mpl_opt,
    mpl_active = mpl_active,
    params = object$conditions$params,
    coef_beta = coef_beta,
    beta_omnibus = beta_omnibus,
    coef_process = coef_process,
    coef_sd = coef_sd,
    heterogeneity_method = heterogeneity_method,
    heterogeneity_omnibus = heterogeneity_omnibus
  )
  class(res) <- "summary.hierLangevin"
  res
}

#' Print summary of a hierLangevin object
#'
#' @param x A \code{summary.hierLangevin} object.
#' @param digits Minimal number of significant digits, see \code{\link[stats]{printCoefmat}}.
#' @param signif.stars Logical. See \code{\link[stats]{printCoefmat}}.
#' @param ... Further arguments passed to \code{\link[stats]{printCoefmat}}.
#'
#' @importFrom stats printCoefmat
#' @export
print.summary.hierLangevin <- function(x, digits = 4, signif.stars = TRUE, ...) {

  cat("\nHierarchical (Stage II CIHM) Langevin Diffusion Model\n")
  cat("=====================================================\n")
  if (!is.null(x$model_type)) {
    m_lbl <- paste0(toupper(substr(x$model_type, 1, 1)), substr(x$model_type, 2, nchar(x$model_type)))
    cat("Model type:        ", m_lbl, "\n")
  }
  cat("Individuals:       ", x$n_individuals, "\n")
  conv_text <- ifelse(x$convergence == 0, "Successful", paste("Failed (Code", x$convergence, ")"))
  cat("Convergence:       ", conv_text, "\n")
  if (x$convergence != 0 && !is.null(x$message)) {
    cat("Message:           ", x$message, "\n")
  }
  if (!is.null(x$formula)) cat("Habitat formula:   ", .fmt_formula(x$formula), "\n")
  if (identical(x$lambda_mode, "tied")) {
    cat("Barrier penalty:    tied\n")
  } else if (!is.null(x$barrier) && !is.null(x$lambda)) {
    if (identical(x$lambda_mode, "estimate")) cat("Barrier penalty:    estimate (pooled)\n")
    else cat("Barrier penalty:   ", signif(x$lambda, 4), "\n")
  }
  if (isTRUE(x$mpl_active)) {
    mpl_txt <- if (isTRUE(x$mpl)) "alpha = 2" else paste("alpha =", paste(x$mpl, collapse = ", "))
    cat("MPL penalty:       ", mpl_txt, "\n")
  }
  cat("Max Log-Likelihood:", round(x$loglik, 4), "\n")

  if (!is.null(x$coef_beta)) {
    cat("\nPopulation-Level Habitat Selection Coefficients (H0: mu_beta = 0):\n")
    cat("------------------------------------------------------------------\n")
    stats::printCoefmat(x$coef_beta, digits = digits, signif.stars = signif.stars,
                        na.print = "NA", has.Pvalue = TRUE, ...)
    if (!is.null(x$beta_omnibus)) {
      cat(sprintf("Omnibus Wald test (all habitat covariates = 0): Chisq = %.2f, df = %d, p = %s\n",
                  x$beta_omnibus$stat, x$beta_omnibus$df,
                  format.pval(x$beta_omnibus$p.value, digits = digits)))
    }
  }

  if (!is.null(x$coef_process)) {
    cat("\nPopulation-Level Process Parameters (Natural Scale):\n")
    cat("------------------------------------------------------------------\n")
    stats::printCoefmat(x$coef_process, digits = digits, signif.stars = FALSE,
                        na.print = "NA", ...)
  }

  cat("\nBetween-Individual Heterogeneity (Working Scale, H0: sd = 0):\n")
  cat("------------------------------------------------------------------\n")
  stats::printCoefmat(x$coef_sd, digits = digits, signif.stars = signif.stars,
                      na.print = "NA", has.Pvalue = TRUE, ...)
  if (identical(x$heterogeneity_method, "LRT")) {
    cat("Note: LRT p-values use the boundary-corrected 0.5*Chisq(0) + 0.5*Chisq(1) null.\n")
    if (isTRUE(x$mpl_active)) {
      cat("Note: LRTs are evaluated on the unpenalized marginal likelihood.\n")
    }
    if (!is.null(x$heterogeneity_omnibus)) {
      cat(sprintf("Omnibus heterogeneity test (all sd = 0): Cochran's Q = %.2f, df = %d, p = %s\n",
                  x$heterogeneity_omnibus$Q, x$heterogeneity_omnibus$df,
                  format.pval(x$heterogeneity_omnibus$p.value, digits = digits)))
    }
  } else {
    cat("Note: Stage I data not stored in this object; p-values use a one-sided Wald approximation.\n")
    cat("Refit with hierLangevin() for exact boundary-corrected LRTs and Cochran's Q.\n")
  }

  invisible(x)
}
