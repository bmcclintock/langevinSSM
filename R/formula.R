## Habitat formula and the forms of 'spatialCovs' (internal helpers)
##
## 'spatialCovs' is a named list of SpatRaster objects, one covariate per element: a single layer is a static
## covariate, and a multi-layer element is a dynamic covariate (its layers are the times, with terra::time values).
## .as_cov_list() checks this form.
##
## 'formula' is a one-sided formula in the layer names, e.g. ~ bathy + d2c or ~ bathy + bathy^2. Each term is a
## habitat covariate with its own coefficient beta. The barrier is not a covariate: it is given separately (the
## 'barrier' argument, a signed distance field from prepBarrier()). The terms are evaluated cell by cell (and layer by
## layer for dynamic covariates) with model.matrix(), so any term R formulas accept can be used: functions
## (log(d2c), I(bathy^2), poly(bathy, 2), ...) and interactions (bathy:d2c, bathy * d2c). As the formula defines
## a function of the covariates rather than a crossing of factors, a power of a single term (bathy^2) is that
## power (I(bathy^2)); a power of a parenthesized sum, e.g. (bathy + d2c)^2, keeps its usual meaning (all terms
## and their two-way interactions). The intercept is dropped, as the utilization distribution is normalized.
## formula = NULL (the default) uses every layer of 'spatialCovs' as it is.

# Check 'spatialCovs': a named list of SpatRaster objects (one covariate per element; a multi-layer element is a
# dynamic covariate whose layers are the times). Returned unchanged.
.as_cov_list <- function(spatialCovs) {
  is_r <- function(x) inherits(x, "SpatRaster")
  if (is_r(spatialCovs))
    stop("'spatialCovs' must be a named list of SpatRaster objects, one per covariate (a multi-layer SpatRaster is ",
         "the time layers of one dynamic covariate), e.g. list(bathy = bathy, d2c = d2c); not a single SpatRaster.")
  if (!is.list(spatialCovs) || !length(spatialCovs) || !all(vapply(spatialCovs, is_r, logical(1))))
    stop("'spatialCovs' must be a named list of SpatRaster objects, one per covariate (a multi-layer SpatRaster is ",
         "the time layers of one dynamic covariate).")
  nms <- names(spatialCovs)
  if (is.null(nms) || any(is.na(nms) | !nzchar(nms))) stop("All elements of 'spatialCovs' must be named (the covariate names).")
  if (anyDuplicated(nms)) stop("Duplicated covariate name(s) in 'spatialCovs': ", paste(unique(nms[duplicated(nms)]), collapse = ", "), ".")
  spatialCovs
}

.is_call_to <- function(e, f) is.call(e) && is.name(e[[1]]) && identical(as.character(e[[1]]), f)

# Parse a habitat formula: habitat term labels (after expanding '.') and the labels of the powers made explicit
# (I(bathy^2) -> "bathy^2"), used to name the coefficients as written.
.parse_langevin_formula <- function(formula, covNames) {
  if (is.character(formula)) formula <- stats::as.formula(formula)
  if (!inherits(formula, "formula") || length(formula) != 2L)
    stop("'formula' must be a one-sided formula in the names of 'spatialCovs', e.g. ~ bathy + d2c.")
  env <- environment(formula)
  if (is.null(env)) env <- parent.frame()
  relabel <- character(0)
  walk <- function(e) {
    if (!is.call(e)) return(e)
    if (.is_call_to(e, "barrier"))
      stop("The barrier is not a term of 'formula': supply the prepBarrier() raster with the 'barrier' argument.")
    if (.is_call_to(e, "^") && !.is_call_to(e[[2]], "(")) {
      ie <- call("I", e)
      relabel[paste(deparse(ie), collapse = "")] <<- paste(deparse(e), collapse = "")
      return(ie)
    }
    if (is.name(e[[1]]) && as.character(e[[1]]) %in% c("+", "-", "*", ":", "/", "(", "%in%", "^") && length(e) > 1L)
      for (k in 2:length(e)) e[[k]] <- walk(e[[k]])
    e
  }
  rhs <- walk(formula[[2]])
  proto <- as.data.frame(stats::setNames(rep(list(numeric(0)), length(covNames)), covNames), check.names = FALSE)   # '.' = all layers
  tt <- stats::terms(stats::as.formula(call("~", rhs), env = env), data = proto)
  if (!is.null(attr(tt, "offset"))) stop("offset() terms are not supported in 'formula'.")
  labs <- attr(tt, "term.labels")
  if (!length(labs)) stop("'formula' has no habitat terms.")
  list(labels = labs, relabel = relabel, env = env)
}

# Rasters of one formula term (one per model matrix column), with the geometry and (for dynamic covariates) the
# time layers of the covariates it uses
.term_rasters <- function(label, raw, env, relabel) {
  ex <- str2lang(label)
  vars <- intersect(all.vars(ex), names(raw))
  if (!length(vars)) stop(sprintf("Term '%s' in 'formula' does not use any layer of 'spatialCovs' (%s).", label, paste(names(raw), collapse = ", ")))
  nl <- vapply(raw[vars], terra::nlyr, numeric(1))
  dyn <- vars[nl > 1]
  tmpl <- raw[[if (length(dyn)) dyn[1] else vars[1]]]
  for (v in dyn) if (terra::nlyr(raw[[v]]) != terra::nlyr(tmpl) || !identical(terra::time(raw[[v]]), terra::time(tmpl)))
    stop(sprintf("The dynamic covariates in term '%s' of 'formula' (%s) must have the same time layers.", label, paste(dyn, collapse = ", ")))
  nt <- terra::nlyr(tmpl); nc <- terra::ncell(tmpl)
  df <- lapply(raw[vars], function(r) {
    v <- as.vector(terra::values(r, mat = TRUE))
    if (terra::nlyr(r) == 1L && nt > 1L) rep(v, nt) else v
  })
  df <- as.data.frame(df, col.names = vars, check.names = FALSE, optional = TRUE)
  names(df) <- vars
  f1 <- stats::reformulate(label, intercept = FALSE, env = env)
  mf <- stats::model.frame(f1, df, na.action = stats::na.pass)
  mm <- stats::model.matrix(attr(mf, "terms"), mf)
  if (nrow(mm) != nc * nt) stop(sprintf("Could not evaluate term '%s' of 'formula' on every cell of 'spatialCovs'.", label))
  cn <- colnames(mm)
  for (k in names(relabel)) cn <- gsub(k, relabel[[k]], cn, fixed = TRUE)
  out <- list()
  for (j in seq_len(ncol(mm))) {
    bad <- sum(!is.finite(mm[, j]))
    if (bad) stop(sprintf("Term '%s' of 'formula' is missing or not finite in %d cell(s).", cn[j], bad))
    r <- terra::setValues(tmpl, matrix(mm[, j], nc, nt))
    names(r) <- rep(cn[j], nt)
    out[[cn[j]]] <- r
  }
  out
}

# Covariates of the model: the habitat terms of 'formula' (named as the coefficients beta_<name>). Without a formula,
# 'spatialCovs' is used as it is. Returns a named list of SpatRaster objects.
.model_covs <- function(spatialCovs, formula = NULL) {
  raw <- .as_cov_list(spatialCovs)
  if (is.null(formula)) return(raw)
  pf <- .parse_langevin_formula(formula, names(raw))
  covs <- list()
  for (l in pf$labels) {
    tr <- if (l %in% names(raw)) raw[l] else .term_rasters(l, raw, pf$env, pf$relabel)
    covs[names(tr)] <- tr
  }
  if (anyDuplicated(names(covs))) stop("Duplicated habitat terms in 'formula'.")
  covs
}

# Covariates of the model of a fit (fitLangevin or hierLangevin), from the covariates it was fitted to
.fit_model_covs <- function(fit, spatialCovs) {
  .model_covs(spatialCovs, fit$conditions$formula)
}

# Check a 'barrier' argument: NULL, or the signed distance field of prepBarrier() on the grid of the covariates
.check_barrier <- function(barrier, spatialCovs = NULL) {
  if (is.null(barrier)) return(invisible(NULL))
  if (is.character(barrier))
    stop("'barrier' is the signed distance field from prepBarrier() itself (e.g. barrier = sdf), not the name of a layer of 'spatialCovs'.")
  if (!inherits(barrier, "SpatRaster") || !isTRUE(attr(barrier, "barLangevin"))) stop(.bar_msg)
  if (terra::nlyr(barrier) != 1L) stop("'barrier' must be a single layer.")
  if (!is.null(spatialCovs)) {
    r1 <- .as_cov_list(spatialCovs)[[1]]
    if (!terra::compareGeom(r1, barrier, stopOnError = FALSE))
      stop("'barrier' must be on the grid of 'spatialCovs' (same extent, resolution and CRS); use the covariates as 'template' in prepBarrier().")
  }
  invisible(barrier)
}

# Fingerprint of a barrier (as for the covariates; NULL without a barrier)
.barrier_signature <- function(barrier) {
  if (is.null(barrier)) NULL else get_covs_signature(list(barrier = barrier))
}

# The barrier is part of the model, like the formula: fitLangevin() stores it in the fit (packed with terra::wrap(),
# so that the fit can be saved with saveRDS()).
.pack_barrier <- function(barrier) if (is.null(barrier)) NULL else terra::wrap(barrier)
.unpack_barrier <- function(b) {
  if (is.null(b)) return(NULL)
  if (inherits(b, "PackedSpatRaster")) b <- terra::unwrap(b)
  if (!inherits(b, "SpatRaster")) stop(.bar_msg)
  attr(b, "barLangevin") <- TRUE
  b
}
# Barrier of a fit (fitLangevin or hierLangevin; NULL without a barrier)
.fit_barrier <- function(fit) {
  if (is.null(fit$conditions$barrier)) return(NULL)
  if (is.null(fit$barrier)) stop("The fit has a barrier but does not contain it (fitted with an earlier version of langevinSSM): refit the model.")
  .unpack_barrier(fit$barrier)
}

# Formula as text (for printing)
.fmt_formula <- function(formula) {
  if (is.null(formula)) return(NULL)
  if (is.character(formula)) return(formula)
  paste(deparse(formula, width.cutoff = 500L), collapse = " ")
}

# error for a 'barrier' that is not a prepBarrier() result (the attribute is also lost when the raster is written to
# a file: set it again with attr(sdf, "barLangevin") <- TRUE only if the raster is the signed distance field)
.bar_msg <- paste0("'barrier' must be the signed distance field returned by prepBarrier() (a SpatRaster with attribute ",
                   "'barLangevin'), not a binary mask or a habitat covariate.")
