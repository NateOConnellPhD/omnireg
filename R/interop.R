# ---------------------------------------------------------------------------------------------
# Methods for emmeans and marginaleffects, registered only when those packages are loaded
# (delayed S3 registration in NAMESPACE; both are in Suggests and neither is needed by omnireg).
# They are written from the two packages' documented extension interfaces: emmeans's
# help("extending-emmeans") and its "xtending" vignette (recover_data, emm_basis), and
# marginaleffects's extension article (get_coef, set_coef, get_vcov, get_predict). omnireg's own
# reg_means(), reg_contrasts(), reg_slopes() and effects() do not use them. Deleting this file and
# the S3method(emmeans::...) and S3method(marginaleffects::...) lines of NAMESPACE removes them.
# ---------------------------------------------------------------------------------------------

# fits whose mean is a linear predictor in (fixed effects, smooth coefficients) on one formula's terms
interop_ok <- function(object) {
  fr <- object$frame
  if (is.null(fr) || is.null(fr$terms) || is.null(fr$data)) return("this fit has no fixed-effects formula and data to build a reference grid from")
  if (identical(object$type, "bayes")) return("Bayesian fits are not supported; use reg_means() or effects(), which summarize the posterior draws")
  if (isTRUE(object$family$ordinal) || !is.null(object$thresholds)) return("ordinal models are not supported; use reg_means(type = \"prob\")")
  if (object$type %in% c("categorical", "multi")) return("multinomial and multivariate models are not supported; use reg_means() or effects()")
  if (length(fr$dropped) && length(object$smooths)) return("rank-deficient models with smooth terms are not supported")
  NULL
}

recover_data.regfit <- function(object, data = NULL, ...) {
  msg <- interop_ok(object); if (!is.null(msg)) return(msg)
  fr <- object$frame
  pw <- fr$weights_raw; if (!is.null(pw) && length(pw) != nrow(fr$data)) pw <- NULL
  tt <- stats::delete.response(fr$terms)
  sv <- setdiff(model_vars(object), all.vars(tt))            # variables of smooth terms
  if (length(sv)) emmeans::recover_data(object$call, tt, na.action = NULL, data = data %||% fr$data, pwts = pw, addl.vars = sv, ...)
  else emmeans::recover_data(object$call, tt, na.action = NULL, data = data %||% fr$data, pwts = pw, ...)
}

# ddf: omnireg's df method for each linear function ("satterthwaite", "kenward-roger", "residual", "asymptotic", ...;
# the fit's default otherwise); vcov_type, cluster: a cluster-robust covariance as in summary.regfit
emm_basis.regfit <- function(object, trms, xlev, grid, ddf = NULL, vcov_type = NULL, cluster = NULL, ...) {
  es <- eff_setup(object, ddf, vcov_type, cluster)
  fr <- object$frame
  if (length(fr$dropped)) {
    # rank deficient: the full design over the grid, NA for the aliased coefficients, and the basis of the
    # non-estimable functions from the full design of the data (estimability's nonest.basis)
    tt <- stats::delete.response(fr$terms)
    full <- function(d) stats::model.matrix(tt, stats::model.frame(tt, d, xlev = fr$xlevels, na.action = stats::na.pass),
                                            contrasts.arg = fr$contrasts)
    X <- full(grid)[, fr$xnames_all, drop = FALSE]
    bhat <- with_aliased(object, es$est[seq_len(es$p)])
    nbasis <- estimability::nonest.basis(full(fr$data)[, fr$xnames_all, drop = FALSE])
    V <- es$V
  } else {
    X <- pop_L(object, grid)$L
    bhat <- es$est; V <- es$V
    nbasis <- estimability::all.estble
  }
  # df of one linear function sum(k * bhat): omnireg's df method on the coefficients that were estimated (emmeans
  # gives dffun the base environment, so the closure that does the work travels in dfargs)
  keep <- if (length(fr$dropped)) match(names(object$beta), fr$xnames_all) else seq_len(es$p)
  df_of <- function(k) {
    k <- as.numeric(k); k[is.na(k)] <- 0
    k <- if (length(k) == length(keep)) k else k[keep]
    contrast_df(object, rbind(k), es$ddf, es$vcov, es$G)
  }
  dffun <- function(k, dfargs) dfargs$df_of(k)
  dfargs <- list(df_of = df_of)
  misc <- list()
  fam <- object$family
  if (!is.null(fam$link) && !identical(fam$link, "identity"))
    misc <- emmeans::.std.link.labels(list(family = fam$family, link = fam$link), misc)
  list(X = X, bhat = bhat, nbasis = nbasis, V = V, dffun = dffun, dfargs = dfargs, misc = misc)
}

# marginaleffects: the fixed effects (and smooth coefficients), the fit with them replaced, their covariance, and
# predictions from omnireg's predict() (population-level or conditional on the random effects as its re.form says)
get_coef.regfit <- function(model, ...) {
  b <- beta_smooth_cov(model)$est
  b[seq_along(model$beta)] <- model$beta
  b
}

set_coef.regfit <- function(model, coefs, ...) {
  bsc <- beta_smooth_cov(model); nm <- names(bsc$est); p <- length(model$beta)
  new <- if (!is.null(names(coefs)) && all(nm %in% names(coefs))) coefs[nm] else coefs[seq_along(nm)]
  new <- stats::setNames(as.numeric(new), nm)
  model$beta[] <- new[seq_len(p)]
  off <- p
  for (i in names(bsc$smooth)) {
    k <- length(bsc$smooth[[i]]); g <- model$re[[as.integer(i)]]$group
    model$smooth_coef[[g]][] <- new[off + seq_len(k)]; off <- off + k
  }
  # a new cache holding only the engine pointer and the updated coefficients, so nothing computed from the old
  # coefficients is reused (the fitted model's own cache is left as it was)
  cache <- new.env(parent = emptyenv())
  if (!is.null(model$cache$ptr)) cache$ptr <- model$cache$ptr
  bsc$est <- new; cache$bsc <- bsc
  model$cache <- cache
  model
}

get_vcov.regfit <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) return(NULL)
  if (is.matrix(vcov)) return(vcov)
  type <- if (is.character(vcov)) vcov else "model"
  V <- eff_setup(model, NULL, type, list(...)$cluster)$V
  nm <- names(get_coef.regfit(model)); dimnames(V) <- list(nm, nm)
  V
}

get_predict.regfit <- function(model, newdata, type = "response", ...) {
  if (is.null(type)) type <- "response"
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(stats::predict(model, newdata = newdata, type = type, ...)))
}

# marginaleffects accepts a model class listed in its option marginaleffects_model_classes; omnireg's class is added
# there when marginaleffects is loaded (and at omnireg's load if marginaleffects already is)
interop_register_me <- function(...) {
  cl <- getOption("marginaleffects_model_classes")
  if (!"regfit" %in% cl) options(marginaleffects_model_classes = c(cl, "regfit"))
}

.onLoad <- function(libname, pkgname) {
  setHook(packageEvent("marginaleffects", "onLoad"), interop_register_me)
  if (isNamespaceLoaded("marginaleffects")) interop_register_me()
  invisible(NULL)
}
