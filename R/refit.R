# ---------------------------------------------------------------------------------------------
# Refits to a new response with the design of an existing fit: the model frame, design matrices and
# random-effects codes are reused, so loops that only change the response (simulation power, permutation
# and simulation tests) skip the formula parsing and model-frame building that dominate small fits.
# The result is a complete fit: every method (summary, anova, effects, ...) works on it.
# ---------------------------------------------------------------------------------------------

# the model frame of a fit, rebuilt from the pieces it keeps
frame_of <- function(fit) {
  fr <- fit$frame
  keep <- vapply(fit$re, function(r) r$kind %in% c("term", "smooth"), NA)
  re <- Map(function(r, cd, xt) { r$codes <- cd; r$Xt <- xt; r }, fit$re[keep], fit$re_codes[keep], fit$re_Xt[keep])
  X <- fit$X; if (is.null(attr(X, "assign"))) attr(X, "assign") <- fr$assign
  list(formula = fit$formula, fixed_formula = fr$fixed_formula, terms = fr$terms, xlevels = fr$xlevels, contrasts = fr$contrasts,
       X = X, assign = fr$assign, yr = fr$yr, weights = fr$weights_raw, offset = fit$offset, re = unname(re), smooths = fit$smooths,
       data = fr$data, data_orig = fr$data_orig, rows = fr$rows, n = fit$nobs, dropped = fr$dropped, env = fr$env)
}

# the frame of a fit with the design-only pieces of its fit, kept with the fit for further refits
frame_cached <- function(fit) {
  if (is.null(fit$cache) || !is.environment(fit$cache)) return(frame_of(fit))
  if (is.null(fit$cache$frame)) { fr <- frame_of(fit); fr$pre <- fit$cache$pre; fit$cache$frame <- fr }
  fit$cache$frame
}

# Refit to a new data set with the design of an existing fit except for its response and the variables of the
# fixed effects alone (a re-randomized treatment, freshly drawn covariates): the random-effects codes and design,
# weights, offsets and the structures of the fit are kept and only the fixed-effects matrix is rebuilt (with the
# fit's terms, factor levels and contrasts). NULL when the new data differ in anything else (the number of rows,
# missing values, grouping, a variable of the random effects or of the residual structure, new or absent factor
# levels, a rank-deficient design), when the caller fits from scratch.
# A builder of a model matrix for new values of the variables of terms `tt`, for terms made of variables alone
# (numbers, logicals, factors, products of them; no functions such as poly() or log(), no offsets): columns from the
# contrast matrices and products, as model.matrix forms them. It is checked against model.matrix on the data `d0`
# and returned only if it reproduces it exactly (NULL otherwise, when callers use model.frame and model.matrix).
# The builder returns NULL for data it cannot code (a new factor level, a changed type).
mm_builder <- function(tt, d0, xlevels = NULL, contrasts = NULL) {
  vl <- as.list(attr(tt, "variables"))[-1]
  if (!all(vapply(vl, is.name, NA)) || length(attr(tt, "offset"))) return(NULL)
  vn <- vapply(vl, as.character, "")
  fac <- attr(tt, "factors"); tl <- attr(tt, "term.labels")
  if (length(tl) && (is.null(fac) || !length(fac))) return(NULL)
  rv <- if (attr(tt, "response") > 0) vn[attr(tt, "response")] else character(0)
  xv <- setdiff(rownames(fac) %||% character(0), rv)
  if (!all(xv %in% names(d0))) return(NULL)
  info <- lapply(stats::setNames(xv, xv), function(v) {
    x <- d0[[v]]
    if (is.numeric(x) && !is.matrix(x)) return(list(type = "num"))
    lev <- if (is.logical(x)) c("FALSE", "TRUE") else if (!is.null(xlevels[[v]])) xlevels[[v]] else if (is.factor(x)) levels(x) else if (is.character(x)) sort(unique(x)) else NULL
    if (is.null(lev)) return(NULL)
    ct <- contrasts[[v]]
    if (is.null(ct)) ct <- if (is.ordered(x)) getOption("contrasts")[[2]] else getOption("contrasts")[[1]]
    C <- if (is.character(ct)) match.fun(ct)(lev) else if (is.function(ct)) ct(lev) else as.matrix(ct)
    if (is.null(colnames(C))) colnames(C) <- seq_len(ncol(C))
    list(type = "fac", lev = lev, logical = is.logical(x), C = C, I = diag(length(lev)))
  })
  if (any(vapply(info, is.null, NA))) return(NULL)
  int <- attr(tt, "intercept") == 1
  build <- function(d) {
    n <- nrow(d); codes <- list()
    for (v in xv) { x <- d[[v]]
      if (info[[v]]$type == "fac") {
        k <- if (info[[v]]$logical) { if (!is.logical(x)) return(NULL); as.integer(x) + 1L }
             else if (is.factor(x) && identical(levels(x), info[[v]]$lev)) as.integer(x) else match(as.character(x), info[[v]]$lev)
        if (anyNA(k)) return(NULL)
        codes[[v]] <- k
      } else if (!is.numeric(x) || is.matrix(x)) return(NULL) }
    cols <- if (int) list(matrix(1, n, 1)) else list()
    for (j in seq_along(tl)) {
      fj <- stats::setNames(fac[, j], rownames(fac)); vs <- names(fj)[fj > 0]
      M <- matrix(1, n, 1)
      for (v in vs) {
        B <- if (info[[v]]$type == "num") matrix(as.numeric(d[[v]]), n, 1)
             else (if (fj[[v]] == 1) info[[v]]$C else info[[v]]$I)[codes[[v]], , drop = FALSE]
        # columns of an interaction: the first variable varies fastest
        M <- M[, rep(seq_len(ncol(M)), times = ncol(B)), drop = FALSE] * B[, rep(seq_len(ncol(B)), each = ncol(M)), drop = FALSE]
      }
      cols[[length(cols) + 1]] <- M
    }
    if (!length(cols)) return(matrix(0, n, 0))
    do.call(cbind, cols)
  }
  Xb <- tryCatch(build(d0), error = function(e) NULL)
  mm <- tryCatch(stats::model.matrix(tt, stats::model.frame(tt, data = d0, na.action = stats::na.pass, xlev = xlevels), contrasts.arg = contrasts),
                 error = function(e) NULL)
  if (is.null(Xb) || is.null(mm) || !identical(dim(Xb), dim(mm)) || max(abs(Xb - unclass(mm)), 0) > 0) return(NULL)
  cn <- colnames(mm)
  function(d) { X <- build(d); if (!is.null(X)) colnames(X) <- cn; X }
}

# the builder of a fit's fixed-effects matrix (its columns, in its order)
x_builder <- function(fit) {
  fr <- fit$frame
  b <- mm_builder(fr$terms, fr$data, fr$xlevels, fr$contrasts)
  if (is.null(b)) return(NULL)
  keep <- match(colnames(fit$X), colnames(b(fr$data)))
  if (anyNA(keep)) return(NULL)
  list(build = function(d) { X <- b(d); if (is.null(X)) return(NULL); X[, keep, drop = FALSE] })
}

refit_data <- function(fit, data, warm = TRUE) {
  if (!refit_fast_ok(fit) || !is.data.frame(data) || length(fit$smooths) || !is.null(fit$cratio)) return(NULL)
  fr0 <- fit$frame; d0 <- fr0$data_orig
  if (!is.data.frame(d0) || nrow(data) != nrow(d0) || length(fr0$rows) != nrow(d0) || length(fr0$dropped)) return(NULL)
  vars <- names(fr0$data)
  if (!all(vars %in% names(data))) return(NULL)
  info <- fit$cache$refit_vars
  if (is.null(info)) {
    ff <- fr0$fixed_formula; tt <- fr0$terms
    resp <- if (length(ff) == 3) all.vars(ff[[2]]) else character(0)
    offv <- unlist(lapply(attr(tt, "offset"), function(i) all.vars(attr(tt, "variables")[[i + 1]])))
    xv <- setdiff(all.vars(stats::delete.response(tt)), offv)
    rev <- unique(unlist(lapply(Filter(function(t) is_re_term(t$expr), rhs_terms(fit$formula[[3]])), function(t) all.vars(t$expr))))
    other <- setdiff(vars, c(resp, xv))
    info <- list(resp = resp, xonly = setdiff(xv, c(rev, offv, other, resp)), fixed_resp = setdiff(resp, xv))
    fit$cache$refit_vars <- info
  }
  ch <- vars[!vapply(vars, function(v) identical(data[[v]], d0[[v]]), NA)]
  if (!all(ch %in% c(info$resp, info$xonly))) return(NULL)
  if (length(ch) && anyNA(.subset(data, ch))) return(NULL)
  fr <- frame_cached(fit)
  d <- data[, vars, drop = FALSE]
  xch <- intersect(ch, info$xonly)
  if (is.null(fit$cache$xb)) fit$cache$xb <- list(x_builder(fit))
  xb <- fit$cache$xb[[1]]
  mfx <- NULL
  if (length(xch)) {
    X <- if (!is.null(xb)) xb$build(d) else NULL
    if (is.null(X)) {
      for (v in xch) if ((is.factor(d[[v]]) || is.character(d[[v]])) && !all(unique(as.character(d[[v]])) %in% fr0$xlevels[[v]])) return(NULL)
      mfx <- tryCatch(stats::model.frame(fr0$terms, data = d, na.action = stats::na.pass, xlev = fr0$xlevels), error = function(e) NULL)
      if (is.null(mfx)) return(NULL)
      X <- tryCatch(stats::model.matrix(fr0$terms, mfx, contrasts.arg = fr0$contrasts), error = function(e) NULL)
      if (is.null(X) || !all(colnames(fit$X) %in% colnames(X)) || anyNA(X)) return(NULL)
      X <- X[, colnames(fit$X), drop = FALSE]
    }
    if (anyNA(X) || qr(X, tol = 1e-7)$rank < ncol(X)) return(NULL)
    attr(X, "assign") <- attr(fr$X, "assign"); attr(X, "contrasts") <- attr(fr$X, "contrasts")
    fr$X <- X; fr$x_changed <- TRUE
  }
  lhs <- fr0$fixed_formula[[2]]
  yr <- tryCatch(eval(lhs, d, fr0$env), error = function(e) NULL)
  if (is.null(yr) || NROW(yr) != nrow(d) || anyNA(unclass(yr)) || (is.numeric(yr) && any(is.infinite(yr)))) return(NULL)
  if (is.factor(fit$frame$yr) && !identical(levels(yr), levels(fit$frame$yr))) return(NULL)
  if (!identical(class(yr), class(fit$frame$yr))) return(NULL)
  fr$yr <- yr; fr$data <- d; fr$data_orig <- data
  tryCatch(refit_fast(fit, NULL, warm = warm, frame = fr), error = function(e) NULL)
}

refit_fast_ok <- function(fit) !is.null(fit$refit_args) && !fit$type %in% c("gee", "cox", "categorical", "clm", "rq", "lqmm", "bayes") &&
  !isTRUE(fit$family$aft) && is.null(fit$nl)

# refit with a new response y_new (successes for binomial models with trials, category codes or a factor for
# ordinal models, the raw response otherwise); warm = TRUE starts the optimizer at the fit's estimates
refit_fast <- function(fit, y_new, warm = TRUE, frame = NULL) {
  if (!refit_fast_ok(fit)) stop("refit_fast(): not available for this model")
  a <- fit$refit_args
  if (!is.null(y_new) && is.factor(y_new)) y_new <- as.integer(y_new)
  st <- if (!is.null(a$start)) a$start else NULL
  if (warm) {
    st <- list()
    if (!fit$nore && is.null(fit$pmap) && !is.null(fit$psi)) st$psi <- unlist(fit$psi, use.names = FALSE)
    if (fit$family$code != 0 && !isTRUE(fit$laplace_reml) && is.null(fit$Ab)) { st$beta <- unname(fit$beta); st$extra <- fit$extra }
    if (!is.null(a$map$beta)) st$beta <- unname(fit$beta)
  }
  out <- fit_model(fit$formula, fit$frame$data_orig, a$family, a$REML, a$weights, NULL, a$correlation, a$cov, a$penalty, a$nAGQ,
                   a$contrasts, a$control, a$factorization, st, fit$call, fit$frame$env, ziformula = a$ziformula,
                   dispformula = a$dispformula, pmap = a$map, select = a$select, discrete = a$discrete, pql = a$pql,
                   frame = if (is.null(frame)) frame_cached(fit) else frame, y_new = y_new)
  out$refit_args <- a
  out$na.action <- fit$na.action
  fit_checks(out, a$penalty)
  # design-only results computed on the base fit carry over (Type III hypothesis matrices)
  for (k in c("type3")) if (!is.null(fit$cache[[k]])) out$cache[[k]] <- fit$cache[[k]]
  out
}

# threads for the OpenMP loops: option omnireg.threads, else the physical cores (2 under R CMD check limits)
# the number of physical cores, counted once per session (detectCores(logical = FALSE) runs a system command)
.omni_cores <- new.env(parent = emptyenv())
physical_cores <- function() {
  if (is.null(.omni_cores$n)) {
    t <- tryCatch(parallel::detectCores(logical = FALSE), error = function(e) 1L)
    .omni_cores$n <- if (is.na(t)) 1L else as.integer(t)
  }
  .omni_cores$n
}
# dense linear algebra in the mixed-model engine: the linked BLAS/LAPACK or Eigen's kernels, chosen by timing
# unless options(omnireg.blas = "blas" | "eigen") says which
la_mode <- function() switch(as.character(getOption("omnireg.blas", "auto"))[1], blas = 1L, eigen = 0L, -1L)
omni_threads <- function() {
  t <- getOption("omnireg.threads")
  if (is.null(t)) t <- physical_cores()
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) t <- min(t, 2L)
  max(1L, as.integer(t))
}
