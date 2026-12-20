# ---------------------------------------------------------------------------------------------
# Generalized estimating equations. reg() fits a GEE when 'id' is given (and the formula has no
# random-effects terms). The C++ solver (src/gee.cpp) alternates Fisher scoring for beta with moment
# estimators for the scale and the working-correlation parameters. The fit is a regfit of type "gee",
# so summary(), anova(), effects(), predict(), plot() and reg_table() work on it; the covariance used
# for inference is chosen with vcov = "robust" (default), "model", "MD", "KC", "FG", "MBN", "CR1".
# ---------------------------------------------------------------------------------------------

gee_family <- function(family) {
  if (is.character(family)) family <- get(family, mode = "function", envir = parent.frame(2))
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) stop("GEE: family must be a stats family object (gaussian, binomial, poisson, Gamma, inverse.gaussian, quasi...)")
  fn <- family$family
  fcode <- switch(fn, gaussian = 0L, binomial = , quasibinomial = 1L, poisson = , quasipoisson = 2L, Gamma = 3L, inverse.gaussian = 4L,
                  stop("GEE: family '", fn, "' is not available (gaussian, binomial, poisson, Gamma, inverse.gaussian and their quasi versions)"))
  lcode <- switch(family$link, identity = 0L, log = 1L, logit = 2L, probit = 3L, cloglog = 4L, inverse = 5L, sqrt = 6L, `1/mu^2` = 7L,
                  stop("GEE: link '", family$link, "' is not available"))
  # the regfit family fields the rest of the package reads (engine codes: 0 gaussian, 1 binomial, 2 poisson, 4 Gamma)
  family$code <- c(0L, 1L, 2L, 4L, 7L)[fcode + 1L]
  family$gee_code <- fcode; family$gee_link <- lcode
  family$ordinal <- FALSE
  family$family <- sub("^quasi", "", fn)
  family
}

gee_corstr <- function(corstr) {
  corstr <- match.arg(tolower(corstr), c("independence", "exchangeable", "ar1", "m-dependent", "unstructured", "fixed"))
  list(name = corstr, code = match(corstr, c("independence", "exchangeable", "ar1", "m-dependent", "unstructured", "fixed")) - 1L)
}

fit_gee <- function(formula, data, family, weights, offset, id, waves, corstr, Mv, Rfixed, scale.fix, scale.value,
                    control, contrasts, cl, env) {
  if (is.function(family) && identical(tryCatch(family()$family, error = function(e) ""), "cumulative")) family <- family()
  if (is.list(family) && identical(family$family, "cumulative"))
    return(fit_ordgee(formula, data, family, weights, offset, id, waves, corstr, control, contrasts, cl, env))
  t0 <- as.numeric(Sys.time())
  fam <- gee_family(family)
  cs <- gee_corstr(corstr)
  ctrl <- utils::modifyList(list(maxit = 50L, tol = 1e-8, fg_bound = 0.75), control)
  if (is.null(id)) stop("GEE: give id = the cluster variable")
  mf <- build_frame(formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula))
  if (length(mf$re)) stop("GEE: the formula cannot have random-effects or smooth terms; the clusters are given by id")
  n <- mf$n; X <- mf$X; yr <- mf$yr; p <- ncol(X)
  if (length(id) != nrow(data)) stop("id must have one value per row of data")
  idv <- id[mf$rows]; if (anyNA(idv)) stop("id has missing values")
  wv <- if (is.null(waves)) NULL else { if (length(waves) != nrow(data)) stop("waves must have one value per row of data"); waves[mf$rows] }
  # response and prior weights on the glm scale (binomial: proportions with weights = trials)
  pw <- if (is.null(mf$weights)) rep(1, n) else mf$weights
  trials <- NULL
  if (fam$gee_code == 1L) {
    if (is.matrix(yr)) { trials <- as.numeric(yr[, 1] + yr[, 2]); y <- ifelse(trials > 0, yr[, 1] / trials, 0); pw <- pw * trials }
    else if (is.factor(yr)) y <- as.numeric(yr != levels(yr)[1])
    else y <- as.numeric(yr)
    if (any(y < 0 | y > 1)) stop("binomial response must be 0/1, a two-level factor, a proportion with weights, or cbind(successes, failures)")
  } else y <- as.numeric(yr)
  # order by cluster, then wave (data order within cluster when waves is NULL)
  idc <- as.integer(factor(idv, levels = unique(idv)))
  wnum <- if (is.null(wv)) stats::ave(seq_len(n), idc, FUN = seq_along) else as.integer(factor(wv, levels = sort(unique(wv))))
  o <- order(idc, wnum)
  G <- max(idc); start <- c(0L, cumsum(tabulate(idc[o], G)))
  wave0 <- wnum[o] - 1L; Tm <- max(wave0) + 1L
  if (cs$name %in% c("unstructured", "fixed", "ar1", "m-dependent")) {
    dup <- duplicated(cbind(idc[o], wave0)); if (any(dup)) stop("GEE: repeated waves within a cluster")
  }
  Rf <- if (cs$name == "fixed") { if (is.null(Rfixed) || any(dim(Rfixed) < Tm)) stop("corstr = 'fixed' needs R = a working correlation matrix with one row per wave"); as.matrix(Rfixed) } else matrix(0, 1, 1)
  # starting values: weighted least squares of the linearized link
  env0 <- new.env(); env0$y <- y; env0$weights <- pw; env0$nobs <- n; env0$etastart <- NULL; env0$mustart <- NULL; env0$start <- NULL
  eval(fam$initialize, env0)
  eta0 <- fam$linkfun(env0$mustart) - mf$offset
  w0 <- pw * fam$mu.eta(fam$linkfun(env0$mustart))^2 / pmax(fam$variance(env0$mustart), 1e-10)
  b0 <- stats::.lm.fit(X * sqrt(w0), eta0 * sqrt(w0))$coefficients; b0[is.na(b0)] <- 0
  t1 <- as.numeric(Sys.time())
  res <- gee_core(X[o, , drop = FALSE], y[o], mf$offset[o], pw[o], as.integer(start), as.integer(wave0), fam$gee_code, fam$gee_link,
                  cs$code, as.integer(Mv), as.integer(Tm), Rf, b0, isTRUE(scale.fix), as.numeric(scale.value), as.integer(ctrl$maxit),
                  ctrl$tol, ctrl$fg_bound)
  t2 <- as.numeric(Sys.time())
  beta <- stats::setNames(drop(res$beta), colnames(X))
  nm <- list(colnames(X), colnames(X))
  Vs <- list(model = res$V_model, robust = res$V_robust, MD = res$V_MD, KC = res$V_KC, FG = res$V_FG)
  Vs$CR1 <- Vs$robust * G / (G - 1)
  Vs$MBN <- gee_mbn(Vs$model, Vs$robust, n, G)
  Vs <- lapply(Vs, function(V) { dimnames(V) <- nm; V })
  inv <- integer(n); inv[o] <- seq_len(n)
  eta <- res$eta[inv]; mu <- res$mu[inv]
  alpha <- drop(res$alpha)
  if (cs$name == "unstructured") { Rw <- res$Run; dimnames(Rw) <- list(sort(unique(wnum)), sort(unique(wnum))) }
  else Rw <- NULL
  # QIC (Pan 2001): quasi-likelihood under independence at beta-hat, trace(Omega_I V_robust); Omega_I = sum D'A^{-1}D / phi,
# with phi = 1 for binomial and Poisson models and the estimated scale otherwise
  ym <- if (is.null(trials)) 1 else trials
  q <- switch(fam$family, gaussian = -sum(pw * (y - mu)^2) / 2,
              binomial = sum(pw * (y * log(pmax(mu, 1e-300) / pmax(1 - mu, 1e-300)) + log(pmax(1 - mu, 1e-300)))),
              poisson = sum(pw * (y * log(pmax(mu, 1e-300)) - mu)), Gamma = sum(pw * (-y / mu - log(mu))),
              inverse.gaussian = sum(pw * (-y / (2 * mu^2) + 1 / mu)))
  sc <- if (fam$family %in% c("binomial", "poisson")) 1 else res$phi   # unit scale for binomial / Poisson, as geepack and MuMIn
  qs <- q / sc
  Omega <- res$Iind / sc
  tr <- sum(diag(Omega %*% res$V_robust))
  qic <- c(QIC = -2 * qs + 2 * tr, QICu = -2 * qs + 2 * p, quasi_lik = qs, CIC = tr)
  csize <- diff(start)
  out <- list(call = cl, formula = mf$formula, family = fam, type = "gee",
              beta = beta, vcov = Vs$robust, sigma = if (fam$gee_code == 0L) sqrt(res$phi) else 1,
              gee = list(corstr = cs$name, Mv = Mv, alpha = alpha, R_unstructured = Rw, phi = res$phi, scale.fix = isTRUE(scale.fix),
                         V = Vs, clusters = G, cluster_sizes = c(min = min(csize), mean = mean(csize), max = max(csize)),
                         iterations = res$iter, converged = res$converged, qic = qic, id = idv, waves = wnum, pd_adjusted = isTRUE(res$pd_adjusted)),
              varcor = list(), ranef = list(), smooth_coef = list(), smooth_var = list(), thresholds = NULL, extra = numeric(0),
              REML = FALSE, deviance = NA_real_, logLik = NA_real_, npar = p, nobs = n, ngrps = c(clusters = G),
              y = if (fam$gee_code == 1L && !is.null(trials)) y * trials else y, trials = trials, weights = mf$weights, offset = mf$offset, X = X,
              eta = eta, eta_fixed = eta, fitted = if (is.null(trials)) mu else mu * trials, pearson = res$pearson[inv],
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = mf$assign, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = list(), re_codes = list(), re_Xt = list(), smooths = list(), nore = TRUE, penalty = "none", nAGQ = 1L,
              convergence = if (res$converged) 0L else 1L, message = if (res$converged) "converged" else "iteration limit reached",
              time = c(frontend = t1 - t0, setup = 0, optimize = t2 - t1, finish = as.numeric(Sys.time()) - t2,
                       total = as.numeric(Sys.time()) - t0),
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  if (!res$converged) warning("GEE did not converge in ", ctrl$maxit, " iterations")
  if (isTRUE(res$alpha_clamped)) warning(sprintf("the moment estimate of the %s correlation fell outside the range that keeps the working correlation positive definite and was truncated at %.3f; the working correlation is misspecified", cs$name, res$alpha))
  if (isTRUE(res$pd_adjusted)) warning("the unstructured working correlation estimate was not positive definite; its eigenvalues were clipped at 1e-4")
  out
}

# Morel, Bokossa and Neerchal (2003) small-sample covariance: c V_robust + delta phi Omega, with Omega the model-based
# covariance, c = (N - 1) / (N - k) x m / (m - 1), phi = max(r, trace(Omega M) / k*) the design effect (M the
# uncorrected meat, so Omega M = V_robust Omega^{-1}; k* = k when m >= k, else the rank of Omega M) and
# delta = k / (m - k) when m > (d + 1) k, else 1 / d; r = 1 and d = 2 (the published defaults)
gee_mbn <- function(Om, Vr, N, m, r = 1, d = 2) {
  k <- ncol(Om); if (!k) return(Om)
  OM <- tryCatch(Vr %*% solve(Om), error = function(e) Vr %*% pinv(Om))
  ks <- if (m >= k) k else sum(svd(OM, 0, 0)$d > max(dim(OM)) * .Machine$double.eps * max(svd(OM, 0, 0)$d))
  cc <- (N - 1) / (N - k) * m / (m - 1)
  phi <- max(r, sum(diag(OM)) / ks)
  delta <- if (m > (d + 1) * k) k / (m - k) else 1 / d
  cc * Vr + delta * phi * Om
}

# covariance choice for GEE fits
gee_vtype <- function(vcov, default = NULL) {
  if (is.null(vcov)) return(if (is.null(default)) "robust" else default)
  v <- switch(tolower(vcov), robust = , sandwich = , cr0 = , hc0 = "robust", model = , naive = "model", md = , `mancl-derouen` = "MD",
              kc = , `kauermann-carroll` = "KC", fg = , `fay-graubard` = "FG", cr1 = "CR1", mbn = , `morel-bokossa-neerchal` = "MBN", ipw = "ipw",
              stop("GEE covariance: 'robust' (sandwich), 'model' (naive), 'MD', 'KC', 'FG', 'MBN' or 'CR1'"))
  v
}

# default covariance for a fit: robust for GEE, model-based otherwise
vtype_resolve <- function(fit, vcov) {
  if (identical(fit$type, "gee")) return(gee_vtype(vcov, fit$gee$vdefault))
  if (identical(fit$type, "cox")) return(if (is.null(vcov)) fit$cox$vdefault else match.arg(tolower(vcov), c("model", "robust")))
  if (identical(fit$type, "rq")) return(if (is.null(vcov)) "nid" else match.arg(tolower(vcov), c("nid", "iid", "ker", "boot", "model")))
  if (identical(fit$type, "lqmm")) return(if (is.null(vcov)) "sandwich" else match.arg(tolower(vcov), c("sandwich", "robust", "model", "boot")))
  if (!is.null(fit$svy)) return(if (is.null(vcov) || identical(vcov, "design")) "design" else stop("survey fits: the design-based covariance only"))
  if (is.null(vcov)) "model" else vcov
}

#' QIC for GEE fits
#'
#' Quasi-likelihood under the independence model criterion (Pan 2001): QIC = -2 Q / phi +
#' 2 trace(Omega_I V_robust), with Omega_I the independence-model information at the fitted
#' coefficients; QICu replaces the trace by the number of coefficients. phi is 1 for binomial and
#' Poisson models and the estimated scale for the others.
#' @param fit a GEE fit from reg(..., id = )
#' @param ... further GEE fits to compare
#' @export
reg_qic <- function(fit, ...) {
  fits <- c(list(fit), list(...))
  if (!all(vapply(fits, function(f) identical(f$type, "gee"), NA))) stop("reg_qic() is for GEE fits")
  out <- do.call(rbind, lapply(fits, function(f) f$gee$qic))
  rownames(out) <- if (length(fits) == 1) "fit" else vapply(as.list(substitute(list(fit, ...)))[-1], deparse, "")
  out
}
