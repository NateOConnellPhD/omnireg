# ---------------------------------------------------------------------------------------------
# Residual correlation and variance structures for gaussian models.
#   nlme syntax:  correlation = corAR1(form = ~ t | id), corCAR1(), corCompSymm(), corSymm(form = ~ t | id),
#                 corARMA(p = , q = , form = ~ t | id), corExp(form = ~ x + y | g, nugget = TRUE), corGaus(),
#                 corLin(), corRatio(), corSpher();
#                 weights = varIdent(form = ~ 1 | g), varPower(form = ~ v), varExp(form = ~ v), varFixed(~ v),
#                 varConstPower(form = ~ v), varComb(...)
#   mmrm syntax:  correlation = us(visit | id), toep(), toeph(), cs(), csh(), ar1(), ar1h() — unstructured,
#                 Toeplitz, compound-symmetric and AR(1) residual covariances by visit (h: heterogeneous variances)
# Residual covariance sigma^2 S R S. The data are whitened (y* = R^{-1/2} S^{-1} y, likewise X and the random-
# effects model matrices), which keeps Z's level structure when every random-effects term is constant within
# residual clusters, and the deviance gains log|S R S|. Unstructured, Toeplitz, ARMA and spatial correlations
# are whitened cluster by cluster in C++ (Cholesky factors cached by visit pattern).
# ---------------------------------------------------------------------------------------------

resid_spec <- function(type, x, hetero) {
  e <- x
  if (!is.call(e) || !identical(e[[1]], as.name("|"))) stop(type, "(): give visit | subject, e.g. ", type, "(AVISIT | USUBJID)")
  structure(list(type = type, visit = e[[2]], group = e[[3]], hetero = hetero), class = "reg_resid")
}
#' Residual covariance structures by visit (mixed models for repeated measures)
#'
#' For the `correlation` argument of `reg()`: the residuals of each subject get a covariance over
#' the levels of the visit factor, as the mmrm package and SAS PROC MIXED's REPEATED statement.
#' `us()` is unstructured (a variance per visit and a correlation per pair of visits); `toep()`
#' Toeplitz (a correlation per lag, common variance), `cs()` compound symmetry, `ar1()` first-order
#' autoregressive over visit order; the `h` versions give each visit its own variance.
#' Kenward-Roger df for `us()` treat the covariance elements as the parameters (SAS; mmrm's
#' "Kenward-Roger-Linear").
#' @param x `visit | subject`
#' @return a residual-structure specification
#' @examples
#' \dontrun{reg(FEV1 ~ ARMCD * AVISIT, fev_data, correlation = us(AVISIT | USUBJID))}
#' @export
us <- function(x) resid_spec("us", substitute(x), TRUE)
#' @rdname us
#' @export
toep <- function(x) resid_spec("toep", substitute(x), FALSE)
#' @rdname us
#' @export
toeph <- function(x) resid_spec("toep", substitute(x), TRUE)
#' @rdname us
#' @export
cs <- function(x) resid_spec("cs", substitute(x), FALSE)
#' @rdname us
#' @export
csh <- function(x) resid_spec("cs", substitute(x), TRUE)
#' @rdname us
#' @export
ar1 <- function(x) resid_spec("ar1", substitute(x), FALSE)
#' @rdname us
#' @export
ar1h <- function(x) resid_spec("ar1", substitute(x), TRUE)

# ---- omnireg's own constructors for the nlme-type structures (no nlme needed) ----
side_formula <- function(e, env) stats::as.formula(call("~", e), env = env)
cor_spec <- function(cls, e, env, extra = list()) structure(c(list(cls = cls, formula = side_formula(e, env)), extra), class = "reg_corspec")
#' @export
formula.reg_corspec <- function(x, ...) x$formula
#' @export
print.reg_corspec <- function(x, ...) { cat("residual correlation:", x$cls, deparse(x$formula), "\n"); invisible(x) }

#' Residual correlation structures on positions or coordinates
#'
#' omnireg's own constructors for the `correlation` argument of `reg()` (gaussian models), the structures of nlme's
#' `corCAR1()`, `corARMA()`, `corSymm()` and the spatial `corExp()`, `corGaus()`, `corLin()`, `corRatio()`,
#' `corSpher()`; nlme's objects are accepted as well. Give `position | cluster` (or `x + y | cluster` for the spatial
#' ones; leave out `| cluster` for one cluster). For visit-indexed structures (unstructured, Toeplitz, compound
#' symmetry, AR(1) over visits, with or without heterogeneous variances) see [us()].
#' \itemize{
#'   \item `car1()`: continuous-time AR(1), correlation phi^|t - s| for real times (phi in (0, 1)); for integer times
#'     it is the AR(1) that respects gaps;
#'   \item `arma()`: ARMA(p, q) over integer positions (stationary and invertible through partial autocorrelations);
#'   \item `symm()`: a general correlation between positions with a common variance (canonical partial correlations);
#'   \item `sp_exp()`, `sp_gau()`, `sp_lin()`, `sp_ratio()`, `sp_sph()`: exponential, Gaussian, linear, rational
#'     quadratic and spherical correlation in the Euclidean distance between coordinates, optionally with a nugget.
#' }
#' @param x `position | cluster`, or `x + y | cluster` for the spatial structures
#' @param p,q autoregressive and moving-average orders
#' @param nugget add a nugget effect (spatial structures)
#' @return a correlation specification
#' @examples
#' \dontrun{
#' reg(y ~ time, d, correlation = car1(time | id))
#' reg(y ~ x, d, correlation = sp_exp(lon + lat | region, nugget = TRUE))
#' }
#' @export
car1 <- function(x) cor_spec("corCAR1", substitute(x), parent.frame())
#' @rdname car1
#' @export
arma <- function(x, p = 0L, q = 0L) {
  if (p + q == 0) stop("arma(): give p and/or q")
  cor_spec("corARMA", substitute(x), parent.frame(), list(p = as.integer(p), q = as.integer(q)))
}
#' @rdname car1
#' @export
symm <- function(x) cor_spec("corSymm", substitute(x), parent.frame())
#' @rdname car1
#' @export
sp_exp <- function(x, nugget = FALSE) cor_spec("corExp", substitute(x), parent.frame(), list(nugget = nugget))
#' @rdname car1
#' @export
sp_gau <- function(x, nugget = FALSE) cor_spec("corGaus", substitute(x), parent.frame(), list(nugget = nugget))
#' @rdname car1
#' @export
sp_lin <- function(x, nugget = FALSE) cor_spec("corLin", substitute(x), parent.frame(), list(nugget = nugget))
#' @rdname car1
#' @export
sp_ratio <- function(x, nugget = FALSE) cor_spec("corRatio", substitute(x), parent.frame(), list(nugget = nugget))
#' @rdname car1
#' @export
sp_sph <- function(x, nugget = FALSE) cor_spec("corSpher", substitute(x), parent.frame(), list(nugget = nugget))

var_spec <- function(cls, e, env) structure(list(cls = cls, formula = side_formula(e, env)), class = c("reg_varspec", "varFunc"))
#' @export
formula.reg_varspec <- function(x, ...) x$formula
#' @export
print.reg_varspec <- function(x, ...) { cat("residual variance function:", x$cls, deparse(x$formula), "\n"); invisible(x) }

#' Residual variance functions
#'
#' omnireg's own constructors for the `weights` argument of `reg()` (gaussian models), the variance functions of
#' nlme's `varIdent()`, `varPower()`, `varExp()`, `varConstPower()`, `varFixed()` and `varComb()`; nlme's objects are
#' accepted as well. The residual SD is sigma times
#' \itemize{
#'   \item `var_ident(g)`: a ratio per level of `g` (the first level 1);
#'   \item `var_power(v)`: |v|^delta;
#'   \item `var_exp(v)`: exp(delta v);
#'   \item `var_constpower(v)`: c + |v|^delta (c > 0);
#'   \item `var_fixed(v)`: sqrt(v) (variance proportional to v, no parameter);
#'   \item `var_comb(...)`: the product of several.
#' }
#' @param g grouping variable
#' @param v variance covariate
#' @param ... variance functions to multiply
#' @return a variance-function specification
#' @examples
#' \dontrun{reg(y ~ x, d, weights = var_comb(var_ident(sex), var_power(dose)))}
#' @export
var_ident <- function(g) var_spec("varIdent", call("|", 1, substitute(g)), parent.frame())
#' @rdname var_ident
#' @export
var_power <- function(v) var_spec("varPower", substitute(v), parent.frame())
#' @rdname var_ident
#' @export
var_exp <- function(v) var_spec("varExp", substitute(v), parent.frame())
#' @rdname var_ident
#' @export
var_constpower <- function(v) var_spec("varConstPower", substitute(v), parent.frame())
#' @rdname var_ident
#' @export
var_fixed <- function(v) var_spec("varFixed", substitute(v), parent.frame())
#' @rdname var_ident
#' @export
var_comb <- function(...) {
  parts <- list(...)
  if (!length(parts) || !all(vapply(parts, inherits, TRUE, "varFunc"))) stop("var_comb(): give variance functions")
  structure(list(parts = parts), class = c("reg_varcomb", "varFunc"))
}
#' @export
formula.reg_varcomb <- function(x, ...) {
  v <- unique(unlist(lapply(x$parts, function(p) all.vars(stats::formula(p)))))
  stats::reformulate(if (length(v)) v else "1")
}
res_vf_vars <- function(v) {
  if (inherits(v, "reg_varcomb")) unique(unlist(lapply(v$parts, res_vf_vars)))
  else if (inherits(v, "varComb")) unique(unlist(lapply(as.list(v), res_vf_vars)))
  else all.vars(stats::formula(v))
}

# Cholesky factor of a correlation matrix from unconstrained canonical partial correlations (tanh scale)
cpc_chol <- function(z, k) {
  P <- matrix(0, k, k); P[lower.tri(P)] <- tanh(z)
  L <- matrix(0, k, k); L[1, 1] <- 1
  if (k > 1) for (i in 2:k) {
    s <- 1
    for (j in seq_len(i - 1)) { L[i, j] <- P[i, j] * sqrt(s); s <- s - L[i, j]^2 }
    L[i, i] <- sqrt(max(s, 0))
  }
  L
}
cor_to_cpc <- function(R) {
  k <- nrow(R); L <- t(chol(R)); z <- matrix(0, k, k)
  if (k > 1) for (i in 2:k) { s <- 1; for (j in seq_len(i - 1)) { z[i, j] <- L[i, j] / sqrt(s); s <- s - L[i, j]^2 } }
  atanh(pmin(pmax(z[lower.tri(z)], -0.99), 0.99))
}
pacf_to_ar <- function(pac) {                 # Durbin-Levinson: partial autocorrelations -> AR coefficients
  a <- numeric(0)
  for (k in seq_along(pac)) a <- if (k == 1) pac[1] else c(a - pac[k] * rev(a), pac[k])
  a
}
near_pd_cor <- function(R) {
  R[!is.finite(R)] <- 0; diag(R) <- 1
  for (w in c(1, 0.9, 0.75, 0.5, 0.25, 0)) { M <- w * R + (1 - w) * diag(nrow(R)); if (min(eigen(M, symmetric = TRUE, only.values = TRUE)$values) > 1e-3) return(M) }
  diag(nrow(R))
}

resid_struct <- function(correlation, varfun, mf, re, eng) {
  d <- mf$data; n <- mf$n
  rs <- list(type = "none", start = numeric(0), lower = numeric(0), upper = numeric(0), names = character(0), ncor = 0L,
             vlist = list(), base = list(X = eng$X, y = eng$y, Xt = eng$Xt), weighted = !is.null(mf$weights))
  ols_res <- tryCatch({ b <- stats::.lm.fit(as.matrix(eng$X), eng$y)$coefficients; b[is.na(b)] <- 0; eng$y - drop(as.matrix(eng$X) %*% b) },
                      error = function(e) eng$y - mean(eng$y))
  add_var <- function(rs, comp, start, lower, upper, names) {
    comp$pos <- length(rs$start) + seq_along(start) - rs$ncor
    rs$vlist[[length(rs$vlist) + 1]] <- comp
    rs$start <- c(rs$start, start); rs$lower <- c(rs$lower, lower); rs$upper <- c(rs$upper, upper); rs$names <- c(rs$names, names)
    rs
  }
  ident_comp <- function(rs, g, lab = "") {
    g <- factor(g); lv <- levels(g)
    sds <- tapply(ols_res, g, function(v) sqrt(mean(v^2))); st <- log(pmax(sds[-1], 1e-8) / max(sds[1], 1e-8)); st[!is.finite(st)] <- 0
    add_var(rs, list(type = "ident", vg = as.integer(g), vlev = lv), unname(st), rep(-Inf, length(lv) - 1), rep(Inf, length(lv) - 1),
            paste0("log_sd_ratio_", lab, lv[-1]))
  }
  check_re <- function(cl) for (r in re) if (!(r$kind %in% c("dummy", "fixed"))) {
    v <- tapply(r$codes, cl, function(z) length(unique(z)))
    if (any(v > 1)) stop("random-effects term for '", r$group, "' varies within the residual-correlation clusters")
  }
  setup_blocks <- function(rs, cl, pos) {
    ord <- order(cl, pos); csz <- tabulate(cl[ord])
    utils::modifyList(rs, list(cl = cl, ord = as.integer(ord - 1L), cstart = as.integer(c(0L, cumsum(csz))), csize = tabulate(cl)))
  }
  if (inherits(correlation, "reg_resid")) {
    sp <- correlation
    vis <- eval(sp$visit, d, mf$env); vf <- factor(vis); vlev <- levels(vf)
    if (is.numeric(vis) && !is.factor(vis)) vf <- factor(vis, levels = sort(unique(vis)))
    g <- eval(sp$group, d, mf$env); cl <- as.integer(factor(interaction(g, drop = TRUE)))
    vi <- as.integer(vf) - 1L; Tn <- nlevels(vf)
    if (any(duplicated(cbind(cl, vi)))) stop(sp$type, "(): a subject has two rows at one visit")
    check_re(cl)
    if (sp$type == "us") {
      rs <- setup_blocks(rs, cl, vi)
      rs <- utils::modifyList(rs, list(type = "symm", vis = vi, Tn = Tn, vlevels = levels(vf), ncor = as.integer(Tn * (Tn - 1) / 2)))
      M <- matrix(NA_real_, max(cl), Tn); M[cbind(cl, vi + 1L)] <- ols_res
      R0 <- near_pd_cor(suppressWarnings(stats::cor(M, use = "pairwise.complete.obs")))
      nmp <- outer(levels(vf), levels(vf), function(a, b) paste0("cpc_", b, "_", a))[lower.tri(diag(Tn))]
      rs$start <- cor_to_cpc(R0); rs$lower <- rep(-Inf, rs$ncor); rs$upper <- rep(Inf, rs$ncor); rs$names <- nmp
    } else if (sp$type == "toep") {
      rs <- setup_blocks(rs, cl, vi)
      rs <- utils::modifyList(rs, list(type = "toep", vis = vi, Tn = Tn, vlevels = levels(vf), ncor = as.integer(Tn - 1L)))
      rs$start <- rep(0.2, Tn - 1); rs$lower <- rep(-Inf, Tn - 1); rs$upper <- rep(Inf, Tn - 1); rs$names <- paste0("pacf_lag", seq_len(Tn - 1))
    } else {
      ctype <- if (sp$type == "cs") "cs" else "ar1"
      ord <- order(cl, vi); prev <- rep(NA_integer_, n); dt <- rep(NA_real_, n)
      same <- c(FALSE, cl[ord][-1] == cl[ord][-n])
      prev[ord[same]] <- ord[which(same) - 1L]; dt[ord[same]] <- vi[ord][same] - vi[ord][which(same) - 1L]
      csize <- tabulate(cl)
      rs <- setup_blocks(rs, cl, vi); rs$vis <- vi; rs$Tn <- Tn
      rs <- utils::modifyList(rs, list(type = ctype, cl = cl, prev = prev, dt = dt, csize = csize, ncor = 1L, vlevels = levels(vf),
                                       start = 0.2, lower = if (ctype == "cs") -1 / (max(csize) - 1) + 1e-6 else -1 + 1e-6, upper = 1 - 1e-6, names = "rho"))
    }
    if (sp$hetero) rs <- ident_comp(rs, vf)
    if (!is.null(varfun)) stop("give heterogeneous variances with the h version of the structure (e.g. csh()), not with weights")
    rs$mmrm <- TRUE
    rs$label <- sprintf("%s(%s | %s)", if (sp$hetero && sp$type != "us") paste0(sp$type, "h") else sp$type, deparse(sp$visit), deparse(sp$group))
    return(rs)
  }
  if (!is.null(correlation)) {
    own <- inherits(correlation, "reg_corspec")
    cls <- if (own) correlation$cls else class(correlation)[1]
    fo <- stats::formula(correlation)
    grp <- form_groups(fo)
    cov_f <- form_covariates(fo)
    cl <- if (is.null(grp)) rep(1L, n) else { g <- eval(grp[[2]], d, mf$env); as.integer(factor(interaction(g, drop = TRUE))) }
    check_re(cl)
    cvars <- all.vars(cov_f)
    spat <- c(corExp = 1L, corGaus = 2L, corLin = 3L, corRatio = 4L, corSpher = 5L)
    if (cls %in% names(spat)) {
      if (!length(cvars)) stop(cls, ": give the coordinates, form = ~ x + y | group")
      co <- as.matrix(stats::model.frame(cov_f, d)); storage.mode(co) <- "double"
      nug <- if (own) isTRUE(correlation$nugget) else isTRUE(attr(correlation, "nugget"))
      rs <- setup_blocks(rs, cl, seq_len(n))
      dd <- { o <- rs$ord + 1L; cs <- rs$cstart; dist_all <- c()
        for (cc in seq_len(min(length(cs) - 1, 200))) { r <- o[(cs[cc] + 1):cs[cc + 1]]; if (length(r) > 1) dist_all <- c(dist_all, stats::dist(co[r, , drop = FALSE])) }
        dist_all[dist_all > 0] }
      r0 <- if (!length(dd)) 1 else if (spat[[cls]] %in% c(3L, 5L)) stats::quantile(dd, 0.1)[[1]] else stats::median(dd)
      rs$alt_starts <- if (length(dd)) log(unique(stats::quantile(dd, c(0.02, 0.1, 0.3, 0.6, 0.9)))) else numeric(0)
      rs <- utils::modifyList(rs, list(type = "spatial", coords = co, sptype = spat[[cls]], nugget = nug, ncor = if (nug) 2L else 1L,
                                       start = c(log(r0), if (nug) stats::qlogis(0.1)), lower = c(-Inf, if (nug) -Inf), upper = c(Inf, if (nug) Inf),
                                       names = c("log_range", if (nug) "logit_nugget"), label = cls))
    } else if (cls %in% c("corSymm", "corARMA")) {
      tv <- if (length(cvars)) as.numeric(eval(cov_f[[2]], d, mf$env)) else stats::ave(seq_len(n), cl, FUN = seq_along)
      if (any(abs(tv - round(tv)) > 1e-8)) stop(cls, ": the covariate must be integer positions")
      if (cls == "corSymm") {
        u <- sort(unique(tv)); vi <- match(tv, u) - 1L; Tn <- length(u)
        if (any(duplicated(cbind(cl, vi)))) stop("corSymm: repeated positions within a cluster")
        rs <- setup_blocks(rs, cl, vi)
        M <- matrix(NA_real_, max(cl), Tn); M[cbind(cl, vi + 1L)] <- ols_res
        R0 <- near_pd_cor(suppressWarnings(stats::cor(M, use = "pairwise.complete.obs")))
        rs <- utils::modifyList(rs, list(type = "symm", vis = vi, Tn = Tn, vlevels = as.character(u), ncor = as.integer(Tn * (Tn - 1) / 2),
                                         start = cor_to_cpc(R0), lower = rep(-Inf, Tn * (Tn - 1) / 2), upper = rep(Inf, Tn * (Tn - 1) / 2),
                                         names = outer(u, u, function(a, b) paste0("cpc_", b, "_", a))[lower.tri(diag(Tn))], label = "corSymm"))
      } else {
        pq <- if (own) correlation$p else attr(correlation, "p"); qq <- if (own) correlation$q else attr(correlation, "q")
        if (is.null(pq)) pq <- 0L; if (is.null(qq)) qq <- 0L
        if (pq + qq == 0) stop("corARMA: give p and/or q")
        vi <- as.integer(round(tv)); if (any(duplicated(cbind(cl, vi)))) stop("corARMA: repeated positions within a cluster")
        rs <- setup_blocks(rs, cl, vi)
        maxlag <- max(tapply(vi, cl, function(v) diff(range(v))))
        rs <- utils::modifyList(rs, list(type = "arma", vis = vi, p = pq, q = qq, maxlag = maxlag, ncor = as.integer(pq + qq),
                                         start = rep(0.2, pq + qq), lower = rep(-Inf, pq + qq), upper = rep(Inf, pq + qq),
                                         names = c(if (pq) paste0("ar_pacf", seq_len(pq)), if (qq) paste0("ma_pacf", seq_len(qq))), label = sprintf("ARMA(%d,%d)", pq, qq)))
      }
    } else {
      ctype <- switch(cls, corAR1 = "ar1", corCAR1 = "car1", corCompSymm = "cs",
                      stop("correlation: car1(), arma(), symm(), sp_exp(), sp_gau(), sp_lin(), sp_ratio(), sp_sph(), us(), toep(), cs(), ar1() and their h versions, or nlme's corStruct objects"))
      tv <- if (length(cvars)) as.numeric(eval(cov_f[[2]], d, mf$env)) else stats::ave(seq_len(n), cl, FUN = seq_along)
      ord <- order(cl, tv)
      prev <- rep(NA_integer_, n); dt <- rep(NA_real_, n)
      same <- c(FALSE, cl[ord][-1] == cl[ord][-n])
      prev[ord[same]] <- ord[which(same) - 1L]
      dt[ord[same]] <- tv[ord][same] - tv[ord][which(same) - 1L]
      if (ctype == "ar1" && any(dt[!is.na(dt)] <= 0)) stop("corAR1: the covariate must be distinct within clusters")
      init <- if (own) numeric(0) else tryCatch(as.numeric(stats::coef(correlation, unconstrained = FALSE)), error = function(e) numeric(0))
      rho0 <- if (length(init) == 1 && is.finite(init) && init != 0) init else 0.2
      csize <- tabulate(cl)
      rs <- utils::modifyList(rs, list(type = ctype, cl = cl, prev = prev, dt = dt, csize = csize, ncor = 1L,
                                       start = rho0, lower = if (ctype == "cs") -1 / (max(csize) - 1) + 1e-6 else -1 + 1e-6,
                                       upper = 1 - 1e-6, names = if (ctype == "car1") "phi" else "rho", label = cls))
      if (ctype == "car1") rs$lower <- 1e-6
    }
  }
  if (!is.null(varfun)) {
    flat <- function(v) if (inherits(v, "reg_varcomb")) unlist(lapply(v$parts, flat), recursive = FALSE)
                        else if (inherits(v, "varComb")) as.list(v) else list(v)
    comps <- flat(varfun)
    for (vfun in comps) {
      vcls <- if (inherits(vfun, "reg_varspec")) vfun$cls else class(vfun)[1]
      fo <- stats::formula(vfun)
      if (vcls == "varFixed") {
        v <- as.numeric(eval(fo[[2]], d, mf$env)); rs <- add_var(rs, list(type = "fixed", s = sqrt(v)), numeric(0), numeric(0), numeric(0), character(0))
      } else if (vcls == "varIdent") {
        grp <- form_groups(fo); if (is.null(grp)) stop("varIdent needs form = ~ 1 | group")
        rs <- ident_comp(rs, eval(grp[[2]], d, mf$env))
      } else if (vcls %in% c("varPower", "varExp", "varConstPower")) {
        cv <- form_covariates(fo)
        if (identical(all.vars(cv), "fitted")) stop(vcls, "(form = ~ fitted(.)) is not supported; use a covariate")
        v <- as.numeric(eval(cv[[2]], d, mf$env)); grp <- form_groups(fo)
        if (!is.null(grp)) stop(vcls, " with a grouping factor is not supported")
        if (vcls == "varPower" && any(v == 0)) stop("varPower: covariate has zeros")
        if (vcls == "varConstPower") rs <- add_var(rs, list(type = "constpower", v = v), c(0, 0), c(-Inf, -Inf), c(Inf, Inf), c("log_const", "power"))
        else rs <- add_var(rs, list(type = if (vcls == "varPower") "power" else "exp", v = v), 0, -Inf, Inf, "delta")
      } else stop("weights: var_ident(), var_power(), var_exp(), var_constpower(), var_fixed(), var_comb() of them, or nlme's varFunc objects")
    }
  }
  rs
}

rs_sd <- function(rs, r) {             # residual SD multipliers s_i
  if (!length(rs$vlist)) return(NULL)
  rv <- if (rs$ncor) r[-seq_len(rs$ncor)] else r
  s <- 1
  for (cp in rs$vlist) {
    p <- rv[cp$pos]
    s <- s * switch(cp$type, fixed = cp$s, ident = exp(c(0, p))[cp$vg], power = abs(cp$v)^p[1], exp = exp(p[1] * cp$v),
                    constpower = exp(p[1]) + abs(cp$v)^p[2])
  }
  s
}

# correlation inputs of the block kinds at parameters r
rs_block_args <- function(rs, r) {
  z <- r[seq_len(rs$ncor)]
  out <- list(kind = 1L, Rfull = matrix(0, 1, 1), acf = 0, coords = matrix(0, 1, 1), sptype = 0L, range = 1, nugget = 0)
  if (rs$type == "symm") { L <- cpc_chol(z, rs$Tn); out$Rfull <- tcrossprod(L) }
  else if (rs$type == "toep") { out$kind <- 2L; out$acf <- c(1, pacf2acf(tanh(z))) }
  else if (rs$type == "arma") {
    ar <- if (rs$p) pacf_to_ar(tanh(z[seq_len(rs$p)])) else numeric(0)
    ma <- if (rs$q) -pacf_to_ar(tanh(z[rs$p + seq_len(rs$q)])) else numeric(0)
    out$kind <- 2L; out$acf <- as.numeric(stats::ARMAacf(ar = ar, ma = ma, lag.max = max(rs$maxlag, 1)))
  } else if (rs$type == "spatial") {
    out$kind <- 3L; out$coords <- rs$coords; out$sptype <- rs$sptype; out$range <- exp(z[1]); out$nugget <- if (rs$nugget) stats::plogis(z[2]) else 0
  }
  out
}
rs_is_block <- function(rs) rs$type %in% c("symm", "toep", "arma", "spatial")

rs_whiten <- function(rs, r, A) {      # R^{-1/2} S^{-1} A for a matrix A (n x m)
  A <- as.matrix(A)
  s <- rs_sd(rs, r); if (!is.null(s)) A <- A / s
  if (rs$ncor == 0) return(A)
  if (rs_is_block(rs)) {
    a <- rs_block_args(rs, r)
    w <- rs_block_whiten(A, rs$ord, rs$cstart, a$kind, if (is.null(rs$vis)) integer(nrow(A)) else as.integer(rs$vis), a$Rfull, a$acf,
                         a$coords, a$sptype, a$range, a$nugget, FALSE)
    if (is.null(w$W)) { if (isTRUE(rs$soft_fail)) return(NULL); stop("residual correlation matrix is not positive definite") }
    return(w$W)
  }
  rho <- r[1]
  if (rs$type %in% c("ar1", "car1")) {
    a <- rho^rs$dt; a[is.na(a)] <- 0
    sc <- sqrt(1 - a^2)
    P <- A[ifelse(is.na(rs$prev), 1L, rs$prev), , drop = FALSE]
    return((A - a * P) / sc)
  }
  # compound symmetry: R = (1 - rho) I + rho J within clusters
  m <- rs$csize[rs$cl]; aa <- 1 - rho; bb <- aa + m * rho
  M <- rowsum(A, rs$cl, reorder = TRUE)[rs$cl, , drop = FALSE] / m
  (A - M) / sqrt(aa) + M / sqrt(bb)
}

rs_logdet <- function(rs, r) {         # log |S R S|
  out <- 0
  s <- rs_sd(rs, r); if (!is.null(s)) out <- out + 2 * sum(log(s))
  if (rs$ncor) {
    if (rs_is_block(rs)) {
      a <- rs_block_args(rs, r)
      w <- rs_block_whiten(matrix(0, length(rs$cl), 1), rs$ord, rs$cstart, a$kind, if (is.null(rs$vis)) integer(length(rs$cl)) else as.integer(rs$vis),
                           a$Rfull, a$acf, a$coords, a$sptype, a$range, a$nugget, TRUE)
      return(out + w$logdet)
    }
    rho <- r[1]
    if (rs$type %in% c("ar1", "car1")) { a <- rho^rs$dt; a <- a[!is.na(a)]; out <- out + sum(log(1 - a^2)) }
    else { m <- rs$csize; out <- out + sum((m - 1) * log(1 - rho) + log(1 - rho + m * rho)) }
  }
  out
}

rs_apply <- function(rs, ptr, r) {
  B <- cbind(rs$base$X, rs$base$y, do.call(cbind, lapply(rs$base$Xt, as.matrix)))
  W <- rs_whiten(rs, r, B)
  if (is.null(W)) return(invisible(FALSE))
  p <- ncol(rs$base$X); Xw <- W[, seq_len(p), drop = FALSE]; yw <- W[, p + 1L]
  ks <- vapply(rs$base$Xt, function(x) ncol(as.matrix(x)), 0L); off <- p + 1L + c(0L, cumsum(ks))
  Xtw <- lapply(seq_along(ks), function(t) W[, off[t] + seq_len(ks[t]), drop = FALSE])
  engine_set_data(ptr, Xw, yw, Xtw)
  invisible(TRUE)
}

# the correlation matrix (by visit) of an unstructured / Toeplitz / AR(1) / CS residual structure at parameters r
rs_cor_matrix <- function(rs, r) {
  if (rs$type == "symm") { M <- tcrossprod(cpc_chol(r[seq_len(rs$ncor)], rs$Tn)) }
  else if (rs$type == "toep") { a <- c(1, pacf2acf(tanh(r[seq_len(rs$ncor)]))); M <- matrix(a[abs(outer(seq_len(rs$Tn), seq_len(rs$Tn), "-")) + 1], rs$Tn) }
  else if (rs$type %in% c("ar1", "cs") && !is.null(rs$vlevels)) { k <- length(rs$vlevels)
    M <- if (rs$type == "ar1") r[1]^abs(outer(seq_len(k), seq_len(k), "-")) else { X <- matrix(r[1], k, k); diag(X) <- 1; X } }
  else return(NULL)
  dimnames(M) <- list(rs$vlevels, rs$vlevels); M
}

# ---- fast path for repeated-measures models without random effects: covariance by visit, exact gradient ----
visit_fast_ok <- function(rs) {
  if (isTRUE(rs$weighted) || is.null(rs$vis) || is.null(rs$Tn) || !rs$type %in% c("symm", "toep", "ar1", "cs")) return(FALSE)
  if (length(rs$vlist) > 1) return(FALSE)
  if (length(rs$vlist) == 1) { cp <- rs$vlist[[1]]
    if (cp$type != "ident" || any(tapply(cp$vg, rs$vis, function(x) length(unique(x))) != 1)) return(FALSE) }
  TRUE
}
visit_sigma <- function(rs, th, vmap = NULL) {
  r <- th[-1]; R <- rs_cor_matrix(rs, r)
  sv <- rep(1, rs$Tn)
  if (length(rs$vlist)) { cp <- rs$vlist[[1]]; rv <- r[-seq_len(rs$ncor)]
    if (is.null(vmap)) vmap <- tapply(cp$vg, rs$vis, `[`, 1)
    sv <- exp(c(0, rv[cp$pos]))[vmap] }
  exp(2 * th[1]) * outer(sv, sv) * unname(R)
}
visit_fast_fit <- function(rs, reml) {
  X <- as.matrix(rs$base$X); y <- as.numeric(rs$base$y)
  res <- y - drop(X %*% stats::.lm.fit(X, y)$coefficients)
  th0 <- c(log(stats::sd(res)), rs$start)
  lo <- c(-Inf, rs$lower); up <- c(Inf, rs$upper)
  vmap <- if (length(rs$vlist)) as.integer(tapply(rs$vlist[[1]]$vg, rs$vis, `[`, 1)) else NULL
  memo <- new.env()
  ev <- function(th) {
    if (!is.null(memo$th) && identical(memo$th, th)) return(memo$v)
    S <- visit_sigma(rs, th, vmap)
    v <- visit_gls(S, X, y, rs$vis, rs$ord, rs$cstart, reml, TRUE)
    memo$th <- th; memo$v <- v; v
  }
  f <- function(th) { v <- ev(th); if (is.finite(v$deviance)) v$deviance else 1e100 }
  g <- function(th) {
    v <- ev(th); if (!is.finite(v$deviance)) return(rep(0, length(th)))
    vapply(seq_along(th), function(k) { h <- 1e-6 * max(1, abs(th[k])); a <- b <- th; a[k] <- min(th[k] + h, up[k]); b[k] <- max(th[k] - h, lo[k])
      sum(v$gradient * (visit_sigma(rs, a, vmap) - visit_sigma(rs, b, vmap))) / (a[k] - b[k]) }, 0)
  }
  o <- stats::nlminb(th0, f, g, lower = lo, upper = up, control = list(rel.tol = 1e-12, x.tol = 1e-10, eval.max = 1000, iter.max = 500))
  # with tolerances this strict nlminb often ends with "singular" or "false convergence" at the optimum itself (the
  # deviance cannot be lowered in its last digits); only running out of iterations or evaluations is a failure
  conv <- if (o$convergence == 0 || !grepl("limit", o$message)) 0L else 1L
  list(r = o$par[-1], log_sigma = o$par[1], convergence = conv, message = o$message, evaluations = o$evaluations)
}
