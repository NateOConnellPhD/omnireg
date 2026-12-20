# ---------------------------------------------------------------------------------------------
# Families. Engine codes: 0 gaussian (identity, profiled REML/ML), 1 binomial, 2 poisson, 3 NB2,
# 4 Gamma (log), 5 beta, 6 ordinal cumulative. Codes 20 and above are written once in C++ as a
# log-likelihood evaluated on truncated Taylor jets: 20 NB1, 21 generalized Poisson, 22 beta-binomial,
# 23 Student t, 24 lognormal, 25 gaussian (other links), 26 Gamma (other links), 27 Poisson (other
# links), 28 binomial (log link), 29-32 zero-truncated Poisson / NB2 / NB1 / generalized Poisson,
# 33 COM-Poisson, 34 zero-truncated COM-Poisson, 35 Tweedie, 36 skew-normal, 37 ordered beta,
# 38 NB12, 39 Bell. Continuation-ratio models are fitted as binomial models on the expanded data.
# ---------------------------------------------------------------------------------------------

new_family <- function(family, link) structure(list(family = family, link = link), class = c("reg_family", "family"))

#' Count, continuous and bounded families beyond those in stats
#'
#' Constructors for the families that `reg()` fits in addition to `gaussian()`, `binomial()`,
#' `poisson()` and `Gamma()` from stats (which also take the links listed below). Each has a
#' dispersion parameter modelled by `dispformula` (log scale) unless noted, and some have a further
#' family parameter estimated with it. A truncated family combined with `ziformula` is a hurdle model;
#' so is `Gamma()` or `lognormal()` with `ziformula` (zeros from the hurdle, positives from the family).
#'
#' * `nbinom2()`: negative binomial, Var = mu + mu^2 / k (dispersion k). `nbinom2(theta = k)` holds k at the given
#'   value instead of estimating it (penalized negative binomial fits need it fixed).
#' * `nbinom1()`: negative binomial, Var = mu (1 + phi).
#' * `nbinom12()`: Var = mu (1 + phi + mu / psi); psi is the family parameter.
#' * `genpois()`: generalized Poisson (Consul), Var = mu phi; phi < 1 is underdispersion.
#' * `compois()`: Conway-Maxwell-Poisson in the mean parameterization of Huang (2017), nu = 1 / phi.
#' * `bell()`: Bell distribution, Var = mu (1 + W(mu)); no dispersion parameter.
#' * `truncated_poisson()`, `truncated_nbinom2()`, `truncated_nbinom1()`, `truncated_genpois()`,
#'   `truncated_compois()`: zero-truncated counts (hurdle models with `ziformula`).
#' * `betabinomial()`: Var = m mu (1 - mu) (phi + m) / (phi + 1), with `cbind(successes, failures)`.
#' * `beta_family()`: responses in (0, 1), Var = mu (1 - mu) / (1 + phi).
#' * `ordbeta()`: ordered beta (Kubinec 2022) for responses in \[0, 1\] with exact 0s and 1s; the two
#'   cutpoints are the family parameters.
#' * `t_family()`: Student t with location mu, scale sigma and degrees of freedom (family parameter).
#' * `lognormal()`: lognormal with mean mu and standard deviation sigma on the data scale.
#' * `skewnormal()`: skew-normal with mean mu, standard deviation sigma and shape (family parameter).
#' * `tweedie()`: Tweedie with Var = phi mu^power, 1 < power < 2 (family parameter); exact zeros allowed.
#'
#' Links: counts take "log" (default), "identity" or "sqrt"; `betabinomial()` "logit", "probit" or
#' "cloglog"; `t_family()` and `skewnormal()` "identity", "log" or "inverse"; `lognormal()` "log",
#' "identity" or "inverse"; `gaussian()` also "log" and "inverse"; `Gamma()` "log", "inverse" and
#' "identity"; `poisson()` "log", "identity" and "sqrt"; `binomial()` "logit", "probit", "cloglog" and "log".
#' @param link link function name
#' @param theta `nbinom2()` only: a fixed dispersion k (a positive number); `NULL` (default) estimates it
#' @name reg_families
NULL
#' @rdname reg_families
#' @export
nbinom2 <- function(link = "log", theta = NULL) {
  if (is.null(theta)) return(new_family("nbinom2", link))
  if (!is.numeric(theta) || length(theta) != 1 || !is.finite(theta) || theta <= 0) stop("nbinom2(): theta must be one positive number")
  nb2_fixed_family(theta, link)
}

# NB2 with its size held at theta, as a complete family object (link functions, variance, unit deviance, AIC) for the
# code that works with a family's R functions (penalized fits). Var = mu + mu^2 / theta; the unit deviance is
# 2 [y log(y / mu) - (y + theta) log((y + theta) / (mu + theta))] (the y log y term is 0 at y = 0).
nb2_fixed_family <- function(theta, link = "log") {
  lk <- stats::make.link(link)
  dev <- function(y, mu, wt) 2 * wt * (ifelse(y > 0, y * log(y / mu), 0) - (y + theta) * log((y + theta) / (mu + theta)))
  ll <- function(y, mu) lgamma(theta + y) - lgamma(theta) - lgamma(y + 1) + theta * log(theta / (theta + mu)) + ifelse(y > 0, y * log(mu / (theta + mu)), 0)
  structure(list(family = "nbinom2", link = link, theta = theta, linkfun = lk$linkfun, linkinv = lk$linkinv,
                 mu.eta = lk$mu.eta, valideta = lk$valideta, variance = function(mu) mu + mu^2 / theta,
                 validmu = function(mu) all(is.finite(mu)) && all(mu > 0), dev.resids = dev,
                 aic = function(y, n, mu, wt, dev) -2 * sum(wt * ll(y, mu)) + 2,
                 initialize = expression({
                   if (any(y < 0)) stop("negative values are not allowed for the negative binomial family")
                   n <- rep(1, nobs); mustart <- y + (y == 0) / 6
                 })),
            class = c("reg_family", "family"))
}
#' @rdname reg_families
#' @export
nbinom1 <- function(link = "log") new_family("nbinom1", link)
#' @rdname reg_families
#' @export
nbinom12 <- function(link = "log") new_family("nbinom12", link)
#' @rdname reg_families
#' @export
genpois <- function(link = "log") new_family("genpois", link)
#' @rdname reg_families
#' @export
compois <- function(link = "log") new_family("compois", link)
#' @rdname reg_families
#' @export
bell <- function(link = "log") new_family("bell", link)
#' @rdname reg_families
#' @export
truncated_poisson <- function(link = "log") new_family("truncated_poisson", link)
#' @rdname reg_families
#' @export
truncated_nbinom2 <- function(link = "log") new_family("truncated_nbinom2", link)
#' @rdname reg_families
#' @export
truncated_nbinom1 <- function(link = "log") new_family("truncated_nbinom1", link)
#' @rdname reg_families
#' @export
truncated_genpois <- function(link = "log") new_family("truncated_genpois", link)
#' @rdname reg_families
#' @export
truncated_compois <- function(link = "log") new_family("truncated_compois", link)
#' @rdname reg_families
#' @export
betabinomial <- function(link = "logit") new_family("betabinomial", link)
#' @rdname reg_families
#' @export
beta_family <- function(link = "logit") new_family("beta", link)
#' @rdname reg_families
#' @export
ordbeta <- function(link = "logit") new_family("ordbeta", link)
#' @rdname reg_families
#' @export
t_family <- function(link = "identity") new_family("t", link)
#' @rdname reg_families
#' @export
lognormal <- function(link = "log") new_family("lognormal", link)
#' @rdname reg_families
#' @export
skewnormal <- function(link = "identity") new_family("skewnormal", link)
#' @rdname reg_families
#' @export
tweedie <- function(link = "log") new_family("tweedie", link)
#' Ordinal regression, cumulative link: P(Y <= j) = F(alpha_j - eta)
#'
#' With `nominal = ~ x` the thresholds depend on x (partial proportional odds: alpha_j + x'gamma_j), and
#' with `scale = ~ z` the latent scale is exp(z'zeta): P(Y <= j) = F((alpha_j + x'gamma_j - eta) / exp(z'zeta)),
#' as ordinal::clm. Nominal and scale effects are for models without random effects.
#' @param link "logit" (proportional odds), "probit" or "cloglog"
#' @param nominal,scale one-sided formulas of the nominal (threshold) and scale effects
#' @export
cumulative <- function(link = "logit", nominal = NULL, scale = NULL) {
  f <- new_family("cumulative", link); f$nominal <- nominal; f$scale <- scale; f
}
#' Ordinal regression, continuation ratio (sequential) link: P(Y = j | Y >= j) = F(alpha_j - eta)
#' @param link "logit", "probit" or "cloglog"
#' @export
cratio <- function(link = "logit") new_family("cratio", link)

# engine link codes of the jet families
jet_link <- function(link, allowed, fam) {
  if (!(link %in% allowed)) stop(sprintf("%s: link must be one of %s", fam, paste(allowed, collapse = ", ")))
  match(link, c("identity", "log", "logit", "probit", "cloglog", "inverse", "sqrt")) - 1L
}

# family parameters: names, natural-scale transforms (with derivative) and default starting values
fam_params <- list(
  t = list(names = "df", tr = function(x) exp(x), dtr = function(x) exp(x)),
  tweedie = list(names = "power", tr = function(x) 1 + stats::plogis(x), dtr = function(x) stats::dlogis(x)),
  skewnormal = list(names = "shape", tr = function(x) x, dtr = function(x) rep(1, length(x))),
  ordbeta = list(names = c("lower cutpoint", "upper cutpoint"), tr = function(x) stats::plogis(x), dtr = function(x) stats::dlogis(x)),
  nbinom12 = list(names = "psi", tr = function(x) exp(x), dtr = function(x) exp(x)))

family_info <- function(family) {
  if (is.character(family)) {
    family <- switch(family, nbinom2 = , negbin = , negative.binomial = nbinom2(), beta = beta_family(),
                     ordinal = , cumulative = , clm = cumulative(), cratio = , sratio = cratio(),
                     get(family, mode = "function", envir = parent.frame())())
  }
  if (is.function(family)) family <- family()
  fam <- family$family; link <- family$link
  if (grepl("^Negative Binomial", fam)) fam <- "nbinom2"
  if (fam %in% c("nbinom2", "nbinom")) fam <- "nbinom2"
  if (fam == "beta_family") fam <- "beta"
  if (fam == "student") fam <- "t"
  lk3 <- function(l) { i <- match(l, c("logit", "probit", "cloglog")); if (is.na(i)) stop("link must be logit, probit or cloglog"); i - 1L }
  cnt <- c("log", "identity", "sqrt")
  J <- function(code, allowed, disp = TRUE, nsp = 0L, ...) c(list(code = as.integer(code), linkcode = jet_link(link, allowed, fam),
                                                                  nx = as.integer(disp), nsp = as.integer(nsp)), list(...))
  out <- switch(fam,
    gaussian = if (link == "identity") list(code = 0L, linkcode = 0L, nx = 0L) else J(25, c("log", "inverse")),
    binomial = if (link == "log") J(28, "log", disp = FALSE) else list(code = 1L, linkcode = lk3(link), nx = 0L),
    poisson = if (link == "log") list(code = 2L, linkcode = 0L, nx = 0L) else J(27, cnt, disp = FALSE),
    nbinom2 = { if (link != "log") stop("nbinom2: log link only"); list(code = 3L, linkcode = 0L, nx = 1L) },
    Gamma = if (link == "log") list(code = 4L, linkcode = 0L, nx = 1L) else J(26, c("inverse", "identity")),
    beta = { if (link != "logit") stop("beta: logit link only"); list(code = 5L, linkcode = 0L, nx = 1L) },
    cumulative = list(code = 6L, linkcode = lk3(link), nx = NA_integer_),
    cratio = list(code = 1L, linkcode = lk3(link), nx = 0L),
    nbinom1 = J(20, cnt), genpois = J(21, cnt), betabinomial = J(22, c("logit", "probit", "cloglog")),
    t = J(23, c("identity", "log", "inverse"), nsp = 1), lognormal = J(24, c("log", "identity", "inverse")),
    truncated_poisson = J(29, "log", disp = FALSE), truncated_nbinom2 = J(30, "log"), truncated_nbinom1 = J(31, "log"),
    truncated_genpois = J(32, "log"), compois = J(33, cnt), truncated_compois = J(34, "log"),
    tweedie = J(35, cnt, nsp = 1), skewnormal = J(36, c("identity", "log", "inverse"), nsp = 1),
    ordbeta = J(37, "logit", nsp = 2), nbinom12 = J(38, cnt, nsp = 1), bell = J(39, cnt, disp = FALSE),
    aft_weibull = J(42, "identity"), aft_lognormal = J(43, "identity"), aft_loglogistic = J(44, "identity"),
    aft_gaussian = J(45, "identity"), aft_logistic = J(46, "identity"), aft_exponential = J(47, "identity", disp = FALSE),
    tobit = J(45, "identity"),
    stop("unsupported family: ", fam))
  if (is.null(out$nsp)) out$nsp <- 0L
  out$family <- fam; out$link <- link
  out$ordinal <- fam %in% c("cumulative", "cratio")
  out$aft <- out$code %in% 42:47
  if (out$aft) { out$aft_log <- out$code %in% c(42L, 43L, 44L, 47L)
    out$tobit <- if (fam == "tobit") c(left = family$left, right = family$right) else NULL }
  out$jet <- out$code >= 20L
  out$truncated <- out$code %in% c(29L, 30L, 31L, 32L, 34L)
  out$count <- fam %in% c("poisson", "nbinom2", "nbinom1", "nbinom12", "genpois", "compois", "bell") || out$truncated
  out$trials <- fam %in% c("binomial", "betabinomial")
  # zero part: "zi" (zero-inflation), "hurdle" (zeros only from the zero model) or none
  out$zero <- if (out$truncated || fam %in% c("Gamma", "lognormal")) "hurdle" else if (out$count || fam == "betabinomial") "zi" else "none"
  out$params <- fam_params[[fam]]
  lo <- if (link == "sqrt") list(linkfun = sqrt, linkinv = function(eta) eta^2, mu.eta = function(eta) 2 * eta) else stats::make.link(link)
  out$linkfun <- lo$linkfun; out$linkinv <- lo$linkinv; out$mu.eta <- lo$mu.eta
  out$disp_name <- switch(fam, nbinom2 = , truncated_nbinom2 = "k (NB2 size)", Gamma = "shape", beta = , betabinomial = , ordbeta = "phi (precision)",
                          nbinom1 = , truncated_nbinom1 = , nbinom12 = "phi (NB1 dispersion)", genpois = , truncated_genpois = "phi (dispersion)",
                          compois = , truncated_compois = "phi (1/nu)", tweedie = "phi (dispersion)",
                          t = "sigma (scale)", lognormal = , skewnormal = , gaussian = "sigma (SD)",
                          aft_weibull = , aft_lognormal = , aft_loglogistic = , aft_gaussian = , aft_logistic = , tobit = "sigma (scale)", NULL)
  out
}

# Moments of the response given eta: list(mean, var, p0) of the observed-data distribution, with
# zero-inflation, truncation or a hurdle (pz = zero-model probability). For families 1-5 and 20+.
resp_moments <- function(fam, eta, ld = NULL, sp = NULL, m = NULL, pz = NULL) {
  n <- length(eta); rep_n <- function(x, v = 0) if (is.null(x)) rep(v, n) else rep_len(x, n)
  s1 <- if (length(sp) >= 1) rep_n(sp[1]) else rep_n(NULL); s2 <- if (length(sp) >= 2) rep_n(sp[2]) else rep_n(NULL)
  lk <- if (fam$jet) fam$linkcode else switch(fam$code, `1` = c(2L, 3L, 4L)[fam$linkcode + 1], 1L, 1L, 1L, 2L)
  mo <- family_moments(fam$code, lk, as.numeric(eta), rep_n(ld), s1, s2, rep_n(m, 1))
  mu <- mo[, 1]; v <- mo[, 2]; p0 <- mo[, 3]
  if (fam$truncated || (fam$zero == "hurdle" && !is.null(pz))) {      # positive part: truncated at zero
    mt <- mu / (1 - p0); vt <- (v + mu^2) / (1 - p0) - mt^2; mu <- mt; v <- vt; p0 <- 0
  }
  if (!is.null(pz)) {
    if (fam$zero == "hurdle") { m2 <- (1 - pz) * (v + mu^2); mu <- (1 - pz) * mu; v <- m2 - mu^2; p0 <- pz }
    else { v <- (1 - pz) * v + pz * (1 - pz) * mu^2; p0 <- pz + (1 - pz) * p0; mu <- (1 - pz) * mu }
  }
  list(mean = mu, var = v, p0 = p0)
}
# continuation-ratio data expansion: record j of an observation with category y (j = 1..min(y, K-1))
# has response 1{y == j} and linear predictor alpha_j - eta
cratio_expand <- function(yc, K) {
  reps <- pmin(yc, K - 1L)
  id <- rep(seq_along(yc), reps)
  j <- sequence(reps)
  list(id = id, j = j, z = as.numeric(yc[id] == j))
}

ordinal_response <- function(yr) {
  if (is.factor(yr)) { lv <- levels(yr); y <- as.integer(yr) }
  else { u <- sort(unique(yr)); lv <- as.character(u); y <- match(yr, u) }
  if (length(lv) < 2) stop("ordinal response needs at least two categories")
  list(y = y, levels = lv, K = length(lv))
}

# per-observation dispersion (on the family's natural scale) and zero-model probability
disp_vec <- function(fit, Xd = NULL) {
  if (is.null(fit$disp_coef)) return(NULL)
  if (is.null(Xd)) return(unname(exp(if (!is.null(fit$ld_obs)) fit$ld_obs else drop(fit$eng$Xd %*% fit$disp_coef))))
  unname(exp(drop(Xd %*% fit$disp_coef)))
}
zi_vec <- function(fit, Xz = fit$eng$Xz) if (is.null(fit$zi)) NULL else unname(stats::plogis(drop(Xz %*% fit$zi)))

# auxiliary design (zero-inflation or dispersion) for new data
aux_new <- function(fit, part, nd) {
  a <- fit$aux[[part]]
  if (is.null(a)) return(if (part == "disp" && !is.null(fit$disp_coef)) matrix(1, nrow(nd), 1) else NULL)
  m <- stats::model.frame(a$terms, nd, xlev = a$xlev, na.action = stats::na.pass)
  X <- stats::model.matrix(a$terms, m)
  for (s in a$smooths) if (isTRUE(s$first) && s$nfix) {          # null-space columns of the part's smooths
    xf <- smooth_rep_design(s, nd)[, -s$rind, drop = FALSE]; colnames(xf) <- s$fixnames; X <- cbind(X, xf) }
  X
}

#' Accelerated failure time and censored regression families
#'
#' `aft(dist)` fits parametric survival models to a `Surv()` response, as survreg: right-censored
#' `Surv(time, status)`, left-censored `Surv(time, status, type = "left")` and interval-censored
#' `Surv(lower, upper, type = "interval2")` data. The linear predictor is the location of log time
#' (Weibull, exponential, lognormal, log-logistic) or of the response itself ("gaussian", "logistic"),
#' and the scale is a dispersion parameter, so `dispformula` models it. Random effects work as in any
#' other family. `tobit(left, right)` is censored normal regression of a numeric response censored at
#' known bounds.
#'
#' Left truncation (delayed entry): `Surv(start, stop, event)` counting-process data, or `entry = ~ e` with any
#' censoring type; each subject's likelihood is then conditional on survival to its entry time (as flexsurv).
#' @param dist "weibull", "exponential", "lognormal", "loglogistic", "gaussian" or "logistic"
#' @param entry one-sided formula giving each subject's entry (left truncation) time
#' @param left,right censoring bounds of the response (values at or beyond them are censored)
#' @export
aft <- function(dist = c("weibull", "exponential", "lognormal", "loglogistic", "gaussian", "logistic"), entry = NULL) {
  dist <- match.arg(dist)
  structure(list(family = paste0("aft_", dist), link = "identity", dist = dist, entry = entry), class = "family")
}
#' @rdname aft
#' @export
tobit <- function(left = 0, right = Inf) {
  if (!(left < right)) stop("tobit: left must be below right")
  structure(list(family = "tobit", link = "identity", left = left, right = right), class = "family")
}

# lower and upper ends and censoring codes (0 exact, 1 right, 2 left, 3 interval) of an AFT response
aft_response <- function(yr, fam) {
  if (!is.null(fam$tobit)) {
    y <- as.numeric(yr); lo <- fam$tobit[["left"]]; hi <- fam$tobit[["right"]]
    cens <- ifelse(y <= lo, 2L, ifelse(y >= hi, 1L, 0L))
    return(list(y = pmin(pmax(y, lo), hi), up = rep(Inf, length(y)), cens = cens))
  }
  if (!inherits(yr, "Surv")) { y <- as.numeric(yr); return(list(y = y, up = rep(Inf, length(y)), cens = rep(0L, length(y)))) }
  ty <- attr(yr, "type")
  if (ty == "right") { st <- yr[, "status"]; return(list(y = as.numeric(yr[, "time"]), up = rep(Inf, nrow(yr)), cens = ifelse(st == 1, 0L, 1L))) }
  if (ty == "counting") { st <- yr[, "status"]
    return(list(y = as.numeric(yr[, "stop"]), up = rep(Inf, nrow(yr)), cens = ifelse(st == 1, 0L, 1L), entry = as.numeric(yr[, "start"]))) }
  if (ty == "left") { st <- yr[, "status"]; return(list(y = as.numeric(yr[, "time"]), up = rep(Inf, nrow(yr)), cens = ifelse(st == 1, 0L, 2L))) }
  if (ty == "interval") {
    st <- yr[, "status"]; t1 <- as.numeric(yr[, "time1"]); t2 <- as.numeric(yr[, "time2"])
    cens <- c(1L, 0L, 2L, 3L)[st + 1]
    up <- ifelse(cens == 3L, t2, Inf)
    if (any(cens == 3L & !(up > t1))) stop("interval-censored rows need upper > lower")
    return(list(y = t1, up = up, cens = cens))
  }
  stop("aft(): Surv() data of type right, counting, left or interval; got '", ty, "'")
}
