# ---------------------------------------------------------------------------------------------
# Causal mediation by the mediation formula: natural direct and indirect effects from a mediator model and an
# outcome model (exposure-mediator interaction allowed), controlled direct effects, delta-method, quasi-Bayesian or
# bootstrap intervals, and difference or ratio scales.
# ---------------------------------------------------------------------------------------------

gh_normal <- function(K) {          # Gauss-Hermite nodes and weights for E f(Z), Z ~ N(0, 1)
  i <- seq_len(K - 1); J <- matrix(0, K, K); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE); list(z = e$values, w = e$vectors[1, ]^2)
}
med_link <- function(link) {
  k <- match(link, c("identity", "logit", "probit", "cloglog", "log", "inverse")) - 1L
  if (is.na(k)) stop("reg_mediate(): outcome link '", link, "' is not supported (identity, logit, probit, cloglog, log, inverse)")
  k
}
set_col <- function(x, v, n) {
  if (is.factor(x)) factor(rep(as.character(v), n), levels = levels(x))
  else if (is.character(x)) rep(as.character(v), n) else if (is.logical(x)) rep(as.logical(v), n) else rep(as.numeric(v), n)
}

#' Causal mediation analysis
#'
#' Natural direct and indirect effects of a treatment through one mediator, from a fitted mediator model and a fitted
#' outcome model (the outcome model includes the mediator and the treatment, and may include their interaction and
#' interactions with covariates). Effects are differences (or ratios) of mean potential outcomes averaged over the
#' rows of the data (or set at covariate values with `at`), by the mediation formula: Gaussian mediators are
#' integrated by Gauss-Hermite quadrature, binary mediators exactly, Poisson and negative binomial mediators by
#' summing their probabilities, so no Monte Carlo error enters the estimates. With linear mediator and outcome models
#' the estimates are VanderWeele's closed forms and, without interaction, the delta-method SE of the indirect effect is
#' Sobel's.
#'
#' Effects returned (mediation package names in brackets): indirect effect under treatment (total NIE, ACME treated),
#' indirect effect under control (pure NIE, ACME control), direct effect under control (pure NDE, ADE control),
#' direct effect under treatment (total NDE, ADE treated), total effect, proportion mediated (total NIE / TE; on the
#' ratio scale VanderWeele's RR_NDE (RR_NIE - 1) / (RR_TE - 1)), and controlled direct effects at `m_cde`.
#'
#' Supported models: mediator lm, LMM (with an identity-link outcome), binary glm (any link), Poisson or nbinom2;
#' outcome lm, glm (identity, logit, probit, cloglog, log or inverse link), or LMM. The identification assumptions
#' (no unmeasured treatment-outcome, mediator-outcome or treatment-mediator confounding, and no mediator-outcome
#' confounder affected by treatment) are not testable; `reg_evalue()` and sensitivity analysis address them.
#' @param mediator fitted mediator model (`reg()`), response = the mediator
#' @param outcome fitted outcome model (`reg()`) containing the mediator and the treatment
#' @param treatment name of the treatment variable
#' @param a,a_star treatment and reference values (defaults: 1 and 0, or the second and first factor levels)
#' @param m_cde mediator values for controlled direct effects
#' @param at named list of covariate values to condition on (default: average over the data)
#' @param scale "difference", "ratio" (risk or rate ratio) or "odds ratio" (binary outcomes)
#' @param ci "delta", "sims" (quasi-Bayesian, as `mediation::mediate()`) or "boot" (nonparametric bootstrap refits)
#' @param sims,B number of parameter draws or bootstrap samples
#' @param level confidence level
#' @param weights optional weights for averaging over the rows (e.g. survey weights)
#' @param nodes Gauss-Hermite nodes for Gaussian mediators with a nonlinear outcome link; "auto" takes the fewest
#'   that agree with a rule of twice as many to 1e-10 on the rows where the mediator matters most
#' @param seed random seed for `sims` and `boot`
#' @param population include the sampling variability of the covariate distribution the effects average over (as the
#'   bootstrap does); FALSE gives intervals conditional on the observed covariates (as `mediation::mediate()`)
#' @export
reg_mediate <- function(mediator, outcome, treatment, a = NULL, a_star = NULL, m_cde = NULL, at = NULL,
                        scale = c("difference", "ratio", "odds ratio"), ci = c("delta", "sims", "boot"), sims = 1000, B = 1000,
                        level = 0.95, weights = NULL, nodes = "auto", seed = NULL, population = TRUE) {
  scale <- match.arg(scale); ci <- match.arg(ci)
  fm <- mediator; fy <- outcome
  med <- all.vars(fm$formula[[2]])
  if (length(med) != 1 || !identical(deparse(fm$formula[[2]]), med)) stop("reg_mediate(): the mediator model's response must be a plain variable")
  if (!med %in% all.vars(fy$formula[[3]])) stop("reg_mediate(): the outcome model does not contain the mediator '", med, "'")
  if (!treatment %in% all.vars(fy$formula[[3]])) stop("reg_mediate(): the outcome model does not contain the treatment '", treatment, "'")
  for (f in list(fm, fy)) if (!f$type %in% c("lm", "glm", "lmm", "gls") || !is.null(f$zi) || !is.null(f$smooths) && length(f$smooths))
    stop("reg_mediate(): mediator and outcome models are lm, glm, gls or LMM fits without zero inflation or smooths")
  # rows in both fits
  rows <- intersect(fm$frame$rows, fy$frame$rows)
  nd <- fy$frame$data_orig[rows, , drop = FALSE]
  if (length(rows) != fm$nobs || length(rows) != fy$nobs)
    warning("reg_mediate(): the two models were fitted to different rows; effects average over the ", length(rows), " rows in both")
  if (!is.null(at)) for (v in names(at)) nd[[v]] <- set_col(nd[[v]], at[[v]], nrow(nd))
  n <- nrow(nd); w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)[rows]
  tv <- nd[[treatment]]
  if (is.factor(tv) || is.character(tv) || is.logical(tv)) {
    lv <- if (is.logical(tv)) c(FALSE, TRUE) else if (is.factor(tv)) levels(tv) else sort(unique(tv))
    if (is.null(a)) a <- lv[2]; if (is.null(a_star)) a_star <- lv[1]
  } else {
    if (is.null(a) || is.null(a_star)) {
      if (all(tv %in% c(0, 1))) { if (is.null(a)) a <- 1; if (is.null(a_star)) a_star <- 0 }
      else stop("reg_mediate(): give a and a_star for a continuous treatment")
    }
  }
  # mediator distribution
  ffam <- fm$family$family
  mtype <- switch(ffam, gaussian = 0L, binomial = 1L, poisson = 2L, nbinom2 = 3L,
                  stop("reg_mediate(): mediator families are gaussian, binomial (binary), poisson and nbinom2"))
  if (mtype == 0L && fm$family$link != "identity") stop("reg_mediate(): Gaussian mediators with the identity link")
  if (mtype == 1L && !is.null(fm$trials) && any(fm$trials != 1)) stop("reg_mediate(): binomial mediators must be binary")
  link <- med_link(fy$family$link)
  ylin <- fy$family$family %in% c("gaussian", "binomial", "poisson", "nbinom2", "Gamma", "beta", "quasibinomial", "quasipoisson") || link == 0L
  if (!ylin) stop("reg_mediate(): outcome family '", fy$family$family, "' is not supported")
  if (fy$family$family == "gaussian" && link != 0L) stop("reg_mediate(): Gaussian outcomes with the identity link")
  if (fy$type == "lmm" && link != 0L) stop("reg_mediate(): outcome models with random effects need the identity link")
  if (fm$type %in% c("lmm", "gls") && link != 0L) stop("reg_mediate(): mediator models with random effects or residual structures need an identity-link outcome")
  mcol <- nd[[med]]; mfac <- is.factor(mcol) || is.character(mcol) || is.logical(mcol)
  mvals <- if (mfac) { lvm <- if (is.logical(mcol)) c(FALSE, TRUE) else if (is.factor(mcol)) levels(mcol) else sort(unique(mcol)); lvm[1:2] } else c(0, 1)
  if (mfac && mtype != 1L) stop("reg_mediate(): a factor mediator must be binary with a binomial mediator model")
  # designs
  sd_m <- if (mtype == 0L) fm$sigma else 1; size <- if (mtype == 3L) exp(fm$disp_coef[[1]]) else 1
  if (mtype == 3L && length(fm$disp_coef) != 1) stop("reg_mediate(): nbinom2 mediators with a constant dispersion")
  Xm <- list(); offm <- list(); Xy0 <- list(); Xy1 <- list(); offy <- list()
  tlab <- c(a = "a", a_star = "a_star"); tval <- list(a = a, a_star = a_star)
  for (k in names(tval)) {
    d1 <- nd; d1[[treatment]] <- set_col(tv, tval[[k]], n)
    dm <- fixed_design(fm, d1); Xm[[k]] <- dm$X; offm[[k]] <- dm$offset
    d0 <- d1; d0[[med]] <- set_col(mcol, mvals[1], n); dd0 <- fixed_design(fy, d0)
    d1m <- d1; d1m[[med]] <- set_col(mcol, mvals[2], n); dd1 <- fixed_design(fy, d1m)
    Xy0[[k]] <- dd0$X; Xy1[[k]] <- dd1$X; offy[[k]] <- dd0$offset
    if (!mfac) {      # the outcome's linear predictor must be linear in the mediator
      d2 <- d1; d2[[med]] <- set_col(mcol, 2.5, n); X2 <- fixed_design(fy, d2)$X
      dev <- max(abs(X2 - dd0$X - 2.5 * (dd1$X - dd0$X)))
      if (dev > 1e-8 * (1 + max(abs(X2)))) stop("reg_mediate(): the outcome model must be linear in the mediator (interactions with the treatment and covariates are fine)")
    }
  }
  by <- fy$beta; th <- fm$beta
  if (mtype %in% 2:3 && link != 0L) { mx <- max(fm$family$linkinv(c(Xm$a %*% th, Xm$a_star %*% th))); if (mx > 600) stop("reg_mediate(): count mediator means above 600") }
  nth <- omni_threads()
  gh <- list(z = 0, w = 1)
  if (mtype == 0L && link != 0L) {
    if (identical(nodes, "auto")) {   # fewest nodes whose rule agrees with twice as many to 1e-10 on the most spread rows
      Bs <- unlist(lapply(c("a", "a_star"), function(t) abs(drop((Xy1[[t]] - Xy0[[t]]) %*% by))))
      ii <- unique(c(order(Bs, decreasing = TRUE)[1:min(50, length(Bs))], round(seq(1, length(Bs), length.out = min(50, length(Bs))))))
      ii <- ((ii - 1) %% n) + 1
      A0 <- drop(Xy0$a[ii, , drop = FALSE] %*% by) + offy$a[ii]; B0 <- drop((Xy1$a[ii, , drop = FALSE] - Xy0$a[ii, , drop = FALSE]) %*% by)
      A1 <- drop(Xy0$a_star[ii, , drop = FALSE] %*% by) + offy$a_star[ii]; B1 <- drop((Xy1$a_star[ii, , drop = FALSE] - Xy0$a_star[ii, , drop = FALSE]) %*% by)
      mu0 <- fm$family$linkinv(drop(Xm$a[ii, , drop = FALSE] %*% th)); AA <- c(A0, A1); BB <- c(B0 * 1.3, B1 * 1.3); MM <- c(mu0, mu0)
      K <- 12L
      repeat { g1 <- gh_normal(K); g2 <- gh_normal(2L * K)
        e1 <- med_core_cpp(AA, BB, MM, sd_m, 1, 0L, link, g1$z, g1$w, 1L)[, 1]; e2 <- med_core_cpp(AA, BB, MM, sd_m, 1, 0L, link, g2$z, g2$w, 1L)[, 1]
        if (max(abs(e1 - e2)) < 1e-10 || K >= 128L) break; K <- K + 8L }
      gh <- gh_normal(K)
    } else gh <- gh_normal(as.integer(nodes))
  }
  sw <- sum(w)
  # theta(t, t') = mean E[h(A(t) + B(t) M(t'))] and its gradient in (beta_y, theta_m, log scale of the mediator)
  py <- length(by); pm <- length(th); has_s <- (mtype == 0L && link != 0L) || (mtype == 3L && link != 0L)
  theta <- function(t, tp, by, th, sdm, size, grad = TRUE) {
    A <- drop(Xy0[[t]] %*% by) + offy[[t]]; Bv <- drop((Xy1[[t]] - Xy0[[t]]) %*% by)
    em <- drop(Xm[[tp]] %*% th) + offm[[tp]]; mu <- fm$family$linkinv(em)
    r <- med_core_cpp(A, Bv, mu, sdm, size, mtype, link, gh$z, gh$w, nth)
    est <- sum(w * r[, 1]) / sw
    if (!grad) return(est)
    gy <- (crossprod(Xy0[[t]], w * r[, 2]) + crossprod(Xy1[[t]] - Xy0[[t]], w * r[, 3])) / sw
    gm <- crossprod(Xm[[tp]], w * r[, 4] * fm$family$mu.eta(em)) / sw
    gs <- if (mtype == 0L) sum(w * r[, 5]) * sdm / sw else if (mtype == 3L) sum(w * r[, 5]) * size / sw else 0
    list(est = est, grad = c(gy, gm, if (has_s) gs), rows = r[, 1])
  }
  combos <- list(c("a", "a"), c("a", "a_star"), c("a_star", "a"), c("a_star", "a_star"))
  cn <- c("aa", "aas", "asa", "asas")
  th_all <- lapply(combos, function(cc) theta(cc[1], cc[2], by, th, sd_m, size))
  est <- stats::setNames(vapply(th_all, `[[`, 0, "est"), cn); G <- do.call(rbind, lapply(th_all, `[[`, "grad"))
  # controlled direct effects
  cde_est <- NULL; Gc <- NULL
  if (!is.null(m_cde)) {
    mv <- if (mfac) match(as.character(m_cde), as.character(mvals)) - 1 else as.numeric(m_cde)
    if (anyNA(mv)) stop("reg_mediate(): m_cde values must be mediator levels")
    cde1 <- function(t, m, by) { eta <- drop(Xy0[[t]] %*% by) + offy[[t]] + m * drop((Xy1[[t]] - Xy0[[t]]) %*% by)
      r <- med_core_cpp(eta, rep(0, n), rep(0, n), 0, 1, 1L, link, 0, 1, nth)
      list(est = sum(w * r[, 1]) / sw, grad = c(crossprod(Xy0[[t]] + m * (Xy1[[t]] - Xy0[[t]]), w * r[, 2]) / sw, rep(0, pm + has_s)), rows = r[, 1]) }
    cc <- lapply(mv, function(m) list(a = cde1("a", m, by), s = cde1("a_star", m, by)))
    cde_est <- lapply(cc, function(x) c(x$a$est, x$s$est)); Gc <- lapply(cc, function(x) rbind(x$a$grad, x$s$grad))
    Rc <- do.call(cbind, lapply(cc, function(x) cbind(x$a$rows, x$s$rows)))
  }
  # parameter covariance
  vs <- if (!has_s) NULL else if (mtype == 0L) 1 / (2 * (fm$nobs - pm)) else fm$vcov_disp[1, 1]
  V <- matrix(0, py + pm + has_s, py + pm + has_s)
  V[seq_len(py), seq_len(py)] <- fy$vcov[names(by), names(by)]; V[py + seq_len(pm), py + seq_len(pm)] <- fm$vcov[names(th), names(th)]
  if (has_s) V[py + pm + 1, py + pm + 1] <- vs
  # effects from the four mean potential outcomes
  eff_fun <- function(e, cde = NULL) {
    out <- switch(scale,
      difference = c(nie_t = e[["aa"]] - e[["aas"]], nie_c = e[["asa"]] - e[["asas"]], nde_c = e[["aas"]] - e[["asas"]],
                     nde_t = e[["aa"]] - e[["asa"]], te = e[["aa"]] - e[["asas"]]),
      ratio = log(c(nie_t = e[["aa"]] / e[["aas"]], nie_c = e[["asa"]] / e[["asas"]], nde_c = e[["aas"]] / e[["asas"]],
                    nde_t = e[["aa"]] / e[["asa"]], te = e[["aa"]] / e[["asas"]])),
      `odds ratio` = { o <- function(p) log(p / (1 - p)); c(nie_t = o(e[["aa"]]) - o(e[["aas"]]), nie_c = o(e[["asa"]]) - o(e[["asas"]]),
                     nde_c = o(e[["aas"]]) - o(e[["asas"]]), nde_t = o(e[["aa"]]) - o(e[["asa"]]), te = o(e[["aa"]]) - o(e[["asas"]])) })
    pmed <- if (scale == "difference") out[["nie_t"]] / out[["te"]] else { r <- exp(out); r[["nde_c"]] * (r[["nie_t"]] - 1) / (r[["te"]] - 1) }
    out <- c(out, pm = pmed)
    if (!is.null(cde)) for (j in seq_along(cde)) { v <- cde[[j]]
      out[paste0("cde", j)] <- switch(scale, difference = v[1] - v[2], ratio = log(v[1] / v[2]), `odds ratio` = log(v[1] / (1 - v[1])) - log(v[2] / (1 - v[2]))) }
    out
  }
  if (scale != "difference" && any(est <= 0)) stop("reg_mediate(): ratio scales need positive mean outcomes")
  if (scale == "odds ratio" && any(est >= 1)) stop("reg_mediate(): the odds-ratio scale needs a binary outcome")
  pt <- eff_fun(as.list(est), cde_est)
  # delta method: gradient of each effect in the four means (and the CDE means) by complex-step-free finite differences
  q <- c(est, unlist(cde_est)); nq <- length(q)
  feval <- function(qq) { e <- as.list(qq[1:4]); names(e) <- cn
    cd <- if (!is.null(cde_est)) split(qq[-(1:4)], rep(seq_along(cde_est), each = 2)) else NULL; eff_fun(e, cd) }
  Jq <- vapply(seq_len(nq), function(j) { h <- 1e-6 * max(abs(q[j]), 1e-3); u <- q; d <- q; u[j] <- u[j] + h; d[j] <- d[j] - h; (feval(u) - feval(d)) / (2 * h) }, pt)
  Gall <- rbind(G, if (!is.null(Gc)) do.call(rbind, Gc))
  # parameter uncertainty plus the sampling of the covariate distribution that the effects average over (the two
  # are uncorrelated for correctly specified conditional models); with every covariate fixed by `at` the second is 0
  Rq <- cbind(do.call(cbind, lapply(th_all, `[[`, "rows")), if (!is.null(m_cde)) Rc)
  Rq <- sweep(Rq, 2, q) * (w / sw)
  Vx <- if (population) crossprod(Rq) * n / max(n - 1, 1) else 0
  Vq <- Gall %*% V %*% t(Gall) + Vx
  se <- sqrt(pmax(diag(Jq %*% Vq %*% t(Jq)), 0))
  z <- stats::qnorm(1 - (1 - level) / 2)
  lo <- pt - z * se; hi <- pt + z * se; pv <- 2 * stats::pnorm(-abs(pt / se))
  draws <- NULL
  if (ci != "delta") {
    if (!is.null(seed)) set.seed(seed)
    if (ci == "sims") {
      R <- chol(V + diag(1e-14 * max(diag(V)), nrow(V)))
      phi0 <- c(by, th, if (has_s) (if (mtype == 0L) log(sd_m) else log(size)))
      Phi <- matrix(stats::rnorm(sims * length(phi0)), sims) %*% R + rep(phi0, each = sims)
      Qd <- med_draws(Phi, py, pm, has_s, mtype, sd_m, size, Xy0, Xy1, offy, Xm, offm, fm$family, link, gh, w, nth, combos,
                      mv = if (!is.null(m_cde)) mv else NULL)
      if (population) { ev <- eigen(Vx, symmetric = TRUE); Qd <- Qd + matrix(stats::rnorm(sims * nq), sims) %*% t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nq)) }
      draws <- t(apply(Qd, 1, feval))
    } else {
      dat <- nd
      one <- function(b) {
        i <- sample.int(n, replace = TRUE); bd <- dat[i, , drop = FALSE]
        tryCatch({ f1 <- refit_on(fm, bd); f2 <- refit_on(fy, bd)
          r <- reg_mediate(f1, f2, treatment, a, a_star, m_cde, at, scale, "delta", level = level, weights = if (!is.null(weights)) w[i], nodes = nodes,
                           population = FALSE)
          r$estimates }, error = function(e) rep(NA_real_, length(pt)))
      }
      bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(B), one, future.seed = TRUE) else lapply(seq_len(B), one)
      draws <- do.call(rbind, bs)
    }
    al <- (1 - level) / 2
    se <- apply(draws, 2, stats::sd, na.rm = TRUE)
    lo <- apply(draws, 2, stats::quantile, al, na.rm = TRUE); hi <- apply(draws, 2, stats::quantile, 1 - al, na.rm = TRUE)
    pv <- apply(draws, 2, function(v) { v <- v[is.finite(v)]; min(1, 2 * min(mean(v <= 0), mean(v >= 0))) })
    pv[names(pt) == "pm"] <- NA
  }
  lab <- c(nie_t = "Indirect effect (treated) [total NIE]", nie_c = "Indirect effect (control) [pure NIE]",
           nde_c = "Direct effect (control) [pure NDE]", nde_t = "Direct effect (treated) [total NDE]", te = "Total effect", pm = "Proportion mediated")
  labs <- c(lab, if (!is.null(m_cde)) stats::setNames(paste0("Controlled direct effect (", med, " = ", m_cde, ")"), paste0("cde", seq_along(m_cde))))
  tab <- data.frame(effect = unname(labs[names(pt)]), estimate = unname(pt), std.error = unname(se), conf.low = unname(lo), conf.high = unname(hi),
                    p.value = unname(pv), stringsAsFactors = FALSE)
  if (scale != "difference") { k <- names(pt) != "pm"; tab$estimate[k] <- exp(tab$estimate[k]); tab$conf.low[k] <- exp(tab$conf.low[k])
    tab$conf.high[k] <- exp(tab$conf.high[k]); tab$std.error[k] <- tab$estimate[k] * tab$std.error[k] }
  tab$p.value[names(pt) == "pm"] <- NA
  structure(list(effects = tab, estimates = pt, potential = stats::setNames(est, c("Y(a, M(a))", "Y(a, M(a*))", "Y(a*, M(a))", "Y(a*, M(a*))")),
                 vcov_potential = Vq[1:4, 1:4], treatment = treatment, mediator = med, a = a, a_star = a_star, scale = scale, ci = ci,
                 level = level, n = n, at = at, draws = draws, mediator_type = c("Gaussian", "binary", "Poisson", "negative binomial")[mtype + 1],
                 outcome_link = fy$family$link, nodes = length(gh$z)), class = "reg_mediate")
}

med_draws <- function(Phi, py, pm, has_s, mtype, sd_m, size, Xy0, Xy1, offy, Xm, offm, mfam, link, gh, w, nth, combos, mv) {
  S <- nrow(Phi); n <- nrow(Xy0$a); chunk <- max(1L, floor(4e6 / n)); out <- vector("list", S)
  Bd <- t(Phi[, seq_len(py), drop = FALSE]); Td <- t(Phi[, py + seq_len(pm), drop = FALSE])
  sdv <- if (has_s && mtype == 0L) exp(Phi[, py + pm + 1]) else rep(sd_m, S)
  szv <- if (has_s && mtype == 3L) exp(Phi[, py + pm + 1]) else rep(size, S)
  E <- matrix(0, S, 4); Ec <- if (!is.null(mv)) matrix(0, S, 2 * length(mv)) else NULL
  for (s0 in seq(1, S, by = chunk)) {
    ii <- s0:min(S, s0 + chunk - 1)
    A <- list(); Bm <- list(); MU <- list()
    for (t in c("a", "a_star")) { A[[t]] <- Xy0[[t]] %*% Bd[, ii, drop = FALSE] + offy[[t]]; Bm[[t]] <- (Xy1[[t]] - Xy0[[t]]) %*% Bd[, ii, drop = FALSE]
      MU[[t]] <- mfam$linkinv(Xm[[t]] %*% Td[, ii, drop = FALSE] + offm[[t]]) }
    for (j in 1:4) E[ii, j] <- med_sims_cpp(A[[combos[[j]][1]]], Bm[[combos[[j]][1]]], MU[[combos[[j]][2]]], sdv[ii], szv[ii], w, mtype, link, gh$z, gh$w, nth)
    if (!is.null(mv)) for (k in seq_along(mv)) for (t in 1:2) { tt <- c("a", "a_star")[t]
      Ec[ii, 2 * (k - 1) + t] <- med_sims_cpp(A[[tt]] + mv[k] * Bm[[tt]], 0 * A[[tt]], 0 * A[[tt]], rep(0, length(ii)), rep(1, length(ii)), w, 1L, link, 0, 1, nth) }
  }
  cbind(E, Ec)
}

# refit a model to new data with its own call
refit_on <- function(fit, data) {
  env <- new.env(parent = fit$frame$env); assign(".omni_data", data, envir = env)
  cl <- fit$call; cl$data <- quote(.omni_data); eval(cl, env)
}

#' @export
print.reg_mediate <- function(x, digits = 4, ...) {
  sc <- switch(x$scale, difference = "differences in mean outcome", ratio = "ratios of mean outcomes", `odds ratio` = "odds ratios")
  civ <- switch(x$ci, delta = "delta method", sims = sprintf("quasi-Bayesian, %d draws", nrow(x$draws)), boot = sprintf("bootstrap, %d samples", nrow(x$draws)))
  cat(sprintf("Causal mediation: %s -> %s -> outcome; %s = %s vs %s\n", x$treatment, x$mediator, x$treatment, format(x$a), format(x$a_star)))
  cat(sprintf("%s mediator, %s-link outcome; %s; %s %s; %d rows%s\n\n", x$mediator_type, x$outcome_link, sc, round(100 * x$level), paste0("% CI (", civ, ")"),
              x$n, if (!is.null(x$at)) paste0("; at ", paste(names(x$at), unlist(x$at), sep = " = ", collapse = ", ")) else ""))
  e <- x$effects; eps <- if (is.null(x$draws)) 1e-4 else max(1e-4, 2 / nrow(x$draws))
  e$p.value <- ifelse(is.na(e$p.value), "", format.pval(pmax(e$p.value, eps / 2), digits = 3, eps = eps))
  num <- vapply(e, is.numeric, NA); e[num] <- lapply(e[num], signif, digits)
  names(e) <- c("Effect", "Estimate", "SE", "Lower", "Upper", "p"); print(e, row.names = FALSE)
  invisible(x)
}
