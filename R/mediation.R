# ---------------------------------------------------------------------------------------------
# Causal mediation by the mediation formula: natural, controlled and path-specific direct and indirect effects for one
# or several (causally ordered) mediators, from fitted mediator and outcome models; effects averaged over the rows or
# set at covariate values (several settings: moderated mediation, with differences between settings); several
# treatment contrasts (continuous treatments); delta-method, quasi-Bayesian or bootstrap (percentile, BCa, cluster)
# intervals; sensitivity analysis for sequential ignorability (reg_medsens()).
# ---------------------------------------------------------------------------------------------

med_link <- function(link) {
  k <- match(link, c("identity", "logit", "probit", "cloglog", "log", "inverse")) - 1L
  if (is.na(k)) stop("reg_mediate(): link '", link, "' is not supported (identity, logit, probit, cloglog, log, inverse)")
  k
}
set_col <- function(x, v, n) {
  if (is.factor(x)) factor(rep(as.character(v), n), levels = levels(x))
  else if (is.character(x)) rep(as.character(v), n) else if (is.logical(x)) rep(as.logical(v), n) else rep(as.numeric(v), n)
}

#' Causal mediation analysis
#'
#' Natural direct and indirect effects of a treatment through one or several mediators, from fitted mediator models and
#' a fitted outcome model, by the mediation formula (Pearl 2001; Imai, Keele and Tingley 2010; VanderWeele 2015):
#' the mean potential outcome \eqn{E[Y(a, M_1(a_1), \ldots, M_K(a_K))]} is integrated exactly over the mediators'
#' fitted distributions given the covariates of each row (Gaussian mediators by Gauss-Hermite rules, binary and
#' ordinal mediators by their categories, Poisson and negative binomial mediators by their probabilities), then
#' averaged over the rows (or set at covariate values with `at`). No Monte Carlo error enters the estimates. With
#' linear models the estimates are VanderWeele's closed forms and, with one mediator and no interaction, the
#' delta-method SE of the indirect effect is Sobel's.
#'
#' @section Effects:
#' For a contrast of treatment values `a` against `a_star` (mediation package names in brackets): the indirect effect
#' under treatment (total NIE, ACME treated), under control (pure NIE, ACME control), the direct effect under control
#' (pure NDE, ADE control) and under treatment (total NDE, ADE treated), the total effect, the proportion mediated
#' (total NIE / TE; on ratio scales VanderWeele's RR_NDE (RR_NIE - 1) / (RR_TE - 1)), and controlled direct effects at
#' the mediator values `m_cde`. With several mediators these are joint effects through all of them, and the joint
#' indirect effect is split along the causal order given by the list (VanderWeele and Vansteelandt 2014; Daniel et al.
#' 2015): the part through mediator j is the change in the outcome when mediator j and those after it are drawn under
#' `a` instead of `a_star`, those before it under `a_star`; it includes the paths from mediator j through later
#' mediators. Mediators that do not depend on one another (parallel mediators) are drawn independently given treatment
#' and covariates: their residuals are assumed independent.
#'
#' @section Models:
#' Mediators: Gaussian (identity link), binary (numeric 0/1 or a two-level factor; any link), Poisson, negative
#' binomial (`nbinom2`) and ordinal (`cumulative()`) models; a mediator's model may contain earlier mediators.
#' Outcomes: Gaussian, binomial, Poisson, negative binomial, Gamma, beta and other GLM families (identity, logit,
#' probit, cloglog, log or inverse link), ordinal outcomes (effects on the probability of a category at or above
#' `outcome_level`), Cox models (effects on the survival probability at `time`) and AFT models (`aft()`: survival
#' probability at `time`, or mean log time when `time` is missing, whose differences are log time ratios). Each model
#' must be linear in each mediator (products of mediators and interactions with treatment and covariates are fine).
#' Any model may have random effects (LMM, GLMM): `random = "conditional"` adds each row's predicted random effects,
#' `random = "marginal"` integrates them over their fitted normal distribution (the effect for a new cluster).
#'
#' @section Intervals:
#' `ci = "delta"`: delta method in all model parameters (and, with `population = TRUE`, the sampling of the covariate
#' distribution the effects average over). `"sims"`: quasi-Bayesian draws of the parameters (King, Tomz and Wittenberg
#' 2000; as `mediation::mediate()`). `"boot"`: nonparametric bootstrap refits of every model, percentile or BCa
#' (`boot_type`; acceleration from a jackknife: delete one row up to 200 rows or one cluster, else 100 delete-a-group
#' blocks), resampling whole clusters with `cluster`.
#'
#' The identification assumptions (no unmeasured treatment-outcome, mediator-outcome or treatment-mediator
#' confounding, and no mediator-outcome confounder affected by treatment) cannot be tested; [reg_medsens()] gives the
#' sensitivity analysis of Imai, Keele and Yamamoto (2010).
#'
#' @section Interventional effects:
#' `estimand = "interventional"` gives interventional (randomized-analogue) effects (VanderWeele, Vansteelandt and
#' Robins 2014; Vansteelandt and Daniel 2017): the mediators are set to random draws from their distribution given
#' treatment and covariates, so they stay identified when a mediator-outcome confounder is affected by treatment. Give
#' each such confounder's fitted model in `confounders` (its draws follow the outcome's treatment, independently of the
#' mediators'); the mediator models must not contain them (they are the mediators' distributions given treatment and
#' covariates). Effects: the interventional indirect effect (joint, through all mediators) and direct effect, each in
#' the treated and control versions, the overall effect (their sum) and the proportion mediated; with several
#' mediators, the indirect effect through each mediator (the mediators drawn independently from their marginal
#' distributions, those before it under `a`, those after it under `a_star`) and through the mediators' mutual
#' dependence (the joint indirect effect minus their sum). The mediators may be correlated through a mediator model
#' that contains earlier mediators; the marginal distributions then integrate over separate draws of those mediators.
#' Integration is exact, as for natural effects, and all interval types apply. Without confounders and with one
#' mediator the interventional effects are the natural effects.
#'
#' @section Lifecycle:
#' Natural effects are stable (validated against mediation's `mediate()`). The interventional effects
#' (`estimand = "interventional"`) are experimental: validated against the natural effects where they coincide (no
#' exposure-induced confounder) and against closed forms for linear models with an exposure-induced confounder and
#' two mediators; their interface may change.
#' @param mediator fitted mediator model ([reg()]), or a list of them in causal order; each response is a plain variable
#' @param outcome fitted outcome model ([reg()]) containing the mediators and the treatment
#' @param treatment name of the treatment variable
#' @param a,a_star treatment and reference values (defaults: 1 and 0, or the second and first factor levels); `a` may
#'   be a vector (contrasts of several treatment values against `a_star`, e.g. for a continuous treatment)
#' @param m_cde mediator values for controlled direct effects: a vector (one mediator) or a named list of vectors of
#'   equal length (several)
#' @param at named list of covariate values to condition on (default: average over the data), or a list of such lists
#'   (effects at each setting: moderated mediation)
#' @param compare with several `at` settings, also give each effect's difference from the first setting
#' @param scale "difference", "ratio" (risk or rate ratio) or "odds ratio" (binary outcomes)
#' @param ci "delta", "sims" or "boot"
#' @param sims,B number of parameter draws or bootstrap samples
#' @param boot_type "percentile" or "bca"
#' @param cluster optional cluster variable (name or vector) for the bootstrap: whole clusters are resampled
#' @param level confidence level
#' @param weights optional weights for averaging over the rows (e.g. survey weights)
#' @param nodes Gauss-Hermite nodes for Gaussian mediators and integrated random effects; "auto" takes the fewest that
#'   agree with a rule of twice as many to 1e-10
#' @param random "conditional" or "marginal" treatment of random effects (see Models)
#' @param time time at which survival probabilities are compared (Cox and AFT outcomes)
#' @param outcome_level ordinal outcomes: the effects concern P(Y >= outcome_level) (default: the highest level)
#' @param seed random seed for `sims` and `boot`
#' @param estimand "natural" (default) or "interventional" (see the section)
#' @param confounders for interventional effects: fitted models of mediator-outcome confounders affected by treatment
#'   (one or a list, in causal order)
#' @param population include the sampling variability of the covariate distribution the effects average over (as the
#'   bootstrap does); FALSE gives intervals conditional on the observed covariates (as `mediation::mediate()`)
#' @return an object of class `"reg_mediate"`: `effects` (table), `estimates`, `potential` (mean potential outcomes),
#'   and the settings.
#' @references Imai, K., Keele, L. and Tingley, D. (2010). A general approach to causal mediation analysis.
#'   Psychological Methods 15, 309-334. Imai, K., Keele, L. and Yamamoto, T. (2010). Identification, inference and
#'   sensitivity analysis for causal mediation effects. Statistical Science 25, 51-71. VanderWeele, T. J. (2015).
#'   Explanation in Causal Inference. Oxford University Press. VanderWeele, T. J. and Vansteelandt, S. (2014).
#'   Mediation analysis with multiple mediators. Epidemiologic Methods 2, 95-115. Daniel, R. M., De Stavola, B. L.,
#'   Cousens, S. N. and Vansteelandt, S. (2015). Causal mediation analysis with multiple mediators. Biometrics 71,
#'   1-14. Tingley, D. et al. (2014). mediation: R package for causal mediation analysis. JSS 59(5).
#' @examples
#' set.seed(1); n <- 400
#' d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
#' d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n)
#' d$y <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.6 * d$m + 0.2 * d$x))
#' fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m + x, d, family = binomial)
#' reg_mediate(fm, fy, "t")
#' reg_mediate(fm, fy, "t", scale = "odds ratio", at = list(list(x = -1), list(x = 1)), compare = TRUE)
#' @export
reg_mediate <- function(mediator, outcome, treatment, a = NULL, a_star = NULL, m_cde = NULL, at = NULL, compare = FALSE,
                        scale = c("difference", "ratio", "odds ratio"), ci = c("delta", "sims", "boot"), sims = 1000, B = 1000,
                        boot_type = c("percentile", "bca"), cluster = NULL, level = 0.95, weights = NULL, nodes = "auto",
                        random = c("conditional", "marginal"), time = NULL, outcome_level = NULL, seed = NULL, population = TRUE,
                        estimand = c("natural", "interventional"), confounders = NULL) {
  scale <- match.arg(scale); ci <- match.arg(ci); boot_type <- match.arg(boot_type); random <- match.arg(random); estimand <- match.arg(estimand)
  fms <- if (inherits(mediator, "regfit") || !is.null(mediator$formula) && !is.null(mediator$beta)) list(mediator) else mediator
  fy <- outcome; K <- length(fms)
  if (!is.null(confounders) && estimand != "interventional") stop("reg_mediate(): exposure-induced `confounders` need estimand = \"interventional\"")
  if (estimand == "interventional") {
    conf <- if (is.null(confounders)) list() else if (inherits(confounders, "regfit") || !is.null(confounders$beta)) list(confounders) else confounders
    if (!is.null(m_cde)) stop("reg_mediate(): controlled direct effects are natural-effect quantities; leave m_cde out for interventional effects")
    return(med_interventional(fms, fy, conf, treatment, a, a_star, at, compare, scale, ci, sims, B, boot_type, cluster, level, weights,
                              nodes, random, time, outcome_level, seed, population))
  }
  setup <- med_setup(fms, fy, treatment, a, a_star, at, weights, random, time, outcome_level, m_cde)
  est <- med_estimate(setup, nodes, scale, deriv = TRUE)
  res <- med_effects(setup, est, scale, compare)
  pt <- res$est; z <- stats::qnorm(1 - (1 - level) / 2)
  single <- length(setup$settings) == 1 && length(setup$a) == 1
  if (single) names(pt) <- res$kind
  main <- paste("1|1", c("aa", "aas", "asa", "asas"), sep = "|"); mi <- match(main, names(est$q))
  Vq <- est$G %*% setup$V %*% t(est$G) + (if (population) est$Vx else 0)
  se <- sqrt(pmax(diag(res$J %*% Vq %*% t(res$J)), 0))
  lo <- pt - z * se; hi <- pt + z * se; pv <- 2 * stats::pnorm(-abs(pt / se))
  draws <- NULL
  if (ci != "delta") {
    if (!is.null(seed)) set.seed(seed)
    al <- (1 - level) / 2
    if (ci == "sims") {
      R <- chol(setup$V + diag(1e-14 * max(diag(setup$V)), nrow(setup$V)))
      Phi <- matrix(stats::rnorm(sims * nrow(R)), sims) %*% R + rep(setup$phi, each = sims)
      Q <- t(apply(Phi, 1, function(ph) med_estimate(setup, est$gh, scale, deriv = FALSE, phi = ph)$q))
      if (population && length(est$Vx) > 1) { ev <- eigen(est$Vx, symmetric = TRUE)
        Q <- Q + matrix(stats::rnorm(sims * ncol(Q)), sims) %*% t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), ncol(Q))) }
      draws <- t(apply(Q, 1, function(q) { names(q) <- names(est$q); med_effects(setup, list(q = q), scale, compare, jac = FALSE)$est }))
      lo <- apply(draws, 2, stats::quantile, al, na.rm = TRUE); hi <- apply(draws, 2, stats::quantile, 1 - al, na.rm = TRUE)
    } else {
      args <- list(treatment = treatment, a = a, a_star = a_star, m_cde = m_cde, at = at, compare = compare, scale = scale,
                   ci = "delta", weights = NULL, nodes = length(est$gh$z), random = random, time = time, outcome_level = outcome_level,
                   population = FALSE)
      bt <- med_boot(fms, fy, setup, args, B, cluster, weights, boot_type == "bca")
      draws <- bt$draws
      if (boot_type == "percentile") {
        lo <- apply(draws, 2, stats::quantile, al, na.rm = TRUE); hi <- apply(draws, 2, stats::quantile, 1 - al, na.rm = TRUE)
      } else {
        ci2 <- vapply(seq_along(pt), function(j) bca_interval(draws[, j], pt[j], bt$jack[, j], level), c(0, 0))
        lo <- ci2[1, ]; hi <- ci2[2, ]
      }
    }
    se <- apply(draws, 2, stats::sd, na.rm = TRUE)
    pv <- apply(draws, 2, function(v) { v <- v[is.finite(v)]; min(1, 2 * min(mean(v <= 0), mean(v >= 0))) })
  }
  tab <- data.frame(setting = res$setting, effect = res$label, estimate = unname(pt), std.error = unname(se), conf.low = unname(lo),
                    conf.high = unname(hi), p.value = unname(pv), stringsAsFactors = FALSE)
  lg <- res$logscale
  tab$estimate[lg] <- exp(tab$estimate[lg]); tab$conf.low[lg] <- exp(tab$conf.low[lg]); tab$conf.high[lg] <- exp(tab$conf.high[lg])
  tab$std.error[lg] <- tab$estimate[lg] * tab$std.error[lg]
  tab$p.value[res$kind == "pm"] <- NA
  if (all(!nzchar(tab$setting))) tab$setting <- NULL
  if (!is.null(draws)) colnames(draws) <- names(pt)
  pot <- stats::setNames(est$q[mi], c("Y(a, M(a))", "Y(a, M(a*))", "Y(a*, M(a))", "Y(a*, M(a*))"))
  structure(list(effects = tab, estimates = pt, potential = pot, vcov_potential = Vq[mi, mi, drop = FALSE], potential_all = est$q,
                 treatment = treatment, mediator = setup$mnames, a = setup$a, a_star = setup$a_star, scale = scale, ci = ci, level = level,
                 n = setup$n, at = at, draws = draws, mediator_type = setup$mtypes, outcome_link = fy$family$link, outcome_type = setup$ylabel,
                 nodes = length(est$gh$z), random = random, keys = res$key), class = "reg_mediate")
}

# ---- set-up: data, models' kernel specifications, parameter vector and covariance
med_setup <- function(fms, fy, treatment, a, a_star, at, weights, random, time, outcome_level, m_cde) {
  K <- length(fms)
  mnames <- vapply(fms, function(f) { v <- all.vars(f$formula[[2]])
    if (length(v) != 1 || !identical(deparse(f$formula[[2]]), v)) stop("reg_mediate(): each mediator model's response must be a plain variable"); v }, "")
  if (anyDuplicated(mnames)) stop("reg_mediate(): mediators must differ")
  yv <- all.vars(fy$formula[[3]])
  if (!any(mnames %in% yv)) stop("reg_mediate(): the outcome model contains none of the mediators")
  if (!treatment %in% yv) stop("reg_mediate(): the outcome model does not contain the treatment '", treatment, "'")
  allf <- c(fms, list(fy))
  for (f in allf) if (!is.null(f$zi) || (!is.null(f$smooths) && length(f$smooths)))
    stop("reg_mediate(): models without zero inflation or smooth terms")
  rows <- Reduce(intersect, lapply(allf, function(f) f$frame$rows))
  nd0 <- fy$frame$data_orig[rows, , drop = FALSE]
  if (any(vapply(allf, function(f) f$nobs != length(rows), NA)))
    warning("reg_mediate(): the models were fitted to different rows; effects average over the ", length(rows), " rows in all of them")
  n <- nrow(nd0); w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)[rows]
  tv <- nd0[[treatment]]
  if (is.factor(tv) || is.character(tv) || is.logical(tv)) {
    lv <- if (is.logical(tv)) c(FALSE, TRUE) else if (is.factor(tv)) levels(tv) else sort(unique(tv))
    if (is.null(a)) a <- lv[-1]; if (is.null(a_star)) a_star <- lv[1]
  } else if (is.null(a) || is.null(a_star)) {
    if (all(tv %in% c(0, 1))) { if (is.null(a)) a <- 1; if (is.null(a_star)) a_star <- 0 } else stop("reg_mediate(): give a and a_star for a continuous treatment")
  }
  # mediator kinds
  mk <- lapply(seq_len(K), function(j) {
    f <- fms[[j]]; col <- nd0[[mnames[j]]]; fam <- f$family$family; fac <- is.factor(col) || is.character(col) || is.logical(col)
    type <- switch(fam, gaussian = 0L, binomial = 1L, poisson = 2L, nbinom2 = 3L, cumulative = 4L,
                   stop("reg_mediate(): mediator families are gaussian, binomial (binary), poisson, nbinom2 and cumulative"))
    if (type == 0L && f$family$link != "identity") stop("reg_mediate(): Gaussian mediators with the identity link")
    if (type == 1L && !is.null(f$trials) && any(f$trials != 1)) stop("reg_mediate(): binomial mediators must be binary")
    if (type == 3L && length(f$disp_coef) != 1) stop("reg_mediate(): nbinom2 mediators with a constant dispersion")
    levs <- if (fac) { if (is.logical(col)) c(FALSE, TRUE) else if (is.factor(col)) levels(col) else sort(unique(col)) } else NULL
    if (type == 4L) levs <- f$ylevels
    if (fac && !type %in% c(1L, 4L)) stop("reg_mediate(): factor mediators need a binomial or cumulative model")
    if (type == 1L && fac && length(levs) != 2) stop("reg_mediate(): binary factor mediators have two levels")
    scores <- if (type == 4L && !fac) as.numeric(f$ylevels) else NULL
    list(type = type, fac = fac, levels = levs, scores = scores, nlev = if (fac) length(levs) else 0L)
  })
  # outcome kind
  yfam <- fy$family$family
  ytype <- if (identical(fy$type, "cox")) 12L else if (isTRUE(fy$family$ordinal) || yfam == "cumulative") 11L
           else if (grepl("^aft_", yfam)) (if (is.null(time)) 14L else 13L) else 10L
  if (ytype == 11L && yfam != "cumulative") stop("reg_mediate(): ordinal outcomes with cumulative() models")
  if (ytype == 12L && is.null(time)) stop("reg_mediate(): give `time` for a Cox outcome (effects on the survival probability at that time)")
  ylink <- if (ytype %in% c(10L, 11L)) med_link(fy$family$link) else 0L
  if (ytype == 10L && yfam == "gaussian" && ylink != 0L) stop("reg_mediate(): Gaussian outcomes with the identity link")
  aftdist <- if (ytype %in% 13:14) match(sub("^aft_", "", yfam), c("weibull", "lognormal", "loglogistic", "exponential")) - 1L else 0L
  if (ytype %in% 13:14 && is.na(aftdist)) stop("reg_mediate(): AFT outcomes with weibull, lognormal, loglogistic or exponential errors")
  if (ytype %in% 13:14 && aftdist == 3L) aftdist <- 0L
  ylevel <- NULL
  if (ytype == 11L) { yl <- fy$ylevels; ylevel <- if (is.null(outcome_level)) length(yl) else match(as.character(outcome_level), yl)
    if (is.na(ylevel) || ylevel < 2) stop("reg_mediate(): outcome_level must be a level of the outcome above the first") }
  # parents of each model (mediators in its formula, earlier in the order)
  par_of <- function(f, upto) { v <- all.vars(f$formula[[3]]); which(mnames[seq_len(upto)] %in% v) }
  parents <- c(lapply(seq_len(K), function(j) par_of(fms[[j]], j - 1)), list(par_of(fy, K)))
  for (r in seq_along(allf)) { f <- allf[[r]]
    if (length(f$re)) for (rr in f$re) if (any(c(mnames, treatment) %in% all.vars(rr$lhs)) && any(mnames %in% all.vars(rr$lhs)))
      stop("reg_mediate(): random slopes on a mediator are not supported") }
  # parameters: per model beta and its globals; V block diagonal (separately fitted models)
  blocks <- list(); glob <- numeric(0); gnames <- character(0); Vg <- list()
  addg <- function(val, nm) { glob <<- c(glob, val); gnames <<- c(gnames, nm); length(glob) }
  gidx <- vector("list", K + 1)
  for (r in seq_along(allf)) { f <- allf[[r]]
    b <- f$beta; vb <- f$vcov[names(b), names(b), drop = FALSE]
    gi <- list(); vg <- NULL; cvb <- NULL
    tp <- if (r <= K) mk[[r]]$type else ytype
    if (r <= K && tp == 0L) { gi$scale <- addg(log(f$sigma), paste0("log_sigma_", r)); vg <- matrix(1 / (2 * (f$nobs - length(b)))) }
    if (r <= K && tp == 3L) { gi$scale <- addg(f$disp_coef[[1]], paste0("log_size_", r)); vg <- f$vcov_disp[1, 1, drop = FALSE] }
    if (tp %in% c(4L, 11L)) { th <- f$thresholds; gi$thr <- vapply(seq_along(th), function(k) addg(th[[k]], paste0("thr_", r, "_", k)), 0)
      vg <- f$vcov_thresholds; J <- f$vcov_beta_thresholds; nt <- length(th)   # joint covariance: thresholds, then beta
      cvb <- if (!is.null(J) && nrow(J) == nt + length(b)) J[nt + seq_along(b), seq_len(nt), drop = FALSE] else NULL }
    if (r > K && tp %in% 13:14) { gi$scale <- addg(f$disp_coef[[1]], "log_sigma_y"); vg <- f$vcov_disp[1, 1, drop = FALSE]
      # beta and log sigma are correlated: their joint covariance is twice the inverse deviance Hessian
      p <- length(b); if (!is.null(f$H) && nrow(f$H) == p + 1) { Vj <- 2 * solve(f$H)
        if (isTRUE(all.equal(unname(Vj[seq_len(p), seq_len(p)]), unname(vb), tolerance = 1e-6))) cvb <- Vj[seq_len(p), p + 1, drop = FALSE] } }
    gidx[[r]] <- gi
    blocks[[r]] <- list(beta = b, Vb = vb, Vg = vg, Cbg = cvb, gpos = unlist(gi))
  }
  # Cox baseline at `time` per stratum (Breslow) with its covariance with beta (Tsiatis 1981)
  cox <- NULL
  if (ytype == 12L) { cox <- cox_baseline_at(fy, time); cox$row_idx <- match(cox$strat[match(rows, fy$frame$rows)], cox$strata) }
  np <- sum(vapply(blocks, function(b) length(b$beta), 0L)); ng <- length(glob); nl <- if (is.null(cox)) 0L else length(cox$lam)
  V <- matrix(0, np + ng + nl, np + ng + nl); off <- 0
  bpos <- list()
  for (r in seq_along(blocks)) { bb <- blocks[[r]]; p <- length(bb$beta); ii <- off + seq_len(p); bpos[[r]] <- ii
    V[ii, ii] <- bb$Vb
    if (!is.null(bb$Vg)) { gg <- np + bb$gpos; V[gg, gg] <- bb$Vg; if (!is.null(bb$Cbg)) { V[ii, gg] <- bb$Cbg; V[gg, ii] <- t(bb$Cbg) } }
    off <- off + p }
  if (!is.null(cox)) { li <- np + ng + seq_len(nl); bi <- bpos[[K + 1]]
    V[li, li] <- cox$V_lam; V[bi, li] <- cox$C_bl; V[li, bi] <- t(cox$C_bl) }
  phi <- c(unlist(lapply(blocks, `[[`, "beta")), glob, if (!is.null(cox)) cox$lam)
  # settings (moderated mediation)
  settings <- if (is.null(at)) list(NULL) else if (!is.null(names(at)) && all(nzchar(names(at)))) list(at) else at
  list(fms = fms, fy = fy, allf = allf, K = K, mnames = mnames, mk = mk, ytype = ytype, ylink = ylink, aftdist = aftdist,
       ylevel = ylevel, time = time, parents = parents, nd0 = nd0, n = n, w = w, treatment = treatment, tv = tv,
       a = a, a_star = a_star, settings = settings, gidx = gidx, glob = glob, gnames = gnames, bpos = bpos, np = np, ng = ng,
       cox = cox, V = V, phi = phi, random = random, m_cde = m_cde, cache = new.env(parent = emptyenv()),
       mtypes = vapply(mk, function(m) c("Gaussian", "binary", "Poisson", "negative binomial", "ordinal")[m$type + 1], ""),
       ylabel = switch(as.character(ytype), `10` = "mean", `11` = paste0("P(", fy$formula[[2]], " >= ", if (!is.null(ylevel)) fy$ylevels[ylevel], ")"),
                       `12` = paste0("S(", time, ")"), `13` = paste0("S(", time, ")"), `14` = "mean log time"))
}

# Breslow cumulative baseline hazard at t per stratum and the covariance of (beta, Lambda_0(t)) (Tsiatis 1981):
# Var Lambda = sum_k d_k / S0_k^2 + h' V h, Cov(beta, Lambda) = -V h, h = sum_k d_k S1_k / S0_k^2 over event times <= t
cox_baseline_at <- function(fit, t) {
  y <- unclass(fit$y); X <- fit$X; b <- fit$beta; w <- if (is.null(fit$weights)) rep(1, nrow(X)) else as.numeric(fit$weights)
  off <- if (is.null(fit$offset)) 0 else as.numeric(fit$offset)
  eta <- drop(X %*% b) + off; r <- w * exp(eta)
  if (ncol(y) == 3) { start <- y[, 1]; stop_ <- y[, 2]; st <- y[, 3] } else { start <- rep(-Inf, nrow(y)); stop_ <- y[, 1]; st <- y[, 2] }
  strat <- if (is.null(fit$cox$strat)) rep(0L, nrow(X)) else fit$cox$strat
  ss <- sort(unique(strat)); lam <- numeric(length(ss)); vl <- numeric(length(ss)); H <- matrix(0, ncol(X), length(ss))
  for (k in seq_along(ss)) { i <- which(strat == ss[k]); et <- sort(unique(stop_[i][st[i] == 1 & stop_[i] <= t]))
    for (tk in et) { risk <- i[start[i] < tk & stop_[i] >= tk]; dk <- sum(w[i][stop_[i] == tk & st[i] == 1])
      S0 <- sum(r[risk]); S1 <- colSums(X[risk, , drop = FALSE] * r[risk])
      lam[k] <- lam[k] + dk / S0; vl[k] <- vl[k] + dk / S0^2; H[, k] <- H[, k] + dk * S1 / S0^2 } }
  Vb <- fit$vcov[names(b), names(b), drop = FALSE]
  list(lam = lam, strata = ss, strat = strat, V_lam = diag(vl, length(ss)) + t(H) %*% Vb %*% H, C_bl = -Vb %*% H)
}

# corner designs of a model: for each level combination of its factor parents and each subset of its numeric parents,
# the design whose product with the coefficients is that subset's coefficient in the multilinear predictor
med_corners <- function(f, nd, parents, setup) {
  mk <- setup$mk; mn <- setup$mnames
  fpar <- parents[vapply(parents, function(j) mk[[j]]$fac, NA)]; npar <- setdiff(parents, fpar)
  flev <- lapply(fpar, function(j) mk[[j]]$levels); nf <- prod(lengths(flev)); nn <- length(npar)
  des <- function(fcomb, nvals) { d <- nd
    for (k in seq_along(fpar)) d[[mn[fpar[k]]]] <- set_col(setup$nd0[[mn[fpar[k]]]], flev[[k]][fcomb[k]], nrow(d))
    for (k in seq_along(npar)) d[[mn[npar[k]]]] <- rep(nvals[k], nrow(d))
    fixed_design(f, d) }
  out <- vector("list", nf * 2^nn); offs <- NULL
  combos <- if (length(fpar)) as.matrix(expand.grid(lapply(flev, seq_along))) else matrix(0L, 1, 0)
  for (fi in seq_len(nf)) {
    fc <- combos[fi, ]
    base <- lapply(0:(2^nn - 1), function(S) des(fc, as.numeric(bitwAnd(S, 2^(seq_len(nn) - 1)) > 0)))
    if (is.null(offs)) offs <- base[[1]]$offset
    for (S in 0:(2^nn - 1)) { D <- 0
      for (T in 0:(2^nn - 1)) if (bitwAnd(T, S) == T) D <- D + (-1)^(sum(bitwAnd(S - T, 2^(seq_len(nn) - 1)) > 0)) * base[[T + 1]]$X
      out[[(fi - 1) * 2^nn + S + 1]] <- D }
    if (nn) {   # check the multilinear representation at other mediator values
      rv <- c(2.5, -1.7, 0.6, 3.1)[seq_len(nn)]; Xr <- des(fc, rv)$X; Xm <- 0
      for (S in 0:(2^nn - 1)) Xm <- Xm + prod(rv[bitwAnd(S, 2^(seq_len(nn) - 1)) > 0]) * out[[(fi - 1) * 2^nn + S + 1]]
      if (max(abs(Xr - Xm)) > 1e-8 * (1 + max(abs(Xr)))) stop("reg_mediate(): each model must be linear in each mediator (products of mediators and interactions with treatment and covariates are fine)")
    }
  }
  # no products of mediators: every corner of two or more numeric parents is zero
  sz <- vapply(0:(2^nn - 1), function(S) sum(bitwAnd(S, 2^(seq_len(nn) - 1)) > 0), 0)
  affine <- all(vapply(seq_along(out), function(k) sz[(k - 1) %% 2^nn + 1] <= 1 || max(abs(out[[k]])) == 0, NA))
  list(D = out, offset = offs, fpar = fpar, npar = npar, faclev = lengths(flev), affine = affine)
}

# random-effect contribution of a model for rows nd: conditional (predicted random effects) or marginal (variance)
med_re <- function(f, nd, random) {
  if (!length(f$re) || is.null(f$ranef)) return(list(zb = 0, v = NULL))
  rd <- re_design(f, nd); zb <- numeric(nrow(nd)); v <- numeric(nrow(nd))
  for (key in names(rd)) { i <- as.integer(key); g <- f$re[[i]]$group; xt <- as.matrix(rd[[key]]$Xt)
    if (random == "conditional") { B <- as.matrix(f$ranef[[g]]); cd <- rd[[key]]$codes; ok <- !is.na(cd)
      xt <- xt[, colnames(B), drop = FALSE]; zb[ok] <- zb[ok] + rowSums(xt[ok, , drop = FALSE] * B[cd[ok], , drop = FALSE]) }
    else { S <- f$varcor[[g]]; xt <- xt[, colnames(S), drop = FALSE]; v <- v + rowSums((xt %*% S) * xt) } }
  if (random == "conditional") list(zb = zb, v = NULL) else list(zb = 0, v = v)
}

# ---- requests: a potential outcome mean per (setting, treatment of the outcome, treatment of each mediator) or a
# controlled outcome mean (mediators fixed); evaluated by the kernel, with gradients in all parameters
med_requests <- function(setup) {
  K <- setup$K; reqs <- list(); key <- function(...) paste(..., sep = "|")
  for (s in seq_along(setup$settings)) for (ai in seq_along(setup$a)) {
    A <- setup$a[[ai]] ; As <- setup$a_star
    add <- function(ay, am, kind) { k <- key(s, ai, kind); reqs[[k]] <<- list(setting = s, ay = ay, am = am, kind = kind, ai = ai) }
    add(A, rep(list(A), K), "aa"); add(A, rep(list(As), K), "aas"); add(As, rep(list(A), K), "asa"); add(As, rep(list(As), K), "asas")
    if (K > 1) for (j in 2:K) add(A, c(rep(list(As), j - 1), rep(list(A), K - j + 1)), paste0("seq", j))
    if (!is.null(setup$m_cde)) { mc <- if (is.list(setup$m_cde)) setup$m_cde else stats::setNames(list(setup$m_cde), setup$mnames[1])
      for (l in seq_along(mc[[1]])) { mv <- lapply(mc, `[[`, l)
        reqs[[key(s, ai, paste0("cdeA", l))]] <- list(setting = s, ay = A, fixed = mv, kind = paste0("cdeA", l), ai = ai)
        reqs[[key(s, ai, paste0("cdeS", l))]] <- list(setting = s, ay = As, fixed = mv, kind = paste0("cdeS", l), ai = ai) } }
  }
  reqs
}

med_estimate <- function(setup, nodes, scale, deriv = TRUE, phi = NULL) {
  K <- setup$K; allf <- setup$allf; n <- setup$n; w <- setup$w; sw <- sum(w)
  if (is.null(phi)) phi <- setup$phi
  betas <- lapply(seq_along(allf), function(r) phi[setup$bpos[[r]]])
  glob <- phi[setup$np + seq_len(setup$ng)]
  lam <- if (!is.null(setup$cox)) phi[setup$np + setup$ng + seq_along(setup$cox$lam)] else NULL
  # designs, cached per (setting, model, treatment value) across calls (draws reuse them)
  cache <- setup$cache
  if (is.null(cache$reqs)) cache$reqs <- med_requests(setup)
  reqs <- cache$reqs
  getdes <- function(s, r, tval, fixed = NULL) {
    k <- paste(s, r, format(tval), if (!is.null(fixed)) paste(unlist(fixed), collapse = ","), sep = "#")
    if (!is.null(cache[[k]])) return(cache[[k]])
    nd <- setup$nd0; st <- setup$settings[[s]]
    if (!is.null(st)) for (v in names(st)) nd[[v]] <- set_col(nd[[v]], st[[v]], n)
    nd[[setup$treatment]] <- set_col(setup$tv, tval, n)
    if (!is.null(fixed)) for (v in names(fixed)) nd[[v]] <- set_col(setup$nd0[[v]], fixed[[v]], n)
    cr <- med_corners(allf[[r]], nd, if (is.null(fixed)) setup$parents[[r]] else integer(0), setup)
    re <- med_re(allf[[r]], nd, setup$random); cr$offset <- cr$offset + re$zb; cr$v <- re$v
    if (r == K + 1 && !is.null(setup$cox)) cr$lam_idx <- setup$cox$row_idx
    cache[[k]] <- cr; cr }
  spec_of <- function(r, cr) {
    tp <- if (r <= K) setup$mk[[r]]$type else setup$ytype
    co <- vapply(cr$D, function(D) drop(D %*% betas[[r]]), numeric(n)); if (!is.matrix(co)) co <- matrix(co, nrow = n)
    co[, seq(1, ncol(co), by = 2^length(cr$npar))] <- co[, seq(1, ncol(co), by = 2^length(cr$npar))] + cr$offset
    gi <- setup$gidx[[r]]
    sp <- list(type = tp, link = if (r <= K) (if (tp %in% c(1L, 4L)) med_link(allf[[r]]$family$link) else if (tp %in% 2:3) 4L else 0L) else setup$ylink,
               facpar = as.integer(cr$fpar - 1L), faclev = as.integer(cr$faclev), numpar = as.integer(cr$npar - 1L), coef = co, rev = cr$v,
               gscale = if (!is.null(gi$scale)) as.integer(gi$scale - 1L) else -1L, gthr = if (!is.null(gi$thr)) as.integer(gi$thr - 1L) else integer(0),
               affine = cr$affine)
    if (r <= K) { sp$isfac <- setup$mk[[r]]$fac; if (!is.null(setup$mk[[r]]$scores)) sp$scores <- setup$mk[[r]]$scores
      if (tp == 1L && !sp$isfac) sp$scores <- c(0, 1) }
    else { if (tp == 11L) sp$level <- as.integer(setup$ylevel - 1L); if (tp == 13L) sp$logt <- log(setup$time); sp$aftdist <- setup$aftdist
      if (tp == 12L) sp$lam0 <- lam[cr$lam_idx] }
    sp }
  # Gauss-Hermite rule
  needgh <- any(vapply(setup$mk, function(m) m$type == 0L, NA)) || setup$random == "marginal"
  gh <- if (is.list(nodes)) nodes else if (!needgh) list(z = 0, w = 1) else if (identical(nodes, "auto")) NULL else gh_normal(as.integer(nodes))
  run <- function(req, gh, d, rows = NULL) {
    if (!is.null(req$fixed)) { cr <- getdes(req$setting, K + 1, req$ay, req$fixed); sp <- list(spec_of(K + 1, cr)); crs <- list(cr) }
    else { crs <- c(lapply(seq_len(K), function(j) getdes(req$setting, j, req$am[[j]])), list(getdes(req$setting, K + 1, req$ay)))
      sp <- lapply(seq_along(crs), function(r) spec_of(r, crs[[r]])) }
    if (!is.null(rows)) { sp <- lapply(sp, function(x) { x$coef <- x$coef[rows, , drop = FALSE]; if (!is.null(x$rev)) x$rev <- x$rev[rows]; if (!is.null(x$lam0)) x$lam0 <- x$lam0[rows]; x }) }
    out <- med_kernel_cpp(sp, glob, gh$z, gh$w, if (is.null(rows)) n else length(rows), d, omni_threads())
    out$crs <- crs; out
  }
  if (is.null(gh)) {   # fewest nodes agreeing with twice as many to 1e-10 on 60 rows of the first request
    ii <- unique(round(seq(1, n, length.out = min(60, n)))); kk <- 12L
    repeat { e1 <- run(reqs[[1]], gh_normal(kk), FALSE, ii)$theta; e2 <- run(reqs[[1]], gh_normal(2L * kk), FALSE, ii)$theta
      if (max(abs(e1 - e2)) < 1e-10 * max(1, max(abs(e2))) || kk >= 96L) break; kk <- kk + 8L }
    gh <- gh_normal(kk)
  }
  nr <- length(reqs); q <- numeric(nr); names(q) <- names(reqs)
  G <- if (deriv) matrix(0, nr, length(setup$phi)) else NULL; Rows <- if (deriv) matrix(0, n, nr) else NULL
  for (k in seq_len(nr)) {
    o <- run(reqs[[k]], gh, deriv); q[k] <- sum(w * o$theta) / sw
    if (!deriv) next
    Rows[, k] <- o$theta
    mods <- if (!is.null(reqs[[k]]$fixed)) K + 1 else seq_len(K + 1)
    for (ri in seq_along(mods)) { r <- mods[ri]; cr <- o$crs[[ri]]; dc <- o$dcoef[[ri]]
      g <- 0; for (cc in seq_along(cr$D)) g <- g + crossprod(cr$D[[cc]], w * dc[, cc])
      G[k, setup$bpos[[r]]] <- G[k, setup$bpos[[r]]] + drop(g) / sw }
    if (setup$ng) G[k, setup$np + seq_len(setup$ng)] <- colSums(o$dglob * w) / sw
    if (!is.null(setup$cox)) { li <- o$crs[[length(o$crs)]]$lam_idx
      G[k, setup$np + setup$ng + seq_along(setup$cox$lam)] <- vapply(seq_along(setup$cox$lam), function(s) sum((w * o$dlam0)[li == s]), 0) / sw }
  }
  Vx <- NULL
  if (deriv) { Rq <- sweep(Rows, 2, q) * (w / sw); Vx <- crossprod(Rq) * n / max(n - 1, 1)
    # rows with every covariate set by `at` carry no sampling of the covariate distribution
  }
  list(q = q, G = G, Vx = Vx, gh = gh, Rows = Rows)
}

# effects from the potential-outcome means; Jacobian by central differences
med_effects <- function(setup, est, scale, compare, jac = TRUE) {
  q <- est$q; K <- setup$K; reqs <- names(q)
  f <- function(qq) {
    names(qq) <- reqs; out <- c(); lab <- c(); kind <- c(); sett <- c(); key <- c()
    tr <- switch(scale, difference = function(u, v) u - v, ratio = function(u, v) log(u / v), `odds ratio` = function(u, v) log(u / (1 - u)) - log(v / (1 - v)))
    mlab <- if (K == 1) "" else paste0(" through ", paste(setup$mnames, collapse = ", "))
    for (s in seq_along(setup$settings)) for (ai in seq_along(setup$a)) {
      g <- function(kd) qq[[paste(s, ai, kd, sep = "|")]]
      e <- c(nie_t = tr(g("aa"), g("aas")), nie_c = tr(g("asa"), g("asas")), nde_c = tr(g("aas"), g("asas")), nde_t = tr(g("aa"), g("asa")), te = tr(g("aa"), g("asas")))
      pmed <- if (scale == "difference") e[["nie_t"]] / e[["te"]] else { r <- exp(e); r[["nde_c"]] * (r[["nie_t"]] - 1) / (r[["te"]] - 1) }
      e <- c(e, pm = pmed)
      l <- c(paste0("Indirect effect (treated)", mlab, " [total NIE]"), paste0("Indirect effect (control)", mlab, " [pure NIE]"),
             "Direct effect (control) [pure NDE]", "Direct effect (treated) [total NDE]", "Total effect", "Proportion mediated")
      kd <- c("nie_t", "nie_c", "nde_c", "nde_t", "te", "pm")
      if (K > 1) { sq <- c("aa", paste0("seq", 2:K), "aas")
        for (j in seq_len(K)) { e <- c(e, tr(g(sq[j]), g(sq[j + 1])))
          l <- c(l, paste0("Indirect effect through ", setup$mnames[j], if (j < K) " (and its paths through later mediators)" else ""))
          kd <- c(kd, paste0("path", j)) } }
      if (!is.null(setup$m_cde)) { mc <- if (is.list(setup$m_cde)) setup$m_cde else stats::setNames(list(setup$m_cde), setup$mnames[1])
        for (lq in seq_along(mc[[1]])) { e <- c(e, tr(g(paste0("cdeA", lq)), g(paste0("cdeS", lq))))
          l <- c(l, paste0("Controlled direct effect (", paste(names(mc), vapply(mc, function(v) format(v[[lq]]), ""), sep = " = ", collapse = ", "), ")"))
          kd <- c(kd, paste0("cde", lq)) } }
      ctr <- if (length(setup$a) > 1) paste0(setup$treatment, " = ", format(setup$a[[ai]]), " vs ", format(setup$a_star)) else ""
      st <- setup$settings[[s]]; stl <- if (is.null(st)) "" else paste(names(st), unlist(lapply(st, format)), sep = " = ", collapse = ", ")
      out <- c(out, e); lab <- c(lab, l); kind <- c(kind, kd); sett <- c(sett, rep(paste(c(stl, ctr)[nzchar(c(stl, ctr))], collapse = "; "), length(e)))
      key <- c(key, paste(s, ai, kd, sep = "|"))
    }
    if (compare && length(setup$settings) > 1) {
      for (s in 2:length(setup$settings)) for (ai in seq_along(setup$a)) for (kd in unique(kind)) {
        k1 <- match(paste(1, ai, kd, sep = "|"), key); k2 <- match(paste(s, ai, kd, sep = "|"), key)
        out <- c(out, out[k2] - out[k1]); lab <- c(lab, paste0(lab[k2], ": difference")); kind <- c(kind, paste0("diff_", kd))
        sett <- c(sett, paste0(sett[k2], " minus ", sett[k1])); key <- c(key, paste(s, ai, paste0("diff_", kd), sep = "|")) } }
    attr(out, "meta") <- list(label = lab, kind = kind, setting = sett, key = key); out
  }
  est0 <- f(q); meta <- attr(est0, "meta"); attributes(est0) <- NULL; names(est0) <- meta$key
  J <- NULL
  if (jac) J <- vapply(seq_along(q), function(j) { h <- 1e-6 * max(abs(q[j]), 1e-3); u <- q; d <- q; u[j] <- u[j] + h; d[j] <- d[j] - h
    a1 <- f(u); a2 <- f(d); attributes(a1) <- NULL; attributes(a2) <- NULL; (a1 - a2) / (2 * h) }, est0)
  if (!is.matrix(J) && jac) J <- matrix(J, nrow = length(est0))
  if (scale != "difference" && any(q <= 0)) stop("reg_mediate(): ratio scales need positive mean outcomes")
  if (scale == "odds ratio" && any(q >= 1)) stop("reg_mediate(): the odds-ratio scale needs a binary outcome")
  base <- sub("^diff_", "", meta$kind)
  list(est = est0, J = J, label = meta$label, kind = meta$kind, setting = meta$setting, key = meta$key,
       logscale = scale != "difference" & base != "pm" & !grepl("^diff_", meta$kind))
}

# ---- bootstrap: refits of every model on resampled rows (or clusters); jackknife for the BCa acceleration
med_boot <- function(fms, fy, setup, args, B, cluster, weights, bca, conf = NULL) {
  dat <- setup$nd0; n <- nrow(dat)
  cl <- if (is.null(cluster)) seq_len(n) else if (is.character(cluster) && length(cluster) == 1) dat[[cluster]] else cluster[as.integer(rownames(dat))]
  ucl <- unique(cl); idx <- split(seq_len(n), match(cl, ucl))
  one <- function(rows) tryCatch({ bd <- dat[rows, , drop = FALSE]; rownames(bd) <- NULL
    f1 <- lapply(fms, refit_on, data = bd); f2 <- refit_on(fy, bd)
    if (length(conf)) args$confounders <- lapply(conf, refit_on, data = bd)
    do.call(reg_mediate, c(list(mediator = f1, outcome = f2), args))$estimates }, error = function(e) NULL)
  draw <- function(b) { s <- sample.int(length(idx), replace = TRUE); one(unlist(idx[s], use.names = FALSE)) }
  bs <- if (requireNamespace("future.apply", quietly = TRUE)) future.apply::future_lapply(seq_len(B), draw, future.seed = TRUE) else lapply(seq_len(B), draw)
  ok <- !vapply(bs, is.null, NA); draws <- do.call(rbind, bs[ok])
  jack <- NULL
  if (bca) {
    grp <- if (length(idx) <= 200) seq_along(idx) else sample(rep_len(seq_len(100), length(idx)))
    jl <- lapply(sort(unique(grp)), function(g) one(unlist(idx[grp != g], use.names = FALSE)))
    jack <- do.call(rbind, jl[!vapply(jl, is.null, NA)])
  }
  list(draws = draws, jack = jack)
}

# BCa interval (Efron 1987): bias correction from the share of draws below the estimate, acceleration from the jackknife
bca_interval <- function(x, est, jk, level) {
  x <- x[is.finite(x)]; al <- (1 - level) / 2
  z0 <- stats::qnorm(mean(x < est) + 0.5 * mean(x == est))
  u <- mean(jk, na.rm = TRUE) - jk; acc <- sum(u^3, na.rm = TRUE) / (6 * sum(u^2, na.rm = TRUE)^1.5)
  if (!is.finite(z0) || !is.finite(acc)) return(stats::quantile(x, c(al, 1 - al), names = FALSE))
  zq <- stats::qnorm(c(al, 1 - al)); p <- stats::pnorm(z0 + (z0 + zq) / (1 - acc * (z0 + zq)))
  stats::quantile(x, p, names = FALSE)
}

# refit a model to new data with its own call
refit_on <- function(fit, data) {
  env <- new.env(parent = fit$frame$env); assign(".omni_data", data, envir = env)
  cl <- fit$call; cl$data <- quote(.omni_data); eval(cl, env)
}

#' @export
print.reg_mediate <- function(x, digits = 4, ...) {
  sc <- switch(x$scale, difference = "differences", ratio = "ratios", `odds ratio` = "odds ratios")
  civ <- switch(x$ci, delta = "delta method", sims = sprintf("quasi-Bayesian, %d draws", nrow(x$draws)), boot = sprintf("bootstrap, %d samples", nrow(x$draws)))
  if (identical(x$estimand, "interventional"))
    cat(sprintf("Interventional (in)direct effects: %s -> %s -> outcome%s; %s = %s vs %s\n", x$treatment, paste(x$mediator, collapse = ", "),
                if (length(x$confounders)) paste0(" (exposure-induced confounders: ", paste(x$confounders, collapse = ", "), ")") else "",
                x$treatment, paste(format(x$a), collapse = ", "), format(x$a_star)))
  else cat(sprintf("Causal mediation: %s -> %s -> outcome; %s = %s vs %s\n", x$treatment, paste(x$mediator, collapse = " -> "), x$treatment,
              paste(format(x$a), collapse = ", "), format(x$a_star)))
  cat(sprintf("%s mediator%s; outcome %s%s; %s; %d%% CI (%s); %d rows%s\n\n", paste(x$mediator_type, collapse = ", "),
              if (length(x$mediator) > 1) "s" else "", x$outcome_type, if (x$outcome_type == "mean") paste0(" (", x$outcome_link, " link)") else "",
              sc, round(100 * x$level), civ, x$n,
              if (x$random == "marginal") "; random effects integrated" else ""))
  e <- x$effects; eps <- if (is.null(x$draws)) 1e-4 else max(1e-4, 2 / nrow(x$draws))
  e$p.value <- ifelse(is.na(e$p.value), "", format.pval(pmax(e$p.value, eps / 2), digits = 3, eps = eps))
  num <- vapply(e, is.numeric, NA); e[num] <- lapply(e[num], signif, digits)
  nm <- c(setting = "Setting", effect = "Effect", estimate = "Estimate", std.error = "SE", conf.low = "Lower", conf.high = "Upper", p.value = "p")
  names(e) <- nm[names(e)]; print(e, row.names = FALSE)
  invisible(x)
}

#' Sensitivity analysis for causal mediation
#'
#' How the average causal mediation effect changes when the mediator and outcome errors are correlated, as an
#' unmeasured confounder of the mediator-outcome relation would make them (Imai, Keele and Yamamoto 2010, Theorem 2):
#' for linear mediator and outcome models,
#' \deqn{\bar\delta(\rho) = \beta_2 \frac{\sigma_1}{\sigma_2}\left\{\tilde\rho - \rho\sqrt{(1 - \tilde\rho^2)/(1 - \rho^2)}\right\},}
#' with \eqn{\beta_2} the treatment coefficient of the mediator model, \eqn{\sigma_2} its residual SD, \eqn{\sigma_1}
#' the residual SD of the outcome model without the mediator, and \eqn{\tilde\rho} the correlation of the two
#' residuals; both follow from the fitted models (the residual of the outcome without the mediator is
#' \eqn{\gamma \epsilon_2 + \epsilon_3}, \eqn{\gamma} the outcome's slope in the mediator). With a treatment-mediator
#' interaction, each arm uses its own slope. Sequential ignorability is \eqn{\rho = 0}. Also returned: the \eqn{\rho} at which each effect
#' is zero, and the corresponding products of partial \eqn{R^2} (\eqn{R^2_M R^2_Y = \rho^2}, residual variance
#' explained by the confounder) and of total \eqn{R^2} (\eqn{\rho^2 (1 - R^2_M)(1 - R^2_Y)}). Bands are delta-method
#' intervals in \eqn{\beta_2}.
#'
#' With a binary mediator or outcome fitted by probit regression (Imai, Keele and Tingley 2010), the errors of the latent
#' probit index and of the other model are bivariate normal with correlation \eqn{\rho}. The mediator model does not
#' depend on \eqn{\rho}; the outcome's structural coefficients do. A linear mediator with a probit outcome: given M,
#' the outcome error is \eqn{\rho \epsilon_2/\sigma_2} plus independent noise, so the fitted probit gives the structural
#' index in closed form for each \eqn{\rho}. A probit mediator: the outcome is refitted at each \eqn{\rho} by maximum
#' likelihood given M (the conditional density of the outcome error given the sign of the mediator's latent index; with
#' a probit outcome the bivariate normal probability of both signs), by Newton's method with the exact Hessian. A probit
#' mediator with a probit outcome (not in the mediation package) is included. Effects are the mean potential outcomes
#' over the rows' covariates under the joint model, for both arms (control and treated), with the direct effects
#' (`$direct`); at \eqn{\rho = 0} they equal [reg_mediate()]'s. Bands are delta-method intervals with the exact gradient
#' and the two-step (Murphy-Topel) covariance of the outcome's parameters. The outcome may contain a treatment-mediator
#' interaction; the \eqn{R^2} products use McKelvey and Zavoina's \eqn{R^2} for probit models.
#' @param mediator,outcome fitted mediator and outcome models ([reg()]) without random effects: linear (gaussian,
#'   identity link) or probit (binomial, probit link)
#' @param treatment name of the binary treatment variable
#' @param rho grid of error correlations
#' @param level confidence level of the bands
#' @return an object of class `"reg_medsens"` with the curves (`curve`), the zero-crossings and the R^2 products
#' @export
reg_medsens <- function(mediator, outcome, treatment, rho = seq(-0.9, 0.9, by = 0.01), level = 0.95) {
  fm <- mediator; fy <- outcome
  for (f in list(fm, fy)) if (!f$type %in% c("lm", "glm") || !f$nore)
    stop("reg_medsens(): mediator and outcome models without random effects (linear or probit)")
  med <- all.vars(fm$formula[[2]])
  if (!med %in% all.vars(fy$formula[[3]])) stop("reg_medsens(): the outcome model does not contain the mediator")
  rows <- intersect(fm$frame$rows, fy$frame$rows); d <- fy$frame$data_orig[rows, , drop = FALSE]
  if (length(fm$frame$rows) != length(rows) || length(fy$frame$rows) != length(rows))
    stop("reg_medsens(): fit the mediator and outcome models to the same rows")
  lin <- function(f) f$family$family == "gaussian" && f$family$link == "identity"
  if (!(lin(fm) && lin(fy))) return(medsens_probit(fm, fy, treatment, med, d, rho[abs(rho) < 1], level))
  tv <- d[[treatment]]; lv <- if (is.factor(tv)) levels(tv)[1:2] else c(0, 1)
  b2 <- fm$beta[[treatment]]; se2 <- sqrt(fm$vcov[treatment, treatment]); s2 <- fm$sigma; s3 <- fy$sigma
  # the outcome's slope in the mediator in each arm (constant over rows: no mediator-covariate interaction)
  slope <- function(t) { d1 <- d; d1[[treatment]] <- set_col(tv, t, nrow(d)); d0 <- d1
    d1[[med]] <- rep(1, nrow(d)); d0[[med]] <- rep(0, nrow(d)); drop((fixed_design(fy, d1)$X - fixed_design(fy, d0)$X) %*% fy$beta) }
  gs <- lapply(lv, slope)
  if (any(vapply(gs, function(g) diff(range(g)) > 1e-8 * (1 + max(abs(g))), NA))) stop("reg_medsens(): the outcome model has mediator-covariate interactions")
  g <- vapply(gs, `[[`, 0, 1); inter <- abs(g[2] - g[1]) > 1e-12 * (1 + max(abs(g)))
  arms <- if (inter) c(control = 1, treated = 2) else c(average = 1)
  z <- stats::qnorm(1 - (1 - level) / 2)
  yy <- fm$y; r2m <- 1 - fm$sigma^2 * (fm$nobs - length(fm$beta)) / sum((yy - mean(yy))^2)
  r2y <- 1 - fy$sigma^2 * (fy$nobs - length(fy$beta)) / sum((fy$y - mean(fy$y))^2)
  out <- lapply(names(arms), function(k) { gt <- g[arms[[k]]]
    # outcome without the mediator, from the structural models: e1 = g e2 + e3 (Imai, Keele and Yamamoto 2010)
    rss2 <- s2^2 * (fm$nobs - length(fm$beta)); rss3 <- s3^2 * (fy$nobs - length(fy$beta))
    p1 <- length(fy$beta) - (1 + inter)              # the outcome model without the mediator terms
    rt <- gt * sqrt(rss2) / sqrt(gt^2 * rss2 + rss3); s1 <- sqrt((gt^2 * rss2 + rss3) / (fy$nobs - p1))
    acme <- b2 * s1 / s2 * (rt - rho * sqrt((1 - rt^2) / (1 - rho^2)))
    se <- abs(acme / b2) * se2
    list(curve = data.frame(arm = k, rho = rho, acme = acme, conf.low = acme - z * se, conf.high = acme + z * se),
         rho0 = rt, r2_partial = rt^2, r2_total = rt^2 * (1 - r2m) * (1 - r2y)) })
  structure(list(curve = do.call(rbind, lapply(out, `[[`, "curve")),
                 zero = data.frame(arm = names(arms), rho = vapply(out, `[[`, 0, "rho0"), r2_partial = vapply(out, `[[`, 0, "r2_partial"),
                                   r2_total = vapply(out, `[[`, 0, "r2_total")),
                 treatment = treatment, mediator = med, interaction = inter, level = level), class = "reg_medsens")
}

#' @export
print.reg_medsens <- function(x, digits = 4, ...) {
  if (!is.null(x$models)) {
    cat(sprintf("Sensitivity of the mediation effects (%s -> %s) to mediator-outcome error correlation rho\n%s mediator, %s outcome\n\n",
                x$treatment, x$mediator, x$models[["mediator"]], x$models[["outcome"]]))
    z <- x$zero; z[-1] <- lapply(z[-1], signif, digits)
    names(z) <- c("ACME", "rho at zero", "R2_M* R2_Y* at zero", "R2_M~ R2_Y~ at zero"); print(z, row.names = FALSE)
    c0 <- x$curve[abs(x$curve$rho) < 1e-12, ]
    if (nrow(c0)) { cat("\nAt rho = 0:\n"); c0[-(1:2)] <- lapply(c0[-(1:2)], signif, digits); print(c0[, -2], row.names = FALSE) }
    return(invisible(x))
  }
  cat(sprintf("Sensitivity of the mediation effect (%s -> %s) to mediator-outcome error correlation rho\n", x$treatment, x$mediator))
  z <- x$zero; z[-1] <- lapply(z[-1], signif, digits)
  names(z) <- c("Effect", "rho at zero", "R2_M* R2_Y* at zero", "R2_M~ R2_Y~ at zero"); print(z, row.names = FALSE)
  c0 <- x$curve[abs(x$curve$rho) < 1e-12, ]
  if (nrow(c0)) { cat("\nAt rho = 0:\n"); c0[-(1:2)] <- lapply(c0[-(1:2)], signif, digits); print(c0[, -2], row.names = FALSE) }
  invisible(x)
}

#' @export
plot.reg_medsens <- function(x, ...) {
  ggplot2::ggplot(x$curve, ggplot2::aes(.data$rho, .data$acme)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.2) + ggplot2::geom_line() +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::facet_wrap(~arm) +
    ggplot2::labs(x = expression(rho), y = "average causal mediation effect") + ggplot2::theme_minimal()
}

#' Mediator models for reg()
#'
#' The mediation specification for `reg(outcome_formula, data, mediation = reg_medspec(...))`: the mediator models in causal
#' order, the treatment, and the options of [reg_mediate()].
#' @param ... mediator formulas, in causal order (a later mediator's formula may contain earlier mediators); they may
#'   have random-effects terms
#' @param treatment name of the treatment variable
#' @param family the mediators' families: one for all, or a list with one per mediator (default gaussian)
#' @param args named list of further arguments of each mediator fit (e.g. `list(REML = FALSE)`)
#' @param options further arguments of [reg_mediate()] (`a`, `a_star`, `scale`, `ci`, `at`, ...), given by name
#' @return a specification of class `"reg_med"`
#' @examples
#' set.seed(1); n <- 300
#' d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
#' d$m <- 0.5 * d$t + rnorm(n); d$y <- d$t + d$m + rnorm(n)
#' reg(y ~ t + m + x, d, mediation = reg_medspec(m ~ t + x, treatment = "t"))
#' @export
reg_medspec <- function(..., treatment, family = gaussian(), args = list(), options = list()) {
  fs <- list(...)
  extra <- fs[!vapply(fs, inherits, NA, "formula")]; fs <- fs[vapply(fs, inherits, NA, "formula")]
  if (!length(fs)) stop("reg_medspec(): give the mediator formulas")
  if (length(extra)) options <- c(options, extra)
  fam <- if (inherits(family, "family") || is.function(family) || is.character(family)) rep(list(family), length(fs)) else family
  if (length(fam) != length(fs)) stop("reg_medspec(): one family per mediator")
  structure(list(formulas = fs, family = fam, treatment = treatment, args = args, options = options), class = "reg_med")
}

reg_mediation_fit <- function(cl, med, env) {
  if (!inherits(med, "reg_med")) med <- eval(med, env)
  if (!inherits(med, "reg_med")) stop("mediation must be reg_medspec(...)")
  cy <- cl; cy$mediation <- NULL; fy <- eval(cy, env)
  keep <- setdiff(names(cy), c("", "formula", "family", "REML", "ziformula", "dispformula", "correlation", "cov", "penalty", "tune", "map", "start"))
  fms <- lapply(seq_along(med$formulas), function(j) {
    cm <- cy[c(1, match(keep, names(cy)))]; cm$formula <- med$formulas[[j]]; cm$family <- med$family[[j]]
    for (a in names(med$args)) cm[[a]] <- med$args[[a]]
    eval(cm, env) })
  do.call(reg_mediate, c(list(mediator = fms, outcome = fy, treatment = med$treatment), med$options))
}
