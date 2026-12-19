# ---------------------------------------------------------------------------------------------
# Marginal means, slopes and contrasts (simple effects, interaction contrasts) with
# SE, df (Satterthwaite / Kenward-Roger / ...), CIs and multiplicity adjustment; one wrapper,
# effects(), for the common analyses.
# ---------------------------------------------------------------------------------------------

model_vars <- function(fit) {
  v <- all.vars(stats::delete.response(fit$frame$terms))
  for (s in fit$smooths) v <- c(v, s$sm$term, if (!is.null(s$sm$by) && s$sm$by != "NA") s$sm$by)
  unique(v)
}

is_factorish <- function(x) is.factor(x) || is.character(x) || is.logical(x)

# reference grid: factor levels for every factor in the model, numeric covariates at their means
ref_grid <- function(fit, at = list(), extra_numeric = character(0)) {
  d <- fit$frame$data; vars <- model_vars(fit)
  vals <- list()
  for (v in vars) {
    x <- d[[v]]
    if (!is.null(at[[v]])) vals[[v]] <- at[[v]]
    else if (is.factor(x)) vals[[v]] <- factor(levels(x), levels = levels(x))
    else if (is.logical(x)) vals[[v]] <- c(FALSE, TRUE)
    else if (is.character(x)) vals[[v]] <- sort(unique(x))
    else if (is.null(x)) stop("variable '", v, "' not found in the model data")
    else vals[[v]] <- mean(x)
  }
  g <- expand.grid(vals, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  for (v in vars) if (is.factor(d[[v]])) g[[v]] <- factor(g[[v]], levels = levels(d[[v]]))
  g
}

parse_specs <- function(specs) {
  if (is.character(specs)) return(list(vars = specs, by = character(0)))
  f <- specs[[length(specs)]]
  by <- character(0)
  if (is.call(f) && identical(f[[1]], as.name("|"))) { by <- all.vars(f[[3]]); f <- f[[2]] }
  list(vars = all.vars(f), by = by)
}

# coefficient vector, covariance and df machinery shared by EMMs and contrasts
eff_setup <- function(fit, ddf, vcov, cluster) {
  vcov <- vtype_resolve(fit, vcov)
  ddf <- norm_ddf(fit, ddf)
  bsc <- beta_smooth_cov(fit)
  Vb <- beta_vcov(fit, ddf, vcov, cluster)
  V <- bsc$V; p <- length(fit$beta); V[seq_len(p), seq_len(p)] <- Vb
  est <- bsc$est
  if (!is.null(fit$thresholds)) {     # ordinal: coefficients (beta, smooths, thresholds); latent means are offset by the mean threshold
    K1 <- length(fit$thresholds); Vbt <- fit$vcov_beta_thresholds; ib <- K1 + seq_len(p); it <- seq_len(K1)
    nb <- length(est); V2 <- matrix(0, nb + K1, nb + K1); V2[seq_len(nb), seq_len(nb)] <- V
    if (vcov == "model") V2[seq_len(p), seq_len(p)] <- Vbt[ib, ib]
    V2[nb + it, nb + it] <- Vbt[it, it]; V2[seq_len(p), nb + it] <- Vbt[ib, it]; V2[nb + it, seq_len(p)] <- Vbt[it, ib]
    V <- V2; est <- c(est, fit$thresholds)
  }
  list(ddf = ddf, vcov = vcov, est = est, V = V, p = p, G = attr(Vb, "clusters"))
}
# extend a linear function for (beta, smooths) with the ordinal threshold columns (-mean threshold for means)
add_thr <- function(fit, L, means = TRUE) {
  if (is.null(fit$thresholds)) return(L)
  K1 <- length(fit$thresholds)
  cbind(L, matrix(if (means) -1 / K1 else 0, nrow(L), K1))
}

lin_table <- function(fit, es, L, off = 0, level = 0.95) {
  est <- drop(L %*% es$est) + off
  se <- sqrt(pmax(rowSums((L %*% es$V) * L), 0))
  Lb <- L[, seq_len(es$p), drop = FALSE]
  df <- if (nrow(L)) contrast_df(fit, Lb, es$ddf, es$vcov, es$G) else numeric(0)
  data.frame(estimate = est, std.error = se, df = df)
}

#' Marginal means
#'
#' Model-based means for each combination of the named factors, averaged over the other factors in
#' the model (equal weights by default) with numeric covariates at their means.
#'
#' @param fit an regfit
#' @param specs formula naming the factors (and "| by" factors), e.g. ~ A, ~ A | B, ~ A * B
#' @param at list of values for covariates (numeric covariates are held at their means otherwise)
#' @param type "link" or "response" (back-transformed); "prob" for ordinal models
#' @param bias_adjust with `type = "response"`: the second-order adjustment g^-1(eta) + sigma^2 / 2 (g^-1)''(eta)
#'   for averaging over a normal effect on the link scale (emmeans' `bias.adjust`), for population-averaged means of
#'   mixed models or of log-transformed responses
#' @param sigma SD of that effect on the link scale (default: the random intercepts' total SD)
#' @param ddf,vcov,cluster inference settings as in summary.regfit
#' @param level confidence level
#' @param weights "equal" (average over the other factors' levels equally) or "proportional"
#' @export
reg_means <- function(fit, specs, at = list(), type = c("link", "response", "prob"), ddf = NULL, vcov = NULL,
                       cluster = NULL, level = 0.95, weights = c("equal", "proportional"), bias_adjust = FALSE, sigma = NULL) {
  type <- match.arg(type); weights <- match.arg(weights); vcov <- vtype_resolve(fit, vcov)
  sp <- parse_specs(specs); vars <- c(sp$vars, sp$by)
  d <- fit$frame$data
  num <- vars[vapply(vars, function(v) !is_factorish(d[[v]]), NA)]
  if (length(num) && is.null(at[num[1]][[1]])) for (v in num) at[[v]] <- if (is.null(at[[v]])) mean(d[[v]]) else at[[v]]
  g <- ref_grid(fit, at)
  pl <- pop_L(fit, g)
  es <- eff_setup(fit, ddf, vcov, cluster)
  key <- if (length(vars)) interaction(g[vars], drop = TRUE, lex.order = FALSE) else factor(rep("overall", nrow(g)))
  w <- rep(1, nrow(g))
  if (weights == "proportional") {
    others <- setdiff(names(g)[vapply(g, is_factorish, NA)], vars)
    if (length(others)) { fr <- as.data.frame(table(d[others])); kk <- interaction(g[others], drop = FALSE)
      w <- fr$Freq[match(as.character(kk), as.character(interaction(fr[others], drop = FALSE)))]; w[is.na(w)] <- 0 }
  }
  Wm <- (if (nlevels(key) == 1) matrix(1, length(key), 1) else stats::model.matrix(~ 0 + key)) * w; Wm <- t(t(Wm) / colSums(Wm))
  L <- add_thr(fit, t(Wm) %*% pl$L); off <- drop(t(Wm) %*% pl$offset)
  lv <- levels(key)
  rows <- g[match(lv, as.character(key)), vars, drop = FALSE]; rownames(rows) <- NULL
  if (fit$family$ordinal && type == "prob") return(ordinal_mean_prob(fit, g, key, Wm, rows, level))
  tab <- lin_table(fit, es, L, off, level)
  crit <- ifelse(is.finite(tab$df), stats::qt(1 - (1 - level) / 2, tab$df), stats::qnorm(1 - (1 - level) / 2))
  tab$conf.low <- tab$estimate - crit * tab$std.error; tab$conf.high <- tab$estimate + crit * tab$std.error
  tab$statistic <- tab$estimate / tab$std.error
  tab$p.value <- ifelse(is.finite(tab$df), 2 * stats::pt(-abs(tab$statistic), tab$df), 2 * stats::pnorm(-abs(tab$statistic)))
  scale <- "link"
  if (identical(fit$type, "bayes")) {
    resp <- type == "response" && fit$family$code != 0 && !fit$family$ordinal
    fam <- fit$family
    bl <- bayes_lin(fit, L, off, level, if (resp) function(e) fam$linkinv(e) else NULL)
    tab <- data.frame(estimate = bl$estimate, std.error = bl$std.error, df = NA_real_, conf.low = bl$conf.low, conf.high = bl$conf.high,
                      statistic = NA_real_, p.value = NA_real_, pd = bl$pd)
    if (resp) scale <- "response"
    out <- cbind(rows, tab)
    return(structure(out, class = c("reg_means", "data.frame"), L = L, offset = off, vars = sp$vars, by = sp$by, scale = scale,
                     ddf = "posterior", vcov = vcov, cluster = cluster, level = level, family = fit$family, est_type = "mean"))
  }
  if (type == "response" && fit$family$code != 0 && !fit$family$ordinal) {
    fam <- fit$family; eta <- tab$estimate
    inv <- fam$linkinv; der <- fam$mu.eta
    if (isTRUE(bias_adjust)) {
      # second-order bias adjustment for averaging over a normal effect of SD sigma on the link scale (as emmeans):
      # g^-1(eta) + sigma^2 / 2 (g^-1)''(eta), its derivative for the SE, and the adjusted map for the CI limits
      sg <- if (!is.null(sigma)) sigma else if (length(fit$varcor)) sqrt(sum(vapply(fit$varcor, function(V) if ("(Intercept)" %in% colnames(V)) V["(Intercept)", "(Intercept)"] else 0, 0)))
            else stop("bias_adjust: give sigma, the SD of the effect averaged over on the link scale")
      d1 <- function(e) { h <- 1e-4 * pmax(1, abs(e)); (fam$mu.eta(e + h) - fam$mu.eta(e - h)) / (2 * h) }
      d2 <- function(e) { h <- 1e-3 * pmax(1, abs(e)); (fam$mu.eta(e + h) - 2 * fam$mu.eta(e) + fam$mu.eta(e - h)) / h^2 }
      if (fam$link == "log") { d1 <- exp; d2 <- exp }
      if (fam$link == "logit") { d1 <- function(e) { p <- stats::plogis(e); p * (1 - p) * (1 - 2 * p) }
                                 d2 <- function(e) { p <- stats::plogis(e); p * (1 - p) * (1 - 6 * p + 6 * p^2) } }
      if (fam$link == "identity") { d1 <- d2 <- function(e) 0 * e }
      if (fam$link == "probit") { d1 <- function(e) -e * stats::dnorm(e); d2 <- function(e) (e^2 - 1) * stats::dnorm(e) }
      if (fam$link == "cloglog") { d1 <- function(e) { m <- exp(e - exp(e)); m * (1 - exp(e)) }; d2 <- function(e) { m <- exp(e - exp(e)); m * ((1 - exp(e))^2 - exp(e)) } }
      if (fam$link == "inverse") { d1 <- function(e) 2 / e^3; d2 <- function(e) -6 / e^4 }
      if (fam$link == "sqrt") { d1 <- function(e) 0 * e + 2; d2 <- function(e) 0 * e }
      inv <- function(e) fam$linkinv(e) + sg^2 / 2 * d1(e); der <- function(e) fam$mu.eta(e) + sg^2 / 2 * d2(e)
      attr(tab, "sigma") <- sg
    }
    tab$estimate <- inv(eta); tab$std.error <- abs(der(eta)) * tab$std.error
    lo <- inv(tab$conf.low); hi <- inv(tab$conf.high); tab$conf.low <- pmin(lo, hi); tab$conf.high <- pmax(lo, hi)
    scale <- "response"
  }
  out <- cbind(rows, tab)
  structure(out, class = c("reg_means", "data.frame"), L = L, offset = off, vars = sp$vars, by = sp$by, scale = scale,
            ddf = es$ddf, vcov = vcov, cluster = cluster, level = level, family = fit$family, est_type = "mean")
}

ordinal_mean_prob <- function(fit, g, key, Wm, rows, level) {
  pl <- fixed_design(fit, g); X <- pl$X
  th <- fit$thresholds; b <- fit$beta; K <- length(th) + 1
  V <- fit$vcov_beta_thresholds
  pfun <- function(par) { tt <- par[seq_along(th)]; bb <- par[length(th) + seq_along(b)]
    fit2 <- fit; fit2$thresholds <- stats::setNames(tt, names(th)); P <- ordinal_probs(fit2, drop(X %*% bb) + pl$offset)
    as.vector(t(Wm) %*% P) }
  par <- c(th, b); est <- pfun(par)
  J <- vapply(seq_along(par), function(j) { h <- 1e-6 * max(1, abs(par[j])); a <- bb <- par; a[j] <- a[j] + h; bb[j] <- bb[j] - h; (pfun(a) - pfun(bb)) / (2 * h) }, est)
  se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); z <- stats::qnorm(1 - (1 - level) / 2)
  nr <- nrow(rows)
  out <- cbind(rows[rep(seq_len(nr), K), , drop = FALSE], category = factor(rep(fit$ylevels, each = nr), levels = fit$ylevels),
               estimate = est, std.error = se, conf.low = pmax(est - z * se, 0), conf.high = pmin(est + z * se, 1))
  rownames(out) <- NULL
  structure(out, class = c("reg_means", "data.frame"), scale = "probability", vars = names(rows), by = character(0), level = level,
            ddf = "asymptotic", vcov = "model", family = fit$family, est_type = "prob")
}

#' Slopes (trends) of a numeric predictor, by factor levels
#'
#' @param fit an regfit
#' @param var name of the numeric predictor
#' @param by formula or character vector of factors within which slopes are estimated
#' @param at,ddf,vcov,cluster,level as in reg_means
#' @export
reg_slopes <- function(fit, var, by = NULL, at = list(), ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95) {
  vcov <- vtype_resolve(fit, vcov)
  byv <- if (is.null(by)) character(0) else if (inherits(by, "formula")) all.vars(by) else by
  d <- fit$frame$data
  if (is_factorish(d[[var]])) stop("'", var, "' is not numeric")
  x0 <- if (!is.null(at[[var]])) at[[var]] else mean(d[[var]])
  h <- 1e-4 * max(1, stats::sd(d[[var]]))
  a1 <- at; a1[[var]] <- x0 + h; a2 <- at; a2[[var]] <- x0 - h
  e1 <- reg_means(fit, if (length(byv)) stats::reformulate(byv) else ~ 1, a1, "link", ddf, vcov, cluster, level)
  e2 <- reg_means(fit, if (length(byv)) stats::reformulate(byv) else ~ 1, a2, "link", ddf, vcov, cluster, level)
  L <- (attr(e1, "L") - attr(e2, "L")) / (2 * h)
  es <- eff_setup(fit, ddf, vcov, cluster)
  tab <- lin_table(fit, es, L, 0, level)
  crit <- ifelse(is.finite(tab$df), stats::qt(1 - (1 - level) / 2, tab$df), stats::qnorm(1 - (1 - level) / 2))
  tab$conf.low <- tab$estimate - crit * tab$std.error; tab$conf.high <- tab$estimate + crit * tab$std.error
  tab$statistic <- tab$estimate / tab$std.error
  tab$p.value <- ifelse(is.finite(tab$df), 2 * stats::pt(-abs(tab$statistic), tab$df), 2 * stats::pnorm(-abs(tab$statistic)))
  rows <- as.data.frame(e1)[, byv, drop = FALSE]
  if (!length(byv)) rows <- data.frame(row.names = 1)
  out <- cbind(rows, tab); rownames(out) <- NULL
  structure(out, class = c("reg_means", "data.frame"), L = L, offset = rep(0, nrow(L)), vars = byv, by = character(0), scale = "link",
            ddf = es$ddf, vcov = vcov, cluster = cluster, level = level, family = fit$family, est_type = paste0("slope of ", var), slope_var = var)
}

# ---- contrast coefficient matrices (rows = contrasts, columns = levels) ----------------------------
contrast_matrix <- function(levs, method = "pairwise", ref = 1) {
  k <- length(levs)
  if (is.numeric(ref) && length(ref) == 1) ref_i <- ref else ref_i <- match(ref, levs)
  if (is.na(ref_i)) stop("reference level '", ref, "' not found")
  if (is.list(method)) { M <- do.call(rbind, method); colnames(M) <- levs; if (is.null(rownames(M))) rownames(M) <- names(method); return(M) }
  if (is.matrix(method)) { if (ncol(method) != k) method <- t(method); colnames(method) <- levs; return(method) }
  pairs <- function(rev = FALSE) {
    out <- list(); nm <- character(0)
    for (i in seq_len(k - 1)) for (j in (i + 1):k) { v <- numeric(k)
      if (rev) { v[j] <- 1; v[i] <- -1; nm <- c(nm, paste(levs[j], "-", levs[i])) } else { v[i] <- 1; v[j] <- -1; nm <- c(nm, paste(levs[i], "-", levs[j])) }
      out[[length(out) + 1]] <- v }
    M <- do.call(rbind, out); dimnames(M) <- list(nm, levs); M }
  M <- switch(method,
    pairwise = pairs(FALSE), revpairwise = pairs(TRUE),
    trt.vs.ctrl = , dunnett = { o <- setdiff(seq_len(k), ref_i); M <- matrix(0, length(o), k); M[cbind(seq_along(o), o)] <- 1; M[, ref_i] <- -1
      dimnames(M) <- list(paste(levs[o], "-", levs[ref_i]), levs); M },
    consec = { M <- matrix(0, k - 1, k); for (i in seq_len(k - 1)) { M[i, i + 1] <- 1; M[i, i] <- -1 }
      dimnames(M) <- list(paste(levs[-1], "-", levs[-k]), levs); M },
    eff = { M <- diag(k) - 1 / k; dimnames(M) <- list(paste(levs, "effect"), levs); M },
    del.eff = { M <- diag(k) * (1 + 1 / (k - 1)) - 1 / (k - 1); dimnames(M) <- list(paste(levs, "- others"), levs); M },
    poly = { P <- stats::poly(seq_len(k), min(6, k - 1)); M <- apply(P, 2, function(con) { pos <- which(con > 0.01); con <- con / min(con[pos])
      z <- max(abs(con - round(con))); while (z > 0.05) { con <- con / z; z <- max(abs(con - round(con))) }; round(con) })
      M <- t(M); dimnames(M) <- list(c("linear", "quadratic", "cubic", "quartic", paste("degree", 5:20))[seq_len(nrow(M))], levs); M },
    identity = { M <- diag(k); dimnames(M) <- list(levs, levs); M },
    stop("unknown contrast method: ", method))
  M
}
default_adjust <- function(method) if (is.list(method) || is.matrix(method)) "none" else
  switch(method, pairwise = , revpairwise = "tukey", trt.vs.ctrl = , dunnett = "mvt", consec = "mvt", poly = "none",
         eff = , del.eff = "fdr", identity = "none", "none")

# multiplicity adjustment of p values and the critical value for CIs within one family
adjust_family <- function(tstat, df, adjust, nmeans, Lc, V, level, pairwise_family) {
  k <- length(tstat); praw <- ifelse(is.finite(df), 2 * stats::pt(-abs(tstat), df), 2 * stats::pnorm(-abs(tstat)))
  qn <- function(pr) ifelse(is.finite(df), stats::qt(pr, df), stats::qnorm(pr))
  if (adjust == "tukey" && !pairwise_family) adjust <- "sidak"
  if (adjust == "dunnett") adjust <- "mvt"            # Dunnett's procedure is the multivariate t of the contrasts
  if (k <= 1 && adjust != "scheffe") adjust <- "none"
  dfi <- ifelse(is.finite(df), df, 1e6)
  ci_adj <- adjust
  out <- switch(adjust,
    none = list(p = praw, crit = qn(1 - (1 - level) / 2)),
    tukey = list(p = stats::ptukey(abs(tstat) * sqrt(2), nmeans, dfi, lower.tail = FALSE), crit = stats::qtukey(level, nmeans, dfi) / sqrt(2)),
    sidak = list(p = pmin(1, 1 - (1 - praw)^k), crit = qn((1 + level^(1 / k)) / 2)),
    bonferroni = list(p = pmin(1, praw * k), crit = qn(1 - (1 - level) / (2 * k))),
    scheffe = { r <- qr(Lc)$rank; list(p = stats::pf(tstat^2 / r, r, dfi, lower.tail = FALSE), crit = sqrt(r * stats::qf(level, r, dfi))) },
    mvt = {
      S <- Lc %*% V %*% t(Lc); R <- stats::cov2cor(S); dfm <- if (all(!is.finite(df))) 0 else max(1, round(mean(df[is.finite(df)])))
      pv <- vapply(abs(tstat), function(t) 1 - pmvt_sym(t, R, dfm), 0)
      cr <- qmvt_two_sided(level, R, dfm)
      list(p = pmin(1, pmax(pv, 0)), crit = rep(cr, k)) },
    { ci_adj <- "bonferroni"; list(p = stats::p.adjust(praw, adjust), crit = qn(1 - (1 - level) / (2 * k))) })
  out$ci_adjust <- ci_adj; out$adjust <- adjust
  out
}
# One-factor correlation R_ij = lambda_i lambda_j (i != j), as in treatment-versus-control comparisons of a one-way
# layout: the lambdas, or NULL when R is not of that form
one_factor <- function(R, tol = 1e-10) {
  k <- nrow(R); if (k < 2) return(NULL)
  if (k == 2) { l <- sqrt(abs(R[1, 2])); return(c(l, sign(R[1, 2]) * l)) }
  lam <- numeric(k)
  for (i in seq_len(k)) { o <- setdiff(seq_len(k), i); j <- o[1]; m <- o[2]
    if (abs(R[j, m]) < 1e-300) return(NULL)
    v <- R[i, j] * R[i, m] / R[j, m]; if (v < 0) return(NULL); lam[i] <- sqrt(v) }
  sg <- sign(R[1, ]); sg[1] <- 1; sg[sg == 0] <- 1; lam <- lam * sg
  M <- outer(lam, lam); diag(M) <- 1
  if (max(abs(M - R)) > tol || any(abs(lam) >= 1 - 1e-12)) return(NULL)
  lam
}
# P(a <= T <= b) for a one-factor correlation: X_i = lambda_i Z + sqrt(1 - lambda_i^2) e_i, so the probability is a
# two-dimensional integral (over Z and, for the t, the scale s = sqrt(chi2_df / df)) of a product of normal
# probabilities, by Gauss-Hermite quadrature on normal scores (nodes doubled until two rules agree to 1e-12)
pmvt_factor <- function(a, b, lam, df) {
  sq <- sqrt(1 - lam^2); prev <- NA
  for (K in c(48, 96, 192, 384)) {
    g <- gh_normal(K)
    s <- if (df > 0) { lp <- stats::pnorm(g$z, log.p = TRUE); lq <- stats::pnorm(g$z, lower.tail = FALSE, log.p = TRUE)
      sqrt(ifelse(g$z < 0, stats::qchisq(lp, df, log.p = TRUE), stats::qchisq(lq, df, lower.tail = FALSE, log.p = TRUE)) / df) } else 1
    ws <- if (df > 0) g$w else 1
    tot <- 0
    for (r in seq_along(s)) {
      pr <- rep(1, K)
      for (i in seq_along(lam)) pr <- pr * (stats::pnorm((b[i] * s[r] - lam[i] * g$z) / sq[i]) - stats::pnorm((a[i] * s[r] - lam[i] * g$z) / sq[i]))
      tot <- tot + ws[r] * sum(g$w * pr)
    }
    if (!is.na(prev) && abs(tot - prev) < 1e-12) return(tot)
    prev <- tot
  }
  tot
}
# P(-c <= T_i <= c for all i): the factor quadrature when it applies, else the lattice rule
pmvt_sym <- function(c, R, df, abseps = 1e-4) {
  k <- nrow(R); lam <- one_factor(R)
  if (!is.null(lam)) pmvt_factor(rep(-c, k), rep(c, k), lam, df) else pmvt_cpp(rep(-c, k), rep(c, k), R, df, abseps)[1]
}
# the two-sided equicoordinate quantile of the multivariate t (normal for df = 0): P(|T_i| <= c for all i) = level
qmvt_two_sided <- function(level, R, df) {
  k <- nrow(R); exact <- !is.null(one_factor(R))
  f <- function(c) pmvt_sym(c, R, df, 2e-5) - level
  q1 <- if (df > 0) stats::qt((1 + level) / 2, df) else stats::qnorm((1 + level) / 2)          # the one-variable bound
  qk <- if (df > 0) stats::qt(1 - (1 - level) / (2 * k), df) else stats::qnorm(1 - (1 - level) / (2 * k))   # Bonferroni
  if (k == 1) return(q1)
  stats::uniroot(f, c(q1, qk + 1e-8), tol = if (exact) 1e-10 else 1e-4)$root
}

#' Contrasts among estimated marginal means (or slopes)
#'
#' @param mtab an object from reg_means() or reg_slopes()
#' @param fit the model
#' @param method "pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly", "eff", "del.eff", a
#'   named list of coefficient vectors, or a matrix; for interaction contrasts a vector of methods,
#'   one per factor
#' @param interaction logical: contrasts of contrasts across the factors in the specs
#' @param ref reference level for trt.vs.ctrl
#' @param adjust "tukey", "dunnett" (the multivariate t of the contrasts, as "mvt"), "mvt", "sidak", "bonferroni", "holm", "hochberg", "hommel",
#'   "fdr", "BY", "scheffe", "none" (default depends on method)
#' @param type "link" or "response" (ratios / odds ratios for log / logit links)
#' @param level confidence level
#' @export
reg_contrasts <- function(mtab, fit, method = "pairwise", interaction = FALSE, ref = 1, adjust = NULL, type = c("link", "response"), level = NULL) {
  type <- match.arg(type)
  if (is.null(level)) level <- attr(mtab, "level")
  L <- attr(mtab, "L"); vars <- attr(mtab, "vars"); byv <- attr(mtab, "by")
  es <- eff_setup(fit, attr(mtab, "ddf"), attr(mtab, "vcov"), NULL)
  if (attr(mtab, "vcov") != "model" && !identical(fit$type, "gee")) es <- eff_setup(fit, attr(mtab, "ddf"), attr(mtab, "vcov"), attr(mtab, "cluster"))
  tab <- as.data.frame(mtab)
  grp <- if (length(byv)) interaction(tab[byv], drop = TRUE, lex.order = FALSE) else factor(rep(1, nrow(tab)))
  res <- list(); Ls <- list()
  for (gl in levels(grp)) {
    idx <- which(grp == gl); sub <- tab[idx, , drop = FALSE]
    if (interaction && length(vars) >= 2) {
      meth <- rep(if (is.list(method)) list(method) else as.list(method), length.out = length(vars))
      Ms <- lapply(seq_along(vars), function(j) { lv <- levels(factor(sub[[vars[j]]], levels = unique(sub[[vars[j]]])))
        contrast_matrix(lv, meth[[j]], ref) })
      C <- Ms[[1]]; labs <- data.frame(rownames(Ms[[1]])); names(labs) <- paste0(vars[1], "_contrast")
      for (j in seq_along(Ms)[-1]) {
        C <- kronecker(Ms[[j]], C)
        lab2 <- expand.grid(a = seq_len(nrow(labs)), b = seq_len(nrow(Ms[[j]])))
        labs <- cbind(labs[lab2$a, , drop = FALSE], stats::setNames(data.frame(rownames(Ms[[j]])[lab2$b]), paste0(vars[j], "_contrast")))
      }
      cl <- do.call(paste, c(labs, sep = " x ")); fam_pw <- FALSE
      adj0 <- if (is.null(adjust)) "none" else adjust
      cnames <- labs; rownames(cnames) <- NULL
    } else {
      lv <- if (length(vars)) do.call(paste, c(sub[vars], sep = " ")) else "overall"
      C <- contrast_matrix(lv, method, ref); cl <- rownames(C)
      fam_pw <- is.character(method) && method %in% c("pairwise", "revpairwise")
      adj0 <- if (is.null(adjust)) default_adjust(method) else adjust
      cnames <- data.frame(contrast = cl)
    }
    Lc <- C %*% L[idx, , drop = FALSE]
    if (identical(fit$type, "bayes")) {
      ratio <- type == "response" && fit$family$code != 0 && fit$family$link %in% c("log", "logit") && !fit$family$ordinal && attr(mtab, "est_type") == "mean"
      bl <- bayes_lin(fit, Lc, 0, level, if (ratio) exp else NULL)
      out <- data.frame(cnames, estimate = bl$estimate, std.error = bl$std.error, conf.low = bl$conf.low, conf.high = bl$conf.high, pd = bl$pd,
                        check.names = FALSE, row.names = NULL)
      if (length(byv)) { bb <- sub[rep(1, nrow(Lc)), byv, drop = FALSE]; rownames(bb) <- NULL; out <- cbind(bb, out) }
      res[[gl]] <- out; Ls[[gl]] <- Lc
      next
    }
    lt <- lin_table(fit, es, Lc, 0, level)
    stat <- lt$estimate / lt$std.error
    aj <- adjust_family(stat, lt$df, adj0, length(idx), Lc, es$V, level, fam_pw)
    out <- data.frame(cnames, lt, statistic = stat, p.value = aj$p, conf.low = lt$estimate - aj$crit * lt$std.error,
                      conf.high = lt$estimate + aj$crit * lt$std.error, adjust = aj$adjust, check.names = FALSE, row.names = NULL)
    if (length(byv)) { bb <- sub[rep(1, nrow(Lc)), byv, drop = FALSE]; rownames(bb) <- NULL; out <- cbind(bb, out) }
    res[[gl]] <- out; Ls[[gl]] <- Lc
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  scale <- "link"
  if (identical(fit$type, "bayes")) {
    if (type == "response" && fit$family$code != 0 && fit$family$link %in% c("log", "logit") && !fit$family$ordinal && attr(mtab, "est_type") == "mean")
      scale <- if (fit$family$link == "log") "ratio" else "odds ratio"
    return(structure(out, class = c("reg_contrasts", "data.frame"), L = do.call(rbind, Ls), scale = scale, level = level, ddf = "posterior",
                     vcov = attr(mtab, "vcov"), est_type = attr(mtab, "est_type"), interaction = interaction))
  }
  if (type == "response" && fit$family$code != 0 && fit$family$link %in% c("log", "logit") && !fit$family$ordinal && attr(mtab, "est_type") == "mean") {
    for (v in c("estimate", "conf.low", "conf.high")) out[[v]] <- exp(out[[v]])
    out$std.error <- out$estimate * out$std.error
    scale <- if (fit$family$link == "log") "ratio" else "odds ratio"
  }
  structure(out, class = c("reg_contrasts", "data.frame"), L = do.call(rbind, Ls), scale = scale, level = level, ddf = attr(mtab, "ddf"),
            vcov = attr(mtab, "vcov"), est_type = attr(mtab, "est_type"), interaction = interaction)
}

#' Effects: marginal means, slopes and contrasts in one call
#'
#' The specs formula says what to compare:
#'   ~ A               marginal means of A and all pairwise differences
#'   ~ A | B           means of A within each level of B and simple pairwise effects of A
#'   ~ A * B           cell means, simple effects in both directions and interaction contrasts
#'                     (differences of differences)
#'   ~ x | A           slope of the numeric predictor x within each level of A, and pairwise
#'                     differences between slopes
#' @param object an regfit
#' @param specs formula (see above)
#' @param contrast contrast method (see reg_contrasts); "none" for means only
#' @param ref reference level for trt.vs.ctrl
#' @param at values for covariates (numeric covariates are held at their means otherwise)
#' @param type "link" (default) or "response": back-transformed means, ratios / odds ratios
#' @param ddf "Satterthwaite", "Kenward-Roger", "between-within", "residual", "asymptotic"
#' @param vcov "model", "CR0" or "CR1"
#' @param cluster cluster for robust covariance
#' @param adjust multiplicity adjustment (default depends on the contrast method)
#' @param level confidence level
#' @param weights "equal" or "proportional" averaging over other factors
#' @param ... unused
#' @export
effects.regfit <- function(object, specs, contrast = "pairwise", ref = 1, at = list(), type = c("link", "response", "prob"),
                          ddf = NULL, vcov = NULL, cluster = NULL, adjust = NULL, level = 0.95, weights = "equal", ...) {
  vcov <- vtype_resolve(object, vcov)
  type <- match.arg(type); fit <- object
  sp <- parse_specs(specs); d <- fit$frame$data
  allv <- c(sp$vars, sp$by)
  bad <- setdiff(allv, model_vars(fit)); if (length(bad)) stop("not in the model: ", paste(bad, collapse = ", "))
  num <- sp$vars[!vapply(sp$vars, function(v) is_factorish(d[[v]]), NA)]
  out <- list(specs = specs, type = type)
  if (length(num)) {
    if (length(num) > 1) stop("one numeric predictor at a time for slopes")
    facs <- c(setdiff(sp$vars, num), sp$by)
    sl <- reg_slopes(fit, num, facs, at, ddf, vcov, cluster, level)
    out$slopes <- sl
    if (contrast != "none" && nrow(sl) > 1) {
      inner <- setdiff(sp$vars, num)
      attr(sl, "vars") <- if (length(inner)) inner else facs; attr(sl, "by") <- if (length(inner)) sp$by else character(0)
      out$contrasts <- reg_contrasts(sl, fit, contrast, FALSE, ref, adjust, "link", level)
    }
    out$kind <- "slopes"
  } else {
    em <- reg_means(fit, specs, at, type, ddf, vcov, cluster, level, weights)
    out$means <- em; out$kind <- "means"
    if (type == "prob") { class(out) <- "reg_effects"; return(out) }
    mtabL <- em; attr(mtabL, "scale") <- "link"
    if (contrast != "none") {
      if (length(sp$vars) >= 2 && !length(sp$by)) {
        # factorial specs: simple effects of each factor within the others, and interaction contrasts
        out$simple <- list()
        for (v in sp$vars) {
          e2 <- mtabL; attr(e2, "vars") <- v; attr(e2, "by") <- setdiff(sp$vars, v)
          o <- order(interaction(as.data.frame(em)[setdiff(sp$vars, v)], drop = TRUE, lex.order = FALSE))
          out$simple[[paste(v, "within", paste(setdiff(sp$vars, v), collapse = ":"))]] <- reg_contrasts(e2, fit, contrast, FALSE, ref, adjust, type, level)
        }
        out$interaction <- reg_contrasts(mtabL, fit, if (contrast %in% c("pairwise", "revpairwise")) "pairwise" else contrast, TRUE, ref, adjust, type, level)
        jt <- tryCatch(anova(fit, ddf = ddf, vcov = vcov, cluster = cluster), error = function(e) NULL)
        if (!is.null(jt)) { keep <- jt$term %in% unlist(lapply(seq_along(sp$vars), function(m) utils::combn(sp$vars, m, paste, collapse = ":")))
          out$joint <- jt[keep, , drop = FALSE] }
      } else if (nrow(mtabL) > 1 || length(sp$by)) {
        out$contrasts <- reg_contrasts(mtabL, fit, contrast, FALSE, ref, adjust, type, level)
      }
    }
  }
  out$fit_info <- list(family = fit$family, title = model_title(fit))
  class(out) <- "reg_effects"
  out
}

fmt_tab <- function(x, digits = 4) {
  y <- as.data.frame(x)
  if (identical(attr(x, "ddf"), "posterior")) y <- y[, setdiff(names(y), c("df", "statistic", "p.value", "adjust")), drop = FALSE]
  for (v in names(y)) if (is.numeric(y[[v]])) {
    if (v == "p.value") y[[v]] <- fmt_p(y[[v]])
    else if (v == "df") y[[v]] <- ifelse(is.finite(y[[v]]), sprintf("%.1f", y[[v]]), "Inf")
    else y[[v]] <- signif(y[[v]], digits)
  }
  if (all(y$df == "Inf")) y$df <- NULL
  y
}

#' @export
print.reg_means <- function(x, digits = 4, ...) {
  if (identical(attr(x, "ddf"), "posterior")) {
    cat(sprintf("%s (%s scale; posterior means, SDs and %g%% credible intervals; pd = probability of direction on the link scale)\n",
                if (identical(attr(x, "est_type"), "mean")) "Marginal means" else paste0("Posterior ", attr(x, "est_type")), attr(x, "scale"), 100 * attr(x, "level")))
    print(fmt_tab(x, digits), row.names = FALSE); return(invisible(x))
  }
  lab <- c(satterthwaite = "Satterthwaite", `kenward-roger` = "Kenward-Roger", `kenward-roger-observed` = "Kenward-Roger (observed information)", `between-within` = "between-within",
           residual = "residual", asymptotic = "asymptotic")[attr(x, "ddf")]
  cat(sprintf("%s (%s scale; %s df; %g%% CI)\n", if (identical(attr(x, "est_type"), "mean")) "Marginal means" else
    if (identical(attr(x, "est_type"), "prob")) "Estimated category probabilities" else paste0("Estimated ", attr(x, "est_type")),
    attr(x, "scale"), lab, 100 * attr(x, "level")))
  print(fmt_tab(x, digits), row.names = FALSE)
  invisible(x)
}
#' @export
print.reg_contrasts <- function(x, digits = 4, ...) {
  if (identical(attr(x, "ddf"), "posterior")) {
    cat(sprintf("Contrasts (%s scale; posterior means, SDs and %g%% credible intervals; pd = probability of direction)\n", attr(x, "scale"), 100 * attr(x, "level")))
    print(fmt_tab(x, digits), row.names = FALSE); return(invisible(x))
  }
  adj <- unique(x$adjust)
  cat(sprintf("Contrasts (%s scale; p and CI adjusted: %s)\n", attr(x, "scale"), paste(adj, collapse = ", ")))
  y <- fmt_tab(x, digits); y$adjust <- NULL
  print(y, row.names = FALSE)
  invisible(x)
}
#' @export
print.reg_effects <- function(x, ...) {
  if (!is.null(x$means)) print(x$means)
  if (!is.null(x$slopes)) print(x$slopes)
  if (!is.null(x$contrasts)) { cat("\n"); print(x$contrasts) }
  if (!is.null(x$simple)) for (nm in names(x$simple)) { cat("\nSimple effects:", nm, "\n"); print(x$simple[[nm]]) }
  if (!is.null(x$interaction)) { cat("\nInteraction contrasts (differences of differences)\n"); print(x$interaction) }
  if (!is.null(x$joint)) { cat("\n"); print(x$joint) }
  invisible(x)
}
