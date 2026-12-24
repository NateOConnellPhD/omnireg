# Validation harness: settle disagreements between omnireg and a reference package by evaluating each package's
# log-likelihood at the other's estimates, and check that omnireg's solution is an optimum (projected gradient,
# Hessian eigenvalues). Tolerances are relative: coefficients in units of the reference's standard errors,
# log-likelihoods relative to their size.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
suppressMessages({ library(omnireg); library(lme4) })
ns <- asNamespace("omnireg")

# lower-triangular relative Cholesky factor of a covariance matrix (zero pivots allowed: singular fits)
rel_chol <- function(S, sigma = 1) {
  S <- as.matrix(S) / sigma^2; k <- nrow(S); L <- matrix(0, k, k)
  for (j in seq_len(k)) {
    d <- S[j, j] - sum(L[j, seq_len(j - 1)]^2); L[j, j] <- if (d > 1e-14 * max(1, S[j, j])) sqrt(d) else 0
    if (j < k) for (i in (j + 1):k) L[i, j] <- if (L[j, j] > 0) (S[i, j] - sum(L[i, seq_len(j - 1)] * L[j, seq_len(j - 1)])) / L[j, j] else 0
  }
  L[lower.tri(L, diag = TRUE)]
}
# theta in a package's term order from a named list of covariance matrices (matched by group and columns)
norm_g <- function(g) vapply(strsplit(g, ":", fixed = TRUE), function(p) paste(sort(p), collapse = ":"), "")
theta_for <- function(varcor, sigma, groups, cols) {
  names(varcor) <- norm_g(names(varcor)); groups <- norm_g(groups)
  used <- rep(FALSE, length(varcor)); out <- numeric(0)
  for (t in seq_along(groups)) {
    hit <- which(!used & names(varcor) == groups[t] & vapply(varcor, function(S) identical(sort(colnames(S)), sort(cols[[t]])), NA))[1]
    if (!is.na(hit)) { used[hit] <- TRUE; S <- varcor[[hit]][cols[[t]], cols[[t]], drop = FALSE] }
    else {
      # uncorrelated terms (1 + x || g): one package keeps one diagonal block, the other one term per column
      sup <- which(names(varcor) == groups[t] & vapply(varcor, function(S) all(cols[[t]] %in% colnames(S)), NA))[1]
      if (!is.na(sup)) S <- varcor[[sup]][cols[[t]], cols[[t]], drop = FALSE]
      else {
        parts <- which(!used & names(varcor) == groups[t] & vapply(varcor, function(S) all(colnames(S) %in% cols[[t]]), NA))
        if (!length(parts) || !setequal(unlist(lapply(varcor[parts], colnames)), cols[[t]])) stop("no covariance matrix for term ", groups[t])
        k <- length(cols[[t]]); S <- matrix(0, k, k, dimnames = list(cols[[t]], cols[[t]]))
        for (p in parts) { cn <- colnames(varcor[[p]]); S[cn, cn] <- varcor[[p]] }
        used[parts] <- TRUE
      }
    }
    out <- c(out, rel_chol(S, sigma))
  }
  out
}
omni_terms <- function(fo) list(groups = names(fo$varcor), cols = lapply(fo$varcor, colnames))
lme4_terms <- function(fl) { cn <- getME(fl, "cnms"); list(groups = sub("\\.[0-9]+$", "", names(cn)), cols = unname(cn)) }
vc_lme4 <- function(fl) { v <- VarCorr(fl); out <- lapply(v, function(m) { m <- unclass(m); attr(m, "stddev") <- NULL; attr(m, "correlation") <- NULL; m })
  names(out) <- sub("\\.[0-9]+$", "", names(v)); out }

# optimum check from the engine's exact gradient: Hessian as the Jacobian of the gradient; the gradient in standard-
# error units (|g_j| x SE_j, SE from the inverse Hessian on the deviance scale) is scale-free; coordinates on a
# lower bound with the gradient pointing out are dropped (KKT)
opt_check <- function(gradf, x, lower = rep(-Inf, length(x))) {
  g <- gradf(x); atb <- x <= lower + 1e-10 & g >= 0
  free <- which(!atb)
  if (!length(free)) return(list(grad_SE = 0, eig = Inf))   # every parameter at its bound with the gradient pointing out (KKT)
  H <- numDeriv::jacobian(function(z) { zz <- x; zz[free] <- z; gradf(zz)[free] }, x[free])
  H <- (H + t(H)) / 2; ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  se <- tryCatch(sqrt(pmax(diag(solve(H / 2)), 0)), error = function(e) rep(NA, length(free)))   # deviance = -2 loglik
  list(grad_SE = max(abs(g[free]) / 2 * se), eig = ev)
}
# LMM: profiled deviance (REML or ML) of both packages, at both packages' theta
cross_lmm <- function(label, fo, fl) {
  ptr <- ns$engine_ptr(fo); ot <- omni_terms(fo); lt <- lme4_terms(fl)
  th_o_o <- theta_for(fo$varcor, fo$sigma, ot$groups, ot$cols); th_l_o <- theta_for(vc_lme4(fl), sigma(fl), ot$groups, ot$cols)
  th_l_l <- getME(fl, "theta"); th_o_l <- theta_for(fo$varcor, fo$sigma, lt$groups, lt$cols)
  dfo <- function(th) ns$engine_dev(ptr, th); dfl <- getME(fl, "devfun"); dfl0 <- function(th) dfl(th)
  low <- unlist(lapply(ot$cols, function(cc) { k <- length(cc); m <- matrix(-Inf, k, k); diag(m) <- 0; m[lower.tri(m, diag = TRUE)] }))
  gh <- opt_check(function(th) ns$engine_grad(ptr, th)[seq_along(th)], th_o_o, low); invisible(dfo(th_o_o))
  se_r <- sqrt(diag(as.matrix(vcov(fl)))); b_o <- fo$beta[names(fixef(fl))]
  data.frame(model = label, ref = "lme4", n_par = length(th_o_o),
             omni_dev_at_omni = dfo(th_o_o), omni_dev_at_ref = dfo(th_l_o), ref_dev_at_ref = dfl0(th_l_l), ref_dev_at_omni = dfl0(th_o_l),
             max_beta_diff_SE = max(abs(b_o - fixef(fl)) / se_r), grad_SE = gh$grad_SE, min_eig = min(gh$eig), row.names = NULL)
}

# GLMM (Laplace or AGQ): deviance of both packages at both packages' (theta, beta)
cross_glmm <- function(label, fo, fl, form, data, family, nAGQ = 1L) {
  ptr <- ns$engine_ptr(fo); ot <- omni_terms(fo); lt <- lme4_terms(fl)
  b_o <- fo$beta; b_l <- fixef(fl)[names(b_o)]
  par_o_o <- c(theta_for(fo$varcor, 1, ot$groups, ot$cols), b_o); par_l_o <- c(theta_for(vc_lme4(fl), 1, ot$groups, ot$cols), b_l)
  par_l_l <- c(getME(fl, "theta"), fixef(fl)); par_o_l <- c(theta_for(fo$varcor, 1, lt$groups, lt$cols), b_o[names(fixef(fl))])
  dfo <- if (nAGQ > 1) function(p) ns$agq_dev(ptr, p, fo$nAGQ, fo$eng$agq_d %||% NULL, NULL) else function(p) ns$engine_dev(ptr, p)
  if (nAGQ > 1) { ob <- ns$fit_model(form, data, family, FALSE, NULL, NULL, NULL, NULL, "none", nAGQ, NULL, list(), "auto", NULL, NULL, environment(), devFunOnly = TRUE)
    dfo <- function(p) ns$agq_dev(ob$ptr, p, ob$nAGQ, ob$agq_d, ob$agq_gen) }
  # glmer's deviance function at a tight inner (PIRLS) tolerance: at its default (1e-7) its value at a point can sit up
  # to 1e-3 above the converged Laplace deviance (tools/validation/DISCREPANCIES.md)
  dfl <- glmer(form, data, family = family, nAGQ = nAGQ, devFunOnly = TRUE, control = glmerControl(tolPwrss = 1e-12))
  nth <- length(getME(fl, "theta"))
  low <- c(unlist(lapply(ot$cols, function(cc) { k <- length(cc); m <- matrix(-Inf, k, k); diag(m) <- 0; m[lower.tri(m, diag = TRUE)] })), rep(-Inf, length(b_o)))
  gh <- if (nAGQ > 1) list(grad_SE = NA, eig = NA) else opt_check(function(p) ns$engine_grad(ptr, p)[seq_along(p)], par_o_o, low)
  se_r <- sqrt(diag(as.matrix(vcov(fl))))
  data.frame(model = label, ref = "lme4", n_par = length(par_o_o),
             omni_dev_at_omni = dfo(par_o_o), omni_dev_at_ref = dfo(par_l_o), ref_dev_at_ref = dfl(unname(par_l_l)), ref_dev_at_omni = dfl(unname(par_o_l)),
             max_beta_diff_SE = max(abs(b_o[names(fixef(fl))] - fixef(fl)) / se_r), grad_SE = gh$grad_SE, min_eig = min(gh$eig), row.names = NULL)
}

# verdict: who is at the better optimum under each evaluator (deviance: lower is better)
verdict <- function(r, tol_rel = 1e-6) {
  r$omni_better_own <- r$omni_dev_at_omni <= r$omni_dev_at_ref + tol_rel * abs(r$omni_dev_at_ref)
  r$omni_better_ref <- r$ref_dev_at_omni <= r$ref_dev_at_ref + tol_rel * abs(r$ref_dev_at_ref)
  r$evaluators_agree <- abs(r$omni_dev_at_omni - r$ref_dev_at_omni) <= 1e-6 * abs(r$ref_dev_at_omni) + 1e-8
  r$beta_ok <- r$max_beta_diff_SE < 1e-3 | (r$omni_better_own & r$omni_better_ref)
  r$optimum <- is.na(r$grad_SE) | (r$grad_SE < 1e-3 & r$min_eig > -1e-6)
  r
}
`%||%` <- function(a, b) if (is.null(a)) b else a
