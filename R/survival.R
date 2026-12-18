# ---------------------------------------------------------------------------------------------
# Survival models. Cox proportional hazards (partial likelihood, Breslow or Efron ties, strata,
# counting-process data, weights, offsets, cluster-robust covariance) with random effects through
# the Laplace approximation of the integrated partial likelihood (coxme's method); the C++ core is
# src/cox.cpp. Parametric accelerated failure time models and censored regression go through the
# likelihood engine as the families in aft().
# ---------------------------------------------------------------------------------------------

#' Cox proportional hazards models
#'
#' `reg(Surv(time, status) ~ x + strata(s) + (1 | g), data)` fits a Cox model; a `Surv()` response
#' with no family gives `cox()`. The baseline hazard is left unspecified and the coefficients
#' maximize the partial likelihood. Random-effects terms (frailties, random slopes, any covariance
#' structure) are integrated out by the Laplace approximation of the partial likelihood, as coxme.
#'
#' Formula specials: `strata(...)` gives each stratum its own baseline hazard; `cluster(id)` gives
#' cluster-robust (sandwich) standard errors. `Surv(start, stop, event)` counting-process data give
#' time-varying covariates and delayed entry.
#'
#' @param ties "efron" (default, as coxph) or "breslow"
#' @return a family object for `reg()`
#' @export
cox <- function(ties = c("efron", "breslow")) {
  structure(list(family = "cox", link = "log", ties = match.arg(ties)), class = "family")
}

is_surv_lhs <- function(formula) {
  if (length(formula) < 3) return(FALSE)
  lhs <- formula[[2]]
  is.call(lhs) && deparse(lhs[[1]]) %in% c("Surv", "survival::Surv")
}

# split the right-hand side at top-level "+" and pull out the strata() / cluster() terms
split_specials <- function(formula, specials = c("strata", "cluster")) {
  split_plus <- function(e) if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) c(split_plus(e[[2]]), list(e[[3]])) else list(e)
  rhs <- formula[[3]]
  parts <- split_plus(rhs)
  is_sp <- function(e, nm) is.call(e) && deparse(e[[1]]) %in% c(nm, paste0("survival::", nm))
  out <- list()
  for (nm in specials) out[[nm]] <- Filter(function(e) is_sp(e, nm), parts)
  keep <- Filter(function(e) !any(vapply(specials, function(nm) is_sp(e, nm), NA)), parts)
  # a special inside an interaction is not supported
  bad <- vapply(keep, function(e) any(specials %in% all.names(e)), NA)
  if (any(bad)) stop("strata() and cluster() must be separate terms of the formula, not parts of an interaction")
  new_rhs <- if (length(keep)) Reduce(function(a, b) call("+", a, b), keep) else 1
  f2 <- formula; f2[[3]] <- new_rhs
  list(formula = f2, specials = out)
}

eval_specials <- function(sp, d, env) {
  ev <- new.env(parent = env)
  ev$strata <- function(..., sep = ", ") { a <- list(...); if (length(a) == 1) factor(a[[1]]) else interaction(a, sep = sep, drop = TRUE) }
  ev$cluster <- function(x) x
  lapply(sp, function(e) { e[[1]] <- as.name(sub("^survival::", "", deparse(e[[1]]))); eval(e, d, ev) })
}

# sparse Lambda = blockdiag(I_L (x) T) in the level-major layout of the random effects
lambda_sparse <- function(Ts, nlev, offs) {
  ii <- jj <- integer(0); xx <- numeric(0)
  for (t in seq_along(Ts)) {
    Tm <- Ts[[t]]; k <- nrow(Tm); L <- nlev[t]
    nz <- which(Tm != 0 & lower.tri(Tm, diag = TRUE), arr.ind = TRUE)
    if (!nrow(nz)) next
    base <- offs[t] + rep((seq_len(L) - 1L) * k, each = nrow(nz))
    ii <- c(ii, base + rep(nz[, 1], L)); jj <- c(jj, base + rep(nz[, 2], L)); xx <- c(xx, rep(Tm[nz], L))
  }
  q <- sum(vapply(seq_along(Ts), function(t) nrow(Ts[[t]]) * nlev[t], 0))
  Matrix::sparseMatrix(i = ii, j = jj, x = xx, dims = c(q, q))
}

surv_parts <- function(yr) {
  if (!inherits(yr, "Surv")) stop("the response must be a Surv() object")
  ty <- attr(yr, "type")
  if (ty == "right") list(start = rep(-Inf, nrow(yr)), stop = as.numeric(yr[, "time"]), status = as.integer(yr[, "status"]), type = ty)
  else if (ty == "counting") list(start = as.numeric(yr[, "start"]), stop = as.numeric(yr[, "stop"]), status = as.integer(yr[, "status"]), type = ty)
  else stop("Cox models take right-censored Surv(time, status) or counting-process Surv(start, stop, status) data; got type '", ty, "'")
}

#' Fine-Gray competing-risks regression
#'
#' `reg(Surv(time, cause) ~ x, data, family = fine_gray("relapse"))` fits the proportional
#' subdistribution hazards model of Fine and Gray (1999) for one cause of failure, where `cause` is a
#' factor whose first level means censored. Subjects who fail from a competing cause stay in the risk
#' set with inverse-probability-of-censoring weights: the data are expanded with
#' `survival::finegray()` and fitted as a weighted Cox model, so strata and random effects work as in
#' `cox()`. Standard errors are robust by subject (models without random effects).
#' @param cause the failure type of interest (a level of the status factor)
#' @param ties "efron" (default) or "breslow" (cmprsk::crr's estimating equations)
#' @export
fine_gray <- function(cause, ties = c("efron", "breslow")) {
  structure(list(family = "cox", link = "log", ties = match.arg(ties), cause = cause), class = "family")
}

fg_expand <- function(formula, data, family, weights, env) {
  ss <- split_specials(formula)
  lhs <- formula[[2]]
  d <- as.data.frame(data); d$.fgid <- seq_len(nrow(d))
  if (!is.null(weights)) d$.fgw <- weights
  rhs <- if (length(ss$specials$strata)) Reduce(function(a, b) call("+", a, b), c(list(quote(.fgid)), ss$specials$strata)) else quote(.fgid)
  ff <- stats::as.formula(call("~", lhs, rhs), env = env)
  yv <- eval(lhs, d, env)
  if (!inherits(yv, "Surv") || !attr(yv, "type") %in% c("mright", "mcounting"))
    stop("fine_gray(): the response must be Surv(time, status) with status a factor whose first level means censored")
  fg <- if (is.null(weights)) survival::finegray(ff, data = d, etype = family$cause, prefix = ".fg")
        else survival::finegray(ff, data = d, etype = family$cause, prefix = ".fg", weights = .fgw)
  cols <- setdiff(names(d), names(fg))
  fg <- cbind(fg, d[fg$.fgid, cols, drop = FALSE])
  f2 <- formula; f2[[2]] <- quote(Surv(.fgstart, .fgstop, .fgstatus))
  list(data = fg, formula = f2)
}

fit_cox <- function(formula, data, family, weights, offset, cov, control, contrasts, cl, env, start = NULL) {
  t0 <- as.numeric(Sys.time())
  if (!is.null(family$cause)) {
    if (!is.null(offset)) stop("fine_gray(): give offsets in the formula")
    fx <- fg_expand(formula, data, family, weights, env)
    fam2 <- family; fam2$cause <- NULL
    has_re <- any(vapply(rhs_terms(formula[[3]]), function(p) is_re_term(p$expr), NA))
    f2 <- fx$formula
    if (!has_re) f2[[3]] <- call("+", f2[[3]], quote(cluster(.fgid)))
    out <- fit_cox(f2, fx$data, fam2, fx$data$.fgwt, NULL, cov, control, contrasts, cl, env, start)
    out$cox$fine_gray <- list(cause = family$cause, formula = formula, nsubjects = nrow(data))
    out$formula <- formula
    return(out)
  }
  ctrl <- utils::modifyList(list(inner_tol = 1e-10, maxit = 50L, rel_tol = 1e-10), control)
  ties <- if (is.null(family$ties)) "efron" else family$ties
  ss <- split_specials(formula)
  sp_vars <- unique(unlist(lapply(c(ss$specials$strata, ss$specials$cluster), all.vars)))
  mf <- build_frame(ss$formula, data, family_info(stats::gaussian()), weights = weights, offset = offset, contrasts = contrasts,
                    env = environment(formula), extra_vars = sp_vars)
  n <- mf$n
  sv <- surv_parts(mf$yr)
  if (any(sv$stop <= sv$start)) stop("Surv(start, stop, event): every stop time must exceed its start time")
  if (any(!sv$status %in% c(0L, 1L))) stop("the event indicator must be 0/1 (or FALSE/TRUE); for competing risks use finegray()")
  dsub <- data[mf$rows, , drop = FALSE]
  strata_f <- if (length(ss$specials$strata)) {
    sl <- eval_specials(ss$specials$strata, dsub, env)
    if (length(sl) == 1) sl[[1]] else interaction(sl, sep = ", ", drop = TRUE)
  } else NULL
  cluster_v <- if (length(ss$specials$cluster)) eval_specials(ss$specials$cluster[1], dsub, env)[[1]] else NULL
  strat <- if (is.null(strata_f)) rep(0L, n) else as.integer(factor(strata_f)) - 1L
  X <- mf$X; asg <- mf$assign
  ic <- which(colnames(X) == "(Intercept)")
  if (length(ic)) { X <- X[, -ic, drop = FALSE]; asg <- asg[-ic] }
  attr(X, "assign") <- asg
  p <- ncol(X)
  w <- if (is.null(mf$weights)) rep(1, n) else as.numeric(mf$weights)
  off <- if (is.null(mf$offset)) rep(0, n) else as.numeric(mf$offset)
  # random effects
  re <- mf$re
  if (length(re) && any(vapply(re, function(r) !identical(r$kind, "term"), NA)))
    stop("Cox models take random-effects terms; smooth terms are not available for Cox models yet")
  nore <- !length(re)
  structs <- lapply(re, function(r) {
    cu <- if (!is.null(cov) && !is.null(cov[[r$group]])) cov[[r$group]] else NULL
    cov_struct(r$structure, ncol(r$Xt), colnames(r$Xt), r$args, custom = cu, env = mf$env, lhs_info = r$lhs_info)
  })
  map <- if (nore) NULL else make_map(structs)
  nlev <- vapply(re, function(r) length(r$levels), 0L); kk <- vapply(re, function(r) ncol(r$Xt), 0L)
  offs <- c(0L, cumsum(nlev * kk)); q <- if (nore) 0L else as.integer(sum(nlev * kk))
  zterms <- lapply(seq_along(re), function(t) list(codes = as.integer(re[[t]]$codes), Xt = as.matrix(re[[t]]$Xt), off = as.integer(offs[t])))
  ptr <- cox_new(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, zterms, q, ties == "efron")
  t1 <- as.numeric(Sys.time())
  # null partial likelihood
  ll0 <- cox_eval(ptr, rep(0, p), rep(0, q), FALSE)$loglik
  st <- new.env(parent = emptyenv())
  st$beta <- if (!is.null(start$beta)) rep_len(start$beta, p) else rep(0, p); st$u <- rep(0, q)
  Ts_of <- function(psi) lapply(seq_along(structs), function(t) structs[[t]]$Tfun(psi[map$poff[t] + seq_len(structs[[t]]$npar)]))
  mode_at <- function(psi) {
    L <- if (nore) Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(0L, 0L)) else lambda_sparse(Ts_of(psi), nlev, offs)
    m <- cox_mode(ptr, st$beta, st$u, L, ctrl$maxit, ctrl$inner_tol)
    if (all(is.finite(m$beta)) && all(is.finite(m$u))) { st$beta <- m$beta; st$u <- m$u }
    m$L <- L
    m
  }
  objective <- function(psi) {
    m <- mode_at(psi)
    v <- -2 * (m$ppl - 0.5 * m$logdet)
    if (!is.finite(v)) 1e100 else v
  }
  psi <- numeric(0); Hpsi <- matrix(0, 0, 0); conv <- 0L; msg <- "converged"
  if (!nore) {
    lo <- map$lower; up <- pmin(map$upper, ifelse(map$sdpar, 20, map$upper))
    p0 <- pmin(pmax(map$start, lo), up)
    o <- stats::nlminb(p0, objective, lower = lo, upper = up, control = list(rel.tol = ctrl$rel_tol, eval.max = 400, iter.max = 200))
    psi <- o$par; conv <- o$convergence; msg <- o$message
    # restart from a different scale once: the integrated likelihood can be flat near zero variance
    o2 <- stats::nlminb(pmin(pmax(p0 * 3 + 0.1 * map$sdpar, lo), up), objective, lower = lo, upper = up,
                        control = list(rel.tol = ctrl$rel_tol, eval.max = 400, iter.max = 200))
    if (o2$objective < o$objective - 1e-8) { psi <- o2$par; conv <- o2$convergence; msg <- o2$message }
    # Hessian of the objective (deviance scale) over the variance parameters, one-sided at bounds
    npsi <- length(psi); Hpsi <- matrix(0, npsi, npsi)
    f0 <- objective(psi)
    hh <- 1e-4 * pmax(abs(psi), 0.05)
    shift <- function(v, j, s) { v[j] <- v[j] + s; v }
    dir <- ifelse(psi - hh < lo, 1, ifelse(psi + hh > up, -1, 0))
    for (j in seq_len(npsi)) for (k in seq_len(j)) {
      hj <- hh[j]; hk <- hh[k]
      if (dir[j] == 0 && dir[k] == 0) {
        fpp <- objective(shift(shift(psi, j, hj), k, hk)); fpm <- objective(shift(shift(psi, j, hj), k, -hk))
        fmp <- objective(shift(shift(psi, j, -hj), k, hk)); fmm <- objective(shift(shift(psi, j, -hj), k, -hk))
        Hpsi[j, k] <- Hpsi[k, j] <- (fpp - fpm - fmp + fmm) / (4 * hj * hk)
      } else Hpsi[j, k] <- Hpsi[k, j] <- NA_real_
    }
  }
  m <- mode_at(psi)
  if (!isTRUE(m$converged)) warning("the Newton iterations for the coefficients did not converge")
  t2 <- as.numeric(Sys.time())
  cn <- colnames(X)
  beta <- stats::setNames(m$beta, cn)
  Vfull <- tryCatch(solve(m$info), error = function(e) pinv(m$info))
  Vb <- Vfull[seq_len(p), seq_len(p), drop = FALSE]; dimnames(Vb) <- list(cn, cn)
  det <- cox_details(ptr, m$beta, m$b)
  # robust (sandwich) covariance from the score residuals (fixed effects only)
  Vrob <- NULL; G <- NULL
  nonint_w <- any(abs(w - round(w)) > 1e-8)
  if (nore && p) {
    D <- (det$score %*% Vb) * w
    if (!is.null(cluster_v)) { D <- rowsum(D, cluster_v, reorder = FALSE); G <- nrow(D) } else G <- n
    Vrob <- crossprod(D); dimnames(Vrob) <- list(cn, cn)
  } else if (!is.null(cluster_v)) stop("cluster() with random effects: the random effects already model the clustering")
  vdefault <- if (!is.null(Vrob) && (!is.null(cluster_v) || nonint_w)) "robust" else "model"
  # random effects, their covariances and conditional variances
  varcor <- ranef <- psi_list <- list(); condvar <- NULL
  if (!nore) {
    Ts <- Ts_of(psi)
    for (t in seq_along(re)) {
      k <- kk[t]; cnr <- colnames(re[[t]]$Xt)
      S <- tcrossprod(Ts[[t]]); dimnames(S) <- list(cnr, cnr); varcor[[t]] <- S
      ranef[[t]] <- matrix(m$b[offs[t] + seq_len(k * nlev[t])], ncol = k, byrow = TRUE, dimnames = list(re[[t]]$levels, cnr))
      psi_list[[t]] <- stats::setNames(psi[map$poff[t] + seq_len(structs[[t]]$npar)], structs[[t]]$names)
    }
    nm <- vapply(re, `[[`, "", "group"); names(varcor) <- names(ranef) <- names(psi_list) <- nm
    Vu <- Vfull[p + seq_len(q), p + seq_len(q), drop = FALSE]
    condvar <- Matrix::diag(m$L %*% Vu %*% Matrix::t(m$L))
  }
  ll <- if (nore) m$loglik else m$ppl - 0.5 * m$logdet
  npsi <- length(psi)
  # global tests against the null model (no covariates, no random effects)
  sc <- cox_eval(ptr, rep(0, p), rep(0, q), TRUE)
  score_test <- if (p) tryCatch(drop(crossprod(sc$gradient[seq_len(p)], solve(sc$info[seq_len(p), seq_len(p), drop = FALSE], sc$gradient[seq_len(p)]))), error = function(e) NA_real_) else NA_real_
  wald <- if (p) tryCatch(drop(crossprod(m$beta, solve(Vb, m$beta))), error = function(e) NA_real_) else NA_real_
  conc <- cox_concordance(sv$start, sv$stop, sv$status, det$eta, as.integer(strat), w)
  cindex <- unname((conc["concordant"] + conc["tied.x"] / 2) / (conc["concordant"] + conc["discordant"] + conc["tied.x"]))
  fam <- list(family = "cox", link = "log", code = -2L, ties = ties, linkfun = log, linkinv = exp, mu.eta = exp, ordinal = FALSE,
              jet = FALSE, truncated = FALSE, count = FALSE, trials = FALSE, zero = "none", nx = 0L, nsp = 0L)
  re_Xt <- lapply(re, `[[`, "Xt"); re_codes <- lapply(re, `[[`, "codes")
  eta_fixed <- drop(X %*% m$beta) + off
  out <- list(call = cl, formula = formula, family = fam, type = "cox",
              beta = beta, vcov = if (vdefault == "robust") Vrob else Vb, sigma = 1,
              cox = list(ties = ties, V = list(model = Vb, robust = Vrob), vdefault = vdefault, clusters = G,
                         loglik_null = ll0, loglik_ppl = m$ppl, loglik_fixed = m$loglik, nevent = sum(sv$status),
                         surv = sv, strata = strata_f, strat = strat, cluster = cluster_v, details = det,
                         tests = c(LRT = if (nore) 2 * (m$loglik - ll0) else 2 * (ll - ll0), Wald = wald, score = score_test, df = p),
                         concordance = c(C = cindex, conc), ptr = ptr, Lambda = if (nore) NULL else m$L, u = m$u, b = m$b,
                         info = m$info, iterations = m$iterations, special_formula = ss$formula,
                         new_args = list(sv$start, sv$stop, sv$status, as.integer(strat), w, off, X, zterms, q, ties == "efron"), offs = offs),
              varcor = varcor, ranef = ranef, psi = psi_list, condvar = condvar, smooth_coef = list(), smooth_var = list(),
              thresholds = NULL, extra = numeric(0), REML = FALSE, deviance = -2 * ll, logLik = ll, npar = p + npsi,
              nobs = n, ngrps = if (nore) integer(0) else stats::setNames(nlev, vapply(re, `[[`, "", "group")),
              y = mf$yr, trials = NULL, weights = mf$weights, offset = mf$offset, X = X,
              eta = det$eta, eta_fixed = eta_fixed, fitted = exp(det$eta),
              frame = list(terms = mf$terms, xlevels = mf$xlevels, contrasts = mf$contrasts, data = mf$data, data_orig = mf$data_orig, rows = mf$rows,
                           assign = asg, fixed_formula = mf$fixed_formula, dropped = mf$dropped, env = mf$env),
              re = re, re_codes = re_codes, re_Xt = re_Xt, structs = structs, map = map, opt_par = psi, H = Hpsi,
              free = seq_along(psi), smooths = list(), nore = nore, penalty = "none", nAGQ = 1L,
              convergence = conv, message = msg,
              time = c(frontend = t1 - t0, setup = 0, optimize = t2 - t1, finish = as.numeric(Sys.time()) - t2,
                       total = as.numeric(Sys.time()) - t0),
              cache = new.env(parent = emptyenv()))
  class(out) <- "regfit"
  out
}

cox_header <- function(x, digits = 4) {
  cat(model_title(x), " [omnireg]\n", sep = "")
  cat("Formula: ", paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), "\n", sep = "")
  lab <- if (x$nore) "partial logLik" else "integrated partial logLik"
  nlab <- if (!is.null(x$cox$fine_gray)) sprintf("subjects = %d (%d weighted rows)", x$cox$fine_gray$nsubjects, x$nobs) else sprintf("n = %d", x$nobs)
  cat(sprintf("%s, events = %g%s | %s %.2f | AIC %.2f", nlab, x$cox$nevent,
              if (!is.null(x$cox$strata)) sprintf(", strata = %d", nlevels(factor(x$cox$strata))) else "",
              lab, x$logLik, -2 * x$logLik + 2 * x$npar))
  if (length(x$ngrps)) cat(" | groups: ", paste(sprintf("%s %d", names(x$ngrps), x$ngrps), collapse = ", "), sep = "")
  cat("\n")
}

print_cox <- function(x, digits = 4) {
  cox_header(x, digits)
  if (length(x$varcor)) {
    cat("\nRandom effects (SD on the diagonal, correlations below):\n")
    for (g in names(x$varcor)) { cat(" ", g, "\n"); print(round(sdcor_mat(x$varcor[[g]]), digits), na.print = "") }
  }
  cat(sprintf("\nCoefficients (log %s ratios):\n", if (identical(x$family$family, "clogit")) "odds" else "hazard")); print(round(x$beta, digits))
  invisible(x)
}

print_cox_summary <- function(x, digits = 4) {
  fit <- x$fit
  cox_header(fit, digits)
  if (!is.null(x$random) && nrow(x$random)) {
    cat(sprintf("\nRandom effects (Wald %g%% CIs on the log-SD / atanh-correlation scale)\n", 100 * x$level))
    rt <- x$random
    print(data.frame(Group = rt$group, Term = rt$term, ` ` = rt$type, Estimate = signif(rt$estimate, digits), Lower = signif(rt$conf.low, digits),
                     Upper = signif(rt$conf.high, digits), check.names = FALSE), row.names = FALSE)
  }
  fx <- x$fixed; vt <- attr(fx, "vcov")
  vlab <- if (vt == "robust") { if (!is.null(fit$cox$cluster)) sprintf("robust SE, %d clusters", fit$cox$clusters) else "robust SE" } else "model-based SE"
  cl_ <- identical(fit$family$family, "clogit")
  cat(sprintf("\nCoefficients (z tests; %s; %g%% CI for the %s ratio)\n", vlab, 100 * x$level, if (cl_) "odds" else "hazard"))
  tab <- data.frame(`log HR` = signif(fx$estimate, digits), SE = signif(fx$std.error, digits), HR = signif(exp(fx$estimate), digits),
                    z = sprintf("%.3f", fx$statistic), p = fmt_p(fx$p.value), Lower = signif(exp(fx$conf.low), digits),
                    Upper = signif(exp(fx$conf.high), digits), row.names = fx$term, check.names = FALSE)
  if (cl_) names(tab)[c(1, 3)] <- c("log OR", "OR")
  print(tab)
  ts <- fit$cox$tests; cc <- fit$cox$concordance
  cat(sprintf("\nConcordance %.3f", cc["C"]))
  if (ts["df"] > 0) {
    if (fit$nore) cat(sprintf(" | likelihood ratio %.2f on %d df, p = %s | Wald %.2f, p = %s | score %.2f, p = %s",
                              ts["LRT"], ts["df"], fmt_p(stats::pchisq(ts["LRT"], ts["df"], lower.tail = FALSE)),
                              ts["Wald"], fmt_p(stats::pchisq(ts["Wald"], ts["df"], lower.tail = FALSE)),
                              ts["score"], fmt_p(stats::pchisq(ts["score"], ts["df"], lower.tail = FALSE))))
    else cat(sprintf(" | Wald %.2f on %d df, p = %s", ts["Wald"], ts["df"], fmt_p(stats::pchisq(ts["Wald"], ts["df"], lower.tail = FALSE))))
  }
  cat("\n")
  if (length(fit$frame$dropped)) cat("Dropped (aliased) columns:", paste(fit$frame$dropped, collapse = ", "), "\n")
  invisible(x)
}

# ---- residuals, proportional-hazards test, predictions and survival curves ----------------------

cox_residuals <- function(fit, type = c("martingale", "deviance", "score", "schoenfeld", "dfbeta", "dfbetas", "scaledsch")) {
  type <- match.arg(type)
  if (is.null(fit$cox$details)) stop("residuals are not available for exact conditional logistic fits (use clogistic('efron'))")
  det <- fit$cox$details; st <- fit$cox$surv$status
  w <- if (is.null(fit$weights)) rep(1, fit$nobs) else fit$weights
  mart <- st - exp(det$eta - det$shift) * det$cumhaz
  cn <- names(fit$beta); V <- fit$cox$V$model
  switch(type,
    martingale = mart,
    deviance = sign(mart) * sqrt(-2 * (mart + ifelse(st == 1, log(pmax(st - mart, 1e-300)), 0))),
    score = { S <- det$score; colnames(S) <- cn; S },
    dfbeta = { D <- (det$score %*% V) * w; colnames(D) <- cn; D },
    dfbetas = { D <- (det$score %*% V) * w; D <- sweep(D, 2, sqrt(diag(V)), "/"); colnames(D) <- cn; D },
    schoenfeld = { S <- det$schoenfeld; o <- order(fit$cox$strat[det$schoenfeld_row + 1L], fit$cox$surv$stop[det$schoenfeld_row + 1L], det$schoenfeld_row)
      S <- S[o, , drop = FALSE]; dimnames(S) <- list(fit$cox$surv$stop[det$schoenfeld_row + 1L][o], cn); S },
    scaledsch = { S <- det$schoenfeld; o <- order(fit$cox$strat[det$schoenfeld_row + 1L], fit$cox$surv$stop[det$schoenfeld_row + 1L], det$schoenfeld_row)
      S <- sweep(S[o, , drop = FALSE] %*% V * nrow(S), 2, fit$beta, "+"); dimnames(S) <- list(fit$cox$surv$stop[det$schoenfeld_row + 1L][o], cn); S })
}

# weighted Kaplan-Meier (pooled over strata), right-censored or counting-process data
km_curve <- function(start, stop, status, w) { k <- km_fast(start, stop, status, w); list(time = k$time, surv = k$surv) }

#' Test of proportional hazards for a Cox model
#'
#' The score test of Grambsch and Therneau for adding an interaction of each covariate with a
#' transform of time, with the full information matrix of the expanded model (as survival's
#' `cox.zph` from version 3), one test per model term and a global test.
#' @param fit a Cox fit from `reg()`
#' @param transform "km" (1 minus the Kaplan-Meier estimate just before each time; default), "rank",
#'   "identity", "log", or a function of time
#' @param terms one test per model term (TRUE) or per coefficient
#' @return a list of class "reg_zph": the table of tests, the transformed event times and the scaled
#'   Schoenfeld residuals
#' @export
reg_zph <- function(fit, transform = "km", terms = TRUE) {
  if (!identical(fit$type, "cox") || identical(fit$family$family, "clogit")) stop("reg_zph() is for Cox models")
  sv <- fit$cox$surv; w <- if (is.null(fit$weights)) rep(1, fit$nobs) else fit$weights
  times <- sv$stop; ev <- sv$status == 1
  tname <- if (is.character(transform)) transform else "user"
  tt <- if (is.function(transform)) transform(times) else switch(transform, identity = times, rank = rank(times), log = log(times),
    km = { k <- km_curve(sv$start, sv$stop, sv$status, rep(1, length(w))); idx <- findInterval(times, k$time, left.open = TRUE); 1 - c(1, k$surv)[idx + 1] },
    stop("transform: km, rank, identity, log or a function"))
  g <- tt - mean(tt[ev])
  z <- cox_zph(fit$cox$ptr, fit$beta, if (fit$nore) numeric(0) else fit$cox$b, g)
  p <- length(fit$beta); cn <- names(fit$beta)
  asg <- fit$frame$assign
  tl <- attr(fit$frame$terms, "term.labels")
  groups <- if (terms) split(seq_len(p), factor(tl[asg], levels = unique(tl[asg]))) else stats::setNames(as.list(seq_len(p)), cn)
  test <- df <- numeric(0)
  for (nm in names(groups)) { jj <- groups[[nm]]; kk <- c(seq_len(p), jj + p)
    u <- c(rep(0, p), z$u[jj]); test[nm] <- drop(solve(z$imat[kk, kk], u) %*% u); df[nm] <- length(jj) }
  u <- c(rep(0, p), z$u); test["GLOBAL"] <- drop(solve(z$imat, u) %*% u); df["GLOBAL"] <- p
  tab <- data.frame(chisq = test, df = df, p = stats::pchisq(test, df, lower.tail = FALSE))
  ss <- cox_residuals(fit, "scaledsch")
  evt <- as.numeric(rownames(ss))
  sr <- fit$cox$details$schoenfeld_row + 1L
  ttv <- tt[sr][order(fit$cox$strat[sr], times[sr])]
  structure(list(table = tab, x = ttv, time = evt, y = ss, transform = tname), class = "reg_zph")
}

#' @export
print.reg_zph <- function(x, digits = 4, ...) {
  cat(sprintf("Test of proportional hazards (score test, %s transform of time)\n", x$transform))
  tab <- x$table; tab$chisq <- signif(tab$chisq, digits); tab$p <- fmt_p(tab$p)
  print(tab)
  invisible(x)
}

# linear predictor of new data (fixed effects, plus random effects of known levels when re.form is NULL)
cox_eta_new <- function(fit, newdata, re.form = NULL) {
  f2 <- fit; f2$type <- "coxlp"
  eta <- stats::predict(f2, newdata, re.form = re.form, type = "link")
  eta
}

predict_cox <- function(fit, newdata = NULL, type = c("lp", "risk", "expected", "survival"), re.form = NULL, se.fit = FALSE, times = NULL, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    eta <- if (is.null(re.form)) fit$eta else fit$eta_fixed
    if (type == "lp" && se.fit) {
      X <- fit$X; se <- sqrt(rowSums((X %*% fit$cox$V$model) * X))
      return(list(fit = eta, se.fit = se))
    }
    if (type == "lp") return(eta)
    if (type == "risk") return(exp(eta))
    det <- fit$cox$details
    H <- exp(eta - det$shift) * det$cumhaz      # cumulative hazard over each observation's own time at risk
    return(if (type == "expected") H else exp(-H))
  }
  f2 <- fit; f2$type <- "coxlp"
  pr <- stats::predict(f2, newdata, re.form = re.form, type = "link", se.fit = se.fit && type == "lp")
  eta <- if (is.list(pr)) pr$fit else pr
  if (type == "lp") return(pr)
  if (type == "risk") return(exp(eta))
  # cumulative hazard at each new row's time (from its Surv() columns, or 'times')
  nd <- as.data.frame(newdata)
  tt <- if (!is.null(times)) rep_len(times, nrow(nd)) else {
    lhs <- fit$formula[[2]]; sv <- eval(lhs, nd, fit$frame$env)
    if (ncol(sv) == 2) sv[, 1] else sv[, 2] }
  sc <- cox_strata_new(fit, nd)
  bh <- cox_basehaz(fit)
  H <- vapply(seq_len(nrow(nd)), function(i) {
    b <- bh[bh$stratum == sc[i], ]; sum(b$hazard[b$time <= tt[i]]) * exp(eta[i]) }, 0)
  if (type == "expected") H else exp(-H)
}

cox_strata_new <- function(fit, nd) {
  if (is.null(fit$cox$strata)) return(rep(0L, nrow(nd)))
  ss <- split_specials(fit$formula)$specials$strata
  sl <- eval_specials(ss, nd, fit$frame$env)
  sf <- if (length(sl) == 1) as.character(sl[[1]]) else as.character(interaction(sl, sep = ", ", drop = TRUE))
  lv <- levels(factor(fit$cox$strata))
  m <- match(sf, lv) - 1L
  if (anyNA(m)) stop("newdata has strata not in the fitted model")
  m
}

# baseline hazard increments (Breslow or Efron), per stratum, on the scale of exp(eta) = 1
cox_basehaz <- function(fit) {
  det <- fit$cox$details
  data.frame(stratum = det$stratum, time = det$time, hazard = det$hazard * exp(-det$shift), hazard2 = det$hazard2 * exp(-2 * det$shift),
             ndeath = det$ndeath, nrisk_w = det$S0)[order(det$stratum, det$time), ]
}

#' Survival curves from a Cox model
#'
#' For flexible parametric (`flexsurv_rp()`) and piecewise exponential (`pw_exp()`) models the curves are the
#' model's, with delta-method standard errors of the cumulative hazard, at `times` (default a grid over follow-up).
#' For Cox models:
#' Predicted survival curves S(t | x) = exp(-H0(t) exp(eta)) for each row of `newdata`, with the
#' baseline hazard estimated as in the fit (Breslow or Efron) and standard errors of the cumulative
#' hazard that include the uncertainty of the coefficients (Tsiatis), as survfit.coxph. Confidence
#' intervals are on the log-survival scale. Random effects enter for known levels when re.form is NULL.
#' @param fit a Cox fit
#' @param newdata covariate profiles (one curve per row); with strata, the strata variables too
#' @param times optional times at which to report the curves (step function values)
#' @param level confidence level
#' @param re.form NULL (include random effects of known levels) or NA (population level, b = 0)
#' @return a data frame: curve, stratum, time, surv, cumhaz, std.err (of the cumulative hazard), lower, upper
#' @export
reg_survfit <- function(fit, newdata, times = NULL, level = 0.95, re.form = NA) {
  if (identical(fit$type, "rp") || !is.null(fit$pwexp)) return(param_survfit(fit, newdata, times, level))
  if (!identical(fit$type, "cox") || identical(fit$family$family, "clogit")) stop("reg_survfit() is for Cox, flexible parametric and piecewise exponential models")
  nd <- as.data.frame(newdata)
  f2 <- fit; f2$type <- "coxlp"
  eta <- stats::predict(f2, nd, re.form = re.form, type = "link")
  # design rows of the new data for the coefficient part of the variance
  X0 <- pop_L(fit, nd)$L
  sc <- cox_strata_new(fit, nd)
  det <- fit$cox$details; V <- fit$cox$V$model
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- vector("list", nrow(nd))
  for (i in seq_len(nrow(nd))) {
    j <- which(det$stratum == sc[i]); j <- j[order(det$time[j])]
    r0 <- exp(eta[i] - det$shift)
    h <- det$hazard[j] * r0; H <- cumsum(h)
    v1 <- cumsum(det$hazard2[j] * r0^2)
    dm <- r0 * (outer(det$hazard[j], X0[i, ]) - det$xbar_h[j, , drop = FALSE])
    D <- apply(dm, 2, cumsum); if (!is.matrix(D)) D <- matrix(D, nrow = length(j))
    v2 <- rowSums((D %*% V) * D)
    se <- sqrt(v1 + v2)
    res <- data.frame(curve = i, stratum = if (is.null(fit$cox$strata)) NA else levels(factor(fit$cox$strata))[sc[i] + 1],
                      time = det$time[j], surv = exp(-H), cumhaz = H, std.err = se,
                      lower = exp(-H) * exp(-z * se), upper = pmin(1, exp(-H) * exp(z * se)))
    if (!is.null(times)) {
      k <- findInterval(times, res$time)
      res <- data.frame(curve = i, stratum = res$stratum[1], time = times,
                        surv = c(1, res$surv)[k + 1], cumhaz = c(0, res$cumhaz)[k + 1], std.err = c(0, res$std.err)[k + 1],
                        lower = c(1, res$lower)[k + 1], upper = c(1, res$upper)[k + 1])
    }
    out[[i]] <- res
  }
  do.call(rbind, out)
}

#' Conditional logistic regression
#'
#' `reg(case ~ x + strata(set), data, family = clogistic())` fits the conditional likelihood of matched sets
#' (as survival's `clogit()`): with `method = "exact"` (default) the exact conditional likelihood, which handles
#' sets with several cases; "efron" and "breslow" are the Cox-model approximations (identical to the exact
#' likelihood when every set has one case). Coefficients are log odds ratios within sets.
#' @param method "exact", "efron" or "breslow"
#' @export
clogistic <- function(method = c("exact", "efron", "breslow")) structure(list(family = "clogit", link = "logit", method = match.arg(method)), class = "family")

fit_clogit <- function(formula, data, family, weights, offset, cov, control, contrasts, cl, env, start = NULL) {
  if (!is.null(weights)) stop("clogistic(): weights are not supported")
  lhs <- formula[[2]]
  d <- data; d$.clogit_time <- 1
  f2 <- formula; f2[[2]] <- call("Surv", as.name(".clogit_time"), lhs)
  if (!length(split_specials(f2)$specials$strata)) stop("clogistic(): give the matched sets as strata(set) in the formula")
  exact <- identical(family$method, "exact")
  fit <- fit_cox(f2, d, cox(ties = if (exact) "breslow" else family$method), NULL, offset, cov, control, contrasts, cl, env, start)
  fit$formula <- formula; fit$family$family <- "clogit"; fit$cox$ties <- family$method
  if (!exact || !isTRUE(fit$nore)) { if (exact && !isTRUE(fit$nore)) stop("clogistic(method = 'exact') with random effects is not available; use method = 'efron'"); return(fit) }
  st <- fit$cox$surv$status; strat <- fit$cox$strat
  ncase <- tapply(st, strat, sum)
  if (all(ncase <= 1)) return(fit)                         # one case per set: the Breslow fit is the exact likelihood
  o <- order(strat); X <- fit$X[o, , drop = FALSE]; off <- (if (is.null(fit$offset)) rep(0, fit$nobs) else fit$offset)[o]
  sto <- as.integer(st[o]); sgo <- as.integer(strat[o])
  ev <- function(b) clogit_exact_cpp(drop(X %*% b) + off, X, sgo, sto)
  b <- fit$beta; r <- ev(b)
  for (it in 1:100) {
    step <- tryCatch(solve(-r$hessian, r$gradient), error = function(e) pinv(-r$hessian) %*% r$gradient)
    hl <- 1; repeat { bn <- b + hl * drop(step); rn <- ev(bn); if (is.finite(rn$loglik) && rn$loglik >= r$loglik - 1e-10) break; hl <- hl / 2; if (hl < 1e-8) break }
    conv <- abs(rn$loglik - r$loglik) < 1e-12 * (1 + abs(r$loglik)); b <- bn; r <- rn
    if (conv) break
  }
  V <- solve(-r$hessian); dimnames(V) <- list(names(fit$beta), names(fit$beta))
  r0 <- ev(rep(0, length(b)))
  b <- stats::setNames(b, names(fit$beta))
  fit$beta <- b; fit$vcov <- V; fit$cox$V$model <- V; fit$cox$V$robust <- NULL; fit$cox$vdefault <- "model"
  fit$logLik <- r$loglik; fit$deviance <- -2 * r$loglik; fit$cox$loglik_null <- r0$loglik; fit$cox$loglik_fixed <- r$loglik
  fit$cox$tests <- c(LRT = 2 * (r$loglik - r0$loglik), Wald = drop(crossprod(b, solve(V, b))),
                     score = tryCatch(drop(crossprod(r0$gradient, solve(-r0$hessian, r0$gradient))), error = function(e) NA_real_), df = length(b))
  eta <- drop(fit$X %*% b) + (if (is.null(fit$offset)) 0 else fit$offset)
  fit$eta <- fit$eta_fixed <- eta; fit$fitted <- exp(eta); fit$cox$info <- -r$hessian; fit$cox$iterations <- it
  sv <- fit$cox$surv
  conc <- cox_concordance(sv$start, sv$stop, sv$status, eta, as.integer(strat), rep(1, fit$nobs))
  fit$cox$concordance <- c(C = unname((conc["concordant"] + conc["tied.x"] / 2) / (conc["concordant"] + conc["discordant"] + conc["tied.x"])), conc)
  fit$cox$details <- NULL                                  # Breslow pieces no longer apply
  fit
}


# survival curves of parametric survival fits (Royston-Parmar, piecewise exponential), delta-method SEs on log H
param_survfit <- function(fit, newdata, times, level) {
  nd <- as.data.frame(newdata); z <- stats::qnorm(1 - (1 - level) / 2)
  if (identical(fit$type, "rp")) {
    tmax <- exp(fit$rp$knots[length(fit$rp$knots)])
    if (is.null(times)) times <- seq(tmax / 100, tmax, length.out = 100)
    X0 <- pop_L(fit, nd)$L; eta <- drop(X0 %*% fit$beta)
    ng <- length(fit$rp$gamma); sc <- rp_scale[[fit$rp$scale]]
    B <- rp_basis(log(times), fit$rp$knots)
    par <- c(fit$rp$gamma, fit$beta); V <- fit$rp$vcov_all
    out <- lapply(seq_len(nrow(nd)), function(i) {
      u <- drop(B %*% fit$rp$gamma) + eta[i]; S <- sc$S(u); H <- -log(S)
      # d log H / d par through u: d(-log S)/du / H times [B, x]
      dH <- -sc$dlogS(u) / H
      J <- cbind(B, matrix(X0[i, ], length(times), length(fit$beta), byrow = TRUE)) * dH
      se <- sqrt(pmax(rowSums((J %*% V) * J), 0))
      data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
    })
    return(do.call(rbind, out))
  }
  # piecewise exponential: H(t) = sum_k exp(alpha_k + eta) * exposure_k(t)
  pw <- fit$pwexp; brk <- c(0, pw$cuts, Inf); K <- length(brk) - 1
  if (is.null(times)) times <- seq(0, max(c(pw$cuts * 1.5, 1)), length.out = 100)
  nd$.interval <- factor(pw$intervals[1], levels = pw$intervals); nd$.exposure <- 1
  X0 <- pop_L(fit, nd)$L
  ia <- grep("^\\.interval", names(fit$beta)); ib <- setdiff(seq_along(fit$beta), ia)
  V <- fit$vcov
  E <- vapply(seq_len(K), function(k) pmax(0, pmin(times, brk[k + 1]) - brk[k]), numeric(length(times)))
  if (!is.matrix(E)) E <- matrix(E, nrow = length(times))
  out <- lapply(seq_len(nrow(nd)), function(i) {
    eta <- sum(X0[i, ib] * fit$beta[ib]); lam <- exp(fit$beta[ia] + eta)
    Hk <- sweep(E, 2, lam, "*"); H <- rowSums(Hk)
    J <- matrix(0, length(times), length(fit$beta)); J[, ia] <- Hk; J[, ib] <- outer(H, X0[i, ib]); J <- J / pmax(H, 1e-300)
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0)); S <- exp(-H)
    data.frame(curve = i, time = times, surv = S, cumhaz = H, std.err = se, lower = exp(-H * exp(z * se)), upper = exp(-H * exp(-z * se)))
  })
  do.call(rbind, out)
}
