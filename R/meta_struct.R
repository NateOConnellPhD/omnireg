# ---------------------------------------------------------------------------------------------
# Multilevel / multivariate meta-analysis with structured random effects (the models of metafor's rma.mv()):
# random = list(~ 1 | id, ~ inner | outer, ...), struct per `inner | outer` term:
#   CS (compound symmetry: tau^2, rho), HCS (tau_j^2, common rho), UN (tau_j^2, rho_jk), ID (tau^2 I), DIAG (tau_j^2),
#   AR (tau^2 rho^|j - k| over the ordered levels), HAR (tau_j tau_k rho^|j - k|), CAR (tau^2 rho^|t_i - t_k| in
#   continuous time), SPEXP, SPGAU, SPLIN, SPRAT, SPSPH (tau^2 times a spatial correlation in the distance between
#   coordinates `x + y | outer`, range rho), GEN (random intercepts and slopes `x | outer` with an unstructured
#   covariance); `~ 1 | id` terms get a variance each, or sigma^2 R with a known correlation matrix (`R = list(id = )`).
# The marginal covariance V + sum of the components is block diagonal over the clusters of rows the components (and V)
# link; each block is factored once per evaluation (C++), and the REML/ML log-likelihood and its exact gradient in
# every variance and correlation parameter come from per-block traces and quadratic forms. Parameters: variances
# (or SDs for the heteroscedastic structures, whose covariances are tau_j tau_k rho), correlations in [-1, 1],
# CAR rho in [0, 1], spatial ranges > 0; nlminb with box constraints and the exact gradient.
# ---------------------------------------------------------------------------------------------

meta_struct_parse <- function(random, struct, Rlist, Rscale, d) {
  terms <- if (inherits(random, "formula")) list(random) else random
  comps <- list(); si <- 0L
  for (tm in terms) {
    rhs <- tm[[length(tm)]]
    if (!is.call(rhs) || !identical(rhs[[1]], as.name("|"))) stop("meta_reg(random =): terms like ~ 1 | study or ~ inner | outer")
    lhs <- rhs[[2]]; g <- rhs[[3]]; env <- environment(tm)
    if (identical(lhs, 1) || identical(lhs, 1L)) {
      parts <- list(); walk <- function(e) if (is.call(e) && identical(e[[1]], as.name("/"))) { walk(e[[2]]); parts[[length(parts) + 1]] <<- e[[3]] } else parts[[length(parts) + 1]] <<- e
      walk(g)
      for (i in seq_along(parts)) {
        vars <- parts[seq_len(i)]; lab <- paste(vapply(vars, deparse, ""), collapse = "/")
        f <- interaction(lapply(vars, function(v) eval(v, d, env)), drop = TRUE, lex.order = TRUE)
        Rm <- if (length(parts) == 1 && !is.null(Rlist[[lab]])) Rlist[[lab]] else NULL
        comps[[length(comps) + 1]] <- list(type = if (is.null(Rm)) "level" else "levelR", label = lab, f = f, R = Rm)
      }
      next
    }
    si <- si + 1L
    st <- toupper(if (length(struct) >= si) struct[si] else struct[length(struct)])
    if (!st %in% c("CS", "HCS", "UN", "ID", "DIAG", "AR", "HAR", "CAR", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH", "GEN"))
      stop("meta_reg(): struct ", st, " is not one of CS, HCS, UN, ID, DIAG, AR, HAR, CAR, SPEXP, SPGAU, SPLIN, SPRAT, SPSPH, GEN")
    outer <- interaction(lapply(all.vars(g), function(v) eval(as.name(v), d, env)), drop = TRUE, lex.order = TRUE)
    lab <- paste(deparse(lhs), "|", deparse(g))
    if (st == "GEN") {
      Z <- stats::model.matrix(stats::as.formula(call("~", lhs), env = env), d)
      comps[[length(comps) + 1]] <- list(type = "GEN", label = lab, outer = outer, Z = Z, q = ncol(Z), levels = colnames(Z))
    } else if (st %in% c("CAR", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH")) {
      co <- do.call(cbind, lapply(all.vars(lhs), function(v) as.numeric(eval(as.name(v), d, env))))
      comps[[length(comps) + 1]] <- list(type = st, label = lab, outer = outer, coords = co)
    } else {
      iv <- eval(lhs, d, env); inner <- if (is.factor(iv)) droplevels(iv) else factor(iv, levels = sort(unique(iv)))
      comps[[length(comps) + 1]] <- list(type = st, label = lab, outer = outer, inner = inner, J = nlevels(inner), levels = levels(inner))
    }
  }
  # known correlation matrices: ordered by the levels, scaled to correlations
  for (i in seq_along(comps)) if (comps[[i]]$type == "levelR") {
    Rm <- as.matrix(comps[[i]]$R); lv <- levels(comps[[i]]$f)
    if (is.null(rownames(Rm))) stop("meta_reg(): R matrices need row and column names matching the levels")
    miss <- setdiff(lv, rownames(Rm)); if (length(miss)) stop("meta_reg(): R lacks levels ", paste(utils::head(miss, 3), collapse = ", "))
    Rm <- Rm[lv, lv, drop = FALSE]
    if (Rscale %in% c("cor", "cor0")) Rm <- stats::cov2cor(Rm)
    if (Rscale == "cor0") Rm <- (Rm - min(Rm)) / (1 - min(Rm))
    if (Rscale == "cov0") Rm <- Rm - min(Rm)
    comps[[i]]$R <- Rm
  }
  comps
}

# parameters of each component: names, starting values, bounds; the component's covariance pieces at theta
meta_struct_params <- function(cp, v0) {
  J <- cp$J; q <- cp$q
  switch(cp$type,
    level = , levelR = list(names = "sigma2", start = v0, lower = 0, upper = Inf),
    CS = list(names = c("tau2", "rho"), start = c(v0, 0.3), lower = c(0, -1), upper = c(Inf, 1)),
    ID = list(names = "tau2", start = v0, lower = 0, upper = Inf),
    AR = list(names = c("tau2", "rho"), start = c(v0, 0.3), lower = c(0, -1), upper = c(Inf, 1)),
    CAR = list(names = c("tau2", "rho"), start = c(v0, 0.5), lower = c(0, 0), upper = c(Inf, 1)),
    HCS = list(names = c(paste0("tau.", cp$levels), "rho"), start = c(rep(sqrt(v0), J), 0.3), lower = c(rep(0, J), -1), upper = c(rep(Inf, J), 1)),
    HAR = list(names = c(paste0("tau.", cp$levels), "rho"), start = c(rep(sqrt(v0), J), 0.3), lower = c(rep(0, J), -1), upper = c(rep(Inf, J), 1)),
    DIAG = list(names = paste0("tau.", cp$levels), start = rep(sqrt(v0), J), lower = rep(0, J), upper = rep(Inf, J)),
    UN = , GEN = { k <- if (cp$type == "GEN") q else J; lv <- cp$levels; pr <- which(lower.tri(diag(k)), arr.ind = TRUE)
      list(names = c(paste0("tau.", lv), paste0("rho.", lv[pr[, 1]], ".", lv[pr[, 2]])), start = c(rep(sqrt(v0), k), rep(0, nrow(pr))),
           lower = c(rep(0, k), rep(-1, nrow(pr))), upper = c(rep(Inf, k), rep(1, nrow(pr)))) },
    { dd <- if (nrow(cp$coords) > 1) { o <- split(seq_len(nrow(cp$coords)), cp$outer); m <- 0
          for (ix in o) if (length(ix) > 1) m <- max(m, max(stats::dist(cp$coords[ix, , drop = FALSE]))); m } else 1
      list(names = c("tau2", "rho"), start = c(v0, max(dd, 1e-6) / 2), lower = c(0, 1e-8 * max(dd, 1)), upper = c(Inf, Inf)) })
}

# inner covariance S (k x k) and its derivatives (k x k x L) at the component's parameters
meta_struct_S <- function(cp, th) {
  tp <- cp$type; k <- if (tp == "GEN") cp$q else cp$J
  D <- abs(outer(seq_len(k), seq_len(k), "-"))
  if (tp %in% c("CS", "ID", "AR")) {
    t2 <- th[1]; rho <- if (tp == "ID") 0 else th[2]
    R <- if (tp == "AR") rho^D else { m <- matrix(rho, k, k); diag(m) <- 1; m }
    dR <- if (tp == "AR") { x <- D * rho^pmax(D - 1, 0); x[D == 0] <- 0; x } else { m <- matrix(1, k, k); diag(m) <- 0; m }
    S <- t2 * R; dS <- array(R, c(k, k, 1)); if (tp != "ID") dS <- array(c(R, t2 * dR), c(k, k, 2))
    return(list(S = S, dS = dS))
  }
  tau <- th[seq_len(k)]
  if (tp == "DIAG") { S <- diag(tau^2, k); dS <- array(0, c(k, k, k)); for (j in seq_len(k)) dS[j, j, j] <- 2 * tau[j]; return(list(S = S, dS = dS)) }
  if (tp %in% c("HCS", "HAR")) {
    rho <- th[k + 1]; R <- if (tp == "HAR") rho^D else { m <- matrix(rho, k, k); diag(m) <- 1; m }
    dR <- if (tp == "HAR") { x <- D * rho^pmax(D - 1, 0); x[D == 0] <- 0; x } else { m <- matrix(1, k, k); diag(m) <- 0; m }
  } else {                                                  # UN, GEN
    R <- diag(k); R[lower.tri(R)] <- th[k + seq_len(k * (k - 1) / 2)]; R[upper.tri(R)] <- t(R)[upper.tri(R)]
  }
  S <- outer(tau, tau) * R
  L <- length(th); dS <- array(0, c(k, k, L))
  for (j in seq_len(k)) { E <- matrix(0, k, k); E[j, ] <- tau; E[, j] <- E[, j] + tau; dS[, , j] <- E * R }   # d(tau_a tau_b)/d tau_j
  if (tp %in% c("HCS", "HAR")) dS[, , k + 1] <- outer(tau, tau) * dR
  else { pr <- which(lower.tri(diag(k)), arr.ind = TRUE)
    for (l in seq_len(nrow(pr))) { E <- matrix(0, k, k); E[pr[l, 1], pr[l, 2]] <- E[pr[l, 2], pr[l, 1]] <- tau[pr[l, 1]] * tau[pr[l, 2]]; dS[, , k + l] <- E } }
  list(S = S, dS = dS)
}

fit_meta_struct <- function(formula, data, family, cl) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass); y <- stats::model.response(mf); X <- stats::model.matrix(formula, mf)
  v <- meta_col(family$vi, data); Vfull <- family$V; if (is.null(v) && !is.null(family$sei)) v <- meta_col(family$sei, data)^2
  if (is.null(v) && is.null(Vfull)) stop("meta_reg(): give vi or V")
  comps <- meta_struct_parse(family$random, family$struct, family$R, family$Rscale, data)
  ok <- !is.na(y) & stats::complete.cases(X)
  for (cp in comps) { g <- if (!is.null(cp$f)) cp$f else cp$outer; ok <- ok & !is.na(g)
    if (!is.null(cp$inner)) ok <- ok & !is.na(cp$inner); if (!is.null(cp$coords)) ok <- ok & stats::complete.cases(cp$coords)
    if (!is.null(cp$Z)) ok <- ok & stats::complete.cases(cp$Z) }
  if (!is.null(v)) ok <- ok & !is.na(v)
  if (is.null(Vfull)) Vfull <- NULL
  k <- sum(ok); y <- y[ok]; X <- X[ok, , drop = FALSE]; p <- ncol(X)
  Vm <- if (!is.null(Vfull)) as.matrix(Vfull)[ok, ok, drop = FALSE] else NULL; vd <- if (is.null(Vm)) as.numeric(v)[ok] else diag(Vm)
  for (i in seq_along(comps)) { cp <- comps[[i]]
    if (!is.null(cp$f)) { cp$f <- droplevels(cp$f[ok]); if (!is.null(cp$R)) cp$R <- cp$R[levels(cp$f), levels(cp$f), drop = FALSE] }
    if (!is.null(cp$outer)) cp$outer <- droplevels(cp$outer[ok])
    if (!is.null(cp$inner)) { cp$inner <- droplevels(cp$inner[ok]); cp$J <- nlevels(cp$inner); cp$levels <- levels(cp$inner) }
    if (!is.null(cp$coords)) cp$coords <- cp$coords[ok, , drop = FALSE]
    if (!is.null(cp$Z)) cp$Z <- cp$Z[ok, , drop = FALSE]
    comps[[i]] <- cp }
  method <- family$method; if (!method %in% c("REML", "ML")) stop("meta_reg(random =): method REML or ML")
  reml <- method == "REML"
  # blocks: rows linked by a shared level or outer cluster, a known R, or the sampling covariance
  par <- seq_len(k); find <- function(i) { while (par[i] != i) { par[i] <<- par[par[i]]; i <- par[i] }; i }
  unite <- function(ix) if (length(ix) > 1) { r <- find(ix[1]); for (j in ix[-1]) { s <- find(j); if (s != r) par[s] <<- r } }
  for (cp in comps) {
    g <- if (cp$type == "levelR") { if (any(cp$R[upper.tri(cp$R)] != 0)) factor(rep(1, k)) else cp$f } else if (!is.null(cp$f)) cp$f else cp$outer
    for (ix in split(seq_len(k), g)) unite(ix)
  }
  if (!is.null(Vm)) { nz <- which(Vm != 0 & upper.tri(Vm), arr.ind = TRUE); for (r in seq_len(nrow(nz))) unite(nz[r, ]) }
  root <- vapply(seq_len(k), find, 0L); blocks <- unname(split(seq_len(k) - 1L, root))
  Vb <- lapply(blocks, function(b) { i <- b + 1L; if (is.null(Vm)) diag(vd[i], length(i)) else Vm[i, i, drop = FALSE] })
  # parameters
  v0 <- max(stats::var(y) / (length(comps) + 1), 1e-4)
  pinfo <- lapply(comps, meta_struct_params, v0 = v0)
  np <- vapply(pinfo, function(z) length(z$start), 0L); off <- c(0L, cumsum(np))
  th0 <- unlist(lapply(pinfo, `[[`, "start")); lo <- unlist(lapply(pinfo, `[[`, "lower")); up <- unlist(lapply(pinfo, `[[`, "upper"))
  fixed <- rep(NA_real_, length(th0))
  fx <- family$fix; if (!is.null(fx)) for (i in seq_along(fx)) { if (is.null(fx[[i]])) next; ii <- off[i] + seq_len(np[i])
    if (length(fx[[i]]) != np[i]) stop("meta_reg(fix =): component ", i, " has ", np[i], " parameters"); fixed[ii] <- fx[[i]] }
  free <- which(is.na(fixed)); gidx <- rep(-1L, length(th0)); gidx[free] <- seq_along(free) - 1L
  build <- function(th) lapply(seq_along(comps), function(i) { cp <- comps[[i]]; t <- th[off[i] + seq_len(np[i])]; pidx <- gidx[off[i] + seq_len(np[i])]
    switch(cp$type,
      level = list(kind = 0L, g = as.integer(cp$f) - 1L, s2 = t[1], pidx = pidx),
      levelR = list(kind = 1L, g = as.integer(cp$f) - 1L, s2 = t[1], R = cp$R, pidx = pidx),
      CAR = list(kind = 4L, g = as.integer(cp$outer) - 1L, tau2 = t[1], rho = t[2], coords = cp$coords, pidx = pidx),
      SPEXP = , SPGAU = , SPLIN = , SPRAT = , SPSPH = list(kind = 5L, g = as.integer(cp$outer) - 1L, tau2 = t[1], rho = t[2], coords = cp$coords,
                                                         sptype = match(cp$type, c("SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH")), pidx = pidx),
      { S <- meta_struct_S(cp, t)
        if (cp$type == "GEN") list(kind = 3L, g = as.integer(cp$outer) - 1L, S = S$S, dS = S$dS, Z = cp$Z, pidx = pidx)
        else list(kind = 2L, g = as.integer(cp$outer) - 1L, inner = as.integer(cp$inner) - 1L, S = S$S, dS = S$dS, pidx = pidx) }) })
  ldXX <- as.numeric(determinant(crossprod(X), logarithm = TRUE)$modulus)
  full <- function(tf) { th <- fixed; th[free] <- tf; th }
  evalf <- function(tf, grad) {
    e <- meta_struct_eval(y, X, blocks, Vb, build(full(tf)), length(free), grad)
    if (!isTRUE(e$ok)) return(NULL)
    Fc <- tryCatch(chol(e$F), error = function(z) NULL); if (is.null(Fc)) return(NULL)
    b <- backsolve(Fc, forwardsolve(t(Fc), e$Xy)); Q <- e$yy - sum(e$Xy * b); ldF <- 2 * sum(log(diag(Fc)))
    ll <- if (reml) -0.5 * ((k - p) * log(2 * pi) - ldXX + e$logdet + ldF + Q) else -0.5 * (k * log(2 * pi) + e$logdet + Q)
    out <- list(ll = ll, b = drop(b), Fi = chol2inv(Fc))
    if (grad) out$g <- vapply(seq_along(free), function(l) {
      q2 <- e$yDy[l] - 2 * sum(b * e$XDy[[l]]) + drop(crossprod(b, e$XDX[[l]] %*% b))
      -0.5 * (e$tr[l] - (if (reml) sum(out$Fi * e$XDX[[l]]) else 0) - q2) }, 0)
    out
  }
  obj <- function(tf) { e <- evalf(tf, FALSE); if (is.null(e)) 1e100 else -e$ll }
  gr <- function(tf) { e <- evalf(tf, TRUE); if (is.null(e)) rep(0, length(tf)) else -e$g }
  ctl <- list(rel.tol = 1e-12, x.tol = 1e-12, eval.max = 3000, iter.max = 2000)
  starts <- list(th0[free])
  if (length(free)) { s2 <- th0; for (i in seq_along(comps)) if (comps[[i]]$type %in% c("CS", "HCS", "AR", "HAR")) s2[off[i] + np[i]] <- -0.3; starts <- c(starts, list(s2[free]))
    # spatial ranges and CAR correlations: a grid of starts (the likelihood is often multimodal in them)
    for (i in seq_along(comps)) if (comps[[i]]$type %in% c("CAR", "SPEXP", "SPGAU", "SPLIN", "SPRAT", "SPSPH")) {
      cp <- comps[[i]]; j <- off[i] + 2
      grid <- if (cp$type == "CAR") c(0.1, 0.5, 0.9) else {
        dd <- unlist(lapply(split(seq_len(k), cp$outer), function(ix) if (length(ix) > 1) as.numeric(stats::dist(cp$coords[ix, , drop = FALSE]))))
        dd <- dd[dd > 0]; if (length(dd)) unique(stats::quantile(dd, c(0.05, 0.2, 0.4, 0.6, 0.8, 1))) * c(rep(1, 5), 1.5)[seq_along(unique(stats::quantile(dd, c(0.05, 0.2, 0.4, 0.6, 0.8, 1))))] else 1 }
      for (g0 in grid) { s3 <- th0; s3[j] <- g0; if (j %in% free) starts <- c(starts, list(s3[free])) } } }
  best <- NULL
  for (s0 in starts) { o <- if (length(free)) stats::nlminb(s0, obj, gr, lower = lo[free], upper = up[free], control = ctl) else list(par = numeric(0), objective = obj(numeric(0)), convergence = 0L)
    if (is.null(best) || o$objective < best$objective - 1e-10) best <- o }
  th <- full(best$par); ev <- evalf(best$par, FALSE)
  b <- stats::setNames(ev$b, colnames(X)); vb <- ev$Fi; dimnames(vb) <- list(colnames(X), colnames(X))
  # residual heterogeneity with the sampling covariance only
  if (is.null(Vm)) { w <- 1 / vd; bw <- solve(crossprod(X * w, X), crossprod(X * w, y)); QE <- sum(w * (y - X %*% bw)^2) }
  else { Vi <- solve(Vm); bw <- solve(crossprod(X, Vi %*% X), crossprod(X, Vi %*% y)); r <- y - X %*% bw; QE <- drop(crossprod(r, Vi %*% r)) }
  ic <- which(colnames(X) == "(Intercept)"); jm <- setdiff(seq_len(p), ic)
  QM <- if (length(jm)) drop(crossprod(b[jm], solve(vb[jm, jm, drop = FALSE], b[jm]))) else NA_real_
  # reported components: variances (squared SDs) and correlations
  rep_comp <- lapply(seq_along(comps), function(i) { cp <- comps[[i]]; t <- th[off[i] + seq_len(np[i])]; nm <- pinfo[[i]]$names
    is_sd <- grepl("^tau\\.", nm); val <- t; val[is_sd] <- t[is_sd]^2; nm[is_sd] <- sub("^tau\\.", "tau2.", nm[is_sd])
    list(label = cp$label, type = cp$type, estimate = stats::setNames(val, nm),
         nlevels = if (!is.null(cp$f)) nlevels(cp$f) else nlevels(cp$outer), fixed = !is.na(fixed[off[i] + seq_len(np[i])])) })
  out <- list(call = cl, formula = formula, family = family, type = "meta_mv", beta = b, vcov = vb, components = rep_comp,
              sigma2 = unlist(lapply(rep_comp, function(z) if (z$type %in% c("level", "levelR")) stats::setNames(z$estimate, z$label))),
              theta = th, k = k, p = p, QE = QE, QEp = stats::pchisq(QE, k - p, lower.tail = FALSE),
              QM = QM, QMdf = length(jm), QMp = if (is.na(QM)) NA_real_ else stats::pchisq(QM, length(jm), lower.tail = FALSE),
              logLik = ev$ll, method = method, test = "z", df = k - p, convergence = best$convergence, npar_cov = length(free),
              nlevels = vapply(rep_comp, `[[`, 0L, "nlevels"))
  class(out) <- c("reg_meta_struct", "reg_meta_mv")
  out
}

#' @export
print.reg_meta_struct <- function(x, digits = 4, ...) {
  cat(sprintf("Multilevel / multivariate meta-analysis (k = %d; %s) [omnireg]\n", x$k, x$method))
  for (cp in x$components) {
    cat(sprintf("\n%s: %s (%d %s)\n", cp$label, switch(cp$type, level = "variance component", levelR = "variance component with known correlation",
                                                     GEN = "random intercepts/slopes, unstructured", paste(cp$type, "structure")),
                cp$nlevels, if (cp$type %in% c("level", "levelR")) "levels" else "clusters"))
    e <- cp$estimate; print(data.frame(estimate = signif(e, digits), fixed = ifelse(cp$fixed, "yes", ""), row.names = names(e)))
  }
  cat(sprintf("\nResidual heterogeneity: Q(df = %d) = %.4f, p %s\n", x$df, x$QE, fmt_p(x$QEp)))
  if (!is.na(x$QM)) cat(sprintf("Test of moderators: QM(df = %d) = %.4f, p %s\n", x$QMdf, x$QM, fmt_p(x$QMp)))
  tb <- meta_coef_table(x); cat("\n")
  print(data.frame(Estimate = signif(tb$estimate, digits), SE = signif(tb$std.error, digits), z = sprintf("%.3f", tb$statistic), p = fmt_p(tb$p.value),
                   Lower = signif(tb$conf.low, digits), Upper = signif(tb$conf.high, digits), row.names = tb$term, check.names = FALSE))
  invisible(x)
}
#' @export
logLik.reg_meta_struct <- function(object, ...) structure(object$logLik, df = object$p + object$npar_cov, class = "logLik")
