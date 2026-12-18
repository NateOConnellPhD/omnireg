# ---------------------------------------------------------------------------------------------
# Nonlinear (mixed-effects) models, nlme's formulation: y = f(phi, x) + e, phi = A beta + B b, b ~ N(0, s^2 D).
# Lindstrom and Bates (1990): penalized nonlinear least squares for (beta, b) at fixed D, alternated with a linear
# mixed model fit of the model linearized at the current estimates; the LMM steps run in the C++ engine. The final
# linearized model is fitted by reg(), so summary(), anova() and the df methods of linear mixed models apply.
# ---------------------------------------------------------------------------------------------

#' Nonlinear mixed-effects models
#'
#' `reg_nl(height ~ SSlogis(age, Asym, xmid, scal), data, fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree,
#' start = c(Asym = 200, xmid = 700, scal = 350))` fits the model of nlme::nlme by the same Lindstrom-Bates
#' algorithm (ML by default, as nlme; REML = TRUE for REML). Without `random` it is nonlinear least squares
#' (nls). The model's right-hand side is any R expression in the data and the parameters; selfStart models
#' supply their own gradient, other expressions are differentiated numerically.
#' @param model two-sided formula: response ~ nonlinear expression
#' @param data data frame
#' @param fixed formula `p1 + p2 ~ 1`, or a list of formulas `p ~ covariates`, one per parameter
#' @param random NULL, or `p1 + p2 ~ 1 | group` (general covariance), or with `cov = "diag"` independent effects
#' @param start named starting values of the fixed effects (one per parameter, or per coefficient)
#' @param REML REML (TRUE) or ML (FALSE, default as nlme)
#' @param cov "us" (general, nlme's pdSymm) or "diag" (pdDiag) covariance of the random effects
#' @param control list: maxit (outer iterations, 50), tol (relative change, 1e-6)
#' @return an omnireg fit (the linear mixed model at convergence, with the nonlinear model attached as $nl)
#' @export
reg_nl <- function(model, data, fixed, random = NULL, start, REML = FALSE, cov = c("us", "diag"), control = list()) {
  cl <- match.call(); cov <- match.arg(cov)
  ctrl <- utils::modifyList(list(maxit = 50L, tol = 1e-6), control)
  data <- as.data.frame(data)
  yname <- all.vars(model[[2]]); y <- eval(model[[2]], data, environment(model))
  rhs <- model[[3]]; env <- environment(model)
  # fixed effects: one design per parameter
  fl <- if (inherits(fixed, "formula")) { pn <- all.vars(fixed[[2]]); lapply(pn, function(p) stats::as.formula(paste(p, "~", deparse(fixed[[3]])), env = env)) } else fixed
  pnames <- vapply(fl, function(f) all.vars(f[[2]]), "")
  Al <- lapply(fl, function(f) { tt <- stats::terms(f[-2]); stats::model.matrix(tt, stats::model.frame(tt, data)) })
  cn <- unlist(lapply(seq_along(Al), function(j) if (ncol(Al[[j]]) == 1 && colnames(Al[[j]]) == "(Intercept)") pnames[j] else paste0(pnames[j], ".", colnames(Al[[j]]))))
  pj <- vapply(Al, ncol, 0L); boff <- c(0, cumsum(pj)); p <- sum(pj); n <- length(y)
  beta <- if (length(start) == p) unname(start) else { b0 <- numeric(p); for (j in seq_along(pnames)) b0[boff[j] + 1] <- start[[pnames[j]]]; b0 }
  # random effects
  rpn <- character(0); grp <- NULL
  if (!is.null(random)) {
    rf <- random; if (!is.call(rf[[3]]) || !identical(rf[[3]][[1]], as.name("|"))) stop("random: give p1 + p2 ~ 1 | group")
    rpn <- all.vars(rf[[2]]); grp <- factor(eval(rf[[3]][[3]], data, env)); codes <- as.integer(grp) - 1L; G <- nlevels(grp)
    if (!all(rpn %in% pnames)) stop("random-effect parameters must be among the fixed-effect parameters")
    if (!identical(deparse(rf[[3]][[2]]), "1")) stop("random effects: only ~ 1 | group per parameter is supported")
  }
  rj <- match(rpn, pnames); q <- length(rpn)
  phi_of <- function(beta, B) { Ph <- vapply(seq_along(pnames), function(j) drop(Al[[j]] %*% beta[boff[j] + seq_len(pj[j])]), numeric(n))
    if (!is.matrix(Ph)) Ph <- matrix(Ph, n)
    if (q) Ph[, rj] <- Ph[, rj] + B[codes + 1L, , drop = FALSE]
    colnames(Ph) <- pnames; Ph }
  f_of <- function(Ph, grad = TRUE) {
    ev <- new.env(parent = env); for (v in names(data)) assign(v, data[[v]], ev); for (j in seq_along(pnames)) assign(pnames[j], Ph[, j], ev)
    val <- eval(rhs, ev)
    J <- attr(val, "gradient")
    if (grad && (is.null(J) || !all(pnames %in% colnames(J)))) {
      J <- vapply(seq_along(pnames), function(j) { h <- 1e-6 * pmax(abs(Ph[, j]), 1e-3); a <- b <- Ph; a[, j] <- a[, j] + h; b[, j] <- b[, j] - h
        (f_of(a, FALSE)$f - f_of(b, FALSE)$f) / (2 * h) }, numeric(n))
      if (!is.matrix(J)) J <- matrix(J, n)
      colnames(J) <- pnames
    }
    list(f = as.numeric(val), J = if (grad) J[, pnames, drop = FALSE] else NULL)
  }
  designs <- function(beta, B) {
    Ph <- phi_of(beta, B); fv <- f_of(Ph)
    X <- do.call(cbind, lapply(seq_along(pnames), function(j) fv$J[, j] * Al[[j]])); colnames(X) <- cn
    Z <- if (q) fv$J[, rj, drop = FALSE] else NULL
    list(f = fv$f, X = X, Z = Z)
  }
  if (!q) {                                  # nonlinear least squares (Gauss-Newton with step halving)
    rss <- function(b) sum((y - f_of(phi_of(b, NULL), FALSE)$f)^2)
    cur <- rss(beta)
    for (it in seq_len(200)) {
      d <- designs(beta, NULL); st <- qr.coef(qr(d$X), y - d$f); st[is.na(st)] <- 0
      a <- 1; repeat { nb <- beta + a * st; nr <- rss(nb); if (is.finite(nr) && nr <= cur) break; a <- a / 2; if (a < 1e-10) break }
      if (a < 1e-10) break
      conv <- max(abs(nb - beta) / (abs(beta) + 1e-8)) < ctrl$tol * 1e-2; beta <- nb; cur <- nr
      if (conv) break
    }
    d <- designs(beta, NULL)
    s2 <- cur / (n - p); V <- s2 * chol2inv(qr.R(qr(d$X))); dimnames(V) <- list(cn, cn)
    out <- list(call = cl, formula = model, family = c(family_info(stats::gaussian()), list(family = "gaussian", link = "identity")), type = "lm",
                beta = stats::setNames(beta, cn), vcov = V, sigma = sqrt(s2), varcor = list(), ranef = list(), smooth_coef = list(), smooth_var = list(),
                thresholds = NULL, extra = numeric(0), REML = FALSE, deviance = cur, logLik = -n / 2 * (log(2 * pi) + log(cur / n) + 1), npar = p + 1L,
                nobs = n, ngrps = integer(0), y = y, X = d$X, eta = d$f, eta_fixed = d$f, fitted = d$f, nore = TRUE, re = list(), re_Xt = list(), re_codes = list(),
                nl = list(model = model, fixed = fl, pnames = pnames, A = Al, boff = boff, pj = pj, f_of = f_of, phi_of = phi_of, data = data, rss = cur),
                frame = list(data = data, env = env), cache = new.env(parent = emptyenv()), penalty = "none", nAGQ = 1L, convergence = 0L, message = "Gauss-Newton")
    class(out) <- "regfit"
    return(out)
  }
  # ---- Lindstrom-Bates iterations with the LMM engine
  structs <- list(cov_struct(cov, q, rpn))
  map <- make_map(structs)
  B <- matrix(0, G, q); psi <- NULL
  lmm_step <- function(w, X, Z, psi0) {
    ptr <- engine_setup(X, w, list(codes), list(Z), G, 0L, REML, 0L)
    fn <- function(ps) engine_dev(ptr, map$theta(ps))
    gr <- function(ps) drop(crossprod(map$jac(ps), engine_grad(ptr, map$theta(ps))))
    o <- stats::optim(if (is.null(psi0)) map$start else psi0, fn, gr, method = "L-BFGS-B", lower = map$lower, upper = map$upper,
                      control = list(factr = 1e3, maxit = 1000))
    engine_dev(ptr, map$theta(o$par)); r <- engine_results(ptr)
    list(psi = o$par, beta = r$beta, B = matrix(r$b, ncol = q, byrow = TRUE), sigma = r$sigma, dev = o$value)
  }
  # penalized nonlinear least squares at fixed relative covariance T T': Gauss-Newton on (beta, u), b = T u
  pnls <- function(beta, B, Tm) {
    Ti <- tryCatch(solve(Tm), error = function(e) pinv(Tm))
    U <- B %*% t(Ti)
    obj <- function(beta, U) { fv <- f_of(phi_of(beta, U %*% t(Tm)), FALSE)$f; sum((y - fv)^2) + sum(U^2) }
    cur <- obj(beta, U)
    for (k in seq_len(100)) {
      d <- designs(beta, U %*% t(Tm))
      ZT <- d$Z %*% Tm                                       # n x q, rows of the group's block
      Zf <- matrix(0, n, G * q); Zf[cbind(rep(seq_len(n), q), as.vector(outer(codes * q, seq_len(q), "+")))] <- as.vector(ZT)
      Jm <- rbind(cbind(d$X, Zf), cbind(matrix(0, G * q, p), diag(G * q)))
      rr <- c(y - d$f, -as.vector(t(U)))
      st <- qr.coef(qr(Jm), rr); st[is.na(st)] <- 0
      a <- 1
      repeat { nb <- beta + a * st[seq_len(p)]; nU <- U + a * matrix(st[p + seq_len(G * q)], G, q, byrow = TRUE); nv <- obj(nb, nU)
        if (is.finite(nv) && nv <= cur) break; a <- a / 2; if (a < 1e-8) break }
      if (a < 1e-8) break
      done <- (cur - nv) < 1e-12 * (1 + cur) && max(abs(a * st)) < 1e-9 * (1 + max(abs(c(beta, U))))
      beta <- nb; U <- nU; cur <- nv
      if (done) break
    }
    list(beta = beta, B = U %*% t(Tm))
  }
  conv <- FALSE
  # first LME step at the starting values gives D
  for (it in seq_len(ctrl$maxit)) {
    d <- designs(beta, B)
    w <- y - d$f + drop(d$X %*% beta) + rowSums(d$Z * B[codes + 1L, , drop = FALSE])
    st <- lmm_step(w, d$X, d$Z, psi)
    dpsi <- if (is.null(psi)) Inf else max(abs(st$psi - psi) / (abs(psi) + 1e-3))
    psi <- st$psi
    Tm <- structs[[1]]$Tfun(psi)
    pn <- pnls(beta, B, Tm)
    dbeta <- max(abs(pn$beta - beta) / (abs(beta) + 1e-6))
    beta <- pn$beta; B <- pn$B
    if (dbeta < ctrl$tol && dpsi < ctrl$tol) { conv <- TRUE; break }
  }
  if (!conv) warning("the nonlinear mixed model did not converge in ", ctrl$maxit, " iterations")
  # final linearized LMM through reg(): every LMM method applies
  d <- designs(beta, B)
  w <- y - d$f + drop(d$X %*% beta) + rowSums(d$Z * B[codes + 1L, , drop = FALSE])
  xn <- paste0(".x", seq_len(p)); zn <- paste0(".z", seq_len(q))
  dd <- data.frame(.w = w, d$X, d$Z, .grp = grp); names(dd) <- c(".w", xn, zn, ".grp")
  re_term <- sprintf("(0 + %s | .grp)", paste(zn, collapse = " + "))
  if (cov == "diag") re_term <- sprintf("diag%s", re_term)
  ff <- stats::as.formula(paste(".w ~ 0 +", paste(xn, collapse = " + "), "+", re_term))
  fit <- reg(ff, dd, REML = REML)
  names(fit$beta) <- cn; dimnames(fit$vcov) <- list(cn, cn); colnames(fit$X) <- cn
  g1 <- names(fit$varcor)[1]
  dimnames(fit$varcor[[g1]]) <- list(rpn, rpn); colnames(fit$ranef[[g1]]) <- rpn
  names(fit$varcor) <- names(fit$ranef) <- deparse(random[[3]][[3]])
  fit$re[[1]]$group <- deparse(random[[3]][[3]]); colnames(fit$re_Xt[[1]]) <- rpn
  fit$formula <- model; fit$call <- cl
  if (length(fit$ngrps)) names(fit$ngrps) <- deparse(random[[3]][[3]])
  Ph <- phi_of(beta, B); fv <- f_of(Ph, FALSE)$f; f0 <- f_of(phi_of(beta, B * 0), FALSE)$f
  fit$fitted <- fv; fit$eta <- fv; fit$eta_fixed <- f0; fit$y <- y
  fit$nl <- list(model = model, fixed = fl, random = random, pnames = pnames, rpn = rpn, A = Al, boff = boff, pj = pj, f_of = f_of, phi_of = phi_of,
                 data = data, group = grp, B = B, iterations = it, converged = conv, cov = cov, y = y)
  fit
}

# predictions of a nonlinear (mixed) model: population level (b = 0) or with the random effects of known groups
predict_nl <- function(fit, newdata = NULL, re.form = NULL) {
  nl <- fit$nl
  if (is.null(newdata)) return(if (is.null(re.form) || is.null(nl$B)) fit$fitted else fit$eta_fixed)
  nd <- as.data.frame(newdata); n0 <- nrow(nd)
  Al <- lapply(nl$fixed, function(f) { tt <- stats::terms(f[-2]); stats::model.matrix(tt, stats::model.frame(tt, nd)) })
  Ph <- vapply(seq_along(nl$pnames), function(j) drop(Al[[j]] %*% fit$beta[nl$boff[j] + seq_len(nl$pj[j])]), numeric(n0))
  if (!is.matrix(Ph)) Ph <- matrix(Ph, n0)
  if (is.null(re.form) && !is.null(nl$B)) {
    g <- eval(nl$random[[3]][[3]], nd, environment(nl$model)); cd <- match(as.character(g), levels(nl$group))
    ok <- !is.na(cd); rj <- match(nl$rpn, nl$pnames)
    Ph[ok, rj] <- Ph[ok, rj] + nl$B[cd[ok], , drop = FALSE]
  }
  ev <- new.env(parent = environment(nl$model)); for (v in names(nd)) assign(v, nd[[v]], ev)
  for (j in seq_along(nl$pnames)) assign(nl$pnames[j], Ph[, j], ev)
  as.numeric(eval(nl$model[[3]], ev))
}
