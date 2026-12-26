# ---------------------------------------------------------------------------------------------
# Inference after penalized regression (gaussian linear models), written from the papers:
#   * the desparsified (debiased) lasso: van de Geer, Buhlmann, Ritov and Dezeure (2014), Zhang and Zhang (2014),
#     with the nodewise-lasso tuning of Dezeure, Buhlmann, Meier and Meinshausen (2015, Appendix A.1); the same
#     one-step correction applies to an elastic-net fit as the initial estimator;
#   * ridge projection: Buhlmann (2013), in the form of Dezeure et al. (2015, Section 2.1.2) that targets beta_j;
#   * selective inference conditional on the selected set and signs at the fitted penalty: the polyhedral lemma of
#     Lee, Sun, Sun and Taylor (2016), with the selection event of the elastic net written from its optimality
#     conditions;
#   * the error SD by the scaled lasso (Sun and Zhang 2012), and the multiplicity adjustment for dependent
#     statistics by simulation from their joint Gaussian law (Buhlmann 2013, Section 3).
# All computations are on the centered and standardized design (columns with mean 0 and mean square 1), the scale
# the engine fits on; estimates and standard errors are returned on the scale of the original columns.
# ---------------------------------------------------------------------------------------------

#' Inference after lasso, elastic-net and ridge regression
#'
#' Confidence intervals and p values for the coefficients of a penalized linear regression.
#'
#' `method = "debiased"` (lasso and elastic-net fits) is the desparsified lasso (van de Geer et al. 2014; Zhang and
#' Zhang 2014): with \eqn{Z_j} the residuals of the lasso regression of column \eqn{j} on the other columns,
#' \deqn{b_j = \hat\beta_j + Z_j^\top (y - X\hat\beta) / Z_j^\top X_j, \qquad
#'   \mathrm{se}(b_j) = \hat\sigma \|Z_j\|_2 / |Z_j^\top X_j|,}{b_j = beta_j + Z_j'(y - X beta) / Z_j'X_j, se(b_j) = sigma ||Z_j|| / |Z_j'X_j|,}
#' asymptotically normal for every coefficient, whether selected or not, when the coefficient vector is sparse.
#' For logistic and Poisson fits (van de Geer et al. 2014, Section 3) X and the residuals are those of the working
#' weights at the fit: the columns of \eqn{W^{1/2}X} with the weighted intercept projected out, and \eqn{(y - \hat\mu)/
#' W^{1/2}}; with exact nodewise residuals the estimator is one Newton step from the fit.
#' The fit's own coefficients are the initial estimator (lasso or elastic net). The nodewise penalties follow
#' `nodewise`: "zz" (default; Dezeure et al. 2015, Appendix A.1, after Zhang and Zhang 2014) takes the common penalty
#' that minimizes the cross-validation error averaged over all nodewise regressions, then for each column the
#' smallest penalty whose variance factor \eqn{\|Z_j\|^2/(Z_j^\top X_j)^2} is at most 1.25 times its value there
#' (hdi's `do.ZnZ` instead takes one penalty for all columns, with the 25% inflation on average);
#' "cv" keeps the common cross-validated penalty; "theory" uses \eqn{\sqrt{2\log(p)/n}}. With `robust = TRUE` the
#' standard errors are \eqn{\sqrt{\sum_i Z_{ij}^2 r_i^2}/|Z_j^\top X_j|}, r the residuals of the fit (valid under
#' heteroscedastic errors).
#'
#' `method = "ridge_projection"` (Buhlmann 2013) corrects the ridge estimator (penalty \eqn{\lambda = 1/n} on
#' the standardized scale) for the bias of projecting onto the row space of X, with the cross-validated lasso as the
#' initial estimator (as Dezeure et al. 2015), and widens the interval by the bound \eqn{\Delta_j = \max_{k \ne j}|P_{jk}/P_{jj}|(\log(p)/n)^{1/2-\xi}}
#' on the remaining bias (\eqn{\xi = 0.05}); its p values are \eqn{2(1 - \Phi((|b_j| - \Delta_j)_+/\mathrm{se}_j))},
#' conservative by construction. It is the default for ridge fits (whose coefficients cannot serve as the initial
#' estimator of the debiased lasso).
#'
#' `method = "selective"` (lasso and elastic-net fits) gives intervals for the coefficients of the selected
#' variables in the least-squares regression on the selected set, conditional on the selected set and the signs
#' at the fitted penalty (Lee et al. 2016): the event is a polyhedron in y, and the statistic is a normal truncated to
#' the interval that event leaves, whose quantiles are inverted for the interval. The penalty is treated as fixed,
#' as in Lee et al.; with a cross-validated penalty that ignores its selection.
#'
#' The error SD is `sigma` if given, otherwise the scaled lasso estimate (Sun and Zhang 2012, with the penalty level
#' \eqn{\sqrt{2} L_n(k/p)} of Sun and Zhang 2013, \eqn{L_n(t) = n^{-1/2}\Phi^{-1}(1-t)}), or the residual SD of least squares on all columns when `n > p + 10` and
#' `sigma = "ls"`.
#'
#' `adjust` corrects the p values for multiplicity: "holm", "bonferroni", "BH", "BY" (as [stats::p.adjust()]) or
#' "westfall", which uses the joint normal law of the statistics (Buhlmann 2013, Section 3: \eqn{P_{corr,j} =
#' F(P_j)}, F the distribution of the smallest p value under the global null, by `nsim` draws), and with it
#' simultaneous intervals (`conf.low.sim`, `conf.high.sim`) from the quantile of the largest |Z|.
#' @param fit a fit of [reg_penalized()] or `reg(..., penalty = )` with a lasso, elastic-net or ridge penalty: gaussian
#'   (all methods), or logistic or Poisson ("debiased")
#' @param method "auto" (debiased for lasso and elastic net, ridge_projection for ridge), "debiased",
#'   "ridge_projection" or "selective"
#' @param level confidence level
#' @param sigma the error SD, or "scaled" (scaled lasso, default) or "ls" (least squares, n > p + 10)
#' @param nodewise penalties of the nodewise regressions: "zz", "cv" or "theory"
#' @param robust heteroscedasticity-robust standard errors (debiased)
#' @param adjust multiplicity adjustment of the p values
#' @param nsim draws for `adjust = "westfall"`
#' @param seed random seed for the cross-validation folds and the draws
#' @param xi exponent of the bias bound (ridge projection)
#' @return A data frame of class `reg_postselect`: term, estimate, std.error, conf.low, conf.high, statistic, p.value,
#'   p.adjusted (and the simultaneous limits for "westfall"); for "selective" only the selected variables, with the
#'   truncation limits of the statistic.
#' @references Buhlmann P (2013). Statistical significance in high-dimensional linear models. Bernoulli
#'   19:1212-1242.
#'
#'   Dezeure R, Buhlmann P, Meier L, Meinshausen N (2015). High-dimensional inference: confidence intervals,
#'   p-values and R-software hdi. Statistical Science 30:533-558.
#'
#'   Lee JD, Sun DL, Sun Y, Taylor JE (2016). Exact post-selection inference, with application to the lasso. Annals
#'   of Statistics 44:907-927.
#'
#'   Sun T, Zhang C-H (2012). Scaled sparse linear regression. Biometrika 99:879-898.
#'
#'   van de Geer S, Buhlmann P, Ritov Y, Dezeure R (2014). On asymptotically optimal confidence regions and tests
#'   for high-dimensional models. Annals of Statistics 42:1166-1202.
#'
#'   Zhang C-H, Zhang SS (2014). Confidence intervals for low dimensional parameters in high dimensional linear
#'   models. Journal of the Royal Statistical Society B 76:217-242.
#' @examples
#' set.seed(1); n <- 100; p <- 60
#' X <- matrix(rnorm(n * p), n); colnames(X) <- paste0("x", 1:p)
#' y <- drop(X[, 1:3] %*% c(1, -0.8, 0.6)) + rnorm(n)
#' f <- reg_penalized(X, y, penalty = lasso(), tune = reg_tune("cv"))
#' head(reg_postselect(f))                         # desparsified lasso, every coefficient
#' reg_postselect(f, method = "selective")         # selected variables, given the selection
#' fr <- reg_penalized(X, y, penalty = ridge(), tune = reg_tune("cv"))
#' head(reg_postselect(fr))                        # ridge projection
#' @export
reg_postselect <- function(fit, method = c("auto", "debiased", "ridge_projection", "selective"), level = 0.95, sigma = "scaled",
                           nodewise = c("zz", "cv", "theory"), robust = FALSE,
                           adjust = c("holm", "bonferroni", "BH", "BY", "westfall", "none"), nsim = 10000, seed = 1, xi = 0.05) {
  method <- match.arg(method); nodewise <- match.arg(nodewise); adjust <- match.arg(adjust)
  if (!(is.numeric(level) && length(level) == 1 && level > 0 && level < 1)) stop("reg_postselect(): level is between 0 and 1")
  pr <- ps_problem(fit)
  if (method == "auto") method <- if (pr$alpha == 0) "ridge_projection" else "debiased"
  if (method %in% c("debiased", "selective") && pr$alpha == 0)
    stop("reg_postselect(): a ridge fit's coefficients are not sparse; use method = \"ridge_projection\"")
  if (pr$glm && method != "debiased") stop("reg_postselect(): logistic and Poisson fits have method = \"debiased\"")
  sig <- if (pr$glm) list(sigma = 1, how = "dispersion 1", beta_s = NULL) else ps_sigma(pr, sigma)
  out <- pen_with_seed(seed, switch(method,
    debiased = ps_debiased(pr, sig, level, nodewise, robust),
    ridge_projection = ps_ridge(pr, sig, level, xi),
    selective = ps_selective(pr, sig, level)))
  if (method != "selective") out <- pen_with_seed(seed, ps_adjust(out, adjust, nsim, level))
  else { out$p.adjusted <- if (adjust %in% c("westfall", "none")) out$p.value else stats::p.adjust(out$p.value, adjust)
         if (adjust == "westfall") warning("reg_postselect(): adjust = \"westfall\" is for the debiased and ridge-projection statistics; selective p values are not adjusted", call. = FALSE) }
  attr(out, "joint") <- NULL
  rownames(out) <- NULL
  for (k in names(out)) if (is.numeric(out[[k]])) out[[k]] <- unname(out[[k]])
  structure(out, class = c("reg_postselect", "data.frame"), method = method, sigma = sig$sigma, sigma_method = sig$how,
            adjust = adjust, level = level, n = pr$n, p = pr$p, penalty = pr$label, lambda = pr$lambda)
}

#' @export
print.reg_postselect <- function(x, digits = 4, ...) {
  m <- attr(x, "method")
  lab <- switch(m, debiased = "Desparsified (debiased) estimator", ridge_projection = "Ridge projection (bias-corrected, with bias bound)",
                selective = "Selective inference given the selected set and signs (polyhedral lemma)")
  sd_txt <- if (identical(attr(x, "sigma_method"), "dispersion 1")) "" else sprintf("; error SD %.4g (%s)", attr(x, "sigma"), attr(x, "sigma_method"))
  cat(sprintf("%s after %s; n = %d, p = %d%s\n", lab, attr(x, "penalty"), attr(x, "n"), attr(x, "p"), sd_txt))
  if (attr(x, "adjust") != "none") cat(sprintf("p.adjusted: %s\n", attr(x, "adjust")))
  cat("\n")
  d <- as.data.frame(unclass(x), stringsAsFactors = FALSE); attributes(d)[c("method", "sigma", "sigma_method", "adjust", "level", "n", "p", "penalty", "lambda")] <- NULL
  num <- vapply(d, is.numeric, NA)
  for (k in names(d)[num]) d[[k]] <- if (k %in% c("p.value", "p.adjusted")) fmt_p(d[[k]]) else signif(d[[k]], digits)
  print(d, row.names = FALSE)
  invisible(x)
}

# ---- the problem on the standardized scale ---------------------------------------------------------------------

ps_problem <- function(fit) {
  if (!inherits(fit, "reg_pen")) stop("reg_postselect(): fit must come from reg_penalized() or reg(..., penalty = )")
  kind <- fit$family$kind
  glm <- kind %in% c("binomial", "poisson")
  if (!(kind == "gaussian" || (kind == "binomial" && identical(fit$family$codes$link, 2L)) || (kind == "poisson" && identical(fit$family$codes$link, 1L))))
    stop("reg_postselect(): gaussian, logistic (binomial, logit link) and Poisson (log link) models")
  pen <- fit$pen
  if (!identical(pen$type, "enet") || !is.null(pen$adaptive)) stop("reg_postselect(): lasso, elastic-net and ridge penalties")
  if (length(unique(fit$weights)) > 1) stop("reg_postselect(): observation weights are not supported")
  if (!is.null(fit$offset)) stop("reg_postselect(): offsets are not supported")
  sp <- fit$settings
  if (any(is.finite(sp$lower)) || any(is.finite(sp$upper))) stop("reg_postselect(): coefficient limits are not supported")
  if (is.null(fit$selected) || length(fit$lambda) != 1) stop("reg_postselect(): the fit has no single selected penalty")
  X <- as.matrix(fit$design); y <- as.numeric(fit$resp$y); n <- nrow(X); p <- ncol(X)
  if (n < 3) stop("reg_postselect(): too few observations")
  b <- pen_coef_at(fit, NULL)
  a0 <- if (isTRUE(fit$intercept)) b[[1]] else 0
  beta <- as.numeric(b[fit$vnames])
  pf <- sp$pf; pf[sp$exclude] <- 0
  if (glm) {
    # GLMs (van de Geer et al. 2014, Section 3): the design weighted by the square roots of the working weights at the
    # fit, the (weighted) intercept projected out, standardized; residuals (y - mu) / sqrt(w) in the same space
    eta <- a0 + drop(X %*% beta)
    mu <- if (kind == "binomial") stats::plogis(eta) else exp(eta)
    w <- if (kind == "binomial") mu * (1 - mu) else mu
    if (any(w < 1e-10)) warning("reg_postselect(): fitted probabilities or means at the boundary; the debiased inference may be inaccurate", call. = FALSE)
    u <- sqrt(pmax(w, 1e-12))
    Xw <- X * u
    if (isTRUE(fit$intercept)) Xw <- Xw - outer(u, drop(crossprod(u, Xw)) / sum(u^2))
    s <- sqrt(colSums(Xw^2) / n)
    if (any(s <= 1e-12)) stop("reg_postselect(): constant columns: ", paste(fit$vnames[s <= 1e-12], collapse = ", "))
    Xs <- Xw / rep(s, each = n)
    return(list(X = X, Xs = Xs, y = y, yc = NULL, resid = (y - mu) / u, n = n, p = p, s = s, beta_s = beta * s, beta = beta, a0 = a0,
                lambda = fit$lambda, alpha = sp$alpha, pf = pf, intercept = isTRUE(fit$intercept), vnames = fit$vnames,
                label = paste(trimws(pen_label(pen)), if (kind == "binomial") "(logistic)" else "(Poisson)"), excluded = sp$exclude,
                glm = TRUE, kind = kind))
  }
  xm <- if (isTRUE(fit$intercept)) colMeans(X) else rep(0, p)
  Xc <- X - rep(xm, each = n)
  s <- if (isTRUE(sp$standardize)) sqrt(colSums(Xc^2) / n) else rep(1, p)
  if (any(s <= 1e-12)) stop("reg_postselect(): constant columns: ", paste(fit$vnames[s <= 1e-12], collapse = ", "))
  Xs <- Xc / rep(s, each = n)
  yc <- if (isTRUE(fit$intercept)) y - mean(y) else y
  list(X = X, Xs = Xs, y = y, yc = yc, resid = yc - drop(Xs %*% (beta * s)), n = n, p = p, s = s, xm = xm, beta_s = beta * s,
       beta = beta, a0 = a0, lambda = fit$lambda, alpha = sp$alpha, pf = pf, intercept = isTRUE(fit$intercept), vnames = fit$vnames,
       label = trimws(pen_label(pen)), excluded = sp$exclude, glm = FALSE, kind = kind)
}

# a lasso path (or one fit) on the standardized scale: (1/(2n)) ||y - X b||^2 + lambda ||b||_1, no intercept
ps_lasso <- function(X, y, lambda = NULL, nlambda = 100, lmr = NULL, thresh = 1e-10, warm = NULL) {
  p <- ncol(X)
  sp <- pen_settings(p, pen_family_codes("gaussian"), intercept = FALSE, standardize = FALSE, thresh = thresh, maxit = 1e7,
                     early_stop = FALSE)
  sp$fdev <- 0
  res <- pen_run(X, y, rep(1, nrow(X)), NULL, sp, lambda, nlambda, lmr, warm = warm)
  B <- matrix(0, p, length(res$lambda))
  if (length(res$beta_x)) B[cbind(res$beta_i + 1L, rep(seq_along(res$lambda), diff(res$beta_p)))] <- res$beta_x
  list(lambda = res$lambda, beta = B)
}

# error SD: given, scaled lasso (Sun and Zhang 2012), or least squares
ps_sigma <- function(pr, sigma) {
  if (is.numeric(sigma)) { if (length(sigma) != 1 || !(sigma > 0)) stop("reg_postselect(): sigma must be a positive number")
    return(list(sigma = sigma, how = "given", beta_s = NULL)) }
  sigma <- match.arg(sigma, c("scaled", "ls"))
  n <- pr$n; p <- pr$p; df_int <- pr$intercept
  if (sigma == "ls") {
    if (n <= p + 10) stop("reg_postselect(): sigma = \"ls\" needs n > p + 10")
    r <- stats::lm.fit(pr$Xs, pr$yc)$residuals
    return(list(sigma = sqrt(sum(r^2) / (n - p - df_int)), how = "least squares", beta_s = NULL))
  }
  sc <- ps_scaled_lasso(pr$Xs, pr$yc)
  list(sigma = sc$sigma, how = "scaled lasso", beta_s = sc$beta)
}

# the scaled lasso's penalty level of Sun and Zhang (2013, Section 4.3): sqrt(2) L_n(k/p), L_n(t) = n^{-1/2}
# qnorm(1 - t), k the solution of k = L_1(k/p)^4 + 2 L_1(k/p)^2
ps_lam0 <- function(n, p) {
  L1 <- function(k) stats::qnorm(1 - k / p)
  f <- function(k) k - L1(k)^4 - 2 * L1(k)^2
  k <- if (f(1e-8) < 0) stats::uniroot(f, c(1e-8, p / 2), tol = 1e-10)$root else 1e-8
  sqrt(2) * stats::qnorm(1 - k / p) / sqrt(n)
}

ps_scaled_lasso <- function(X, y, lam0 = ps_lam0(nrow(X), ncol(X)), tol = 1e-8, maxit = 200) {
  n <- nrow(X); s <- sqrt(sum(y^2) / n); b <- NULL
  for (it in seq_len(maxit)) {
    f <- ps_lasso(X, y, lambda = lam0 * s, warm = if (!is.null(b)) list(beta = b, a0 = 0, lambda = lam0 * s))
    b <- f$beta[, 1]; s_new <- sqrt(sum((y - X %*% b)^2) / n)
    if (abs(s_new - s) < tol * s) { s <- s_new; break }
    s <- s_new
  }
  list(sigma = s, beta = b, lambda = lam0 * s)
}

# ---- desparsified lasso ------------------------------------------------------------------------------------------

# nodewise residuals Z (n x p) on the standardized scale (src/postselect.cpp)
ps_nodewise <- function(Xs, how, nfolds = 10) {
  n <- nrow(Xs); p <- ncol(Xs)
  if (p == 1) return(Xs)
  C <- crossprod(Xs) / n; diag(C) <- 0
  lmax <- max(abs(C)); if (!(lmax > 0)) return(Xs)
  nth <- pen_threads(NULL)
  if (how == "theory") return(ps_nodewise_cpp(Xs, sqrt(2 * log(p) / n), rep(0L, p), nth, 1e-7, 100000L)$Z)
  lmr <- if (n < p) 0.01 else 1e-4
  grid <- lmax * lmr^seq(0, 1, length.out = 100)
  folds <- sample(rep_len(seq_len(nfolds), n)) - 1L
  # the cross-validation curve along the grid until its minimum is 10 points behind the last one computed (the
  # small penalties, near least squares, are the costly ones)
  if (3 * nfolds * p^2 * 8 <= 2e9) kcv <- ps_nodewise_cv_stop_cpp(Xs, folds, grid, nth, 1e-7, 100000L, 10L)$best
  else {                      # large p: folds one at a time, the grid extended until the minimum is 10 points back
    L <- 30L
    repeat {
      cverr <- ps_nodewise_cv_cpp(Xs, folds, grid[seq_len(L)], nth, 1e-7, 100000L)
      kcv <- which.min(cverr)
      if (kcv <= L - 10L || L >= length(grid)) break
      L <- min(length(grid), L + 20L)
    }
  }
  sel <- rep(kcv, p)
  if (how == "zz") {
    # each column's smallest penalty with variance factor within 1.25 times its value at the common penalty
    L <- min(length(grid), kcv + 20L)
    repeat {
      ab <- ps_nodewise_cpp(Xs, grid[seq_len(L)], rep(-1L, p), nth, 1e-7, 100000L)
      vf <- ab$A / ab$B^2
      okm <- vf <= 1.25 * vf[, kcv]
      if (L >= length(grid) || !any(okm[, L])) break
      L <- min(length(grid), L + 20L)
    }
    sel <- vapply(seq_len(p), function(j) { ok <- which(okm[j, ] & seq_len(L) >= kcv); max(ok) }, 0L)
  }
  ps_nodewise_cpp(Xs, grid, as.integer(sel - 1L), nth, 1e-7, 100000L)$Z
}

ps_debiased <- function(pr, sig, level, nodewise, robust) {
  Xs <- pr$Xs; n <- pr$n
  Z <- ps_nodewise(Xs, nodewise)
  r <- pr$resid
  zx <- colSums(Z * Xs)
  b <- pr$beta_s + drop(crossprod(Z, r)) / zx
  se <- if (robust) sqrt(colSums(Z^2 * r^2)) / abs(zx) else sig$sigma * sqrt(colSums(Z^2)) / abs(zx)
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- data.frame(term = pr$vnames, estimate = b / pr$s, std.error = se / pr$s, stringsAsFactors = FALSE)
  out$conf.low <- out$estimate - z * out$std.error; out$conf.high <- out$estimate + z * out$std.error
  out$statistic <- out$estimate / out$std.error; out$p.value <- 2 * stats::pnorm(-abs(out$statistic))
  # joint law of the statistics: columns of U have unit norm and U'U the correlation matrix
  U <- if (robust) Z * r else Z
  attr(out, "joint") <- U / rep(sqrt(colSums(U^2)), each = n)
  out
}

# ---- ridge projection ----------------------------------------------------------------------------------------------

ps_ridge <- function(pr, sig, level, xi) {
  Xs <- pr$Xs; n <- pr$n; p <- pr$p
  lam <- 1 / n
  sv <- svd(Xs); k <- sv$d > max(sv$d) * 1e-10; V <- sv$v[, k, drop = FALSE]; d <- sv$d[k]; U <- sv$u[, k, drop = FALSE]
  ev <- d^2 / n
  bR <- drop(V %*% ((d / n) / (ev + lam) * drop(crossprod(U, pr$yc))))
  P <- tcrossprod(V); Pd <- diag(P)
  # initial estimator for the bias correction: the cross-validated lasso (Dezeure et al. 2015, Section 2.1.2)
  binit <- ps_cv_lasso(Xs, pr$yc)
  corr <- drop(P %*% binit) - Pd * binit
  b <- bR / Pd - corr / Pd
  Om <- V %*% (ev / (ev + lam)^2 * t(V))
  se <- sig$sigma * sqrt(diag(Om) / n) / abs(Pd)
  Q <- abs(P / Pd); diag(Q) <- 0
  Delta <- if (length(d) == p) rep(0, p) else apply(Q, 1, max) * (log(p) / n)^(0.5 - xi)   # P = I at full column rank
  z <- stats::qnorm(1 - (1 - level) / 2)
  out <- data.frame(term = pr$vnames, estimate = b / pr$s, std.error = se / pr$s, stringsAsFactors = FALSE)
  out$conf.low <- out$estimate - (Delta + z * se) / pr$s; out$conf.high <- out$estimate + (Delta + z * se) / pr$s
  out$bias.bound <- Delta / pr$s
  out$statistic <- out$estimate / out$std.error
  out$p.value <- 2 * stats::pnorm(-pmax(abs(b) - Delta, 0) / se)
  # r x p, whose columns' Gram matrix is the correlation of Om
  attr(out, "joint") <- (sqrt(ev) / (ev + lam)) * t(V) / rep(sqrt(diag(Om)), each = length(ev))
  attr(out, "delta_z") <- Delta / se
  out
}

# the 10-fold cross-validated lasso on the standardized scale (minimum rule)
ps_cv_lasso <- function(Xs, yc, nfolds = 10) {
  f <- reg_penalized(Xs, yc, penalty = lasso(standardize = FALSE), tune = reg_tune("cv", nfolds = nfolds), intercept = FALSE)
  as.numeric(pen_coef_at(f, NULL)[f$vnames])
}

# ---- multiplicity ------------------------------------------------------------------------------------------------

ps_adjust <- function(out, adjust, nsim, level) {
  if (adjust %in% c("holm", "bonferroni", "BH", "BY")) { out$p.adjusted <- stats::p.adjust(out$p.value, adjust); return(out) }
  if (adjust == "none") { out$p.adjusted <- out$p.value; return(out) }
  U <- attr(out, "joint")                      # rows: independent standard normal inputs; Z = W U has unit variances
  W <- matrix(stats::rnorm(nsim * nrow(U)), nsim, nrow(U))
  Zs <- abs(W %*% U)
  mx <- apply(Zs, 1, max)
  pmin_sim <- 2 * stats::pnorm(-mx)
  out$p.adjusted <- pmax(vapply(out$p.value, function(pv) mean(pmin_sim <= pv), 0), out$p.value)   # F(p) >= p
  cq <- stats::quantile(mx, level, names = FALSE)
  extra <- if (is.null(out$bias.bound)) 0 else out$bias.bound
  out$conf.low.sim <- out$estimate - cq * out$std.error - extra; out$conf.high.sim <- out$estimate + cq * out$std.error + extra
  out
}

# ---- selective inference (polyhedral lemma) ----------------------------------------------------------------------

# P(X <= x | a <= X <= b), X ~ N(mu, s^2), computed in the tail where it is accurate
ps_tn_cdf <- function(x, mu, s, a, b) {
  za <- (a - mu) / s; zb <- (b - mu) / s; zx <- (x - mu) / s
  if (zx <= za) return(0); if (zx >= zb) return(1)
  if (za > 0) {                     # upper tail: survival functions
    la <- stats::pnorm(za, lower.tail = FALSE, log.p = TRUE); lx <- stats::pnorm(zx, lower.tail = FALSE, log.p = TRUE)
    lb <- stats::pnorm(zb, lower.tail = FALSE, log.p = TRUE)
    v <- exp(log1p(-exp(lx - la)) - log1p(-exp(lb - la)))
  } else if (zb < 0) {              # lower tail
    la <- stats::pnorm(za, log.p = TRUE); lx <- stats::pnorm(zx, log.p = TRUE); lb <- stats::pnorm(zb, log.p = TRUE)
    v <- exp(lx + log1p(-exp(la - lx)) - lb - log1p(-exp(la - lb)))
  } else {
    pa <- stats::pnorm(za); v <- (stats::pnorm(zx) - pa) / (stats::pnorm(zb) - pa)
  }
  min(max(v, 0), 1)
}

# the mean mu at which the truncated normal CDF at x equals q (decreasing in mu)
ps_tn_invert <- function(x, s, a, b, q) {
  f <- function(mu) ps_tn_cdf(x, mu, s, a, b) - q
  step <- s
  lo <- x - step; hi <- x + step
  k <- 0
  while (f(lo) < 0 && k < 60) { lo <- lo - step * 2^k; k <- k + 1 }
  if (f(lo) < 0) return(-Inf)
  k <- 0
  while (f(hi) > 0 && k < 60) { hi <- hi + step * 2^k; k <- k + 1 }
  if (f(hi) > 0) return(Inf)
  stats::uniroot(f, c(lo, hi), tol = 1e-10 * max(1, abs(x), s))$root
}

ps_selective <- function(pr, sig, level) {
  Xs <- pr$Xs; n <- pr$n; y <- pr$y
  # the engine fits y / sd(y) (as glmnet), so on the scale of y the ridge part's penalty is lambda (1 - alpha) / sd(y)
  sy <- sqrt(sum(pr$yc^2) / n)
  lam <- pr$lambda; a1 <- lam * pr$alpha * n; a2 <- lam * (1 - pr$alpha) * n / sy
  M <- which(pr$beta_s != 0)
  if (!length(M)) stop("reg_postselect(): no variable is selected at the fitted penalty")
  if (any(pr$excluded[M]) || any(pr$pf[M] == 0)) stop("reg_postselect(): unpenalized or excluded columns are not supported by method = \"selective\"")
  sg <- sign(pr$beta_s[M]); XM <- Xs[, M, drop = FALSE]; pfM <- pr$pf[M]
  G <- crossprod(XM) + a2 * diag(pfM, length(M))
  Gi <- solve(G)
  # optimality conditions on y (centering is absorbed: the columns are centered)
  A1 <- -(sg * Gi) %*% t(XM); b1 <- -(sg * drop(Gi %*% (a1 * pfM * sg)))
  cons_A <- A1; cons_b <- b1
  if (length(M) < pr$p) {
    Mo <- setdiff(seq_len(pr$p), M); Xo <- Xs[, Mo, drop = FALSE]; pfo <- pr$pf[Mo]
    H <- XM %*% Gi %*% t(XM)
    A2 <- t(Xo) - t(Xo) %*% H
    shift <- drop(t(Xo) %*% XM %*% Gi %*% (a1 * pfM * sg))
    pen_o <- a1 * pfo
    keep <- is.finite(pen_o) & pfo > 0
    cons_A <- rbind(cons_A, A2[keep, , drop = FALSE], -A2[keep, , drop = FALSE])
    cons_b <- c(cons_b, (pen_o - shift)[keep], (pen_o + shift)[keep])
  }
  slack <- cons_b - drop(cons_A %*% y)
  if (any(slack < -1e-6 * max(1, abs(cons_b)))) warning("reg_postselect(): the fit does not meet its optimality conditions to 1e-6 (", sum(slack < -1e-6 * max(1, abs(cons_b))),
                                         " constraints); the intervals may be inaccurate", call. = FALSE)
  a_norm <- sqrt(rowSums(cons_A^2))
  Ginv0 <- solve(crossprod(XM))
  z <- stats::qnorm(1 - (1 - level) / 2); al <- (1 - level) / 2
  res <- lapply(seq_along(M), function(k) {
    eta <- drop(XM %*% Ginv0[, k])
    est <- sum(eta * y); sd_ <- sig$sigma * sqrt(sum(eta^2))
    cvec <- eta / sum(eta^2)
    Ac <- drop(cons_A %*% cvec); ry <- slack + Ac * est       # b - A y + (A c) eta'y
    tol <- 1e-10 * a_norm * sqrt(sum(cvec^2))                    # constraints that do not move with eta'y (rounding)
    ng <- Ac < -tol; ps <- Ac > tol
    vlo <- if (any(ng)) max(ry[ng] / Ac[ng]) else -Inf
    vhi <- if (any(ps)) min(ry[ps] / Ac[ps]) else Inf
    F0 <- ps_tn_cdf(est, 0, sd_, vlo, vhi)
    lo <- ps_tn_invert(est, sd_, vlo, vhi, 1 - al); hi <- ps_tn_invert(est, sd_, vlo, vhi, al)
    c(estimate = est, std.error = sd_, conf.low = lo, conf.high = hi, p.value = 2 * min(F0, 1 - F0), vlo = vlo, vhi = vhi)
  })
  R <- do.call(rbind, res); sM <- pr$s[M]
  data.frame(term = pr$vnames[M], estimate = R[, "estimate"] / sM, std.error = R[, "std.error"] / sM, conf.low = R[, "conf.low"] / sM,
             conf.high = R[, "conf.high"] / sM, statistic = R[, "estimate"] / R[, "std.error"], p.value = R[, "p.value"],
             trunc.low = R[, "vlo"] / sM, trunc.high = R[, "vhi"] / sM, stringsAsFactors = FALSE)
}
