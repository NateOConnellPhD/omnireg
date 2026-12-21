# ---------------------------------------------------------------------------------------------
# Survey-weighted two-level mixed models by pseudo-likelihood (Pfeffermann, Skinner, Holmes, Goldstein & Rasbash
# 1998; Rabe-Hesketh & Skrondal 2006). Cluster j (the level of the random effects) enters with its sampling weight
# w_j, and each unit's log-likelihood inside the cluster's integral with its conditional weight a_ij:
#   l(theta) = sum_j w_j log integral prod_i f(y_ij | b_j)^{a_ij} N(b_j; 0, Sigma) db_j.
# The conditional weights are scaled within clusters ("size": to sum to the cluster's sample size, "effective": to its
# effective sample size, "none"). Gaussian models are integrated in closed form, binomial and Poisson models by the
# Laplace approximation or adaptive quadrature (src/svymixed.cpp). Standard errors are design-based: the sandwich
# A^{-1} J A^{-1}, with A the negative Hessian of l and J the design variance of the clusters' scores over the PSUs
# and strata (Taylor linearization, as for the other survey fits).
# ---------------------------------------------------------------------------------------------

fit_survey_mixed <- function(formula, data, family, spec, cl, env, offset = NULL, nAGQ = 1L, contrasts = NULL, control = list()) {
  if (!is.null(spec$subset)) stop("survey-weighted mixed models: domains (subset =) are not available")
  if (is.null(spec$weights)) stop("survey-weighted mixed models: give weights = ~ cluster_weight + unit_weight")
  fam <- if (is.function(family)) family() else family
  code <- switch(fam$family, gaussian = 0L, binomial = 1L, poisson = 2L,
                 stop("survey-weighted mixed models: gaussian, binomial and poisson families"))
  link <- if (code == 1L) match(fam$link, c("logit", "probit", "cloglog")) - 1L else 0L
  if (is.na(link) || (code == 0L && fam$link != "identity") || (code == 2L && fam$link != "log"))
    stop("survey-weighted mixed models: identity link (gaussian), logit / probit / cloglog (binomial), log (poisson)")
  data <- as.data.frame(data)
  W <- stats::model.frame(spec$weights, data, na.action = stats::na.pass)
  if (ncol(W) != 2) stop("survey-weighted mixed models: weights = ~ cluster_weight + unit_weight (the unit weights conditional on the cluster)")
  svy_off <- if (is.null(offset)) rep(0, nrow(data)) else as.numeric(offset)
  # the model frame, designs and starting values from the unweighted fit
  fit0 <- reg(formula, data, family = fam, offset = svy_off, contrasts = contrasts)
  if (fit0$nore) stop("survey-weighted mixed models need random-effects terms")
  kinds <- vapply(fit0$re, `[[`, "", "kind")
  if (any(kinds != "term") || !is.null(fit0$rs) || !is.null(fit0$zi) || !is.null(fit0$disp_coef) && length(fit0$disp_coef) > 1)
    stop("survey-weighted mixed models: random-effects terms only (no smooths, residual structures or zero / dispersion models)")
  cds <- fit0$re_codes
  if (!all(vapply(cds, function(z) identical(as.integer(z), as.integer(cds[[1]])), NA)))
    stop("survey-weighted mixed models: every random-effects term on one grouping factor (two-level designs)")
  structs <- vapply(fit0$structs, `[[`, "", "type")
  if (!all(structs %in% c("us", "diag"))) stop("survey-weighted mixed models: unstructured or diagonal random-effects covariances")
  rows <- fit0$frame$rows; if (is.logical(rows)) rows <- which(rows)
  w2 <- as.numeric(W[[1]])[rows]; w1 <- as.numeric(W[[2]])[rows]
  if (anyNA(w2) || anyNA(w1) || any(w2 < 0) || any(w1 < 0)) stop("survey weights must be non-negative and not missing")
  cid <- as.integer(cds[[1]]); G <- max(cid) + 1L
  w2c <- tapply(w2, cid, function(z) { if (max(z) - min(z) > 1e-8 * max(1, abs(z[1]))) NA else z[1] })
  if (anyNA(w2c)) stop("survey-weighted mixed models: the cluster weight must be constant within each cluster")
  # level-1 weights scaled within clusters
  sc <- spec$scale %||% "size"
  a <- switch(sc,
    size = w1 * stats::ave(rep(1, length(w1)), cid, FUN = sum) / stats::ave(w1, cid, FUN = sum),
    effective = w1 * stats::ave(w1, cid, FUN = sum) / stats::ave(w1^2, cid, FUN = sum),
    none = w1)
  a[!is.finite(a)] <- 0
  o <- order(cid, seq_along(cid)); start <- c(0L, cumsum(tabulate(cid + 1L, nbins = G)))
  X <- fit0$X[o, , drop = FALSE]; Z <- do.call(cbind, lapply(fit0$re_Xt, as.matrix))[o, , drop = FALSE]
  y <- as.numeric(fit0$y)[o]; m <- if (code == 1L) (if (is.null(fit0$trials)) (if (is.null(fit0$eng$trials)) rep(1, length(y)) else fit0$eng$trials) else fit0$trials)[o] else rep(1, length(y))
  off <- (if (is.null(fit0$offset)) rep(0, length(y)) else rep_len(as.numeric(fit0$offset), length(y)))[o]
  a <- a[o]; p <- ncol(X); k <- ncol(Z)
  # free entries of the lower triangle of L (by columns): whole blocks for unstructured terms, diagonals for diagonal ones
  ks <- vapply(fit0$re_Xt, ncol, 0L); ko <- c(0L, cumsum(ks))
  lt <- which(lower.tri(diag(k), diag = TRUE), arr.ind = TRUE); lt <- lt[order(lt[, 2], lt[, 1]), , drop = FALSE]
  blk <- rep(seq_along(ks), ks)
  free <- blk[lt[, 1]] == blk[lt[, 2]] & (structs[blk[lt[, 1]]] == "us" | lt[, 1] == lt[, 2])
  isdiag <- lt[free, 1] == lt[free, 2]
  S0 <- matrix(0, k, k); for (t in seq_along(ks)) { ii <- ko[t] + seq_len(ks[t]); S0[ii, ii] <- as.matrix(fit0$varcor[[t]]) }
  L0 <- t(chol(S0 + diag(1e-6 * max(1, max(diag(S0))), k)))
  par0 <- c(fit0$beta, L0[lt][free], if (code == 0L) log(fit0$sigma))
  np <- length(par0); lower <- c(rep(-Inf, p), ifelse(isdiag, 0, -Inf), if (code == 0L) -Inf)
  full <- function(x) { lv <- numeric(nrow(lt)); lv[free] <- x[p + seq_len(sum(free))]; c(x[seq_len(p)], lv, if (code == 0L) x[np]) }
  gh <- gh_normal(if (code == 0L) 1L else nAGQ)
  gr <- as.matrix(expand.grid(rep(list(seq_along(gh$z)), k)))
  Zn <- t(matrix(gh$z[gr], nrow(gr), k)); wk <- apply(matrix(gh$w[gr], nrow(gr), k), 1, prod)
  keep <- wk > 1e-14 * max(wk); Zn <- Zn[, keep, drop = FALSE]; wk <- wk[keep]
  nth <- omni_threads()
  llj <- function(x, modes = FALSE) svymix_ll(full(x), X, Z, y, m, a, off, as.integer(start), code, link, Zn, wk, nth, modes)
  obj <- function(x) { v <- llj(x)$ll; s <- -sum(w2c * v); if (is.finite(s)) s else 1e100 }
  hstep <- function(x) 1e-5 * pmax(abs(x), 0.1)
  grad <- function(x) { h <- hstep(x); vapply(seq_along(x), function(r) { e1 <- e2 <- x
    e1[r] <- x[r] + h[r]; e2[r] <- max(x[r] - h[r], lower[r]); (obj(e1) - obj(e2)) / (e1[r] - e2[r]) }, 0) }
  op <- stats::nlminb(par0, obj, grad, lower = lower, control = utils::modifyList(list(rel.tol = 1e-12, x.tol = 1e-10, iter.max = 500, eval.max = 2000), control))
  x <- op$par
  # Newton polish with the Hessian by differences of the gradient
  # Hessian: central differences of the gradient at steps h and 2h combined by Richardson extrapolation, so that the
  # truncation error is O(h^4) with a step large enough to keep the gradient's rounding out (h = 1e-3 relative)
  hess1 <- function(x, hh) vapply(seq_along(x), function(r) { e1 <- e2 <- x
    e1[r] <- x[r] + hh[r]; e2[r] <- max(x[r] - hh[r], lower[r]); (grad(e1) - grad(e2)) / (e1[r] - e2[r]) }, numeric(length(x)))
  hess <- function(x) { hh <- 1e-3 * pmax(abs(x), 0.1); hh <- pmin(hh, pmax((x - lower) / 2.5, 1e-7))
    H <- (4 * hess1(x, hh) - hess1(x, 2 * hh)) / 3; (H + t(H)) / 2 }
  for (it in 1:5) { H <- hess(x); g <- grad(x); act <- x > lower + 1e-8
    st <- tryCatch(solve(H[act, act, drop = FALSE], g[act]), error = function(e) NULL); if (is.null(st) || sum(st * g[act]) < 1e-12) break
    xn <- x; xn[act] <- pmax(x[act] - st, lower[act]); if (obj(xn) < obj(x)) x <- xn else break }
  H <- hess(x); A <- H                                        # negative Hessian of the pseudo-log-likelihood
  # cluster scores w_j d log I_j / d theta, then the design variance of their totals
  h <- hstep(x)
  Sc <- vapply(seq_along(x), function(r) { e1 <- e2 <- x; e1[r] <- x[r] + h[r]; e2[r] <- max(x[r] - h[r], lower[r])
    w2c * (llj(e1)$ll - llj(e2)$ll) / (e1[r] - e2[r]) }, numeric(G))
  Sc <- matrix(Sc, G)
  Ai <- tryCatch(solve(A), error = function(e) pinv(A))
  U <- matrix(0, nrow(data), np); first <- rows[match(seq_len(G) - 1L, cid)]; U[first, ] <- Sc %*% Ai
  if (is.null(spec$ids) || !length(all.vars(spec$ids))) spec$ids <- stats::as.formula(paste("~", fit0$re[[1]]$group), env = environment(formula))
  des <- svy_build(spec, data)
  psu_ok <- tapply(des$cluster[rows, 1], cid, function(z) length(unique(z)) == 1)
  if (!all(psu_ok)) stop("survey-weighted mixed models: each cluster of the random effects must lie inside one PSU")
  clm <- des$cluster - 1L; stm <- des$strata - 1L; storage.mode(clm) <- storage.mode(stm) <- "integer"
  pop <- if (is.null(des$pop)) matrix(0, 0, 0) else des$pop
  Vall <- svy_var_cpp(U, clm, stm, des$nPSU, pop, match(des$lonely, c("fail", "adjust", "average", "remove", "certainty")) - 1L)
  # results in the regfit layout
  pf <- full(x); beta <- stats::setNames(x[seq_len(p)], colnames(X)); L <- matrix(0, k, k); L[lt] <- pf[p + seq_len(nrow(lt))]
  Sig <- L %*% t(L); varcor <- lapply(seq_along(ks), function(t) { ii <- ko[t] + seq_len(ks[t]); s <- Sig[ii, ii, drop = FALSE]
    dimnames(s) <- list(colnames(fit0$re_Xt[[t]]), colnames(fit0$re_Xt[[t]])); s }); names(varcor) <- names(fit0$varcor)
  B <- llj(x, TRUE)$b; Bo <- matrix(0, G, k); Bo[seq_len(G), ] <- B          # modes in cluster order
  ranef <- lapply(seq_along(ks), function(t) { r <- Bo[, ko[t] + seq_len(ks[t]), drop = FALSE]
    dimnames(r) <- dimnames(fit0$ranef[[t]]); r }); names(ranef) <- names(fit0$ranef)
  vb <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(vb) <- list(names(beta), names(beta))
  out <- fit0
  eta <- drop(fit0$X %*% beta) + (if (is.null(fit0$offset)) 0 else fit0$offset)
  zb <- rowSums(do.call(cbind, lapply(fit0$re_Xt, as.matrix)) * Bo[cid + 1L, , drop = FALSE])
  out$eta_fixed <- eta; out$eta <- eta + zb
  out$fitted <- if (code == 0L) out$eta else if (code == 1L) m[order(o)] * c(stats::plogis, stats::pnorm, function(e) -expm1(-exp(e)))[[link + 1L]](out$eta) else exp(out$eta)
  out$beta <- beta; out$vcov <- vb; out$vcov_model <- tryCatch(solve(A)[seq_len(p), seq_len(p), drop = FALSE], error = function(e) NULL)
  out$sigma <- if (code == 0L) exp(x[np]) else 1; out$varcor <- varcor; out$ranef <- ranef
  out$logLik <- structure(-op$objective, df = np, nobs = length(y)); out$npar <- np
  out$svy <- list(V = vb, V_all = Vall, degf = des$degf, df = des$degf + 1 - p, nPSU = length(unique(des$cluster[, 1])),
                  nstrata = length(unique(des$strata[, 1])), stages = ncol(des$cluster), lonely = des$lonely, domain = FALSE,
                  mixed = list(scale = sc, nAGQ = if (code == 0L) NA_integer_ else as.integer(nAGQ), clusters = G,
                               convergence = op$convergence, message = op$message, par = x))
  out$call <- cl; out$type <- "svymixed"; out$nAGQ <- if (code == 0L) 1L else as.integer(nAGQ)
  class(out) <- c("reg_svymixed", class(fit0))
  out
}

#' @export
print.reg_svymixed <- function(x, ...) {
  s <- x$svy
  cat(sprintf("Survey-weighted %s mixed model by pseudo-likelihood [omnireg]\n", x$family$family))
  cat("Formula:", deparse(x$formula), "\n")
  cat(sprintf("%d observations in %d clusters; %d PSUs, %d strata; unit weights scaled by %s; %s\n", x$nobs, s$mixed$clusters,
              s$nPSU, s$nstrata, s$mixed$scale, if (is.na(s$mixed$nAGQ)) "closed-form integral" else if (s$mixed$nAGQ == 1L)
              "Laplace approximation" else sprintf("adaptive quadrature, %d nodes", s$mixed$nAGQ)))
  cat(sprintf("pseudo-log-likelihood %.4f\n\n", as.numeric(x$logLik)))
  print(summary(x)$fixed, row.names = FALSE, digits = 4)
  cat("\nRandom effects (covariance)\n"); for (g in names(x$varcor)) { cat(" ", g, "\n"); print(signif(x$varcor[[g]], 4)) }
  if (x$family$family == "gaussian") cat(sprintf("Residual SD: %.4g\n", x$sigma))
  invisible(x)
}

#' @export
summary.reg_svymixed <- function(object, level = 0.95, ...) {
  se <- sqrt(diag(object$vcov)); df <- object$svy$degf; tq <- stats::qt(1 - (1 - level) / 2, df)
  tab <- data.frame(term = names(object$beta), estimate = unname(object$beta), std.error = unname(se), df = df,
                    statistic = unname(object$beta / se), p.value = 2 * stats::pt(-abs(unname(object$beta / se)), df),
                    conf.low = unname(object$beta - tq * se), conf.high = unname(object$beta + tq * se))
  structure(list(fixed = tab, varcor = object$varcor, sigma = object$sigma, svy = object$svy, fit = object), class = "summary.reg_svymixed")
}

#' @export
print.summary.reg_svymixed <- function(x, ...) { print(x$fit); invisible(x) }
