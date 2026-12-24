# ---------------------------------------------------------------------------------------------
# Lava: a dense plus a sparse signal (Chernozhukov, Hansen and Liao 2017), written from the paper.
#
# On the centered (intercept) and standardized columns Z, with responses ys and observation weights
# averaging one folded into both, the estimate theta = beta + delta minimizes
#   (1/(2n)) ||ys - Z (beta + delta)||^2 + (lambda2 / 2) ||beta||^2 + lambda1 sum_j f_j |delta_j|,
# the paper's (1/n) ||Y - X(beta + delta)||^2 + l2 ||beta||^2 + l1 ||delta||_1 with l1 = 2 lambda1 and l2 = lambda2:
# lambda1 is on the scale of lasso(), so lava tends to lasso(lambda = lambda1) as lambda2 grows; lambda2 is on the
# response's own scale (ridge(), like glmnet, fits y / sd(y), so its lambda is sd(y) lambda2).
#
# Given delta the dense part is the ridge fit of the remainder, beta(delta) = (Z'Z + n lambda2 I)^{-1} Z'(ys - Z delta),
# and profiling it out leaves a lasso in delta on transformed data (the paper's Theorem 3.1):
#   (1/(2n)) (ys - Z delta)' K (ys - Z delta) + lambda1 sum f_j |delta_j|,  K = I - Z (Z'Z + n lambda2 I)^{-1} Z'.
# With Z = U D V' (rank r), K = (I - UU') + U diag(w) U', w_i = n lambda2 / (d_i^2 + n lambda2), so the quadratic is
# ||diag(sqrt w) (U'ys - D V' delta)||^2 plus a constant: a lasso with r rows, X~ = diag(sqrt(w) d) V' and
# y~ = sqrt(w) U'ys, solved by omnireg's coordinate-descent engine for a whole path in lambda1. U'ys = D^{-1} V' Z'ys,
# so only V and d are needed, from the eigendecomposition of Z'Z (n >= p) or of ZZ' (n < p).
#
# Degrees of freedom (the paper's Theorem 3.2): df = rank(X~_J) + tr(K~_J P), J the support of delta,
# P = Z (Z'Z + n lambda2 I)^{-1} Z' and K~_J the projection off the columns J of K^{1/2} Z; in the r coordinates
# P = diag(1 - w) and the columns of K^{1/2} Z are diag(sqrt(w) d) V'. Post-lava (the paper's Section 3.4) refits
# delta by least squares on J to the response with the dense part removed.
# ---------------------------------------------------------------------------------------------

#' @rdname reg_penalties
#' @section Lifecycle:
#' `lava()` is experimental: it is checked against the optimality conditions of its objective, its lasso and ridge
#' limits and the paper's degrees of freedom and post-lava identity, but not yet against another implementation;
#' its defaults (the grid of `lambda2`) may change.
#' @param lambda2 lava: the ridge penalty of the dense part, a value or a grid (default: `nlambda2` values, see
#'   Details)
#' @param nlambda2 lava: number of values in the default grid of `lambda2`
#' @param sigma lava with `tune = "sure"`: the error SD (default: estimated, see [reg_tune()])
#' @export
lava <- function(lambda2 = NULL, nlambda2 = 10, sigma = NULL, ...) {
  bad <- intersect(names(list(...)), c("lower_limits", "upper_limits", "dfmax", "pmax", "type_gaussian", "early_stop",
                                       "ranef", "ranef_factor", "pql", "exclude"))
  if (length(bad)) stop("not used by lava(): ", paste(bad, collapse = ", "))
  if (!is.null(lambda2) && (!is.numeric(lambda2) || anyNA(lambda2) || any(!is.finite(lambda2)) || any(lambda2 <= 0)))
    stop("lambda2 must be positive and finite")
  if (!is.numeric(nlambda2) || length(nlambda2) != 1 || nlambda2 < 1) stop("nlambda2 must be a positive integer")
  if (!is.null(sigma) && (!is.numeric(sigma) || length(sigma) != 1 || !(sigma > 0))) stop("sigma must be a positive number")
  pen <- new_penalty("lava", alpha = 1, ...)
  pen[["lambda2"]] <- if (is.null(lambda2)) NULL else sort(unique(as.numeric(lambda2)), decreasing = TRUE)
  pen$nlambda2 <- as.integer(nlambda2); pen$sigma <- sigma
  pen
}

# centered, standardized and weighted design and response; constant columns are left out (coefficient 0)
lava_prep <- function(x, y, w, off, intercept, standardize) {
  if (inherits(x, "sparseMatrix")) x <- as.matrix(x)
  n <- nrow(x); p <- ncol(x)
  y <- as.numeric(y); if (!is.null(off)) y <- y - as.numeric(off)
  w <- if (is.null(w)) rep(1, n) else as.numeric(w) / mean(w)
  xm <- if (intercept) colSums(x * w) / n else rep(0, p)
  ym <- if (intercept) sum(w * y) / n else 0
  Z <- x - rep(xm, each = n)
  s <- if (standardize) sqrt(colSums(w * Z^2) / n) else rep(1, p)
  keep <- which(s > 1e-10 * pmax(1, abs(xm)))
  sw <- sqrt(w)
  Z <- (Z[, keep, drop = FALSE] * sw) / rep(s[keep], each = n)
  list(Z = Z, ys = sw * (y - ym), xm = xm, ym = ym, s = s, keep = keep, n = n, p = p, w = w, intercept = intercept)
}

lava_basis <- function(Z, ys) {
  n <- nrow(Z); q <- ncol(Z)
  if (q == 0) return(list(V = matrix(0, 0, 0), d = numeric(0), uy = numeric(0), yy = sum(ys^2), n = n, q = 0L))
  if (n >= q) {
    e <- eigen(crossprod(Z), symmetric = TRUE)
    k <- which(e$values > max(e$values[1], 0) * 1e-12)
    V <- e$vectors[, k, drop = FALSE]; d <- sqrt(e$values[k])
    uy <- drop(crossprod(V, crossprod(Z, ys))) / d
  } else {
    e <- eigen(tcrossprod(Z), symmetric = TRUE)
    k <- which(e$values > max(e$values[1], 0) * 1e-12)
    U <- e$vectors[, k, drop = FALSE]; d <- sqrt(e$values[k])
    V <- crossprod(Z, U) / rep(d, each = q)
    uy <- drop(crossprod(U, ys))
  }
  list(V = V, d = d, uy = uy, yy = sum(ys^2), n = n, q = q)
}

# the default grid of lambda2: n lambda2 from 10 times the largest squared singular value of Z (close to the lasso)
# down to 1e-4 times it (close to ridge with almost no shrinkage of the leading directions)
lava_grid2 <- function(b, nl2) {
  if (!length(b$d)) return(1)
  top <- b$d[1]^2 / b$n
  if (nl2 == 1) return(top)
  top * 10^seq(1, -4, length.out = nl2)
}

# the transformed lasso at one lambda2: its rows (scaled so the engine's (1/(2r)) loss is (1/(2n)) ||y~ - X~ delta||^2)
# and the gradient of its quadratic at delta = 0, c = X~'y~ / n
lava_problem <- function(b, l2) {
  n <- b$n; r <- length(b$d); nl2 <- n * l2
  w <- nl2 / (b$d^2 + nl2)
  sc <- sqrt(r / n)
  list(Xt = (sc * sqrt(w) * b$d) * t(b$V), yt = sc * sqrt(w) * b$uy, w = w, nl2 = nl2,
       c = drop(b$V %*% (w * b$d * b$uy)) / n)
}

# the lambda1 grid at one lambda2: nlambda values from the smallest penalty with delta = 0 down to lmr times it
lava_lambda1 <- function(prob, pf, nlambda, lmr) {
  f <- pf; pos <- f > 0
  lmax <- if (any(pos)) max(abs(prob$c[pos]) / f[pos]) else 0
  if (!(lmax > 0)) lmax <- 1e-10
  if (nlambda == 1) return(lmax)
  lmax * lmr^seq(0, 1, length.out = nlambda)
}

# exact solution on the support and signs of a coordinate-descent solution: G_JJ delta_J = c_J - lambda1 f_J s_J,
# kept when the signs hold and every coordinate off J meets its optimality condition (otherwise the
# coordinate-descent solution stays). Used for the reported fits; the cross-validation folds keep the
# coordinate-descent solutions (convergence threshold 1e-7), which move the curves by far less than their SEs.
lava_polish <- function(b, prob, D, lam, f) {
  n <- b$n; wd2 <- prob$w * b$d^2
  for (l in seq_len(ncol(D))) {
    J <- which(D[, l] != 0)
    if (!length(J)) next
    sg <- sign(D[J, l]); VJ <- b$V[J, , drop = FALSE]
    G <- (VJ %*% (wd2 * t(VJ))) / n
    dJ <- tryCatch(solve(G, prob$c[J] - lam[l] * f[J] * sg), error = function(e) NULL)
    if (is.null(dJ) || any(sign(dJ) != sg)) next
    g <- prob$c - drop(b$V %*% (wd2 * crossprod(VJ, dJ))) / n
    off <- setdiff(seq_along(g), J)
    if (length(off) && any(abs(g[off]) > lam[l] * f[off] * (1 + 1e-9) + 1e-12)) next
    D[, l] <- 0; D[J, l] <- dJ
  }
  D
}

# the lava fits at one lambda2 along the penalties lam (decreasing), from a warm start (delta at warm$lambda)
lava_at <- function(b, l2, lam, sp, warm = NULL, prob = NULL, polish = TRUE) {
  q <- b$q; L <- length(lam)
  if (length(b$d) == 0) return(list(lambda1 = lam, delta = matrix(0, q, L), beta = matrix(0, q, L), w = numeric(0)))
  if (is.null(prob)) prob <- lava_problem(b, l2)
  r <- length(b$d)
  res <- if (is.null(warm)) pen_run(prob$Xt, prob$yt, rep(1, r), NULL, sp, lam)
         else pen_run(prob$Xt, prob$yt, rep(1, r), NULL, sp, lam, warm = list(beta = warm$delta, a0 = 0, lambda = warm$lambda))
  D <- as.matrix(as_pen_path(res, q, paste0("V", seq_len(q)), NULL, r)$beta)
  dimnames(D) <- NULL
  if (ncol(D) < L) D <- cbind(D, matrix(D[, ncol(D)], q, L - ncol(D)))
  if (polish) D <- lava_polish(b, prob, D, sort(lam, decreasing = TRUE), sp$pf)
  B <- b$V %*% ((b$d / (b$d^2 + prob$nl2)) * (b$uy - b$d * crossprod(b$V, D)))
  list(lambda1 = sort(lam, decreasing = TRUE), delta = D, beta = B, w = prob$w)
}

# degrees of freedom of each fit of a path at one lambda2 (Theorem 3.2), standardized scale, plus the intercept
lava_df <- function(b, w, D, intercept) {
  trP <- sum(1 - w)
  vapply(seq_len(ncol(D)), function(l) {
    J <- which(D[, l] != 0)
    if (!length(J)) return(trP + intercept)
    A <- (sqrt(w) * b$d) * t(b$V[J, , drop = FALSE])
    qa <- qr(A); rk <- qa$rank
    Q <- qr.Q(qa)[, seq_len(rk), drop = FALSE]
    rk + trP - sum((1 - w) * rowSums(Q^2)) + intercept
  }, 0)
}

# standardized-scale coefficients -> original scale: intercept first, then one row per column of x
lava_unscale <- function(pr, Bs) {
  out <- matrix(0, pr$p, ncol(Bs)); out[pr$keep, ] <- Bs / pr$s[pr$keep]
  out
}

lava_settings <- function(pen, q) {
  pf <- pen$penalty_factor
  if (!is.null(pf)) pf <- pf
  pen_settings(q, pen_family_codes("gaussian"), penalty = "lasso", alpha = 1, intercept = FALSE, standardize = FALSE,
               thresh = pen$thresh %||% 1e-7, maxit = pen$maxit %||% 1e6, penalty_factor = pf, early_stop = FALSE,
               covariance = TRUE)
}

# the data's eigen basis, engine settings and lambda grids: lambda2 from pen[["lambda2"]] or the default, and lambda1 at
# each lambda2 from pen[["lambda"]] or the default sequence of that lambda2's transformed lasso
lava_setup <- function(pr, pen, l2grid = NULL, l1grids = NULL) {
  b <- lava_basis(pr$Z, pr$ys)
  pf <- pen$penalty_factor
  pen2 <- pen; if (!is.null(pf)) pen2$penalty_factor <- pf[pr$keep]
  sp <- lava_settings(pen2, max(1L, b$q))
  if (is.null(l2grid)) l2grid <- pen[["lambda2"]] %||% lava_grid2(b, pen$nlambda2)
  probs <- lapply(l2grid, function(l2) if (length(b$d)) lava_problem(b, l2))
  lmr <- pen$lambda_min_ratio %||% (if (pr$n < pr$p) 0.01 else 1e-4)
  if (is.null(l1grids)) l1grids <- lapply(probs, function(pb)
    if (!is.null(pen[["lambda"]])) sort(as.numeric(pen[["lambda"]]), decreasing = TRUE)
    else if (is.null(pb)) 0 else lava_lambda1(pb, sp$pf, pen[["nlambda"]] %||% 100, lmr))
  list(basis = b, sp = sp, lambda2 = l2grid, lambda1 = l1grids, probs = probs)
}

# all fits on the grid, the lambda1 path of the j-th lambda2 up to index upto[j]
lava_fits <- function(st, upto = NULL) {
  fits <- lapply(seq_along(st$lambda2), function(j) {
    l1 <- st$lambda1[[j]]; if (!is.null(upto)) l1 <- l1[seq_len(min(length(l1), upto[j]))]
    lava_at(st$basis, st$lambda2[j], l1, st$sp, prob = st$probs[[j]])
  })
  list(basis = st$basis, lambda2 = st$lambda2, lambda1 = st$lambda1, fits = fits)
}
lava_grid_fit <- function(pr, pen, l2grid = NULL, l1grids = NULL, upto = NULL) lava_fits(lava_setup(pr, pen, l2grid, l1grids), upto)

lava_coefs <- function(pr, fit) {
  delta <- lava_unscale(pr, fit$delta); beta <- lava_unscale(pr, fit$beta)
  a0 <- pr$ym - drop(crossprod(pr$xm, delta + beta))
  list(a0 = a0, delta = delta, beta = beta)
}

lava_core <- function(x, y, family, pen, tune, w = NULL, off = NULL, intercept = TRUE) {
  fk <- pen_family(family, y)
  if (fk$kind != "gaussian") stop("lava() is for squared-error (gaussian) regression")
  if (is.matrix(y) && ncol(y) > 1) stop("lava() takes one response")
  n <- NROW(x); p <- ncol(x)
  if (p < 1) stop("the model has no predictors to penalize")
  vnames <- pen_colnames(x)
  if (!is.null(w) && (length(w) != n || anyNA(w) || any(w < 0) || sum(w) <= 0)) stop("weights must be nonnegative and not all zero, one per observation")
  if (!is.null(pen$penalty_factor) && length(pen$penalty_factor) != p) stop("penalty_factor must have one value per predictor")
  tune <- as_reg_tune(tune)
  method <- tune$method
  if (method == "auto") method <- "cv"
  fixed <- length(pen[["lambda"]]) == 1 && length(pen[["lambda2"]]) == 1
  if (fixed) method <- "none"
  if (!method %in% c("cv", "sure", "none")) stop("lava() is tuned by \"cv\" (default) or \"sure\", or fixed by lambda and lambda2")
  standardize <- pen$standardize %||% TRUE
  pr <- lava_prep(x, y, w, off, intercept, standardize)
  st <- lava_setup(pr, pen)
  l2 <- st$lambda2; l1 <- st$lambda1
  tres <- NULL; sel <- NULL; upto <- NULL
  if (method == "cv") {
    if (!is.null(w) && any(w == 0)) stop("lava cross-validation: give observations with zero weight a positive weight or drop them")
    tres <- lava_cv(x, y, w, off, intercept, pen, l2, l1, tune, n, standardize)
    sel <- tres$index; upto <- tres$upto
  }
  full <- lava_fits(st, upto)
  coefs <- lapply(full$fits, function(f) lava_coefs(pr, f))
  if (method == "sure") {
    if (!is.null(w) && stats::sd(w) > 0) stop("tune = \"sure\" is for unweighted fits; use \"cv\"")
    tres <- lava_sure(pr, full, x, y, off, intercept, pen, standardize)
    sel <- tres$index
  } else if (fixed) sel <- c(lambda1 = 1L, lambda2 = 1L)
  out <- list(lambda1 = l1, lambda2 = l2, coef_path = coefs, tune = tres, method = method, family = fk, nobs = n,
              vnames = vnames, pen = pen, weights = w, offset = off, standardize = standardize, intercept = intercept,
              selected = NULL, lambda = NULL)
  if (!is.null(sel)) {
    j <- sel[["lambda2"]]; i <- sel[["lambda1"]]
    out$lambda <- c(lambda1 = l1[[j]][i], lambda2 = l2[j])
    cf <- coefs[[j]]
    out$selected <- list(a0 = cf$a0[i], delta = cf$delta[, i], beta = cf$beta[, i])
    out$df <- lava_df(full$basis, full$fits[[j]]$w, full$fits[[j]]$delta[, i, drop = FALSE], intercept)
  }
  out
}

# K-fold cross-validation over the grid (folds as in reg_tune: balanced random partitions, groups kept together,
# repeated partitions averaged); the loss is the weighted squared prediction error of the held-out rows. At each
# lambda2 the fold paths advance together in blocks of 10 penalties, each from its previous solution, and stop once
# the curve's minimum lies reg_tune(stop_after) grid points behind (the small-penalty end, where coordinate descent is slowest,
# is not reached when it cannot be selected); the first partition sets where the others stop.
lava_cv <- function(x, y, w, off, intercept, pen, l2, l1, tune, n, standardize) {
  if (inherits(x, "sparseMatrix")) x <- as.matrix(x)
  y <- as.numeric(y); yo <- if (is.null(off)) y else y - as.numeric(off)
  wv <- if (is.null(w)) rep(1, n) else as.numeric(w)
  foldid <- if (!is.null(tune$foldid)) check_foldid(tune$foldid, n) else {
    K <- tune$nfolds %||% 10
    if (K < 2 || K > n) stop("nfolds must be between 2 and the number of observations")
    fold_drawer(n, K, FALSE, NULL, tune$groups, FALSE)(tune$nrep %||% 1)
  }
  K <- max(foldid); R <- ncol(foldid); J <- length(l2); L <- max(lengths(l1))
  stopk <- tune$stop_after %||% 10; blk <- 10L
  loss <- array(NA_real_, c(L, J, K, R)); fw <- matrix(0, K, R)
  upto <- rep(NA_integer_, J)
  for (r in seq_len(R)) {
    sets <- lapply(seq_len(K), function(k) {
      te <- which(foldid[, r] == k); tr <- which(foldid[, r] != k)
      prk <- lava_prep(x[tr, , drop = FALSE], yo[tr], wv[tr], NULL, intercept, standardize)
      list(te = te, pr = prk, st = lava_setup(prk, pen, l2, l1))
    })
    fw[, r] <- vapply(sets, function(s) sum(wv[s$te]), 0)
    for (j in seq_len(J)) {
      last <- if (r > 1) upto[j] else length(l1[[j]])
      warm <- vector("list", K); done <- 0L
      while (done < last) {
        idx <- (done + 1L):min(last, done + blk)
        for (k in seq_len(K)) {
          s <- sets[[k]]
          f <- lava_at(s$st$basis, l2[j], l1[[j]][idx], s$st$sp, warm[[k]], s$st$probs[[j]], polish = FALSE)
          cf <- lava_coefs(s$pr, f)
          pred <- x[s$te, , drop = FALSE] %*% (cf$delta + cf$beta) + rep(cf$a0, each = length(s$te))
          loss[idx, j, k, r] <- colSums(wv[s$te] * (yo[s$te] - pred)^2)
          warm[[k]] <- list(delta = f$delta[, ncol(f$delta)], lambda = l1[[j]][max(idx)])
        }
        done <- max(idx)
        if (r == 1 && is.finite(stopk)) {
          cur <- rowSums(matrix(loss[seq_len(done), j, , 1], done, K))
          if (done - which.min(cur) >= stopk) break
        }
      }
      if (r == 1) upto[j] <- done
    }
  }
  curves <- apply(loss, c(1, 2, 4), sum) / rep(colSums(fw), each = L * J)      # L x J x R
  cvm <- apply(curves, c(1, 2), mean)
  # with several partitions the first set where the others stopped; if the averaged curve's minimum lies within
  # stop_after points of that, the whole grid is fitted
  if (R > 1 && is.finite(stopk)) {
    edge <- vapply(seq_len(J), function(j) upto[j] < length(l1[[j]]) && upto[j] - which.min(cvm[seq_len(upto[j]), j]) < stopk, NA)
    if (any(edge)) { tune$stop_after <- Inf; tune$foldid <- foldid; return(lava_cv(x, y, w, off, intercept, pen, l2, l1, tune, n, standardize)) }
  }
  # fold-level standard error, averaged over partitions
  v <- array(0, c(L, J, R))
  for (r in seq_len(R)) {
    mk <- loss[, , , r, drop = FALSE] / rep(fw[, r], each = L * J)
    dev <- (mk - rep(curves[, , r], K))^2
    v[, , r] <- apply(dev * rep(fw[, r], each = L * J), c(1, 2), sum) / sum(fw[, r]) / (K - 1)
  }
  cvsd <- sqrt(apply(v, c(1, 2), mean))
  cm <- cvm; cm[is.na(cm)] <- Inf
  im <- arrayInd(which.min(cm), dim(cm))
  imin <- c(lambda1 = im[1], lambda2 = im[2])
  # one standard error: at the selected lambda2, the largest lambda1 within one SE of the minimum
  ok <- which(is.finite(cm[, im[2]]) & cm[, im[2]] <= cm[im] + cvsd[im])
  i1se <- c(lambda1 = min(ok), lambda2 = im[2])
  pick <- if (tune$rule == "1se") i1se else imin
  list(method = "cv", rule = tune$rule, index = pick, index.min = imin, index.1se = i1se, cvm = cvm, cvsd = cvsd,
       curves = curves, nfolds = K, nrep = R, foldid = foldid, upto = upto)
}

# Stein's unbiased risk estimate (the paper's Theorem 3.2): RSS / n + 2 sigma^2 df / n, up to the constant -sigma^2
lava_sure <- function(pr, full, x, y, off, intercept, pen, standardize) {
  n <- pr$n
  sig <- pen$sigma; how <- "given"
  if (is.null(sig)) {
    dfres <- n - ncol(pr$Z) - intercept
    if (qr(pr$Z)$rank == ncol(pr$Z) && dfres >= 10) {
      sig <- sqrt(sum(stats::lm.fit(pr$Z, pr$ys)$residuals^2) / dfres); how <- "least squares"
    } else {
      # the cross-validated lasso's residual variance with its degrees of freedom (Reid, Tibshirani and Friedman 2016)
      la <- pen_fit_core(x, y, "gaussian", new_penalty("enet", alpha = 1, standardize = standardize), reg_tune("cv"),
                         off = off, intercept = intercept)
      b <- pen_shape(interp_coef(la$selected, NULL)[, 1], c(la, list(intercept = intercept)))
      fitv <- drop(as.matrix(x) %*% b[la$vnames]) + (if (intercept) b[["(Intercept)"]] else 0)
      yo <- as.numeric(y) - (if (is.null(off)) 0 else as.numeric(off))
      s <- sum(b[la$vnames] != 0)
      sig <- sqrt(sum((yo - fitv)^2) / max(1, n - s - intercept)); how <- "cross-validated lasso"
    }
  }
  J <- length(full$lambda2); L <- max(vapply(full$fits, function(f) ncol(f$delta), 0L))
  sure <- dfm <- matrix(NA_real_, L, J)
  for (j in seq_len(J)) {
    f <- full$fits[[j]]
    th <- f$delta + f$beta
    rss <- colSums((pr$ys - pr$Z %*% th)^2)
    dfj <- lava_df(full$basis, f$w, f$delta, intercept)
    sure[seq_along(rss), j] <- rss / n + 2 * sig^2 * dfj / n
    dfm[seq_along(dfj), j] <- dfj
  }
  im <- arrayInd(which.min(replace(sure, is.na(sure), Inf)), dim(sure))
  list(method = "sure", index = c(lambda1 = im[1], lambda2 = im[2]), sure = sure, df = dfm, sigma = sig, sigma_from = how)
}

# exact refit at one (lambda1, lambda2) on the stored data
lava_refit <- function(object, l1, l2, relaxed = FALSE) {
  pr <- lava_prep(object$design, object$y, object$weights, object$offset, object$intercept, object$standardize)
  pen <- object$pen
  g <- lava_grid_fit(pr, pen, l2, list(l1))
  f <- g$fits[[1]]
  if (relaxed) f$delta <- lava_post(pr, f)
  cf <- lava_coefs(pr, f)
  list(a0 = cf$a0[1], delta = cf$delta[, 1], beta = cf$beta[, 1])
}

# post-lava: least squares of the response without the dense part on the sparse part's support
lava_post <- function(pr, f) {
  D <- f$delta
  for (l in seq_len(ncol(D))) {
    Jl <- which(D[, l] != 0)
    if (!length(Jl)) next
    W <- pr$ys - pr$Z %*% f$beta[, l]
    cf <- stats::lm.fit(pr$Z[, Jl, drop = FALSE], W)$coefficients
    cf[is.na(cf)] <- 0
    D[, l] <- 0; D[Jl, l] <- cf
  }
  D
}

lava_pick <- function(object, lambda1, lambda2, which) {
  relaxed <- which == "relaxed" || (which == "reported" && isTRUE(object$pen$relax))
  if (is.null(lambda1) && is.null(lambda2) && !relaxed) {
    if (is.null(object$selected)) stop("no penalties were selected (tune = \"none\"): give lambda1 and lambda2")
    return(object$selected)
  }
  l1 <- lambda1 %||% object$lambda[["lambda1"]]; l2 <- lambda2 %||% object$lambda[["lambda2"]]
  if (is.null(l1) || is.null(l2)) stop("give both lambda1 and lambda2 (no penalties were selected)")
  if (length(l1) != 1 || length(l2) != 1 || !(l1 >= 0) || !(l2 > 0)) stop("lambda1 must be a nonnegative number and lambda2 a positive one")
  lava_refit(object, l1, l2, relaxed)
}

#' @export
coef.reg_lava <- function(object, lambda1 = NULL, lambda2 = NULL, part = c("total", "dense", "sparse"),
                          which = c("reported", "relaxed"), ...) {
  part <- match.arg(part); which <- match.arg(which)
  s <- lava_pick(object, lambda1, lambda2, which)
  b <- switch(part, total = s$delta + s$beta, dense = s$beta, sparse = s$delta)
  names(b) <- object$vnames
  if (part == "total" && object$intercept) b <- c(`(Intercept)` = s$a0, b)
  b
}

#' @export
predict.reg_lava <- function(object, newdata = NULL, lambda1 = NULL, lambda2 = NULL, which = c("reported", "relaxed"),
                             newoffset = NULL, ...) {
  which <- match.arg(which)
  s <- lava_pick(object, lambda1, lambda2, which)
  X <- pen_newx(object, newdata)
  off <- if (is.null(newdata)) object$offset else newoffset
  eta <- drop(as.matrix(X %*% (s$delta + s$beta))) + s$a0
  if (!is.null(off)) eta <- eta + as.numeric(off)
  eta
}

#' @export
fitted.reg_lava <- function(object, ...) predict.reg_lava(object)
#' @export
residuals.reg_lava <- function(object, ...) as.numeric(object$y) - predict.reg_lava(object)
#' @export
nobs.reg_lava <- function(object, ...) object$nobs

#' @export
print.reg_lava <- function(x, digits = 4, ...) {
  cat("Lava (dense + sparse) regression, n =", x$nobs, "\n")
  if (!is.null(x$lambda)) {
    how <- switch(x$method, cv = sprintf("%d-fold cross-validation%s (rule %s)", x$tune$nfolds,
                                         if (x$tune$nrep > 1) paste0(", ", x$tune$nrep, " partitions") else "", x$tune$rule),
                  sure = sprintf("Stein's unbiased risk estimate (sigma %s from %s)", format(x$tune$sigma, digits = 4), x$tune$sigma_from),
                  none = "fixed")
    cat(sprintf("lambda1 (sparse part) = %s, lambda2 (dense part) = %s, chosen by %s\n",
                format(x$lambda[["lambda1"]], digits = 4), format(x$lambda[["lambda2"]], digits = 4), how))
    cat(sprintf("Nonzero sparse coefficients: %d of %d; degrees of freedom %.2f\n", sum(x$selected$delta != 0), length(x$vnames), x$df))
    tab <- data.frame(total = x$selected$delta + x$selected$beta, dense = x$selected$beta, sparse = x$selected$delta, row.names = x$vnames)
    if (x$intercept) tab <- rbind(data.frame(total = x$selected$a0, dense = NA, sparse = NA, row.names = "(Intercept)"), tab)
    print(utils::head(round(tab, digits), 30))
    if (nrow(tab) > 30) cat("...", nrow(tab) - 30, "more rows (coef())\n")
  } else cat("Grid of", length(x$lambda2), "lambda2 values; coef() and predict() at given lambda1 and lambda2\n")
  invisible(x)
}

#' @export
plot.reg_lava <- function(x, y, ...) {
  tn <- x$tune
  if (is.null(tn)) stop("the penalties were not chosen by cross-validation or SURE")
  M <- if (tn$method == "cv") tn$cvm else tn$sure
  d <- do.call(rbind, lapply(seq_along(x$lambda2), function(j) {
    l1 <- x$lambda1[[j]]
    data.frame(loglam1 = log(l1), value = M[seq_along(l1), j], lambda2 = format(signif(x$lambda2[j], 3)))
  }))
  d$lambda2 <- factor(d$lambda2, levels = unique(d$lambda2))
  ggplot2::ggplot(d, ggplot2::aes(.data$loglam1, .data$value, colour = .data$lambda2, group = .data$lambda2)) +
    ggplot2::geom_line() + ggplot2::geom_vline(xintercept = log(x$lambda[["lambda1"]]), linetype = 2) +
    ggplot2::labs(x = "log(lambda1)", y = if (tn$method == "cv") "Mean squared error" else "SURE", colour = "lambda2") + reg_theme()
}

#' @export
tidy.reg_lava <- function(x, ...) {
  s <- x$selected
  if (is.null(s)) stop("no penalties were selected")
  out <- data.frame(term = x$vnames, estimate = s$delta + s$beta, dense = s$beta, sparse = s$delta)
  if (x$intercept) out <- rbind(data.frame(term = "(Intercept)", estimate = s$a0, dense = NA_real_, sparse = NA_real_), out)
  rownames(out) <- NULL
  if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(out) else out
}
