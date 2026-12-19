# ---------------------------------------------------------------------------------------------
# omnireg's own smoothing bases (no mgcv at run time). Each smooth term s(), te(), ti(), t2() is a spec; a
# constructor turns it into a basis X and penalties S on the data and keeps what prediction needs. The bases are
# those of Wood (2017, Generalized Additive Models, 2nd ed.) and the papers cited at each one, with mgcv's
# conventions (knot placement, orders, penalty scaling, constraints), so a model has the same function space,
# penalties and smoothing parameters as the corresponding mgcv model.
# ---------------------------------------------------------------------------------------------

# ---- specs --------------------------------------------------------------------------------------------------
sl_terms <- function(...) {
  vars <- as.list(substitute(list(...)))[-1]
  vapply(vars, function(v) paste(deparse(v, backtick = TRUE, width.cutoff = 500), collapse = ""), "")
}
sl_by <- function(by) { b <- deparse(by, backtick = TRUE, width.cutoff = 500); if (identical(b, "NA")) "NA" else b }

sl_s <- function(..., k = -1, fx = FALSE, bs = "tp", m = NA, by = NA, xt = NULL, id = NULL, sp = NULL, pc = NULL) {
  term <- sl_terms(...); byv <- sl_by(substitute(by))
  dim <- length(term)
  if (dim == 0) stop("s(): no covariate")
  label <- paste0("s(", paste(term, collapse = ","), ")")
  if (byv != "NA") label <- paste0(label, ":", byv)
  structure(list(term = term, bs.dim = k, fixed = fx, dim = dim, p.order = m, by = byv, label = label, xt = xt, id = id, sp = sp, pc = pc,
                 bs = bs), class = c(paste0(bs, ".smooth.spec"), "omni.smooth.spec"))
}
sl_tensor_spec <- function(type, call_terms, k, bs, m, d, by, fx, np, xt, id, sp, mc = NULL, full = FALSE, ord = NULL, pc = NULL) {
  term <- call_terms; n <- length(term)
  if (all(is.na(d))) d <- rep(1, n)
  nm <- length(d); if (sum(d) != n) stop(type, "(): d must sum to the number of covariates")
  if (length(k) == 1 && is.na(k)) k <- rep(NA, nm)
  k <- rep_len(k, nm); bs <- rep_len(bs, nm)
  if (!is.list(m)) m <- if (length(m) == 1 && is.na(m)) rep(list(NA), nm) else rep_len(as.list(m), nm)
  xt <- if (is.null(xt) || !is.list(xt) || length(xt) != nm) rep(list(xt), nm) else xt
  margins <- list(); j0 <- 0
  for (i in seq_len(nm)) {
    tm <- term[j0 + seq_len(d[i])]; j0 <- j0 + d[i]
    kk <- if (is.na(k[i])) { if (bs[i] %in% c("tp", "ts", "ds")) -1 else 5^d[i] } else k[i]
    margins[[i]] <- structure(list(term = tm, bs.dim = kk, fixed = isTRUE(fx), dim = d[i], p.order = m[[i]], by = "NA",
                                   label = paste0("s(", paste(tm, collapse = ","), ")"), xt = xt[[i]], id = NULL, sp = NULL, bs = bs[i]),
                              class = c(paste0(bs[i], ".smooth.spec"), "omni.smooth.spec"))
  }
  label <- paste0(type, "(", paste(term, collapse = ","), ")")
  if (by != "NA") label <- paste0(label, ":", by)
  if (type == "ti" && is.null(mc)) mc <- rep(TRUE, nm)
  structure(list(term = term, dim = n, margin = margins, by = by, fx = fx, label = label, np = np, id = id, sp = sp, mc = mc, full = full,
                 ord = ord, pc = pc, inter = type == "ti"),
            class = c(if (type == "t2") "t2.smooth.spec" else "tensor.smooth.spec", "omni.smooth.spec"))
}
sl_te <- function(..., k = NA, bs = "cr", m = NA, d = NA, by = NA, fx = FALSE, np = TRUE, xt = NULL, id = NULL, sp = NULL, pc = NULL)
  sl_tensor_spec("te", sl_terms(...), k, bs, m, d, sl_by(substitute(by)), fx, np, xt, id, sp, pc = pc)
sl_ti <- function(..., k = NA, bs = "cr", m = NA, d = NA, by = NA, fx = FALSE, np = TRUE, xt = NULL, id = NULL, sp = NULL, mc = NULL, pc = NULL)
  sl_tensor_spec("ti", sl_terms(...), k, bs, m, d, sl_by(substitute(by)), fx, np, xt, id, sp, mc = mc, pc = pc)
sl_t2 <- function(..., k = NA, bs = "cr", m = NA, d = NA, by = NA, xt = NULL, id = NULL, sp = NULL, full = FALSE, ord = NULL, pc = NULL)
  sl_tensor_spec("t2", sl_terms(...), k, bs, m, d, sl_by(substitute(by)), FALSE, FALSE, xt, id, sp, full = full, ord = ord, pc = pc)

# evaluate a smooth call (s(x), te(x, z, k = 5), ...) as a spec, with the data and the formula environment for
# argument values
sl_eval_spec <- function(expr, data, env = parent.frame()) {
  fn <- as.character(expr[[1]]); if (length(fn) > 1) fn <- fn[length(fn)]
  e <- expr; e[[1]] <- switch(fn, s = quote(sl_s), te = quote(sl_te), ti = quote(sl_ti), t2 = quote(sl_t2), stop("unknown smooth ", fn))
  eval(e, envir = list(sl_s = sl_s, sl_te = sl_te, sl_ti = sl_ti, sl_t2 = sl_t2), enclos = env)
}

# a covariate of a smooth: a column of the data, or an expression in its columns (s(log(x)))
sl_get_var <- function(term, data) {
  v <- data[[term]]
  if (is.null(v)) v <- tryCatch(eval(str2lang(term), as.list(data), globalenv()), error = function(e) NULL)
  if (is.null(v)) stop("smooth: variable ", term, " not found")
  v
}
sl_num <- function(terms, data) {
  out <- lapply(terms, function(v) { x <- sl_get_var(v, data); if (is.factor(x) || is.character(x)) stop("smooth: ", v, " must be numeric"); as.numeric(x) })
  matrix(unlist(out), ncol = length(terms))
}
sl_k <- function(spec, default) if (is.null(spec$bs.dim) || is.na(spec$bs.dim) || spec$bs.dim < 0) default else as.integer(spec$bs.dim)
sl_user_knots <- function(knots, term) if (!is.null(knots) && !is.null(knots[[term]])) as.numeric(knots[[term]]) else NULL
# a raw smooth: basis X on the data, penalties S, the basis code bs and what prediction needs
sl_raw <- function(spec, X, S, rank, null.space.dim, cls, ...) {
  out <- list(term = spec$term, bs.dim = ncol(X), fixed = isTRUE(spec$fixed), dim = spec$dim, p.order = spec$p.order, by = spec$by,
              label = spec$label, xt = spec$xt, id = spec$id, sp = spec$sp, bs = spec$bs, pc = spec$pc,
              X = X, S = S, rank = rank, null.space.dim = null.space.dim, df = ncol(X), ...)
  class(out) <- c(cls, "omni.smooth")
  out
}
# rebuild a symmetric matrix with its null-space eigenvalues set to fractions of the smallest positive one
# (the shrinkage smoothers cs and ts)
sl_shrink <- function(S, r, mult) {
  e <- eigen(S, symmetric = TRUE); k <- ncol(S)
  if (r < k) e$values[(r + 1):k] <- e$values[r] * rep_len(mult, k - r)
  S <- e$vectors %*% (e$values * t(e$vectors)); (S + t(S)) / 2
}

# ---- one-dimensional cubic regression splines (Wood 2017, section 5.3.1) ------------------------------------
sl_cr_knots <- function(x, k) { u <- sort(x); u <- u[c(TRUE, diff(u) != 0)]; stats::quantile(u, seq(0, 1, length.out = k), type = 7, names = FALSE) }
sl_nunique <- function(x) { u <- sort(x); 1L + sum(diff(u) != 0) }
# F maps the values at the knots to the second derivatives there; S = D'B^{-1}D is the integrated squared
# second derivative
sl_cr_FS <- function(kn) {
  k <- length(kn); h <- diff(kn)
  if (k < 3) stop("cr basis: at least 3 knots")
  D <- matrix(0, k - 2, k); B <- matrix(0, k - 2, k - 2)
  i <- seq_len(k - 2)
  D[cbind(i, i)] <- 1 / h[i]; D[cbind(i, i + 1)] <- -1 / h[i] - 1 / h[i + 1]; D[cbind(i, i + 2)] <- 1 / h[i + 1]
  B[cbind(i, i)] <- (h[i] + h[i + 1]) / 3
  if (k > 3) { j <- seq_len(k - 3); B[cbind(j, j + 1)] <- h[j + 1] / 6; B[cbind(j + 1, j)] <- h[j + 1] / 6 }
  Fm <- solve(B, D)
  list(F = rbind(0, Fm, 0), S = crossprod(D, Fm))
}
sl_cr_X <- function(x, kn, F) {
  k <- length(kn); h <- diff(kn); n <- length(x); X <- matrix(0, n, k)
  inr <- which(x >= kn[1] & x <= kn[k])
  if (length(inr)) {
    xi <- x[inr]; j <- findInterval(xi, kn, rightmost.closed = TRUE, all.inside = TRUE)
    hj <- h[j]; am <- (kn[j + 1] - xi) / hj; ap <- (xi - kn[j]) / hj
    cm <- ((kn[j + 1] - xi)^3 / hj - hj * (kn[j + 1] - xi)) / 6; cp <- ((xi - kn[j])^3 / hj - hj * (xi - kn[j])) / 6
    Xi <- cm * F[j, , drop = FALSE] + cp * F[j + 1, , drop = FALSE]
    Xi[cbind(seq_along(xi), j)] <- Xi[cbind(seq_along(xi), j)] + am
    Xi[cbind(seq_along(xi), j + 1)] <- Xi[cbind(seq_along(xi), j + 1)] + ap
    X[inr, ] <- Xi
  }
  lo <- which(x < kn[1]); hi <- which(x > kn[k])          # linear extrapolation
  if (length(lo)) { h1 <- h[1]; d1 <- c(-1 / h1, 1 / h1, rep(0, k - 2)) - h1 / 3 * F[1, ] - h1 / 6 * F[2, ]
    X[lo, ] <- outer(rep(1, length(lo)), c(1, rep(0, k - 1))) + outer(x[lo] - kn[1], d1) }
  if (length(hi)) { hk <- h[k - 1]; dk <- c(rep(0, k - 2), -1 / hk, 1 / hk) + hk / 6 * F[k - 1, ] + hk / 3 * F[k, ]
    X[hi, ] <- outer(rep(1, length(hi)), c(rep(0, k - 1), 1)) + outer(x[hi] - kn[k], dk) }
  X
}

# cyclic cubic regression spline (Wood 2017, section 5.3.2): k knots, k - 1 coefficients (the value at the last
# knot is the value at the first); x outside the knots is wrapped into the period
sl_cc_FS <- function(kn) {
  k <- length(kn); h <- diff(kn); n <- k - 1
  if (n < 3) stop("cc basis: at least 4 knots")
  B <- matrix(0, n, n); D <- matrix(0, n, n)
  for (i in seq_len(n)) { im <- if (i == 1) n else i - 1; ip <- if (i == n) 1 else i + 1; hm <- h[im]; hi <- h[i]
    B[i, i] <- (hm + hi) / 3; B[i, im] <- B[i, im] + hm / 6; B[i, ip] <- B[i, ip] + hi / 6
    D[i, i] <- -1 / hm - 1 / hi; D[i, im] <- D[i, im] + 1 / hm; D[i, ip] <- D[i, ip] + 1 / hi }
  Fm <- solve(B, D)
  list(F = Fm, S = crossprod(D, Fm), BD = list(B = B, D = D))
}
sl_cc_X <- function(x, kn, F) {
  k <- length(kn); n <- k - 1; h <- diff(kn); P <- kn[k] - kn[1]
  x <- kn[1] + (x - kn[1]) %% P
  j <- findInterval(x, kn, rightmost.closed = TRUE, all.inside = TRUE)
  j1 <- ifelse(j == n, 1L, j + 1L)
  hj <- h[j]; am <- (kn[j + 1] - x) / hj; ap <- (x - kn[j]) / hj
  cm <- ((kn[j + 1] - x)^3 / hj - hj * (kn[j + 1] - x)) / 6; cp <- ((x - kn[j])^3 / hj - hj * (x - kn[j])) / 6
  X <- cm * F[j, , drop = FALSE] + cp * F[j1, , drop = FALSE]
  ii <- seq_along(x)
  X[cbind(ii, j)] <- X[cbind(ii, j)] + am; X[cbind(ii, j1)] <- X[cbind(ii, j1)] + ap
  X
}

# B-spline knots of the P-spline and B-spline bases: nk - 1 equal intervals over the range widened by 0.1% each
# side, with ord - 1 more knots beyond each end
sl_bspline_knots <- function(x, nk, ord) {
  xl <- min(x); xr <- max(x); r <- xr - xl; xl <- xl - r * 0.001; xr <- xr + r * 0.001
  dx <- (xr - xl) / (nk - 1)
  seq(xl - dx * (ord - 1), xr + dx * (ord - 1), length.out = nk + 2 * ord - 2)
}
# integrated squared m2-th derivative of the B-spline basis of order ord over the interior knot span, by
# Gauss-Legendre quadrature exact for the piecewise polynomials (Wood 2017, section 5.3.3)
sl_gauss_legendre <- function(n) {
  if (n == 1) return(list(x = 0, w = 2))
  i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values); list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
}
sl_bs_penalty <- function(knots, ord, m2, lo, hi) {
  int <- knots[knots >= lo - 1e-12 * abs(lo) & knots <= hi + 1e-12 * abs(hi)]
  pd <- max(ord - 1 - m2, 0); gl <- sl_gauss_legendre(pd + 1)
  nb <- length(knots) - ord; S <- matrix(0, nb, nb)
  for (i in seq_len(length(int) - 1)) {
    a <- int[i]; b <- int[i + 1]; xx <- (a + b) / 2 + (b - a) / 2 * gl$x
    Bd <- splines::splineDesign(knots, xx, ord = ord, derivs = rep(m2, length(xx)), outer.ok = TRUE)
    S <- S + crossprod(Bd * sqrt(gl$w * (b - a) / 2))
  }
  S
}

# ---- thin plate regression splines (Wood 2003, JRSSB 65, 95-114) -----------------------------------------
# eta(r) of order m in d dimensions (Duchon's radial functions with their normalizing constants), as the kernel
# code of sl_kernel_cpp: type 0 is c r^p, type 1 is c r^p log r
sl_tp_kernel <- function(m, d) {
  if (d %% 2 == 0) list(type = 1L, sub = 0L, c = (-1)^(m + 1 + d / 2) / (2^(2 * m - 1) * pi^(d / 2) * factorial(m - 1) * factorial(m - d / 2)), p = 2 * m - d)
  else list(type = 0L, sub = 0L, c = gamma(d / 2 - m) / (2^(2 * m) * pi^(d / 2) * factorial(m - 1)), p = 2 * m - d)
}
sl_tp_eta <- function(r, m, d) { kk <- sl_tp_kernel(m, d); out <- kk$c * r^kk$p; if (kk$type == 1) out <- out * log(r); out[r == 0] <- 0; out }
sl_threads <- function() getOption("omnireg.threads", physical_cores())
# radial-basis design at the rows of x: kernel(x, knots) W + T(x) Wt; the 1-D odd-power case by prefix moments
sl_radial_design <- function(xc, kn, W, Wt, pw, kk) {
  xc <- as.matrix(xc); kn <- as.matrix(kn)
  if (ncol(xc) == 1 && kk$type == 0 && kk$p == round(kk$p) && kk$p %% 2 == 1 && nrow(xc) * nrow(kn) > 2e5) {
    X <- sl_radial1_cpp(xc[, 1], kn[, 1], W, kk$c, as.integer(kk$p), sl_threads())
    if (nrow(pw)) X <- X + sl_tp_T(xc, pw) %*% Wt
    return(X)
  }
  sl_radial_design_cpp(xc, kn, W, if (nrow(pw)) Wt else matrix(0, 0, ncol(W)), matrix(as.integer(pw), nrow(pw)), kk$type, kk$sub, kk$c, kk$p, sl_threads())
}
# monomial powers of total degree < m in d variables, in order of total degree, then reverse lexicographic within
# a degree (1; x, z; ...)
sl_tp_powers <- function(m, d) {
  g <- as.matrix(expand.grid(rep(list(0:(m - 1)), d))); g <- g[rowSums(g) < m, , drop = FALSE]
  g[do.call(order, c(list(rowSums(g)), lapply(seq_len(d), function(j) -g[, j]))), , drop = FALSE]
}
sl_tp_T <- function(xc, pw) { out <- matrix(1, nrow(xc), nrow(pw)); for (j in seq_len(nrow(pw))) for (v in seq_len(ncol(xc))) if (pw[j, v]) out[, j] <- out[, j] * xc[, v]^pw[j, v]; out }
sl_dist <- function(A, B) {        # Euclidean distances between rows of A and rows of B
  if (ncol(A) == 1) return(abs(outer(A[, 1], B[, 1], "-")))
  sqrt(pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B), 0))
}
# temporary seed: the sample of knots does not disturb the session's random number stream
sl_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed); expr
}
sl_tp_construct <- function(spec, data, knots = NULL, shrink = NULL) {
  d <- spec$dim; vars <- spec$term
  xt <- spec$xt; maxk <- if (!is.null(xt$max.knots)) xt$max.knots else 2000; seed <- if (!is.null(xt$seed)) xt$seed else 1
  x <- sl_num(vars, data)
  shift <- colMeans(x); xc <- sweep(x, 2, shift)
  m <- spec$p.order[1]; if (is.na(m) || m == 0) m <- 0
  mdef <- 1; while (2 * mdef <= d + 1) mdef <- mdef + 1
  if (m < mdef) m <- mdef
  M <- choose(m + d - 1, d)
  k <- spec$bs.dim; if (k < 0) k <- M + c(8, 27, 100)[min(d, 3)]
  if (k < M + 1) { k <- M + 1; warning("basis dimension, k, increased to minimum possible") }
  # knots: the distinct (centred) covariate rows in sorted order, or a sample of them when there are more than
  # max.knots (with seed `seed`, as mgcv)
  if (!is.null(knots) && all(vars %in% names(knots))) kn <- sweep(sl_num(vars, knots), 2, shift)
  else {
    u <- unique(xc); u <- u[do.call(order, as.data.frame(u)), , drop = FALSE]
    if (nrow(xc) > maxk && nrow(u) > maxk) kn <- u[sl_with_seed(seed, sample(seq_len(nrow(u)), maxk)), , drop = FALSE] else kn <- u
  }
  kn <- matrix(kn, ncol = d); nk <- nrow(kn)
  if (k > nk) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom")
  pw <- sl_tp_powers(m, d); kk <- sl_tp_kernel(m, d)
  E <- sl_kernel_cpp(kn, kn, kk$type, kk$sub, kk$c, kk$p, sl_threads())
  es <- sl_top_eigen(E, k)                         # the k eigenvalues largest in magnitude, and their vectors
  Uk <- es$vectors; Dk <- es$values
  Tk <- sl_tp_T(kn, pw)
  qrz <- qr(crossprod(Uk, Tk)); Z <- qr.Q(qrz, complete = TRUE)[, -seq_len(M), drop = FALSE]
  UZ <- rbind(cbind(Uk %*% Z, matrix(0, nk, M)), cbind(matrix(0, M, k - M), diag(M)))
  S <- matrix(0, k, k); S[seq_len(k - M), seq_len(k - M)] <- crossprod(Z, Dk * Z)
  S <- (S + t(S)) / 2
  if (!is.null(shrink)) S <- sl_shrink(S, k - M, shrink)
  out <- sl_raw(spec, matrix(0, 0, k), list(S), if (is.null(shrink)) k - M else k, if (is.null(shrink)) M else 0L,
                if (is.null(shrink)) "tprs.smooth" else c("ts.smooth", "tprs.smooth"), UZ = UZ, Xu = kn, shift = shift, m = m, pw = pw, kern = kk)
  out$p.order <- c(m, 0)
  X <- sl_tp_predict(out, data)
  # columns scaled to unit root mean square over the data (mgcv's convention, so penalties and smoothing
  # parameters are on the same scale as mgcv's)
  rms <- sqrt(colMeans(X^2)); rms[!(rms > 0)] <- 1
  out$UZ <- out$UZ * rep(1 / rms, each = nrow(out$UZ)); out$X <- X * rep(1 / rms, each = nrow(X))
  out$S <- lapply(out$S, function(S) S / tcrossprod(rms))
  out
}
sl_tp_predict <- function(sm, data) {
  x <- sl_num(sm$term, data)
  xc <- sweep(x, 2, sm$shift); nk <- nrow(sm$Xu)
  sl_radial_design(xc, sm$Xu, sm$UZ[seq_len(nk), , drop = FALSE], sm$UZ[-seq_len(nk), , drop = FALSE], sm$pw, sm$kern)
}
# the k eigenpairs of the symmetric matrix A largest in absolute value (all of them by LAPACK for small A)
sl_top_eigen <- function(A, k) {
  e <- sl_top_eigen_cpp(A, as.integer(k), 8L, 1e-13, sl_threads())
  v <- e$vectors; s <- sign(v[cbind(max.col(abs(t(v)), ties.method = "first"), seq_len(ncol(v)))]); s[s == 0] <- 1
  list(values = e$values, vectors = v * rep(s, each = nrow(v)))
}

# ---- one-dimensional bases: construction and prediction ---------------------------------------------------
sl_cr_construct <- function(spec, data, knots, shrink = FALSE) {
  x <- sl_num(spec$term, data)[, 1]; k <- sl_k(spec, 10L)
  if (k < 3) { k <- 3L; warning("basis dimension, k, increased to minimum possible") }
  kn <- sl_user_knots(knots, spec$term)
  if (is.null(kn)) { if (sl_nunique(x) < k) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom"); kn <- sl_cr_knots(x, k) }
  else { kn <- sort(kn); if (length(kn) != k) stop("number of supplied knots != k for a cr smooth") }
  fs <- sl_cr_FS(kn); S <- (fs$S + t(fs$S)) / 2
  if (shrink) S <- sl_shrink(S, k - 2, c(0.1, 0.01))
  sl_raw(spec, sl_cr_X_cpp(x, kn, fs$F, FALSE, sl_threads()), list(S), if (shrink) k else k - 2L, if (shrink) 0L else 2L, if (shrink) "cs.smooth" else "cr.smooth",
         xp = kn, F = fs$F, noterp = TRUE)
}
sl_cc_construct <- function(spec, data, knots) {
  x <- sl_num(spec$term, data)[, 1]; k <- sl_k(spec, 10L)
  if (k < 4) { k <- 4L; warning("basis dimension, k, increased to minimum possible") }
  kn <- sl_user_knots(knots, spec$term)
  if (is.null(kn)) { if (sl_nunique(x) < k) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom"); kn <- sl_cr_knots(x, k) }
  else { kn <- sort(kn); if (length(kn) == 2) kn <- seq(kn[1], kn[2], length.out = k) else if (length(kn) != k) stop("number of supplied knots != k for a cc smooth") }
  fs <- sl_cc_FS(kn)
  sl_raw(spec, sl_cr_X_cpp(x, kn, fs$F, TRUE, sl_threads()), list((fs$S + t(fs$S)) / 2), k - 2L, 1L, "cyclic.smooth", xp = kn, F = fs$F, noterp = TRUE)
}
sl_pm <- function(m, def) { if (length(m) == 1 && is.na(m)) def else if (length(m) == 1) c(m, m) else m }
sl_ps_construct <- function(spec, data, knots) {
  x <- sl_num(spec$term, data)[, 1]; m <- sl_pm(spec$p.order, c(2, 2)); m1 <- m[1]; m2 <- m[2]; ord <- m1 + 2
  k <- sl_k(spec, max(10L, as.integer(m1 + 2)))
  if (k < m1 + 2) { k <- as.integer(m1 + 2); warning("basis dimension, k, increased to minimum possible") }
  kn <- sl_user_knots(knots, spec$term)
  if (is.null(kn)) kn <- sl_bspline_knots(x, k - m1, ord)
  else if (length(kn) == 2) { nk <- k - m1; dx <- diff(range(kn)) / (nk - 1); kn <- seq(min(kn) - dx * (ord - 1), max(kn) + dx * (ord - 1), length.out = nk + 2 * ord - 2) }
  else if (length(kn) != k + ord) stop("there should be ", k + ord, " supplied knots for a ps smooth")
  D <- diff(diag(k), differences = m2)
  sl_raw(spec, sl_bspline_X(x, kn, ord), list(crossprod(D)), k - m2, as.integer(m2), "pspline.smooth", knots = kn, m = m, ord = ord, D = D)
}
# B-spline basis with linear extrapolation outside the span where the basis sums to one
sl_bspline_X <- function(x, kn, ord) {
  nk <- length(kn); lo <- kn[ord]; hi <- kn[nk - ord + 1]
  inr <- x >= lo & x <= hi
  X <- matrix(0, length(x), nk - ord)
  if (any(inr)) X[inr, ] <- splines::splineDesign(kn, x[inr], ord = ord, outer.ok = TRUE)
  if (any(!inr)) {
    for (side in c("lo", "hi")) {
      ii <- if (side == "lo") which(x < lo) else which(x > hi); if (!length(ii)) next
      e <- if (side == "lo") lo else hi
      b0 <- splines::splineDesign(kn, e, ord = ord, outer.ok = TRUE); b1 <- splines::splineDesign(kn, e, ord = ord, derivs = 1, outer.ok = TRUE)
      X[ii, ] <- outer(rep(1, length(ii)), b0[1, ]) + outer(x[ii] - e, b1[1, ])
    }
  }
  X
}
sl_cp_construct <- function(spec, data, knots) {
  x <- sl_num(spec$term, data)[, 1]; m <- sl_pm(spec$p.order, c(2, 2)); ord <- m[1] + 2; m2 <- m[2]
  k <- sl_k(spec, max(10L, as.integer(ord)))
  kn <- sl_user_knots(knots, spec$term)
  if (is.null(kn)) kn <- seq(min(x), max(x), length.out = k + 1)
  else if (length(kn) == 2) kn <- seq(min(kn), max(kn), length.out = k + 1)
  else if (length(kn) != k + 1) stop("there should be ", k + 1, " supplied knots for a cp smooth")
  Dc <- matrix(0, k, k)
  dc <- (-1)^(m2:0) * choose(m2, m2:0)
  for (r in seq_len(k)) Dc[r, ((r - 1 + 0:m2) %% k) + 1] <- Dc[r, ((r - 1 + 0:m2) %% k) + 1] + dc
  sl_raw(spec, sl_cp_X(x, kn, ord), list(crossprod(Dc)), k - 1L, 1L, "cpspline.smooth", knots = kn, m = m, ord = ord)
}
sl_cp_X <- function(x, kn, ord) {
  k <- length(kn) - 1; P <- kn[k + 1] - kn[1]; h <- P / k
  x <- kn[1] + (x - kn[1]) %% P
  ext <- c(kn[1] + h * (-(ord - 1):-1), kn, kn[k + 1] + h * seq_len(ord - 1))
  X0 <- splines::splineDesign(ext, x, ord = ord, outer.ok = TRUE)
  X <- X0[, seq_len(k), drop = FALSE]; extra <- ncol(X0) - k
  if (extra > 0) X[, seq_len(extra)] <- X[, seq_len(extra)] + X0[, k + seq_len(extra)]
  X
}
sl_bsp_construct <- function(spec, data, knots) {
  x <- sl_num(spec$term, data)[, 1]; m <- spec$p.order
  if (length(m) == 1 && is.na(m)) m <- c(3, 2) else if (length(m) == 1) m <- c(m, max(0, m - 1))
  m1 <- m[1]; ord <- m1 + 1; k <- sl_k(spec, max(10L, as.integer(ord)))
  if (k < ord) { k <- as.integer(ord); warning("basis dimension, k, increased to minimum possible") }
  kn <- sl_user_knots(knots, spec$term)
  nk <- k - m1 + 1
  if (is.null(kn)) kn <- sl_bspline_knots(x, nk, ord)
  else if (length(kn) == 2) { dx <- diff(range(kn)) / (nk - 1); kn <- seq(min(kn) - dx * (ord - 1), max(kn) + dx * (ord - 1), length.out = nk + 2 * ord - 2) }
  else if (length(kn) != k + ord) stop("there should be ", k + ord, " supplied knots for a bs smooth")
  lo <- kn[ord]; hi <- kn[length(kn) - ord + 1]
  S <- lapply(m[-1], function(m2) { P <- sl_bs_penalty(kn, ord, m2, lo, hi); (P + t(P)) / 2 })
  sl_raw(spec, sl_bspline_X(x, kn, ord), S, as.integer(k - m[-1]), as.integer(min(m[-1])), "Bspline.smooth", knots = kn, m = m, ord = ord)
}

# ---- simple random effects: s(f, bs = "re") is the indicator design of f (interactions for several terms),
# s(x, bs = "re") a random slope, with an identity penalty ------------------------------------------------------
sl_re_frame <- function(sm, data) {
  cols <- lapply(seq_along(sm$term), function(j) {
    v <- sl_get_var(sm$term[j], data)
    if (!is.null(sm$re_levels[[j]])) factor(as.character(v), levels = sm$re_levels[[j]]) else as.numeric(v) })
  names(cols) <- paste0("v", seq_along(cols)); as.data.frame(cols)
}
sl_re_X <- function(sm, data) {
  df <- sl_re_frame(sm, data)
  f <- stats::as.formula(paste("~", paste(names(df), collapse = ":"), "- 1"))
  mf <- stats::model.frame(f, df, na.action = stats::na.pass)
  ctr <- lapply(Filter(is.factor, df), function(z) stats::contrasts(z, contrasts = FALSE))
  X <- stats::model.matrix(f, mf, contrasts.arg = if (length(ctr)) ctr else NULL)
  X[is.na(X)] <- 0
  attr(X, "assign") <- NULL; attr(X, "contrasts") <- NULL; colnames(X) <- NULL
  X
}
sl_re_construct <- function(spec, data, knots) {
  levs <- lapply(spec$term, function(v) { x <- sl_get_var(v, data); if (is.factor(x) || is.character(x)) levels(factor(x)) else NULL })
  sm <- list(term = spec$term, re_levels = levs)
  X <- sl_re_X(sm, data)
  sl_raw(spec, X, list(diag(ncol(X))), ncol(X), 0L, "random.effect", re_levels = levs, C = matrix(0, 0, ncol(X)))
}

# ---- factor-smooth interactions (bs = "fs"): one copy of a base smooth per factor level, the base in its
# natural parametrization (Wood 2017, section 5.4.2) so the wiggly part has an identity penalty shared by all
# levels and each null-space function has its own ridge penalty across levels ---------------------------------
sl_fs_construct <- function(spec, data, knots) {
  isf <- vapply(spec$term, function(v) { x <- sl_get_var(v, data); is.factor(x) || is.character(x) }, NA)
  if (sum(isf) != 1) stop("fs smooths need exactly one factor variable")
  fterm <- spec$term[isf]; fv <- factor(sl_get_var(fterm, data)); flev <- levels(fv)
  bbs <- if (is.character(spec$xt)) spec$xt[1] else if (!is.null(spec$xt$bs)) spec$xt$bs else "tp"
  if (bbs %in% c("fs", "re", "mrf")) stop("fs: base smooth cannot be ", bbs)
  bspec <- spec; bspec$term <- spec$term[!isf]; bspec$dim <- length(bspec$term); bspec$bs <- bbs; bspec$by <- "NA"
  bspec$xt <- if (is.list(spec$xt)) spec$xt else NULL
  base <- sl_basis(bspec, data, knots)
  if (length(base$S) != 1) stop("fs: the base smooth must have a single penalty")
  tr <- sl_natural(base$X, base$S[[1]], base$rank[1])
  Xb <- base$X %*% tr$T; kb <- ncol(Xb); r <- tr$r; L <- length(flev)
  X <- matrix(0, nrow(Xb), kb * L)
  for (l in seq_len(L)) { ii <- which(fv == flev[l]); X[ii, (l - 1) * kb + seq_len(kb)] <- Xb[ii, ] }
  S <- list(diag(rep(c(rep(1, r), rep(0, kb - r)), L)))
  if (kb > r) for (j in seq_len(kb - r)) { dj <- rep(0, kb); dj[r + j] <- 1; S[[length(S) + 1]] <- diag(rep(dj, L)) }
  sl_raw(spec, X, S, as.integer(c(r * L, rep(L, kb - r))), 0L, "fs.interaction", base = base, T = tr$T, fterm = fterm, flev = flev,
         C = matrix(0, 0, kb * L))
}
sl_fs_X <- function(sm, data) {
  fv <- factor(as.character(sl_get_var(sm$fterm, data)), levels = sm$flev)
  Xb <- sl_basis_X(sm$base, data) %*% sm$T; kb <- ncol(Xb)
  X <- matrix(0, nrow(Xb), kb * length(sm$flev))
  for (l in seq_along(sm$flev)) { ii <- which(fv == sm$flev[l]); X[ii, (l - 1) * kb + seq_len(kb)] <- Xb[ii, ] }
  X
}
# natural parametrization of a basis X with penalty S of rank r: X T has orthogonal columns, the first r with
# penalty I (penalty eigenvalues absorbed into the column scale), the null-space columns with mean square 1
# (their rotation is the eigen solver's, as mgcv's, so identical bases give identical null-space penalties)
sl_natural <- function(X, S, r) {
  n <- nrow(X); k <- ncol(X)
  qx <- qr(X); if (qx$rank < k) stop("smooth basis is rank deficient")
  Ri <- solve(qr.R(qx)[, order(qx$pivot), drop = FALSE])      # X Ri has orthonormal columns
  M <- crossprod(Ri, S %*% Ri); e <- eigen((M + t(M)) / 2, symmetric = TRUE)
  T <- Ri %*% e$vectors
  if (r > 0) T[, seq_len(r)] <- T[, seq_len(r), drop = FALSE] %*% diag(1 / sqrt(e$values[seq_len(r)]), r)
  if (r < k) T[, (r + 1):k] <- T[, (r + 1):k, drop = FALSE] * sqrt(n)
  list(T = T, r = r)
}

# ---- tensor products ---------------------------------------------------------------------------------------
# row-wise Kronecker product: row i is X1[i, ] %x% X2[i, ] %x% ... (the last margin varies fastest)
sl_rowkron <- function(Xs) {
  X <- Xs[[1]]
  if (length(Xs) > 1) for (j in 2:length(Xs)) X <- sl_rowkron2_cpp(X, Xs[[j]], sl_threads())
  X
}
sl_kron_pen <- function(Sj, ks, i) {     # I %x% ... %x% Sj (in position i) %x% ... %x% I
  out <- matrix(1, 1, 1)
  for (j in seq_along(ks)) out <- kronecker(out, if (j == i) Sj else diag(ks[j]))
  out
}
# margin of a tensor product on the data: normal parametrization of one-dimensional margins whose
# coefficients are not already function values (values at k equally spaced points of the covariate's range),
# then for ti() the margin's own sum-to-zero constraint
sl_margin <- function(mspec, data, knots, np, mc) {
  mg <- sl_basis(mspec, data, knots)
  if (mc) {
    qrc <- qr(matrix(colMeans(mg$X), ncol = 1)); Q <- qr.Q(qrc, complete = TRUE)[, -1, drop = FALSE]
    mg$X <- mg$X %*% Q; mg$S <- lapply(mg$S, function(S) { S <- crossprod(Q, S %*% Q); (S + t(S)) / 2 }); mg$mQ <- Q
  }
  if (np && mg$dim == 1 && !isTRUE(mg$noterp) && !inherits(mg, "random.effect")) {
    x <- sl_num(mg$term, data)[, 1]; kk <- ncol(mg$X)
    pd <- stats::setNames(list(seq(min(x), max(x), length.out = kk)), mg$term)
    B <- sl_basis_X(mg, pd); if (!is.null(mg$mQ)) B <- B %*% mg$mQ
    XP <- solve(B)
    mg$X <- mg$X %*% XP; mg$S <- lapply(mg$S, function(S) { S <- crossprod(XP, S %*% XP); (S + t(S)) / 2 }); mg$XP <- XP
  }
  mg
}
sl_margin_X <- function(mg, data) {
  X <- sl_basis_X(mg, data)
  if (!is.null(mg$mQ)) X <- X %*% mg$mQ
  if (!is.null(mg$XP)) X <- X %*% mg$XP
  X
}
sl_te_construct <- function(spec, data, knots) {
  nm <- length(spec$margin); mc <- if (is.null(spec$mc)) rep(FALSE, nm) else rep_len(spec$mc, nm)
  mg <- lapply(seq_len(nm), function(i) sl_margin(spec$margin[[i]], data, knots, isTRUE(spec$np), mc[i]))
  ks <- vapply(mg, function(m) ncol(m$X), 0L)
  X <- sl_rowkron(lapply(mg, `[[`, "X"))
  S <- list(); rank <- integer(0)
  for (i in seq_len(nm)) for (Sj in mg[[i]]$S) {
    P <- sl_kron_pen(Sj, ks, i); S[[length(S) + 1]] <- P
    rank <- c(rank, as.integer(sl_rank(Sj) * prod(ks[-i])))
  }
  nsd <- as.integer(prod(vapply(mg, function(m) ncol(m$X) - sl_rank(Reduce(`+`, lapply(m$S, function(Sj) Sj / max(abs(Sj))))), 0)))
  if (isTRUE(spec$fx)) { S <- list(); rank <- integer(0) }
  out <- list(margin = mg, term = spec$term, by = spec$by, fx = isTRUE(spec$fx), fixed = isTRUE(spec$fx), label = spec$label, dim = spec$dim,
              np = spec$np, id = spec$id, sp = spec$sp, inter = isTRUE(spec$inter), mc = spec$mc, pc = spec$pc, bs = "te",
              X = X, S = S, rank = rank, null.space.dim = nsd, df = ncol(X))
  if (isTRUE(spec$inter)) out$C <- matrix(0, 0, ncol(X))
  class(out) <- c("tensor.smooth", "omni.smooth")
  out
}
sl_te_X <- function(sm, data) sl_rowkron(lapply(sm$margin, sl_margin_X, data = data))
sl_rank <- function(S, tol = 1e-7) { e <- eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values; sum(e > max(e) * tol) }

# t2(): Wood, Scheipl and Faraway (2013). Each margin is split into its penalized range (columns rescaled so
# the penalty is the identity) and its null space; every product of one part per margin is a block, and each
# block with at least one range part gets its own identity penalty. Range parts are scaled to unit mean square
# per column, null parts are orthonormal over the data (unit mean square, mutually orthogonal), so the model
# does not depend on the arbitrary basis of a margin's null space.
sl_t2_construct <- function(spec, data, knots) {
  nm <- length(spec$margin); n <- NROW(sl_get_var(spec$term[1], data))
  parts <- lapply(seq_len(nm), function(i) {
    mg <- sl_basis(spec$margin[[i]], data, knots)
    Sm <- Reduce(`+`, lapply(mg$S, function(Sj) Sj / max(abs(Sj))))
    e <- eigen((Sm + t(Sm)) / 2, symmetric = TRUE); k <- ncol(mg$X); r <- sum(e$values > max(e$values) * 1e-7)
    Tr <- e$vectors[, seq_len(r), drop = FALSE] %*% diag(1 / sqrt(e$values[seq_len(r)]), r)
    Xr <- mg$X %*% Tr; Tr <- Tr * sqrt(n * r / sum(Xr^2))
    Tn <- NULL
    if (r < k) { Un <- e$vectors[, (r + 1):k, drop = FALSE]; qn <- qr(mg$X %*% Un); Tn <- Un %*% solve(qr.R(qn)) * sqrt(n)
      v <- colMeans(mg$X %*% Tn); if (sum(v^2) > 1e-20) { H <- qr.Q(qr(matrix(v)), complete = TRUE); if (sum(v * H[, 1]) < 0) H[, 1] <- -H[, 1]; Tn <- Tn %*% H } }
    list(mg = mg, Tr = Tr, Tn = Tn)
  })
  # blocks: margin 1's range/null indicator varies fastest (RR, NR, RN, NN for two margins)
  combos <- as.matrix(expand.grid(rep(list(0:1), nm)))           # 0 = range, 1 = null
  keep <- apply(combos, 1, function(cb) all(vapply(seq_len(nm), function(i) cb[i] == 0 || !is.null(parts[[i]]$Tn), NA)))
  combos <- combos[keep, , drop = FALSE]
  if (!is.null(spec$ord)) combos <- combos[(nm - rowSums(combos)) %in% spec$ord | rowSums(combos) == nm, , drop = FALSE]
  blocks <- list(); pens <- list()
  for (b in seq_len(nrow(combos))) {
    cb <- combos[b, ]
    Xs <- lapply(seq_len(nm), function(i) parts[[i]]$mg$X %*% (if (cb[i] == 0) parts[[i]]$Tr else parts[[i]]$Tn))
    blocks[[b]] <- sl_rowkron(Xs)
  }
  X <- do.call(cbind, blocks); kk <- vapply(blocks, ncol, 0L); off <- c(0, cumsum(kk))
  S <- list(); rank <- integer(0)
  for (b in seq_len(nrow(combos))) {
    cb <- combos[b, ]; if (all(cb == 1)) next
    if (isTRUE(spec$full) && any(cb == 1)) {
      # one penalty per combination of null-space columns
      sizes <- vapply(seq_len(nm), function(i) if (cb[i] == 0) ncol(parts[[i]]$Tr) else ncol(parts[[i]]$Tn), 0L)
      pos <- as.matrix(expand.grid(rev(lapply(sizes, seq_len))))[, nm:1, drop = FALSE]   # margin indices of each column
      key <- apply(pos[, cb == 1, drop = FALSE], 1, paste, collapse = ".")
      for (g in unique(key)) { d <- rep(0, ncol(X)); d[off[b] + which(key == g)] <- 1; S[[length(S) + 1]] <- diag(d); rank <- c(rank, sum(key == g)) }
    } else { d <- rep(0, ncol(X)); d[off[b] + seq_len(kk[b])] <- 1; S[[length(S) + 1]] <- diag(d); rank <- c(rank, kk[b]) }
  }
  nn <- which(apply(combos, 1, function(cb) all(cb == 1)))
  C <- NULL
  if (length(nn)) { C <- matrix(0, 1, ncol(X)); C[1, off[nn] + seq_len(kk[nn])] <- colMeans(blocks[[nn]]) }
  out <- list(margin = lapply(parts, `[[`, "mg"), parts = lapply(parts, function(p) p[c("Tr", "Tn")]), combos = combos,
              term = spec$term, by = spec$by, fx = FALSE, fixed = FALSE, label = spec$label, dim = spec$dim, id = spec$id, sp = spec$sp,
              full = isTRUE(spec$full), ord = spec$ord, pc = spec$pc, bs = "t2", X = X, S = S, rank = rank,
              null.space.dim = if (length(nn)) kk[nn] else 0L, df = ncol(X), C = C)
  class(out) <- c("t2.smooth", "omni.smooth")
  out
}
sl_t2_X <- function(sm, data) {
  Xm <- lapply(sm$margin, sl_basis_X, data = data)
  do.call(cbind, lapply(seq_len(nrow(sm$combos)), function(b) {
    cb <- sm$combos[b, ]
    sl_rowkron(lapply(seq_along(Xm), function(i) Xm[[i]] %*% (if (cb[i] == 0) sm$parts[[i]]$Tr else sm$parts[[i]]$Tn))) }))
}

# ---- dispatch ------------------------------------------------------------------------------------------------
sl_basis <- function(spec, data, knots = NULL) {
  if (inherits(spec, "t2.smooth.spec")) return(sl_t2_construct(spec, data, knots))
  if (inherits(spec, "tensor.smooth.spec")) return(sl_te_construct(spec, data, knots))
  sm <- switch(spec$bs,
    cr = sl_cr_construct(spec, data, knots), cs = sl_cr_construct(spec, data, knots, shrink = TRUE),
    cc = sl_cc_construct(spec, data, knots), ps = sl_ps_construct(spec, data, knots), cp = sl_cp_construct(spec, data, knots),
    bs = sl_bsp_construct(spec, data, knots),
    tp = sl_tp_construct(spec, data, knots), ts = sl_tp_construct(spec, data, knots, shrink = 0.1),
    re = sl_re_construct(spec, data, knots), fs = sl_fs_construct(spec, data, knots),
    gp = sl_gp_construct(spec, data, knots), ds = sl_ds_construct(spec, data, knots),
    mrf = sl_mrf_construct(spec, data, knots), ad = sl_ad_construct(spec, data, knots),
    sz = sl_sz_construct(spec, data, knots), sos = sl_sos_construct(spec, data, knots),
    so = , sf = , sw = stop("soap film smooths (bs = \"", spec$bs, "\") are not available"),
    stop("smooth basis '", spec$bs, "' is not available: use tp, ts, ds, cr, cs, cc, ps, cp, bs, ad, gp, sos, re, fs, sz or mrf"))
  if (isTRUE(spec$fixed)) { sm$S <- list(); sm$rank <- integer(0) }
  sm
}
sl_basis_X <- function(sm, data) {
  switch(sm$bs,
    cr = , cs = sl_cr_X_cpp(sl_num(sm$term, data)[, 1], sm$xp, sm$F, FALSE, sl_threads()),
    cc = sl_cr_X_cpp(sl_num(sm$term, data)[, 1], sm$xp, sm$F, TRUE, sl_threads()),
    ps = , bs = sl_bspline_X(sl_num(sm$term, data)[, 1], sm$knots, sm$ord),
    cp = sl_cp_X(sl_num(sm$term, data)[, 1], sm$knots, sm$ord),
    tp = , ts = , gp = , ds = sl_tp_predict(sm, data),
    re = sl_re_X(sm, data), fs = sl_fs_X(sm, data), mrf = sl_mrf_X(sm, data), ad = sl_ad_X(sm, data), sz = sl_sz_X(sm, data),
    sos = sl_sos_X(sm, data), te = sl_te_X(sm, data), t2 = sl_t2_X(sm, data),
    stop("no prediction method for smooth basis ", sm$bs))
}

# ---- smoothCon: by-variables, penalty scaling and identifiability constraints ------------------------------
# Returns a list of smooths (one per level of a factor by-variable). Each penalty S_j is scaled by
# ||X||_inf^2 / ||S_j||_inf (the raw basis and penalty; Wood 2017 section 5.4) so smoothing parameters are on
# comparable scales. Unless the smooth carries its own constraint matrix C (none for random effects, factor
# smooths, ti(), numeric by-variables), it gets the sum-to-zero constraint 1'X b = 0 (count-weighted for
# binned data), absorbed by a Householder reparametrization: X <- X Z, S <- Z'SZ, with Z the last columns of
# the orthogonal factor of the QR decomposition of C' (only over the columns C involves).
sl_smoothCon <- function(spec, data, knots = NULL, absorb.cons = TRUE, scale.penalty = TRUE, cnt = NULL) {
  if (!is.null(spec$id)) stop(spec$label, ": linked smoothing parameters (id =) are not available; fit the smooths with separate parameters")
  if (!is.null(spec$sp)) stop(spec$label, ": fixed smoothing parameters (sp =) are not available; use fx = TRUE for an unpenalized smooth")
  sm <- sl_basis(spec, data, knots)
  k <- ncol(sm$X)
  if (!is.null(spec$pc)) {
    pcd <- if (is.list(spec$pc)) spec$pc else stats::setNames(list(spec$pc), sm$term[1])
    sm$C <- sl_basis_X(sm, pcd)[1, , drop = FALSE]
  }
  byv <- if (!is.null(spec$by) && spec$by != "NA") sl_get_var(spec$by, data) else NULL
  if (is.null(sm$C)) sm$C <- matrix(if (is.null(cnt)) colMeans(sm$X) else colSums(cnt * sm$X) / sum(cnt), 1)
  if (!is.null(byv) && !is.factor(byv) && !is.character(byv)) {
    byv <- as.numeric(byv)
    if (is.null(spec$pc) && length(unique(byv)) > 1 && !inherits(sm, c("random.effect", "fs.interaction"))) sm$C <- matrix(0, 0, k)
  }
  if (scale.penalty && length(sm$S)) {
    nx <- norm(sm$X, "I")^2
    sc <- vapply(sm$S, function(S) { ns <- norm(S, "I"); if (ns > 0) nx / ns else 1 }, 0)
    sm$S <- Map(`*`, sm$S, sc); sm$S.scale <- 1 / sc
  }
  base <- sm
  out <- if (is.null(byv)) list(sm)
  else if (is.factor(byv) || is.character(byv)) {
    byv <- factor(byv); levs <- levels(byv); if (is.ordered(byv)) levs <- levs[-1]
    lapply(levs, function(l) { s <- base; s$X <- base$X * as.numeric(byv == l); s$by.level <- l; s$label <- paste0(base$label, l); s })
  } else { s <- base; s$X <- base$X * byv; list(s) }
  if (absorb.cons) out <- lapply(out, sl_absorb)
  out
}
sl_absorb <- function(sm) {
  C <- sm$C
  if (is.null(C) || nrow(C) == 0) return(sm)
  cols <- which(colSums(abs(C)) > 0); nc <- nrow(C)
  qrc <- qr(t(C[, cols, drop = FALSE])); Z <- qr.Q(qrc, complete = TRUE)[, -seq_len(nc), drop = FALSE]
  keep <- setdiff(seq_len(ncol(sm$X)), cols)
  if (nc == 1 && !length(keep)) {
    # one constraint on every column: apply the reflector H directly (Z = H without its first column)
    # (LINPACK stores H = I - u u' / u_1 with u_1 in qraux and the rest of u below the diagonal)
    u <- c(qrc$qraux[1], qrc$qr[-1, 1])
    sm$X <- if (u[1] != 0) sl_house_absorb_cpp(sm$X, u, 1 / u[1], sl_threads()) else sm$X %*% Z
  } else sm$X <- cbind(sm$X[, keep, drop = FALSE], sm$X[, cols, drop = FALSE] %*% Z)
  Zf <- matrix(0, ncol(C), ncol(sm$X)); Zf[cbind(keep, seq_along(keep))] <- 1; Zf[cols, length(keep) + seq_len(ncol(Z))] <- Z
  sm$S <- lapply(sm$S, function(S) { S <- crossprod(Zf, S %*% Zf); (S + t(S)) / 2 })
  sm$Zcon <- Zf; sm$nCons <- nc; sm$df <- ncol(sm$X)
  if (length(sm$null.space.dim) && sm$null.space.dim > 0 && length(cols) == ncol(C)) sm$null.space.dim <- max(0L, sm$null.space.dim - nc)
  sm
}
# basis of a constructed smooth at new data, in the fitted parametrization
sl_PredictMat <- function(sm, data) {
  X <- sl_basis_X(sm, data)
  if (!is.null(sm$by) && sm$by != "NA") {
    bv <- sl_get_var(sm$by, data)
    if (!is.null(sm$by.level)) X <- X * as.numeric(as.character(bv) == sm$by.level) else X <- X * as.numeric(bv)
  }
  if (!is.null(sm$Zcon)) X <- X %*% sm$Zcon
  if (!is.null(sm$del.index)) X <- X[, -sm$del.index, drop = FALSE]
  X
}

# ---- smooths as mixed-model terms (single penalty, and t2's block penalties) ------------------------------
# S = U diag(lambda) U': the penalized columns X U_r diag(lambda_r^{-1/2}) become i.i.d. random effects and the
# null-space columns X U_n fixed effects. Diagonal penalties (random effects, t2) keep their columns in place.
sl_smooth2random <- function(sm) {
  X <- sm$X; k <- ncol(X)
  if (!length(sm$S)) return(list(rand = list(), Xf = X, trans.U = NULL, trans.D = rep(1, k), rind = integer(0)))
  offd <- vapply(sm$S, function(S) max(abs(S - diag(diag(S), nrow(S)))), 0)
  if (all(offd == 0)) {
    dd <- vapply(sm$S, diag, numeric(k)); if (!is.matrix(dd)) dd <- matrix(dd, nrow = k)
    rand <- list(); rind <- integer(0); D <- rep(1, k)
    for (j in seq_along(sm$S)) { cj <- which(dd[, j] > 0); if (!length(cj)) next
      D[cj] <- 1 / sqrt(dd[cj, j]); rand[[length(rand) + 1]] <- X[, cj, drop = FALSE] * rep(D[cj], each = nrow(X)); rind <- c(rind, cj) }
    fix <- setdiff(seq_len(k), rind)
    U <- diag(k)[, c(rind, fix), drop = FALSE]; Dv <- D[c(rind, fix)]
    return(list(rand = rand, Xf = if (length(fix)) X[, fix, drop = FALSE] else NULL, trans.U = U, trans.D = Dv, rind = seq_along(rind),
                pen.ind = rep(seq_along(rand), vapply(rand, ncol, 0L))))
  }
  if (length(sm$S) > 1) stop("sl_smooth2random: one penalty expected")
  e <- eigen(sm$S[[1]], symmetric = TRUE)
  r <- if (!is.null(sm$rank) && length(sm$rank)) min(sm$rank[1], k) else sum(e$values > max(e$values) * .Machine$double.eps^0.8)
  r <- min(r, sum(e$values > max(e$values) * 1e-14))
  D <- c(1 / sqrt(e$values[seq_len(r)]), rep(1, k - r))
  Xt <- X %*% e$vectors
  list(rand = if (r > 0) list(Xt[, seq_len(r), drop = FALSE] * rep(D[seq_len(r)], each = nrow(X))) else list(),
       Xf = if (r < k) Xt[, (r + 1):k, drop = FALSE] else NULL, trans.U = e$vectors, trans.D = D, rind = seq_len(r), pen.ind = c(rep(1, r), rep(0, k - r)))
}

# ---- identifiability of nested smooths (s(x) + te(x, z), s(x) + s(x, by = f)) -----------------------------
# Smooths are taken in order of increasing dimension; the columns of a smooth that are linearly dependent on
# the parametric design and on the smooths of lower dimension whose variables are a subset of its own are
# deleted (Wood 2017, section 5.6.3). Dependence: the columns of the smooth's basis, after projection onto the
# orthogonal complement of the lower-order design, whose pivoted QR diagonal falls below tol times the largest.
sl_gam_side <- function(sml, Xp, tol = .Machine$double.eps^0.5) {
  if (length(sml) < 2) return(sml)
  vars <- lapply(sml, function(s) unique(c(s$term, if (!is.null(s$by) && s$by != "NA") s$by)))
  dims <- vapply(vars, length, 0L)
  ord <- order(dims)
  for (j in ord) {
    sj <- sml[[j]]
    if (inherits(sj, c("random.effect")) || isTRUE(sj$side.constrain == FALSE)) next
    lower <- which(vapply(seq_along(sml), function(i) i != j && dims[i] <= dims[j] && all(vars[[i]] %in% vars[[j]]) &&
                                 (dims[i] < dims[j] || i < j), NA))
    if (!length(lower) && (is.null(Xp) || !ncol(Xp))) next
    # dependence is judged with the penalties (mgcv's with.pen = TRUE): each smooth's design is stacked on a
    # square root of its (normalized) total penalty, so a column only counts as aliased if it is aliased in the
    # penalty too
    Ms <- c(if (!is.null(Xp) && ncol(Xp)) list(list(X = Xp, P = NULL)), lapply(lower, function(i) list(X = sml[[i]]$X, P = sl_pen_root(sml[[i]]$S, ncol(sml[[i]]$X)))))
    P2 <- sl_pen_root(sj$S, ncol(sj$X))
    k1 <- vapply(Ms, function(m) ncol(m$X), 0L); p1 <- vapply(Ms, function(m) if (is.null(m$P)) 0L else nrow(m$P), 0L)
    X1 <- matrix(0, nrow(sj$X) + sum(p1) + nrow(P2), sum(k1)); X2 <- matrix(0, nrow(X1), ncol(sj$X))
    X1[seq_len(nrow(sj$X)), ] <- do.call(cbind, lapply(Ms, `[[`, "X")); X2[seq_len(nrow(sj$X)), ] <- sj$X
    ro <- nrow(sj$X); co <- 0
    for (m in seq_along(Ms)) { if (p1[m]) X1[ro + seq_len(p1[m]), co + seq_len(k1[m])] <- Ms[[m]]$P; ro <- ro + p1[m]; co <- co + k1[m] }
    if (nrow(P2)) X2[ro + seq_len(nrow(P2)), ] <- P2
    del <- sl_fix_dependence(X1, X2, tol)
    if (length(del)) {
      sj$X <- sj$X[, -del, drop = FALSE]
      sj$S <- lapply(sj$S, function(S) S[-del, -del, drop = FALSE])
      sj$del.index <- del; sj$df <- ncol(sj$X)
      sj$rank <- vapply(sj$S, sl_rank, 0)
      sml[[j]] <- sj
    }
  }
  sml
}
sl_pen_root <- function(S, k) {
  if (!length(S)) return(matrix(0, 0, k))
  St <- Reduce(`+`, lapply(S, function(Sj) { nf <- norm(Sj, "F"); if (nf > 0) Sj / nf else Sj }))
  e <- eigen((St + t(St)) / 2, symmetric = TRUE); r <- e$values > max(e$values) * 1e-12
  t(e$vectors[, r, drop = FALSE] * rep(sqrt(e$values[r]), each = k))
}
sl_fix_dependence <- function(X1, X2, tol = .Machine$double.eps^0.5) {
  # the part of X2 orthogonal to X1, then a column-pivoted QR (largest remaining norm first): columns pivoted
  # past the numerical rank are the dependent ones
  if (is.null(X1) || !ncol(X1)) return(integer(0))
  q1 <- qr(X1, LAPACK = TRUE)
  r1 <- sum(abs(diag(qr.R(q1))) > max(abs(diag(qr.R(q1)))) * 1e-12)
  B <- qr.qty(q1, X2)
  B2 <- B[-seq_len(r1), , drop = FALSE]
  q2 <- qr(B2, LAPACK = TRUE)
  dg <- abs(diag(qr.R(q2)))
  r0 <- max(abs(diag(qr.R(qr(X2, LAPACK = TRUE)))))
  if (!length(dg)) return(integer(0))
  dep <- which(dg < tol * r0)
  if (!length(dep)) return(integer(0))
  sort(q2$pivot[dep])
}

# ---- distribution of a weighted sum of chi-squares ----------------------------------------------------------
# P(sum_j lambda_j chi^2_{df_j} > q) by Imhof's (1961) inversion integral, integrated over a finite range set by
# the integrand's envelope, and by the Lugannani-Rice saddlepoint approximation (Kuonen 1999) in the far upper
# tail, where the integral's absolute error would swamp the probability.
sl_psum_chisq <- function(q, lb, df = rep(1, length(lb))) {
  ok <- lb != 0 & df > 0; lb <- lb[ok]; df <- df[ok]
  if (!length(lb)) return(as.numeric(q < 0))
  imhof <- function(q) {
    f <- function(u) {
      th <- 0.5 * colSums(df * atan(outer(lb, u))) - 0.5 * q * u
      rho <- exp(colSums(df / 4 * log1p(outer(lb^2, u^2))))
      out <- sin(th) / (u * rho); out[u == 0] <- 0.5 * (sum(df * lb) - q); out }
    # upper limit where the envelope 1 / (u rho(u)) is below 1e-14
    U <- 1; while (U < 1e8 && 1 / (U * exp(sum(df / 4 * log1p(lb^2 * U^2)))) > 1e-14) U <- U * 2
    br <- c(0, U * c(1e-4, 1e-3, 1e-2, 0.1, 0.5), U)
    tot <- 0
    for (i in seq_len(length(br) - 1)) tot <- tot + stats::integrate(f, br[i], br[i + 1], subdivisions = 2000L, rel.tol = 1e-12, abs.tol = 1e-15, stop.on.error = FALSE)$value
    0.5 + tot / pi
  }
  saddle <- function(q) {
    K <- function(t) -0.5 * sum(df * log1p(-2 * t * lb)); K1 <- function(t) sum(df * lb / (1 - 2 * t * lb)); K2 <- function(t) 2 * sum(df * lb^2 / (1 - 2 * t * lb)^2)
    hi <- if (any(lb > 0)) 0.5 / max(lb[lb > 0]) else Inf; lo <- if (any(lb < 0)) 0.5 / min(lb[lb < 0]) else -Inf
    lo2 <- if (is.finite(lo)) lo * (1 - 1e-12) else -1e6; hi2 <- if (is.finite(hi)) hi * (1 - 1e-12) else 1e6
    t0 <- stats::uniroot(function(t) K1(t) - q, c(lo2, hi2), tol = 1e-14)$root
    w <- sign(t0) * sqrt(2 * (t0 * q - K(t0))); v <- t0 * sqrt(K2(t0))
    if (abs(w) < 1e-8) return(NA_real_)
    stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1 / v - 1 / w)
  }
  p <- imhof(q)
  if (!is.finite(p) || p < 1e-6) { ps <- tryCatch(saddle(q), error = function(e) NA_real_); if (is.finite(ps)) p <- ps }
  min(1, max(0, p))
}

# grid nodes farther than dist from every data point, after scaling the grid's range to the unit square
sl_exclude_too_far <- function(gx, gy, dx, dy, dist) {
  rx <- range(gx); ry <- range(gy); sx <- diff(rx); sy <- diff(ry); if (sx == 0) sx <- 1; if (sy == 0) sy <- 1
  sl_too_far_cpp((gx - rx[1]) / sx, (gy - ry[1]) / sy, (dx - rx[1]) / sx, (dy - ry[1]) / sy, dist)
}

# ---- Gaussian-process smooths (Kammann & Wand 2003) and Duchon splines (Duchon 1977; Miller & Wood 2014) -----
# Both use the knots of the thin plate construction (distinct covariate rows, or a sample of max.knots of them).
sl_radial_knots <- function(spec, xc, knots, shift) {
  xt <- spec$xt; maxk <- if (is.list(xt) && !is.null(xt$max.knots)) xt$max.knots else 2000; seed <- if (is.list(xt) && !is.null(xt$seed)) xt$seed else 1
  if (!is.null(knots) && all(spec$term %in% names(knots))) return(sweep(sl_num(spec$term, knots), 2, shift))
  u <- unique(xc); u <- u[do.call(order, as.data.frame(u)), , drop = FALSE]
  if (nrow(xc) > maxk && nrow(u) > maxk) u <- u[sl_with_seed(seed, sample(seq_len(nrow(u)), maxk)), , drop = FALSE]
  matrix(u, ncol = ncol(xc))
}
# f(x) = beta_0 + beta' x + sum_k u_k c(|x - kappa_k| / rho) with penalty u' C u, C the correlation matrix of
# the knots; low rank through its leading eigenvectors (u = U delta, penalty delta' diag(lambda) delta).
# m = c(type, range, power): type 1 spherical, 2 power exponential (power, default 1), 3 Matern 3/2 (default),
# 4 Matern 5/2, 5 Matern 7/2; a negative type drops the linear trend; range defaults to the largest distance
# between data points.
sl_gp_construct <- function(spec, data, knots) {
  d <- spec$dim; x <- sl_num(spec$term, data); shift <- colMeans(x); xc <- sweep(x, 2, shift)
  m <- spec$p.order; if (length(m) == 1 && is.na(m)) m <- 3
  type <- as.integer(m[1]); if (type == 0 || abs(type) > 5) stop("gp: m[1] must be one of 1 to 5 (negative to drop the linear trend)")
  kn <- sl_radial_knots(spec, xc, knots, shift)
  rho <- if (length(m) >= 2 && !is.na(m[2]) && m[2] > 0) m[2] else { if (d == 1) diff(range(kn[, 1])) else max(stats::dist(kn)) }
  pow <- if (length(m) >= 3 && !is.na(m[3])) m[3] else 1
  pw <- if (type > 0) sl_tp_powers(2, d) else matrix(0L, 1, d)
  M <- nrow(pw); k <- sl_k(spec, M + c(8, 27, 100)[min(d, 3)])
  if (k > nrow(kn) + M) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom")
  kk <- list(type = 2L, sub = abs(type), c = rho, p = pow)
  E <- sl_kernel_cpp(kn, kn, 2L, abs(type), rho, pow, sl_threads())
  es <- sl_top_eigen(E, k - M)
  UZ <- rbind(cbind(es$vectors, matrix(0, nrow(kn), M)), cbind(matrix(0, M, k - M), diag(M)))
  S <- matrix(0, k, k); S[seq_len(k - M), seq_len(k - M)] <- diag(es$values, k - M)
  out <- sl_raw(spec, matrix(0, 0, k), list(S), k - M, as.integer(M), "gp.smooth", UZ = UZ, Xu = kn, shift = shift, pw = pw, kern = kk,
                gp.defn = c(type, rho, pow))
  out$X <- sl_tp_predict(out, data)
  out
}
# Duchon splines: penalty on |tau|^{2s} |F D^m f|^2; radial function r^{2m + 2s - d} (times log r when that power
# is an even integer), polynomial null space of degree < m, constraint T' delta = 0 as for thin plates.
sl_ds_construct <- function(spec, data, knots) {
  d <- spec$dim; x <- sl_num(spec$term, data); shift <- colMeans(x); xc <- sweep(x, 2, shift)
  m <- spec$p.order; if (length(m) == 1 && is.na(m)) m <- c(2, 0) else if (length(m) == 1) m <- c(m, 0)
  mm <- m[1]; s <- m[2]
  if (2 * mm + 2 * s <= d) { mm <- floor((d - 2 * s) / 2) + 1; warning("m value increased") }
  if (s >= d / 2) { s <- d / 2 - 0.5; warning("s value reduced") }
  p <- 2 * mm + 2 * s - d
  kn <- sl_radial_knots(spec, xc, knots, shift)
  pw <- sl_tp_powers(mm, d); M <- nrow(pw); k <- sl_k(spec, M + c(8, 27, 100)[min(d, 3)])
  if (k > nrow(kn)) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom")
  even <- abs(p - round(p)) < 1e-12 && round(p) %% 2 == 0
  kk <- list(type = if (even) 1L else 0L, sub = 0L, c = 1, p = p)
  E <- sl_kernel_cpp(kn, kn, kk$type, 0L, 1, p, sl_threads())
  es <- sl_top_eigen(E, k); Uk <- es$vectors; Dk <- es$values
  Tk <- sl_tp_T(kn, pw); Z <- qr.Q(qr(crossprod(Uk, Tk)), complete = TRUE)[, -seq_len(M), drop = FALSE]
  P <- crossprod(Z, Dk * Z); P <- (P + t(P)) / 2
  # the radial function's normalizing constant only scales the penalty, but its sign makes the kernel
  # conditionally positive definite: take the sign that makes the penalty positive semi-definite
  if (sum(eigen(P, symmetric = TRUE, only.values = TRUE)$values) < 0) P <- -P
  UZ <- rbind(cbind(Uk %*% Z, matrix(0, nrow(kn), M)), cbind(matrix(0, M, k - M), diag(M)))
  S <- matrix(0, k, k); S[seq_len(k - M), seq_len(k - M)] <- P
  out <- sl_raw(spec, matrix(0, 0, k), list(S), k - M, as.integer(M), "duchon.spline", UZ = UZ, Xu = kn, shift = shift, pw = pw, kern = kk)
  out$p.order <- c(mm, s)
  out$X <- sl_tp_predict(out, data)
  out
}

# ---- Markov random fields (bs = "mrf"): one coefficient per region with the neighbourhood penalty (the graph
# Laplacian: S[i, i] = number of neighbours, S[i, j] = -1 for neighbours), from xt$penalty, xt$nb (neighbour lists)
# or xt$polys (polygons that share a vertex are neighbours). With k below the number of regions, the basis is the
# k smoothest generalized eigenvectors of S relative to the regions' data counts (S v = lambda N v), columns
# scaled to unit mean square over the data.
sl_mrf_construct <- function(spec, data, knots) {
  fv <- sl_get_var(spec$term[1], data); fv <- factor(fv)
  xt <- spec$xt; if (!is.list(xt)) stop("mrf smooths need xt = list(penalty =, nb = or polys =)")
  if (!is.null(xt$penalty)) {
    S <- as.matrix(xt$penalty); levs <- if (!is.null(rownames(S))) rownames(S) else levels(fv)
  } else {
    nb <- xt$nb
    if (is.null(nb) && !is.null(xt$polys)) nb <- sl_polys2nb(xt$polys)
    if (is.null(nb)) stop("mrf smooths need xt = list(penalty =, nb = or polys =)")
    levs <- if (!is.null(names(nb))) names(nb) else levels(fv)
    L <- length(levs); S <- matrix(0, L, L)
    for (i in seq_len(L)) { j <- nb[[i]]; if (is.character(j)) j <- match(j, levs); j <- j[!is.na(j) & j != i & j >= 1 & j <= L]
      S[i, j] <- -1; S[j, i] <- -1 }
    diag(S) <- 0; diag(S) <- -rowSums(S)
  }
  dimnames(S) <- list(levs, levs)
  if (!all(levels(fv) %in% levs)) stop("mrf: data contain regions not in the neighbourhood structure: ", paste(setdiff(levels(fv), levs), collapse = ", "))
  L <- length(levs); Xi <- sl_mrf_ind(fv, levs)
  k <- sl_k(spec, L); if (k > L) k <- L
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values; nsd <- sum(ev < max(ev) * 1e-9)
  if (k >= L) {
    colnames(Xi) <- paste0("x", levs)
    return(sl_raw(spec, Xi, list(S), L - nsd, as.integer(nsd), "mrf.smooth", levs = levs, V = NULL))
  }
  n <- nrow(Xi); cnt <- pmax(colSums(Xi), 1e-8 * max(1, colSums(Xi)))
  Nh <- 1 / sqrt(cnt); e <- eigen(Nh * t(Nh * S), symmetric = TRUE)
  keep <- (L - k + 1):L
  V <- (Nh * e$vectors[, keep, drop = FALSE]) * sqrt(n)
  lam <- pmax(e$values[keep], 0) * n; lam[lam < max(lam) * 1e-12] <- 0
  sl_raw(spec, Xi %*% V, list(diag(lam, k)), sum(lam > 0), as.integer(sum(lam == 0)), "mrf.smooth", levs = levs, V = V)
}
sl_mrf_ind <- function(fv, levs) { idx <- match(as.character(fv), levs); X <- matrix(0, length(fv), length(levs)); ok <- !is.na(idx); X[cbind(which(ok), idx[ok])] <- 1; X }
sl_mrf_X <- function(sm, data) { X <- sl_mrf_ind(sl_get_var(sm$term[1], data), sm$levs); if (!is.null(sm$V)) X <- X %*% sm$V; X }
# neighbours of polygons: two regions are neighbours when their polygons share a vertex (to 1e-8 of the
# coordinate range)
sl_polys2nb <- function(polys) {
  L <- length(polys); allv <- do.call(rbind, lapply(polys, function(p) as.matrix(p)[stats::complete.cases(as.matrix(p)), , drop = FALSE]))
  tol <- 1e-8 * max(diff(range(allv[, 1])), diff(range(allv[, 2])), 1e-300)
  key <- lapply(polys, function(p) { p <- as.matrix(p); p <- p[stats::complete.cases(p), , drop = FALSE]; unique(paste(round(p[, 1] / tol), round(p[, 2] / tol))) })
  owner <- rep(seq_len(L), vapply(key, length, 0L)); keys <- unlist(key)
  byk <- split(owner, keys)
  nb <- replicate(L, integer(0), simplify = FALSE)
  for (g in byk) if (length(g) > 1) for (i in g) nb[[i]] <- union(nb[[i]], setdiff(g, i))
  names(nb) <- names(polys)
  lapply(nb, sort)
}

# ---- adaptive smoothers (bs = "ad"): a P-spline whose difference penalty has weights that vary smoothly along
# the covariate, w(t) = sum_j lambda_j B_j(t), with B a small basis (xt$bs, default P-spline; m = its dimension,
# default 5) over the positions of the differences; each B_j gives one penalty D' diag(B_j) D (Wood 2017,
# section 5.3.5). Two covariates: a tensor product of P-splines with difference penalties in each direction,
# weighted by a tensor-product weight basis (m = c(3, 3) by default).
sl_ad_construct <- function(spec, data, knots) {
  d <- spec$dim; xt <- if (is.list(spec$xt)) spec$xt else list()
  wbs <- if (!is.null(xt$bs)) xt$bs else "ps"
  if (d == 1) {
    k <- sl_k(spec, 40L); ma <- spec$p.order; ma <- if (length(ma) == 1 && is.na(ma)) 5L else as.integer(ma[1])
    if (!wbs %in% c("ps", "cr", "cs")) stop("adaptive smooths: xt$bs must be \"ps\" or \"cr\"")
    bspec <- spec; bspec$bs <- if (wbs == "ps") "ps" else "cr"; bspec$bs.dim <- k; bspec$p.order <- NA; bspec$xt <- NULL
    base <- if (wbs == "ps") sl_ps_construct(bspec, data, knots) else sl_cr_construct(bspec, data, knots)
    D <- if (wbs == "ps") base$D else diff(diag(k), differences = 2); nd <- nrow(D)
    W <- sl_ad_weights(seq_len(nd), ma, "ps")
    S <- lapply(seq_len(ncol(W)), function(j) crossprod(D, W[, j] * D))
    rk <- vapply(S, sl_rank, 0)
    out <- base; out$S <- S; out$rank <- as.integer(rk); out$ad <- list(W = W, d = 1, base = base$bs); out$bs <- "ad"
    class(out) <- c(if (wbs == "ps") "pspline.smooth" else "cr.smooth", "omni.smooth")
    return(out)
  }
  if (d != 2) stop("adaptive smooths take one or two covariates")
  k <- spec$bs.dim; k <- if (length(k) == 1 && (is.na(k) || k < 0)) c(15L, 15L) else rep_len(as.integer(k), 2)
  ma <- spec$p.order; ma <- if (length(ma) == 1 && is.na(ma)) c(3L, 3L) else rep_len(as.integer(ma), 2)
  mg <- lapply(1:2, function(i) { ms <- spec; ms$term <- spec$term[i]; ms$dim <- 1; ms$bs <- "ps"; ms$bs.dim <- k[i]; ms$p.order <- NA; sl_ps_construct(ms, data, knots) })
  X <- sl_rowkron(list(mg[[1]]$X, mg[[2]]$X))
  Dx <- kronecker(mg[[1]]$D, diag(k[2])); Dz <- kronecker(diag(k[1]), mg[[2]]$D)
  gx <- expand.grid(j = seq_len(k[2]), i = seq_len(nrow(mg[[1]]$D))); gz <- expand.grid(j = seq_len(nrow(mg[[2]]$D)), i = seq_len(k[1]))
  Wi <- sl_ad_weights(seq_len(nrow(mg[[1]]$D)), ma[1], "ps"); Wj <- sl_ad_weights(seq_len(k[2]), ma[2], "ps")
  Wi2 <- sl_ad_weights(seq_len(k[1]), ma[1], "ps"); Wj2 <- sl_ad_weights(seq_len(nrow(mg[[2]]$D)), ma[2], "ps")
  S <- list()
  for (l2 in seq_len(ma[2])) for (l1 in seq_len(ma[1])) {
    wx <- Wi[gx$i, l1] * Wj[gx$j, l2]; wz <- Wi2[gz$i, l1] * Wj2[gz$j, l2]
    S[[length(S) + 1]] <- crossprod(Dx, wx * Dx) + crossprod(Dz, wz * Dz)
  }
  out <- list(term = spec$term, bs.dim = ncol(X), fixed = FALSE, dim = 2, p.order = ma, by = spec$by, label = spec$label, xt = spec$xt, id = spec$id,
              sp = spec$sp, bs = "ad", margin = mg, X = X, S = S, rank = as.integer(vapply(S, sl_rank, 0)), null.space.dim = 3L, df = ncol(X), ad = list(d = 2))
  class(out) <- c("tensor.smooth", "omni.smooth")
  out
}
# weight basis over difference positions t = 1..nd: a P-spline (order up to cubic, limited by its dimension) or
# a cubic regression spline
sl_ad_weights <- function(t, m, bs) {
  if (m == 1) return(matrix(1, length(t), 1))
  if (bs == "cr") { kn <- seq(min(t), max(t), length.out = m); fs <- sl_cr_FS(kn); return(sl_cr_X(t, kn, fs$F)) }
  m1 <- max(0L, min(2L, as.integer(m) - 2L)); ord <- m1 + 2
  kn <- sl_bspline_knots(t, m - m1, ord)
  splines::splineDesign(kn, t, ord = ord, outer.ok = TRUE)
}
sl_ad_X <- function(sm, data) {
  if (sm$ad$d == 1) return(if (sm$ad$base == "ps") sl_bspline_X(sl_num(sm$term, data)[, 1], sm$knots, sm$ord) else sl_cr_X_cpp(sl_num(sm$term, data)[, 1], sm$xp, sm$F, FALSE, sl_threads()))
  sl_rowkron(lapply(sm$margin, function(mg) sl_bspline_X(sl_num(mg$term, data)[, 1], mg$knots, mg$ord)))
}

# ---- constrained factor smooth interactions (bs = "sz"): a copy of a base smooth for each factor level, each
# with its own penalty, constrained so the level curves sum to zero over the levels (coefficient by
# coefficient), so they are deviations from a main-effect smooth of the same covariates
sl_sz_construct <- function(spec, data, knots) {
  isf <- vapply(spec$term, function(v) { x <- sl_get_var(v, data); is.factor(x) || is.character(x) }, NA)
  if (sum(isf) < 1) stop("sz smooths need a factor variable")
  fterm <- spec$term[isf]
  fv <- interaction(lapply(fterm, function(v) factor(sl_get_var(v, data))), drop = TRUE, lex.order = TRUE); flev <- levels(fv)
  bbs <- if (is.character(spec$xt)) spec$xt[1] else if (is.list(spec$xt) && !is.null(spec$xt$bs)) spec$xt$bs else "tp"
  bspec <- spec; bspec$term <- spec$term[!isf]; bspec$dim <- length(bspec$term); bspec$bs <- bbs; bspec$by <- "NA"
  bspec$xt <- if (is.list(spec$xt)) spec$xt else NULL
  base <- sl_basis(bspec, data, knots); kb <- ncol(base$X); L <- length(flev)
  X <- matrix(0, nrow(base$X), kb * L); S <- list()
  for (l in seq_len(L)) {
    ii <- which(fv == flev[l]); cols <- (l - 1) * kb + seq_len(kb); X[ii, cols] <- base$X[ii, ]
    for (Sb in base$S) { P <- matrix(0, kb * L, kb * L); P[cols, cols] <- Sb; S[[length(S) + 1]] <- P }
  }
  C <- matrix(0, kb, kb * L); for (l in seq_len(L)) C[cbind(seq_len(kb), (l - 1) * kb + seq_len(kb))] <- 1
  sl_raw(spec, X, S, rep(as.integer(base$rank), L), as.integer(base$null.space.dim * L - kb), "sz.interaction", base = base, fterm = fterm, flev = flev, C = C)
}
sl_sz_X <- function(sm, data) {
  fv <- interaction(lapply(sm$fterm, function(v) factor(as.character(sl_get_var(v, data)))), drop = FALSE, lex.order = TRUE)
  fv <- factor(as.character(fv), levels = sm$flev)
  Xb <- sl_basis_X(sm$base, data); kb <- ncol(Xb)
  X <- matrix(0, nrow(Xb), kb * length(sm$flev))
  for (l in seq_along(sm$flev)) { ii <- which(fv == sm$flev[l]); X[ii, (l - 1) * kb + seq_len(kb)] <- Xb[ii, ] }
  X
}

# ---- splines on the sphere (bs = "sos"): s(lat, lon) in degrees. m = 0 (default): the second-order spline on the
# sphere (Wendelberger 1981); m = 1..4: Wahba's (1981) pseudo-splines of penalty order (m + 2) / 2; m = -1, -2:
# Duchon splines (m = 2 or 1, s = 1/2) of the sphere embedded in three dimensions. The null space is the constant
# functions; low rank as for thin plates (Wood 2003). Points are handled as unit vectors.
sl_sphere_xyz <- function(la, lo) { la <- la * pi / 180; lo <- lo * pi / 180; cbind(cos(la) * cos(lo), cos(la) * sin(lo), sin(la)) }
sl_sos_construct <- function(spec, data, knots) {
  if (spec$dim != 2) stop("sos smooths take exactly two covariates: latitude and longitude, in degrees")
  ll <- sl_num(spec$term, data); P <- sl_sphere_xyz(ll[, 1], ll[, 2])
  m <- spec$p.order[1]; if (is.na(m)) m <- 0
  if (!(m %in% c(-2, -1, 0, 1, 2, 3, 4))) stop("sos: m must be -2, -1, 0, 1, 2, 3 or 4")
  # kernels as Wahba's, with her factors 1 / (4 pi) (m = 0) and 1 / (2 pi) (m > 0); Duchon m = -1: r^2 log r with
  # the linear functions of the embedding in the null space; m = -2: r with constants only
  kk <- if (m >= 0) list(type = 3L, sub = as.integer(m), c = if (m == 0) 1 / (4 * pi) else 1 / (2 * pi), p = 0) else if (m == -1) list(type = 1L, sub = 0L, c = 1 / (8 * pi), p = 2) else list(type = 0L, sub = 0L, c = 1, p = 1)
  pw <- if (m == -1) sl_tp_powers(2, 3) else matrix(0L, 1, 3); M <- nrow(pw)
  xt <- spec$xt; maxk <- if (is.list(xt) && !is.null(xt$max.knots)) xt$max.knots else 2000; seed <- if (is.list(xt) && !is.null(xt$seed)) xt$seed else 1
  if (!is.null(knots) && all(spec$term %in% names(knots))) { kl <- sl_num(spec$term, knots); kn <- sl_sphere_xyz(kl[, 1], kl[, 2]) }
  else { u <- unique(ll); u <- u[do.call(order, as.data.frame(u)), , drop = FALSE]
    if (nrow(u) > maxk) u <- u[sl_with_seed(seed, sample(seq_len(nrow(u)), maxk)), , drop = FALSE]
    kn <- sl_sphere_xyz(u[, 1], u[, 2]) }
  k <- sl_k(spec, 50L); if (k > nrow(kn)) stop("A term has fewer unique covariate combinations than specified maximum degrees of freedom")
  E <- sl_kernel_cpp(kn, kn, kk$type, kk$sub, kk$c, kk$p, sl_threads())
  es <- sl_top_eigen(E, k); Uk <- es$vectors; Dk <- es$values
  Tk <- sl_tp_T(kn, pw); Z <- qr.Q(qr(crossprod(Uk, Tk)), complete = TRUE)[, -seq_len(M), drop = FALSE]
  Pn <- crossprod(Z, Dk * Z); Pn <- (Pn + t(Pn)) / 2
  if (sum(eigen(Pn, symmetric = TRUE, only.values = TRUE)$values) < 0) Pn <- -Pn
  UZ <- rbind(cbind(Uk %*% Z, matrix(0, nrow(kn), M)), cbind(matrix(0, M, k - M), diag(M)))
  S <- matrix(0, k, k); S[seq_len(k - M), seq_len(k - M)] <- Pn
  out <- sl_raw(spec, matrix(0, 0, k), list(S), k - M, as.integer(M), "sos.smooth", UZ = UZ, Xu = kn, kern = kk, pw = pw)
  out$p.order <- m
  out$X <- sl_sos_X(out, data)
  out
}
sl_sos_X <- function(sm, data) {
  ll <- sl_num(sm$term, data); P <- sl_sphere_xyz(ll[, 1], ll[, 2]); nk <- nrow(sm$Xu)
  sl_radial_design(P, sm$Xu, sm$UZ[seq_len(nk), , drop = FALSE], sm$UZ[-seq_len(nk), , drop = FALSE], sm$pw, sm$kern)
}
