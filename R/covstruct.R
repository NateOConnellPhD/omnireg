# ---------------------------------------------------------------------------------------------
# Covariance structures for random-effects terms. Each structure maps its parameters psi to the
# lower Cholesky factor T of the (relative) covariance; the engine works with theta = vech(T).
#   us       unstructured (lme4 theta)              homdiag  one SD, independent
#   diag     heterogeneous SDs, independent          cs       heterogeneous SDs, common correlation
#   homcs    one SD, common correlation              ar1      one SD, AR(1) correlation
#   hetar1   heterogeneous SDs, AR(1)                toep     heterogeneous SDs, Toeplitz (partial autocorrelations)
#   homtoep  one SD, Toeplitz                        propto   SD times a known matrix: propto(0 + x | g, K)
#   custom   reg_cov(fun, start, lower, upper): fun(psi) returns the k x k covariance
#   exp, gau, mat, ou   spatial / continuous-time: SD times a correlation that decays with the distance
#            between the positions of a numFactor() (exponential, Gaussian, Matern with estimated
#            smoothness; ou is the exponential in one dimension)
#   rr       reduced rank: Sigma = Lambda Lambda' with Lambda k x d, rr(0 + trait | id, d = 2)
# ---------------------------------------------------------------------------------------------

#' Custom random-effects covariance structure
#'
#' @param fun function of a parameter vector returning the k x k covariance matrix of the term
#'   (relative to the residual variance in linear mixed models)
#' @param start,lower,upper starting values and bounds for the parameters
#' @param names optional parameter names
#' @export
reg_cov <- function(fun, start, lower = rep(-Inf, length(start)), upper = rep(Inf, length(start)), names = NULL) {
  structure(list(fun = fun, start = start, lower = lower, upper = upper, names = names), class = "reg_cov")
}

#' Numeric factor of positions for spatial and continuous-time covariance structures
#'
#' Codes one or more coordinate vectors as a factor whose levels hold the coordinates, "(x,y)", for
#' use in `exp()`, `gau()`, `mat()` and `ou()` random-effects terms, e.g.
#' `reg(y ~ x + exp(0 + pos | g), d)` with `d$pos <- numFactor(d$lon, d$lat)`.
#' @param x,... coordinate vectors of equal length
#' @export
numFactor <- function(x, ...) {
  m <- cbind(x, ...); if (anyNA(m)) stop("numFactor: coordinates must not be missing")
  lab <- apply(m, 1, function(r) paste0("(", paste(as.character(signif(r, 15)), collapse = ","), ")"))
  u <- unique(m); o <- do.call(order, as.data.frame(u))
  ulab <- apply(u[o, , drop = FALSE], 1, function(r) paste0("(", paste(as.character(signif(r, 15)), collapse = ","), ")"))
  factor(lab, levels = ulab)
}
parse_coords <- function(lv) {
  s <- gsub("[()]", "", lv); v <- strsplit(s, ",", fixed = TRUE)
  out <- suppressWarnings(do.call(rbind, lapply(v, as.numeric)))
  if (anyNA(out)) stop("spatial covariance structures need a numFactor() of positions: levels like \"(1.5,2)\"")
  out
}
# Matern correlation with smoothness nu at scaled distance r (as TMB's matern(): r = d / range)
matern_cor <- function(r, nu) { out <- r; z <- r > 0; out[!z] <- 1
  out[z] <- (2^(1 - nu) / gamma(nu)) * r[z]^nu * besselK(r[z], nu); out }

pacf2acf <- function(phi) {                 # Durbin-Levinson: partial autocorrelations -> autocorrelations
  m <- length(phi); if (!m) return(numeric(0))
  # r_k = sum_{j<k} a_{k-1,j} r_{k-j} + phi_k v_{k-1},  v_{k-1} = prod_{j<k} (1 - phi_j^2)
  r <- numeric(m); a <- numeric(0); v <- 1
  for (k in seq_len(m)) {
    rk <- if (k > 1) sum(a * r[(k - 1):1]) + phi[k] * v else phi[1]
    r[k] <- rk
    a <- if (k > 1) c(a - phi[k] * rev(a), phi[k]) else phi[1]
    v <- v * (1 - phi[k]^2)
  }
  r
}

cov_struct <- function(type, k, cn, args = list(), custom = NULL, env = parent.frame(), lhs_info = NULL) {
  if (!is.null(custom)) type <- "custom"
  if (k == 1 && type %in% c("cs", "hetar1", "toep", "diag", "us")) type <- if (type == "us") "us" else "diag"
  if (type == "fixed") k <- k
  if (k == 1 && type %in% c("homcs", "ar1", "homtoep")) type <- "homdiag"
  sdn <- paste0("sd_", cn)
  eps <- 1e-6
  corR <- function(type, rho) {
    if (k == 1) return(matrix(1, 1, 1))
    switch(type,
      cs = , homcs = { R <- matrix(rho, k, k); diag(R) <- 1; R },
      ar1 = , hetar1 = rho^abs(outer(seq_len(k), seq_len(k), "-")),
      toep = , homtoep = { r <- c(1, pacf2acf(rho)); matrix(r[abs(outer(seq_len(k), seq_len(k), "-")) + 1], k, k) },
      diag(k))
  }
  vech <- function(M) M[lower.tri(M, diag = TRUE)]
  out <- switch(type,
    us = list(npar = k * (k + 1) / 2, start = vech(diag(k)),
              lower = vech({ m <- matrix(-Inf, k, k); diag(m) <- 0; m }), upper = rep(Inf, k * (k + 1) / 2),
              names = { nm <- outer(cn, cn, paste, sep = "."); paste0("theta_", vech(nm)) },
              Tfun = function(p) { T <- matrix(0, k, k); T[lower.tri(T, diag = TRUE)] <- p; T }),
    diag = list(npar = k, start = rep(1, k), lower = rep(0, k), upper = rep(Inf, k), names = sdn,
                Tfun = function(p) diag(p, k)),
    homdiag = list(npar = 1, start = 1, lower = 0, upper = Inf, names = "sd",
                   Tfun = function(p) diag(p, k)),
    cs = list(npar = k + 1, start = c(rep(1, k), 0.1), lower = c(rep(0, k), -1 / (k - 1) + eps), upper = c(rep(Inf, k), 1 - eps),
              names = c(sdn, "rho"), Tfun = function(p) p[seq_len(k)] * t(chol(corR("cs", p[k + 1])))),
    homcs = list(npar = 2, start = c(1, 0.1), lower = c(0, -1 / (k - 1) + eps), upper = c(Inf, 1 - eps), names = c("sd", "rho"),
                 Tfun = function(p) p[1] * t(chol(corR("cs", p[2])))),
    ar1 = list(npar = 2, start = c(1, 0.1), lower = c(0, -1 + eps), upper = c(Inf, 1 - eps), names = c("sd", "rho"),
               Tfun = function(p) p[1] * t(chol(corR("ar1", p[2])))),
    hetar1 = list(npar = k + 1, start = c(rep(1, k), 0.1), lower = c(rep(0, k), -1 + eps), upper = c(rep(Inf, k), 1 - eps),
                  names = c(sdn, "rho"), Tfun = function(p) p[seq_len(k)] * t(chol(corR("ar1", p[k + 1])))),
    toep = list(npar = 2 * k - 1, start = c(rep(1, k), rep(0.1, k - 1)), lower = c(rep(0, k), rep(-1 + eps, k - 1)),
                upper = c(rep(Inf, k), rep(1 - eps, k - 1)), names = c(sdn, paste0("pacf", seq_len(k - 1))),
                Tfun = function(p) p[seq_len(k)] * t(chol(corR("toep", p[-seq_len(k)])))),
    homtoep = list(npar = k, start = c(1, rep(0.1, k - 1)), lower = c(0, rep(-1 + eps, k - 1)), upper = c(Inf, rep(1 - eps, k - 1)),
                   names = c("sd", paste0("pacf", seq_len(k - 1))), Tfun = function(p) p[1] * t(chol(corR("toep", p[-1])))),
    propto = {
      if (!length(args)) stop("propto() needs a known matrix: propto(0 + x | g, K)")
      K <- eval(args[[1]], env)
      if (!is.matrix(K) || nrow(K) != k || ncol(K) != k) stop("propto(): the known matrix must be ", k, " x ", k)
      LK <- t(chol(K))
      list(npar = 1, start = 1, lower = 0, upper = Inf, names = "scale", Tfun = function(p) p[1] * LK)
    },
    exp = , gau = , mat = , ou = {
      lv <- if (!is.null(lhs_info) && length(lhs_info$xlevels) == 1) lhs_info$xlevels[[1]] else NULL
      if (is.null(lv) || length(lv) != k) stop(type, "(): the term needs one numFactor() of positions and no intercept, e.g. ", type, "(0 + pos | g)")
      C <- parse_coords(lv)
      if (type == "ou" && ncol(C) != 1) stop("ou(): positions must be one-dimensional (times)")
      Dm <- as.matrix(stats::dist(C)); dpos <- Dm[upper.tri(Dm)]
      r0 <- if (length(dpos)) stats::median(dpos) else 1
      # range (and Matern smoothness) on the log scale: the likelihood can have separate modes at short and long ranges
      cor_fun <- switch(type, exp = , ou = function(p) exp(-Dm / exp(p[2])), gau = function(p) exp(-(Dm / exp(p[2]))^2),
                        mat = function(p) matern_cor(Dm / exp(p[2]), exp(p[3])))
      cholR <- function(R) tryCatch(t(chol(R)), error = function(e) t(chol(R + diag(1e-8, k))))
      np <- if (type == "mat") 3 else 2
      list(npar = np, start = c(1, log(r0), if (type == "mat") 0), lower = c(0, -Inf, if (type == "mat") log(0.05))[seq_len(np)],
           upper = c(Inf, Inf, if (type == "mat") log(20))[seq_len(np)],
           names = c("sd", "log_range", if (type == "mat") "log_smoothness"), coords = C, spatial = TRUE,
           Tfun = function(p) p[1] * cholR(cor_fun(p)))
    },
    penalty = {                     # smooth with several penalties: precision sum_j exp(-2 p_j) P_j (p_j = log SD per penalty)
      P <- args$P; m <- length(P); kq <- nrow(P[[1]]); rv <- kq:1
      if (all(vapply(P, function(Pj) max(abs(Pj - diag(diag(Pj), kq))) == 0, NA))) {
        # diagonal penalties (two-penalty smooths are diagonalized together when the term is built): the
        # precision is diag(d), d = sum_j exp(-2 p_j) diag(P_j), exact however far apart the parameters are
        w <- vapply(P, diag, numeric(kq)); if (!is.matrix(w)) w <- matrix(w, nrow = kq)
        dd <- function(p) drop(w %*% exp(-2 * p))
        list(npar = m, start = rep(0, m), lower = rep(-12, m), upper = rep(12, m), names = paste0("log_sd", seq_len(m)),
          Tfun = function(p) diag(1 / sqrt(dd(p)), kq),
          Dfun = function(p) { d <- dd(p); lapply(seq_len(m), function(l) diag(exp(-2 * p[l]) * w[, l] / d^1.5, kq)) })
      } else
      # lower-triangular T with T T' = Q^{-1}, from the Cholesky factor of Q in reversed order (no explicit inverse:
      # Q can be very ill-conditioned when one penalty is much heavier than another)
      list(npar = m, start = rep(0, m), lower = rep(-12, m), upper = rep(12, m), names = paste0("log_sd", seq_len(m)),
           Tfun = function(p) { Q <- Reduce(`+`, Map(function(Pj, pj) exp(-2 * pj) * Pj, P, p))[rv, rv, drop = FALSE]
             cq <- tryCatch(chol(Q), error = function(e) chol(Q + diag(1e-12 * max(diag(Q)), kq)))   # Q~ = R'R, R upper
             backsolve(cq, diag(kq))[rv, rv, drop = FALSE] },
           # analytic d T / d p_l: dQ~ = -2 exp(-2 p_l) P~_l, dR = Phi(R^-T dQ~ R^-1) R (Phi: upper triangle, halved
           # diagonal), d R^-1 = -R^-1 dR R^-1, then reversed back (finite differences fail when Q is ill-conditioned)
           Dfun = function(p) { Q <- Reduce(`+`, Map(function(Pj, pj) exp(-2 * pj) * Pj, P, p))[rv, rv, drop = FALSE]
             cq <- tryCatch(chol(Q), error = function(e) chol(Q + diag(1e-12 * max(diag(Q)), kq))); Ri <- backsolve(cq, diag(kq))
             lapply(seq_len(m), function(l) { dQ <- -2 * exp(-2 * p[l]) * P[[l]][rv, rv, drop = FALSE]
               A <- crossprod(Ri, dQ %*% Ri); Ph <- A; Ph[lower.tri(Ph)] <- 0; diag(Ph) <- diag(A) / 2
               dRi <- -Ri %*% (Ph %*% cq) %*% Ri; dRi[rv, rv, drop = FALSE] }) })
    },
    fixed = list(npar = 0, start = numeric(0), lower = numeric(0), upper = numeric(0), names = character(0),
                 Tfun = function(p) diag(k)),
    rr = {
      d <- if (!is.null(args$d)) as.integer(eval(args$d, env)) else 2L
      if (d < 1 || d > k) stop("rr(): d must be between 1 and the number of columns of the term (", k, ")")
      idx <- which(row(diag(k))[, seq_len(d), drop = FALSE] >= col(diag(k))[, seq_len(d), drop = FALSE])   # lower-trapezoidal entries
      rc <- arrayInd(idx, c(k, d))
      list(npar = length(idx), start = ifelse(rc[, 1] == rc[, 2], 1, 0.1), lower = ifelse(rc[, 1] == rc[, 2], 0, -Inf),
           upper = rep(Inf, length(idx)), names = paste0("lambda_", cn[rc[, 1]], ".", rc[, 2]), rank = d,
           Tfun = function(p) { T <- matrix(0, k, k); T[cbind(rc[, 1], rc[, 2])] <- p; T })
    },
    custom = {
      ff <- custom$fun
      list(npar = length(custom$start), start = custom$start, lower = custom$lower, upper = custom$upper,
           names = if (is.null(custom$names)) paste0("par", seq_along(custom$start)) else custom$names,
           Tfun = function(p) { S <- ff(p); S <- (S + t(S)) / 2
             L <- tryCatch(t(chol(S)), error = function(e) { ev <- eigen(S, symmetric = TRUE); t(chol(S + diag(1e-10 * max(1, max(abs(ev$values))) - min(0, min(ev$values)), k))) })
             L })
    },
    stop("unknown covariance structure: ", type))
  out$type <- type; out$k <- k
  ltri <- which(lower.tri(diag(k), diag = TRUE))          # vech index, computed once
  out$theta <- function(p) out$Tfun(p)[ltri]
  if (!is.null(out$Dfun)) out$jacfun <- function(p) vapply(out$Dfun(p), function(D) D[ltri], numeric(length(ltri)))
  out$cov <- function(p) tcrossprod(out$Tfun(p))
  out
}

# the parameter map of a whole model: psi (all terms) -> theta (engine), with Jacobian
make_map <- function(structs) {
  np <- vapply(structs, `[[`, 0, "npar"); nt <- vapply(structs, function(s) s$k * (s$k + 1) / 2, 0)
  poff <- c(0, cumsum(np)); toff <- c(0, cumsum(nt))
  identity <- all(vapply(structs, function(s) s$type == "us", NA))
  # theta(psi) and its Jacobian, each remembered for the last psi (the objective and its gradient ask at the same point)
  memo_t <- new.env(parent = emptyenv()); memo_j <- new.env(parent = emptyenv())
  theta_raw <- function(psi) unlist(lapply(seq_along(structs), function(i) structs[[i]]$theta(psi[poff[i] + seq_len(np[i])])))
  theta <- function(psi) {
    if (!is.null(memo_t$psi) && identical(memo_t$psi, psi)) return(memo_t$val)
    v <- theta_raw(psi); memo_t$psi <- psi; memo_t$val <- v; v
  }
  jac <- function(psi) {
    if (!is.null(memo_j$psi) && identical(memo_j$psi, psi)) return(memo_j$val)
    J <- jac_raw(psi); memo_j$psi <- psi; memo_j$val <- J; J
  }
  jac_raw <- function(psi) {
    J <- matrix(0, sum(nt), sum(np))
    for (i in seq_along(structs)) {
      ri <- toff[i] + seq_len(nt[i]); ci <- poff[i] + seq_len(np[i])
      if (structs[[i]]$type == "us") { J[ri, ci] <- diag(nt[i]); next }
      p <- psi[ci]
      if (!is.null(structs[[i]]$jacfun)) { J[ri, ci] <- structs[[i]]$jacfun(p); next }
      if (isTRUE(structs[[i]]$spatial) && p[1] > 1e-8) {   # the SD scales the factor: d theta / d sd = theta / sd
        th <- structs[[i]]$theta(p); J[ri, ci[1]] <- th / p[1]
        for (j in 2:np[i]) { h <- 1e-6 * max(1, abs(p[j])); a <- b <- p; a[j] <- p[j] + h; b[j] <- p[j] - h
          J[ri, ci[j]] <- (structs[[i]]$theta(a) - structs[[i]]$theta(b)) / (2 * h) }
        next
      }
      for (j in seq_len(np[i])) {
        h <- 1e-6 * max(1, abs(p[j])); a <- b <- p
        lo <- structs[[i]]$lower[j]; up <- structs[[i]]$upper[j]
        a[j] <- min(p[j] + h, up); b[j] <- max(p[j] - h, lo)
        J[ri, ci[j]] <- (structs[[i]]$theta(a) - structs[[i]]$theta(b)) / (a[j] - b[j])
      }
    }
    J
  }
  # second-order term of the map in the Hessian of a function of theta: S_jl = sum_i g_i d2 theta_i / d psi_j d psi_l
  # (zero for the linear structures), by central differences of the structure's analytic Jacobian, or second
  # differences of g' theta without one
  linear <- vapply(structs, function(s) s$type %in% c("us", "diag", "homdiag", "propto", "fixed"), NA)
  hess2 <- function(psi, gth) {
    S <- matrix(0, sum(np), sum(np))
    for (i in which(!linear & np > 0)) {
      ri <- toff[i] + seq_len(nt[i]); ci <- poff[i] + seq_len(np[i]); p <- psi[ci]; gi <- gth[ri]; st <- structs[[i]]
      lo <- st$lower; up <- st$upper; m <- np[i]
      hs <- vapply(seq_len(m), function(l) 1e-5 * max(1, abs(p[l])), 0)
      shift <- function(q, l, h) { q[l] <- min(max(q[l] + h, lo[l]), up[l]); q }
      if (!is.null(st$jacfun)) {
        for (l in seq_len(m)) { a <- shift(p, l, hs[l]); b <- shift(p, l, -hs[l])
          S[ci, ci[l]] <- drop(crossprod(st$jacfun(a) - st$jacfun(b), gi)) / (a[l] - b[l]) }
      } else {
        f <- function(q) sum(gi * st$theta(q)); hs <- hs * 10
        for (j in seq_len(m)) for (l in j:m) {
          a1 <- shift(shift(p, j, hs[j]), l, hs[l]); a2 <- shift(shift(p, j, hs[j]), l, -hs[l])
          a3 <- shift(shift(p, j, -hs[j]), l, hs[l]); a4 <- shift(shift(p, j, -hs[j]), l, -hs[l])
          v <- (f(a1) - f(a2) - f(a3) + f(a4)) / ((a1[j] - a3[j]) * (a1[l] - a2[l]))
          if (j == l) { a <- shift(p, j, hs[j]); b <- shift(p, j, -hs[j]); v <- (f(a) - 2 * f(p) + f(b)) / (((a[j] - b[j]) / 2)^2) }
          S[ci[j], ci[l]] <- S[ci[l], ci[j]] <- v }
      }
    }
    (S + t(S)) / 2
  }
  list(identity = identity, theta = theta, jac = jac, hess2 = hess2, linear = all(linear), npsi = sum(np), ntheta = sum(nt), poff = poff, toff = toff,
       start = unlist(lapply(structs, `[[`, "start")), lower = unlist(lapply(structs, `[[`, "lower")),
       upper = unlist(lapply(structs, `[[`, "upper")),
       sdpar = unlist(lapply(structs, function(s) s$lower == 0 & is.finite(s$lower))),
       logsd = unlist(lapply(structs, function(s) rep(identical(s$type, "penalty"), length(s$start)))),
       pcenter = unlist(lapply(structs, function(s) if (is.null(s$center)) rep(0, length(s$start)) else s$center)),
       names = unlist(lapply(seq_along(structs), function(i) structs[[i]]$names)))
}
