# ---------------------------------------------------------------------------------------------
# Checks for smooth terms: basis dimension (k-index; Pya and Wood 2016, as mgcv's k.check) and
# concurvity (as mgcv's concurvity).
# ---------------------------------------------------------------------------------------------

#' Basis-dimension check for smooth terms
#'
#' For each smooth: k' (its number of coefficients), its edf, the k-index and a permutation p-value.
#' The k-index compares the mean squared difference of residuals between neighbouring covariate values
#' with that of all residuals; values well below 1 with small p-values suggest pattern left in the
#' residuals along that covariate, and that k may be too low (Pya and Wood 2016). Neighbours are the
#' ordered values for one-variable smooths and the three nearest points (axes scaled by the smooth's
#' mean absolute gradient for tensor products) otherwise. As in mgcv, the p-value is random.
#' @param fit a model fitted by reg() with smooth terms
#' @param subsample rows used when there are more (a random subsample)
#' @param nsim permutations for the p-value
#' @param seed optional seed (the session's RNG state is restored afterwards)
#' @return a matrix with columns k', edf, k-index, p-value
#' @export
reg_kcheck <- function(fit, subsample = 5000, nsim = 400, seed = NULL) {
  si <- smooth_index(fit); if (!length(si)) stop("the model has no smooth terms")
  if (!is.null(seed)) {
    has <- exists(".Random.seed", envir = globalenv(), inherits = FALSE); if (has) old <- get(".Random.seed", envir = globalenv())
    on.exit(if (has) assign(".Random.seed", old, envir = globalenv()) else rm(".Random.seed", envir = globalenv()))
    set.seed(seed)
  }
  rsd <- unname(resid_core(fit, if (fit$family$code == 0) "response" else "deviance"))
  d <- fit$frame$data; n <- length(rsd)
  ind <- if (n > subsample) sample(seq_len(n), subsample) else seq_len(n)
  rsd <- rsd[ind]; dd <- d[ind, , drop = FALSE]; nr <- length(rsd)
  edf <- smooth_edf(fit)$edf; bsc <- beta_smooth_cov(fit)
  out <- t(vapply(names(si), function(lab) {
    s1 <- smooth_obj(fit, si[[lab]]$terms[1]); sm <- s1$sm; vars <- sm$term
    kc <- length(smooth_coef_map(fit, lab)$nm)
    ok <- all(vars %in% names(dd)) && all(vapply(vars, function(v) is.numeric(dd[[v]]), NA)) && !inherits(sm, c("random.effect", "fs.interaction"))
    if (!ok) return(c(kc, edf[[lab]], NA, NA))
    X <- as.matrix(dd[, vars, drop = FALSE])
    if (length(vars) == 1) {
      o <- order(X[, 1]); vobs <- mean(diff(rsd[o])^2) / 2
      ve <- vapply(seq_len(nsim), function(i) mean(diff(rsd[sample.int(nr)])^2) / 2, 0)
    } else {
      if (!is.null(sm$margin)) {                     # tensor product: scale each axis by the mean absolute gradient
        nd <- dd; f0 <- drop(smooth_design(fit, lab, nd) %*% bsc$est[smooth_coef_map(fit, lab)$nm])
        gr <- vapply(seq_along(vars), function(j) { dx <- diff(range(X[, j])) / 1000; ndp <- nd; ndp[[vars[j]]] <- ndp[[vars[j]]] + dx
          mean(abs(drop(smooth_design(fit, lab, ndp) %*% bsc$est[smooth_coef_map(fit, lab)$nm]) - f0)) / dx }, 0)
        for (j in seq_along(vars)) { X[, j] <- X[, j] - min(X[, j]); X[, j] <- gr[j] * X[, j] / max(X[, j]) }
      }
      ni <- knn_brute(X, 3)
      edev <- function(r) mean(c(r - r[ni[, 1]], r - r[ni[, 2]], r - r[ni[, 3]])^2) / 2
      vobs <- edev(rsd); ve <- vapply(seq_len(nsim), function(i) edev(rsd[sample.int(nr)]), 0)
    }
    c(kc, edf[[lab]], vobs / mean(rsd^2), mean(ve < vobs))
  }, numeric(4)))
  colnames(out) <- c("k'", "edf", "k-index", "p-value")
  out
}

#' Concurvity of smooth terms
#'
#' How far each smooth can be approximated by the rest of the model (Wood 2017, section 5.6.3; mgcv's
#' concurvity): "worst" is the largest squared cosine between the smooth's space and the space of the
#' other terms, "observed" the share of the fitted smooth that the other terms reproduce, "estimate" a
#' basis-weighted average in between. Values near 1 signal a problem.
#' @param fit a model fitted by reg() with smooth terms
#' @param full TRUE: each smooth against all other terms ("para" is the parametric part); FALSE: a
#'   matrix for each pair (list of three matrices: worst, observed, estimate)
#' @export
reg_concurvity <- function(fit, full = TRUE) {
  si <- smooth_index(fit); if (!length(si)) stop("the model has no smooth terms")
  bsc <- beta_smooth_cov(fit)
  nsc <- unlist(lapply(si, `[[`, "fixnames"))
  para <- fit$X[, setdiff(colnames(fit$X), nsc), drop = FALSE]
  blocks <- list(); coefs <- list()
  if (ncol(para)) { blocks$para <- para; coefs$para <- fit$beta[colnames(para)] }
  for (lab in names(si)) {
    cm <- smooth_coef_map(fit, lab); s1 <- cm$s1; kt <- cm$ktot
    Mt <- (if (is.null(s1$trans.U)) diag(kt) else s1$trans.U) %*% diag(if (is.null(s1$trans.D)) rep(1, kt) else s1$trans.D, kt)
    if (length(si[[lab]]$fixnames) == s1$nfix && nrow(s1$sm$X) == nrow(fit$X)) {   # mgcv's basis
      blocks[[lab]] <- s1$sm$X; coefs[[lab]] <- drop(Mt %*% cm$P %*% bsc$est[cm$nm])
    } else { blocks[[lab]] <- smooth_design_fit(fit, lab); coefs[[lab]] <- bsc$est[cm$nm] }
  }
  X <- do.call(cbind, blocks); X <- qr.R(qr(X, tol = 0, LAPACK = FALSE))
  idx <- split(seq_len(ncol(X)), rep(seq_along(blocks), vapply(blocks, ncol, 0L))); names(idx) <- names(blocks)
  meas <- function(Xi, Xj, beta) {
    r <- ncol(Xi)
    R <- qr.R(qr(cbind(Xi, Xj), LAPACK = FALSE, tol = 0))[, -(1:r), drop = FALSE]
    Rt <- qr.R(qr(R, tol = 0))
    c(worst = svd(forwardsolve(t(Rt), t(R[1:r, , drop = FALSE])))$d[1]^2,
      observed = sum((R[1:r, , drop = FALSE] %*% beta)^2) / sum((Rt %*% beta)^2),
      estimate = sum(R[1:r, ]^2) / sum(R^2))
  }
  if (full) {
    out <- vapply(names(blocks), function(b) meas(X[, -idx[[b]], drop = FALSE], X[, idx[[b]], drop = FALSE], coefs[[b]]), numeric(3))
    return(out)
  }
  m <- length(blocks); res <- lapply(1:3, function(i) { M <- matrix(1, m, m, dimnames = list(names(blocks), names(blocks))); M })
  for (i in seq_len(m)) for (j in seq_len(m)) if (i != j) {
    v <- meas(X[, idx[[i]], drop = FALSE], X[, idx[[j]], drop = FALSE], coefs[[j]])
    for (a in 1:3) res[[a]][i, j] <- v[a]
  }
  names(res) <- c("worst", "observed", "estimate")
  res
}
