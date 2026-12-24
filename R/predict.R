# ---------------------------------------------------------------------------------------------
# Designs for new data, predict(), residuals(), simulate()
# ---------------------------------------------------------------------------------------------

# fixed-effects design (same columns as the fit) and offset for new data
fixed_design <- function(fit, nd) {
  tt <- stats::delete.response(fit$frame$terms)
  mfn <- stats::model.frame(tt, nd, xlev = fit$frame$xlevels, na.action = stats::na.pass)
  X <- stats::model.matrix(tt, mfn, contrasts.arg = fit$frame$contrasts)
  off <- stats::model.offset(mfn); off <- if (is.null(off)) rep(0, nrow(X)) else as.numeric(off)
  sp <- smooth_parts(fit, nd)
  if (!is.null(sp$fixed)) X <- cbind(X, sp$fixed)
  miss <- setdiff(colnames(fit$X), colnames(X))
  if (length(miss)) stop("new data do not produce the model columns: ", paste(miss, collapse = ", "))
  list(X = X[, colnames(fit$X), drop = FALSE], offset = off, smooth_rand = sp$rand)
}

# a smooth's basis for new data in the fitted parameterization (X U D; t2 smooths may have no rotation U)
smooth_rep_design <- function(s, nd) {
  Xo <- sl_PredictMat(s$sm, nd); k <- ncol(Xo)
  if (!is.null(s$trans.U)) Xo <- Xo %*% s$trans.U
  if (!is.null(s$trans.D)) Xo <- Xo * rep(s$trans.D, each = nrow(Xo))
  Xo
}

# smooth bases for new data: unpenalized columns and, per random-effects term index, the penalized columns
smooth_parts <- function(fit, nd) {
  if (!length(fit$smooths)) return(list(fixed = NULL, rand = list()))
  fixed <- list(); rand <- list()
  re_idx <- which(vapply(fit$re, function(r) identical(r$kind, "smooth"), NA))
  for (j in seq_along(fit$smooths)) {
    s <- fit$smooths[[j]]
    Xt <- smooth_rep_design(s, nd)
    if (isTRUE(s$first) && s$nfix) { xf <- Xt[, -s$rind, drop = FALSE]; colnames(xf) <- s$fixnames; fixed[[length(fixed) + 1]] <- xf }
    if (!is.null(s$Xr)) {
      i <- re_idx[vapply(re_idx, function(k) fit$re[[k]]$smooth == j, NA)]
      xr <- Xt[, s$rcols, drop = FALSE]; if (!is.null(s$post)) xr <- xr %*% s$post
      colnames(xr) <- colnames(fit$re_Xt[[i]]); rand[[as.character(i)]] <- xr
    }
  }
  list(fixed = if (length(fixed)) do.call(cbind, fixed) else NULL, rand = rand)
}

# random-effects codes (1-based, NA for new levels) and model matrices for new data
re_design <- function(fit, nd, which = NULL) {
  out <- list()
  for (i in seq_along(fit$re)) {
    r <- fit$re[[i]]
    if (!(r$kind %in% c("term", "zi", "disp")) || (if (is.null(which)) r$kind != "term" else !(i %in% which))) next
    lab <- group_labels(r$group_expr, nd)
    cd <- match(lab, r$levels)
    if (is.null(r$lhs_info)) xt <- matrix(1, nrow(nd), 1, dimnames = list(NULL, "(Intercept)"))
    else if (isTRUE(fit$structs[[i]]$spatial)) xt <- spatial_design(fit, i, nd)
    else {
      lt <- r$lhs_info$terms
      mfl <- stats::model.frame(lt, nd, xlev = r$lhs_info$xlevels, na.action = stats::na.pass)
      xt <- stats::model.matrix(lt, mfl, contrasts.arg = r$lhs_info$contrasts)
    }
    out[[as.character(i)]] <- list(codes = cd, Xt = xt)
  }
  out
}

# spatial / continuous-time terms: a row at a fitted position picks that position's random effect; a row at a new
# position gets the kriging weights R_no R_oo^{-1} over the fitted positions, so its random effect is the conditional
# mean (the mode of the joint posterior) given the fitted ones -- what glmmTMB gives for unobserved levels of the
# numFactor. attr "kriged" marks the new-position rows.
spatial_cor <- function(type, D, p) switch(type, exp = , ou = exp(-D / exp(p[2])), gau = exp(-(D / exp(p[2]))^2),
                                           mat = matern_cor(D / exp(p[2]), exp(p[3])))
spatial_design <- function(fit, i, nd) {
  r <- fit$re[[i]]; st <- fit$structs[[i]]; lev <- r$lhs_info$xlevels[[1]]; vn <- names(r$lhs_info$xlevels)[1]
  v <- eval(str2lang(vn), nd, fit$frame$env); labs <- as.character(v)
  j <- match(labs, lev)
  xt <- matrix(0, nrow(nd), length(lev), dimnames = list(NULL, colnames(fit$re_Xt[[i]])))
  ok <- which(!is.na(j)); xt[cbind(ok, j[ok])] <- 1
  new <- which(is.na(j) & !is.na(labs))
  if (length(new)) {
    un <- unique(labs[new]); Cn <- parse_coords(un); Co <- st$coords
    if (ncol(Cn) != ncol(Co)) stop("new positions must have ", ncol(Co), " coordinate(s)")
    p <- as.numeric(fit$psi[[i]])
    Dno <- sqrt(pmax(outer(rowSums(Cn^2), rowSums(Co^2), "+") - 2 * tcrossprod(Cn, Co), 0))
    Roo <- spatial_cor(st$type, as.matrix(stats::dist(Co)), p)
    ch <- tryCatch(chol(Roo), error = function(e) chol(Roo + diag(1e-8, nrow(Roo))))
    W <- t(backsolve(ch, forwardsolve(t(ch), t(spatial_cor(st$type, Dno, p)))))
    xt[new, ] <- W[match(labs[new], un), , drop = FALSE]
  }
  attr(xt, "kriged") <- seq_len(nrow(nd)) %in% new
  xt
}

re_terms_selected <- function(fit, re.form) {
  if (is.null(re.form)) return(which(vapply(fit$re, function(r) r$kind == "term", NA)))
  if (identical(re.form, NA) || (inherits(re.form, "formula") && identical(re.form[[length(re.form)]], 0))) return(integer(0))
  if (inherits(re.form, "formula")) {
    bars <- find_bars(re.form); g <- vapply(bars, function(b) deparse(b[[3]]), "")
    return(which(vapply(fit$re, function(r) r$kind == "term" && r$group %in% g, NA)))
  }
  stop("re.form must be NULL, NA, ~0 or a formula of random-effects terms")
}

# relative Cholesky factor T of random-effects term i (b = T u within each level)
term_T <- function(fit, i) {
  k <- ncol(fit$re_Xt[[i]]); Tm <- matrix(0, k, k)
  Tm[lower.tri(Tm, diag = TRUE)] <- fit$theta[fit$map$toff[i] + seq_len(k * (k + 1) / 2)]; Tm
}
blockdiag <- function(ms) { n <- sum(vapply(ms, nrow, 0L)); out <- matrix(0, n, n); o <- 0
  for (m in ms) { r <- o + seq_len(nrow(m)); out[r, r] <- m; o <- o + nrow(m) }; out }

# weights of the mean model at the fit (the W_00 block of the multi-predictor information when the zero or
# dispersion model has random terms); NULL for Gaussian fits
mean_weights <- function(fit, ptr, part = "cond") {
  if (part == "cond" && fit$family$code == 0) return(NULL)
  if (part == "cond" && !isTRUE(fit$multi)) return(engine_glmm_parts(ptr, fit$epar)$w)
  Wm <- engine_multi_w(ptr, fit$epar); P <- round(sqrt(ncol(Wm))); d <- part_dim(fit, P)[[part]]
  invisible(engine_dev(ptr, fit$epar)); Wm[, 1 + d + d * P]
}
# predictor index of each model part in the multi-predictor engine (0 = mean)
part_dim <- function(fit, P) {
  dz <- if (!is.null(fit$zi)) 1L else NA_integer_; dd <- if (P > 1 + !is.na(dz)) as.integer(1 + !is.na(dz)) else NA_integer_
  list(cond = 0L, zi = dz, disp = dd)
}

# Fixed effects estimated outside the penalized system (all of them in profiled fits; under Laplace REML only
# those of zero/dispersion models with random terms): A = M^{-1} Lambda'Z'W F and their covariance
# V = s2 (F'WF - (Lambda'Z'WF)' A)^{-1}, conditional on the variance parameters. With random terms in the
# zero or dispersion model, W holds the cross-predictor blocks W_{p,q}. NULL when there are none.
outer_fixed <- function(fit, ptr) {
  Xm <- fit$eng$X; if (!is.null(fit$rs)) Xm <- rs_whiten(fit$rs, fit$rs_par, Xm)
  s2 <- if (fit$family$code == 0) fit$sigma^2 else 1
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); off <- c(0, cumsum(k * nl)); qq <- sum(k * nl)
  if (isTRUE(fit$multi)) {
    Wm <- engine_multi_w(ptr, fit$epar); P <- round(sqrt(ncol(Wm)))
    pdim <- part_dim(fit, P); dz <- pdim$zi; dd <- pdim$disp
    parts <- list(list(X = Xm, d = 0L, name = "cond"))
    if (!is.na(dz)) parts[[length(parts) + 1]] <- list(X = fit$eng$Xz, d = dz, name = "zi")
    if (!is.na(dd) && !is.null(fit$eng$Xd)) parts[[length(parts) + 1]] <- list(X = fit$eng$Xd, d = dd, name = "disp")
    tdim <- vapply(fit$re, function(r) switch(r$kind, zi = dz, disp = dd, 0L), 0L)
    wcol <- function(a, b) Wm[, 1 + a + b * P]
  } else {
    w <- if (fit$family$code == 0) rep(1, nrow(Xm)) else engine_glmm_parts(ptr, fit$epar)$w
    parts <- list(list(X = Xm, d = 0L, name = "cond")); tdim <- rep(0L, length(fit$re)); wcol <- function(a, b) w
  }
  nc <- vapply(parts, function(p) ncol(p$X), 0L)
  if (!sum(nc)) { invisible(engine_dev(ptr, fit$epar)); return(NULL) }
  co <- c(0, cumsum(nc)); H <- matrix(0, sum(nc), sum(nc)); ZX <- matrix(0, qq, sum(nc))
  for (a in seq_along(parts)) for (b in seq_along(parts)) if (nc[a] && nc[b])
    H[co[a] + seq_len(nc[a]), co[b] + seq_len(nc[b])] <- crossprod(parts[[a]]$X, parts[[b]]$X * wcol(parts[[a]]$d, parts[[b]]$d))
  for (b in seq_along(parts)) if (nc[b]) for (p in unique(tdim)) {
    Zp <- engine_Zt(ptr, parts[[b]]$X * wcol(p, parts[[b]]$d))
    for (i in which(tdim == p)) { r <- off[i] + seq_len(k[i] * nl[i]); ZX[r, co[b] + seq_len(nc[b])] <- Zp[r, ] } }
  invisible(engine_dev(ptr, fit$epar))
  LZX <- engine_lambda(ptr, ZX, TRUE); A <- engine_solveM(ptr, LZX)
  V <- s2 * solve(H - crossprod(LZX, A))
  cols <- stats::setNames(lapply(seq_along(parts), function(a) co[a] + seq_len(nc[a])), vapply(parts, `[[`, "", "name"))
  list(V = V, A = A, nmean = ncol(Xm), cols = cols)
}

# joint estimate and covariance of the fixed effects and the penalized smooth coefficients
beta_smooth_cov <- function(fit, part = "cond") {
  if (part != "cond") return(part_smooth_cov(fit, part))
  if (!is.null(fit$cache$bsc)) return(fit$cache$bsc)
  sm <- which(vapply(fit$re, function(r) identical(r$kind, "smooth"), NA))
  if (!length(sm) || !is.null(fit$cratio)) { out <- list(est = fit$beta, V = fit$vcov, smooth = list()); fit$cache$bsc <- out; return(out) }
  ptr <- engine_ptr(fit)
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); off <- c(0, cumsum(k * nl))
  lap <- isTRUE(fit$laplace_reml)
  fx <- if (lap) which(vapply(fit$re, function(r) identical(r$kind, "fixed"), NA)) else integer(0)
  rows <- c(unlist(lapply(fx, function(i) off[i] + seq_len(k[i]))), unlist(lapply(sm, function(i) off[i] + seq_len(k[i]))))
  E <- matrix(0, sum(k * nl), length(rows)); E[cbind(rows, seq_along(rows))] <- 1
  s2 <- if (fit$family$code == 0) fit$sigma^2 else 1
  of <- outer_fixed(fit, ptr)
  C <- s2 * engine_solveM(ptr, E)[rows, , drop = FALSE]
  if (!is.null(of)) C <- C + of$A[rows, , drop = FALSE] %*% of$V %*% t(of$A[rows, , drop = FALSE])
  Lam <- blockdiag(c(lapply(fx, function(i) diag(k[i])), lapply(sm, function(i) term_T(fit, i))))
  if (lap) V <- Lam %*% C %*% t(Lam)
  else {
    mi <- seq_len(of$nmean)
    Vb <- of$V[mi, mi, drop = FALSE]; Cbb <- -Lam %*% (of$A[rows, , drop = FALSE] %*% of$V)[, mi, drop = FALSE]
    V <- rbind(cbind(Vb, t(Cbb)), cbind(Cbb, Lam %*% C %*% t(Lam)))
  }
  est <- c(fit$beta, unlist(lapply(sm, function(i) { r <- fit$smooth_coef[[fit$re[[i]]$group]]; if (is.null(r)) rep(0, k[i]) else as.numeric(r) })))
  nm <- c(names(fit$beta), unlist(lapply(sm, function(i) colnames(fit$re_Xt[[i]]))))
  dimnames(V) <- list(nm, nm); names(est) <- nm
  out <- list(est = est, V = V, smooth = stats::setNames(lapply(sm, function(i) colnames(fit$re_Xt[[i]])), as.character(sm)))
  fit$cache$bsc <- out
  out
}

# the same for the zero-inflation or dispersion model: its coefficients and its smooths' coefficients
part_smooth_cov <- function(fit, part) {
  key <- paste0("bsc_", part); if (!is.null(fit$cache[[key]])) return(fit$cache[[key]])
  sm <- which(vapply(fit$re, function(r) identical(r$kind, part) && !is.null(r$aux_smooth), NA))
  if (!length(sm)) stop("no smooth terms in the ", part, " model")
  ptr <- engine_ptr(fit); of <- outer_fixed(fit, ptr); pc <- of$cols[[part]]
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); off <- c(0, cumsum(k * nl))
  rows <- unlist(lapply(sm, function(i) off[i] + seq_len(k[i])))
  E <- matrix(0, sum(k * nl), length(rows)); E[cbind(rows, seq_along(rows))] <- 1
  C <- engine_solveM(ptr, E)[rows, , drop = FALSE] + of$A[rows, , drop = FALSE] %*% of$V %*% t(of$A[rows, , drop = FALSE])
  Lam <- blockdiag(lapply(sm, function(i) term_T(fit, i)))
  Vf <- of$V[pc, pc, drop = FALSE]; Cbf <- -Lam %*% (of$A[rows, , drop = FALSE] %*% of$V)[, pc, drop = FALSE]
  V <- rbind(cbind(Vf, t(Cbf)), cbind(Cbf, Lam %*% C %*% t(Lam)))
  cf <- if (part == "zi") fit$zi else fit$disp_coef
  est <- c(cf, unlist(lapply(sm, function(i) as.numeric(fit$smooth_coef[[fit$re[[i]]$group]]))))
  nm <- c(names(cf), unlist(lapply(sm, function(i) colnames(fit$re_Xt[[i]]))))
  dimnames(V) <- list(nm, nm); names(est) <- nm
  out <- list(est = est, V = V, smooth = stats::setNames(lapply(sm, function(i) colnames(fit$re_Xt[[i]])), as.character(sm)))
  fit$cache[[key]] <- out
  out
}

# fixed part plus penalized smooths on the fitting data
smooth_eta <- function(fit, eta) {
  sm <- which(vapply(fit$re, function(r) identical(r$kind, "smooth"), NA))
  for (i in sm) eta <- eta + drop(fit$re_Xt[[i]] %*% as.numeric(fit$smooth_coef[[fit$re[[i]]$group]]))
  unname(eta)
}

# population-level linear function on the fitting data (stored designs)
own_L <- function(fit) {
  bsc <- beta_smooth_cov(fit)
  L <- fit$X
  if (length(bsc$smooth)) for (i in names(bsc$smooth)) L <- cbind(L, fit$re_Xt[[as.integer(i)]])
  colnames(L) <- names(bsc$est)
  list(L = unname(L), offset = 0, bsc = bsc)
}

# population-level linear function (fixed + smooth) for new data
pop_L <- function(fit, nd) {
  fd <- fixed_design(fit, nd)
  bsc <- beta_smooth_cov(fit)
  L <- fd$X
  if (length(bsc$smooth)) for (i in names(bsc$smooth)) {
    xr <- fd$smooth_rand[[i]]; L <- cbind(L, if (is.null(xr)) matrix(0, nrow(L), length(bsc$smooth[[i]])) else xr)
  }
  colnames(L) <- names(bsc$est)
  list(L = L, offset = fd$offset, bsc = bsc)
}

ordinal_probs <- function(fit, eta) {
  th <- fit$thresholds; K <- length(th) + 1; Fl <- fit$family$linkinv
  if (fit$family$family == "cumulative") {
    cum <- cbind(sapply(th, function(a) Fl(a - eta)), 1); if (!is.matrix(cum)) cum <- matrix(cum, nrow = length(eta))
    P <- cbind(cum[, 1], cum[, -1, drop = FALSE] - cum[, -K, drop = FALSE])
  } else {
    h <- sapply(th, function(a) Fl(a - eta)); if (!is.matrix(h)) h <- matrix(h, nrow = length(eta))
    P <- matrix(0, length(eta), K); surv <- rep(1, length(eta))
    for (j in seq_len(K - 1)) { P[, j] <- surv * h[, j]; surv <- surv * (1 - h[, j]) }
    P[, K] <- surv
  }
  colnames(P) <- fit$ylevels; P
}

#' Predictions from a fitted model
#'
#' @param object a model fitted by reg()
#' @param newdata data frame (default: the fitting data)
#' @param re.form NULL (include all random effects), NA or ~0 (population level), or a formula
#'   naming the random-effects terms to include. Penalized smooths are always included.
#' @param type "link", "response"; for ordinal models also "prob" (category probabilities),
#'   "class" (most probable category) and "mean" (expected category score); for zero-inflated models
#'   "response" is the marginal mean (1 - p) mu, "conditional" the count-process mean mu and "zprob" the
#'   zero-inflation probability p; "disp" returns the dispersion (k, shape or precision). For hurdle and
#'   zero-truncated models "response" is E\[y\] (zeros included) and "conditional" E\[y | y > 0\], the mean of
#'   the truncated distribution; for ordered beta "response" includes the masses at 0 and 1 and
#'   "conditional" is the mean of the beta part.
#' @param se.fit return standard errors (population-level part: fixed effects and smooths)
#' @param interval "none", "confidence" or "prediction" (gaussian models)
#' @param level confidence level
#' @param allow.new.levels new grouping levels get random effects of zero
#' @param unconditional for models with smooths: standard errors from the covariance corrected for
#'   smoothing-parameter uncertainty (Wood, Pya and Saefken 2016; \code{reg_vcov_smooth})
#' @param ... unused
#' @export
predict.regfit <- function(object, newdata = NULL, re.form = NULL, type = c("link", "response", "prob", "class", "mean", "conditional", "zprob", "disp"),
                          se.fit = FALSE, interval = c("none", "confidence", "prediction"), level = 0.95,
                          allow.new.levels = TRUE, unconditional = FALSE, ...) {
  out <- predict_core(object, newdata = newdata, re.form = re.form, type = if (missing(type)) NULL else type, se.fit = se.fit,
                      interval = if (missing(interval)) NULL else interval, level = level, allow.new.levels = allow.new.levels,
                      unconditional = unconditional, ...)
  if (!is.null(newdata) || !inherits(object$na.action, "exclude")) return(out)
  # na.action = na.exclude: predictions for the fitting data padded with NA at the excluded rows
  pad <- function(v) if (is.numeric(v) && (NROW(v) == object$nobs)) stats::napredict(object$na.action, v) else v
  if (is.list(out) && !is.data.frame(out)) lapply(out, pad) else pad(out)
}
predict_core <- function(object, newdata = NULL, re.form = NULL, type = c("link", "response", "prob", "class", "mean", "conditional", "zprob", "disp"),
                          se.fit = FALSE, interval = c("none", "confidence", "prediction"), level = 0.95,
                          allow.new.levels = TRUE, unconditional = FALSE, ...) {
  if (is.null(type)) type <- eval(formals(predict_core)$type); if (is.null(interval)) interval <- eval(formals(predict_core)$interval)
  missing_type <- length(type) > 1
  if (!is.null(object$nl)) return(predict_nl(object, newdata, re.form))
  if (identical(object$type, "categorical")) return(predict_categorical(object, newdata, type = if (missing_type) "prob" else type, re.form = re.form))
  if (identical(object$type, "cox")) return(predict_cox(object, newdata, type = if (missing_type) "lp" else type, re.form = re.form, se.fit = se.fit, ...))
  if (identical(object$type, "cure")) return(predict_cure(object, newdata, if (missing_type) "cure" else type))
  if (identical(object$type, "coxlp")) { object$type <- "cox"; type <- "link" }
  type <- match.arg(type); interval <- match.arg(interval)
  fit <- object
  sel <- re_terms_selected(fit, re.form)
  own <- is.null(newdata) && is.null(fit$cratio)
  if (own) {
    # the fitting data: stored designs, no model frame rebuilt
    nd <- NULL
    eta_pop <- smooth_eta(fit, fit$eta_fixed)
    eta <- if (length(sel)) re_eta_add(eta_pop, lapply(fit$re_codes[sel], as.integer), lapply(fit$re_Xt[sel], as.matrix),
                                       lapply(sel, function(i) { B <- fit$ranef[[fit$re[[i]]$group]]; B[, colnames(fit$re_Xt[[i]]), drop = FALSE] }))
           else eta_pop
    pl <- if (se.fit || interval != "none") own_L(fit) else NULL
  } else {
    nd <- as.data.frame(newdata)
    pl <- pop_L(fit, nd)
    eta_pop <- unname(drop(pl$L %*% pl$bsc$est)) + pl$offset
    eta <- eta_pop
    if (length(sel)) {
      rd <- re_design(fit, nd, sel)
      cds <- list(); xts <- list(); bs <- list()
      for (key in names(rd)) {
        i <- as.integer(key); cd <- rd[[key]]$codes
        if (!allow.new.levels && anyNA(cd)) stop("new levels in '", fit$re[[i]]$group, "'")
        B <- fit$ranef[[fit$re[[i]]$group]]
        if (is.null(B)) next
        cds[[key]] <- as.integer(cd - 1L); xts[[key]] <- as.matrix(rd[[key]]$Xt[, colnames(B), drop = FALSE]); bs[[key]] <- as.matrix(B)
      }
      if (length(cds)) eta <- re_eta_add(eta, cds, xts, bs)
    }
  }
  se <- NULL
  if (se.fit || interval != "none") {
    Vse <- if (unconditional && length(pl$bsc$smooth)) smooth_cov(fit, TRUE)$V else pl$bsc$V
    se <- sqrt(pmax(row_quad(pl$L, Vse), 0))
  }
  fam <- fit$family
  if (fam$ordinal) {
    if (type %in% c("prob", "class", "mean")) {
      P <- ordinal_probs(fit, eta)
      if (type == "prob") return(P)
      if (type == "class") return(factor(fit$ylevels[max.col(P, ties.method = "first")], levels = fit$ylevels))
      return(drop(P %*% seq_len(ncol(P))))
    }
    type <- "link"
  }
  # zero-model and log-dispersion predictors (their random effects included when re.form includes all terms)
  aux_on <- is.null(re.form)
  aux_sm <- function(p) { v <- 0                     # smooths of the zero / dispersion model (population level)
    for (i in which(vapply(fit$re, function(r) r$kind == p && !is.null(r$aux_smooth), NA)))
      v <- v + drop(fit$re_Xt[[i]] %*% as.numeric(fit$smooth_coef[[fit$re[[i]]$group]]))
    v }
  zeta_of <- function() if (is.null(fit$zi)) NULL else if (is.null(nd)) { if (aux_on || !isTRUE(fit$multi)) stats::qlogis(fit$zprob) else drop(fit$eng$Xz %*% fit$zi) + aux_sm("zi") }
                                                else aux_lp(fit, "zi", nd, aux_on)
  ld_of <- function() if (is.null(fit$disp_coef)) NULL else if (is.null(nd)) { if (aux_on || !isTRUE(fit$multi)) log(disp_vec(fit)) else drop(fit$eng$Xd %*% fit$disp_coef) + aux_sm("disp") }
                                                  else aux_lp(fit, "disp", nd, aux_on)
  if (type %in% c("zprob", "disp")) {
    v <- if (type == "zprob") { z <- zeta_of(); if (is.null(z)) NULL else stats::plogis(z) } else { l <- ld_of(); if (is.null(l)) NULL else exp(l) }
    if (is.null(v)) stop("this model has no ", if (type == "zprob") "zero-inflation" else "dispersion", " part")
    return(unname(v))
  }
  zp <- if (type == "response" && !is.null(fit$zi)) stats::plogis(zeta_of()) else NULL
  # E[y] differs from the inverse link when there is a zero part, a truncation, or (ordered beta) masses at 0 and 1
  own_mean <- (type == "response" && (!is.null(zp) || isTRUE(fam$truncated) || identical(fam$code, 37L))) || (type == "conditional" && isTRUE(fam$truncated))
  if (type %in% c("prob", "class", "mean", "conditional")) type <- "response"
  eta <- unname(eta)
  out <- if (type == "link" || fam$code == 0) eta else fam$linkinv(eta)
  if (own_mean) {
    out <- resp_moments(fam, eta, ld_of(), fit$family_params$raw, NULL, zp)$mean
    if (se.fit || interval != "none") stop("se.fit / intervals for E[y] of models with a zero part, a truncation or ordered-beta masses: ",
                                           "use type = \"link\"")
  }
  if (interval == "none" && !se.fit) return(out)
  # t quantiles on the residual df where the model's own inference uses them (lm, gls: as predict.lm), else normal
  rdf <- if (fit$type %in% c("lm", "gls", "rlm") && identical(norm_ddf(fit, NULL), "residual")) fit$nobs - length(fit$beta) else Inf
  z <- stats::qt(1 - (1 - level) / 2, rdf)
  res <- data.frame(fit = out)
  if (se.fit) res$se.fit <- if (type == "link" || fam$code == 0) se else abs(fam$mu.eta(eta)) * se
  if (interval == "confidence") {
    lo <- eta - z * se; hi <- eta + z * se
    if (type == "response" && fam$code != 0) { lo <- fam$linkinv(lo); hi <- fam$linkinv(hi) }
    res$lower <- pmin(lo, hi); res$upper <- pmax(lo, hi)
  }
  if (interval == "prediction") {
    if (fam$code != 0) stop("prediction intervals are for gaussian models")
    v <- se^2 + fit$sigma^2
    if (!length(sel)) for (g in names(fit$varcor)) {
      i <- which(vapply(fit$re, function(r) r$group == g && r$kind == "term", NA))[1]
      xt0 <- if (is.null(nd)) fit$re_Xt[[i]] else re_design(fit, nd, i)[[1]]$Xt
      xt <- xt0[, colnames(fit$varcor[[g]]), drop = FALSE]
      vg <- rowSums((xt %*% fit$varcor[[g]]) * xt)
      kr <- attr(xt0, "kriged"); if (!is.null(kr) && any(kr)) vg[kr] <- fit$varcor[[g]][1, 1]
      v <- v + vg
    }
    res$lower <- out - z * sqrt(v); res$upper <- out + z * sqrt(v)
  }
  res
}

#' @export
residuals.regfit <- function(object, type = c("response", "pearson", "deviance", "working", "normalized"), ...) {
  if (identical(object$type, "cox")) return(cox_residuals(object, if (missing(type)) "martingale" else type))
  stats::naresid(object$na.action, resid_core(object, match.arg(type)))
}
# residuals of the rows used in the fit (no padding for na.action = na.exclude): what internal code works with
resid_core <- function(object, type = "response") {
  if (identical(object$type, "cox")) return(cox_residuals(object, type))
  fit <- object; fam <- fit$family
  if (fit$type %in% c("rq", "lqmm")) { if (type != "response") stop("quantile regression: response residuals only"); return(fit$y - fit$fitted) }
  if (identical(fit$type, "gee")) {
    mu <- fit$fitted
    return(switch(type, response = fit$y - mu, pearson = fit$pearson, working = (fit$y - mu) / fam$mu.eta(fit$eta) / (if (is.null(fit$trials)) 1 else fit$trials),
                  stop("GEE fits: residuals of type response, pearson or working")))
  }
  if (fam$ordinal) {
    if (type != "response") stop("ordinal models: response residuals (observed minus expected category score) only")
    return(as.numeric(fit$y) - stats::predict(fit, type = "mean"))
  }
  y <- fit$y; mu <- fit$fitted
  if (fam$code == 0) {
    # Pearson and deviance residuals are not divided by the residual SD (as glm and lme4: the dispersion stays out);
    # they carry the prior weights and any variance function. "normalized" divides by sigma (and whitens: nlme)
    r <- y - mu
    if (type %in% c("pearson", "deviance")) { if (!is.null(fit$weights)) r <- r * sqrt(fit$weights)
      if (!is.null(fit$rs)) { s <- rs_sd(fit$rs, fit$rs_par); if (!is.null(s)) r <- r / s } }
    if (type == "normalized") {
      r <- (y - mu); if (!is.null(fit$weights)) r <- r * sqrt(fit$weights)
      if (!is.null(fit$rs)) r <- drop(rs_whiten(fit$rs, fit$rs_par, r))
      r <- r / fit$sigma
    }
    return(r)
  }
  m <- if (!is.null(fit$trials)) fit$trials else 1
  ptr <- engine_ptr(fit)
  if (!is.null(fit$cratio)) stop("residuals for continuation-ratio models are not available")
  if (type == "response") return((y - mu) / m)        # binomial with trials: on the proportion scale (glm, lme4)
  if (type == "working") return((y - fam$linkinv(fit$eta) * m) / fam$mu.eta(fit$eta) / m)
  v <- cond_var(fit)
  if (type == "pearson") return((y - mu) / sqrt(v))
  # deviance residuals: sign * sqrt(2 (l_saturated - l_fitted)), saturated per family
  if (!is.null(fit$zprob)) stop("deviance residuals for models with a zero part are not available; use pearson or response")
  ll_fit <- engine_family_derivs(ptr, fit$eta)[, 1]
  closed <- !fam$jet && fam$family %in% c("binomial", "poisson", "nbinom2", "Gamma")
  if (closed) {                     # the observation's log-likelihood peaks at mu = y (dispersion held at its estimate)
    eta_sat <- switch(fam$family, binomial = fam$linkfun(pmin(pmax(y / m, 1e-10), 1 - 1e-10)), log(pmax(y, 1e-10)))
    ll_sat <- engine_family_derivs(ptr, eta_sat)[, 1]
    if (fam$family == "binomial") ll_sat[y == 0 | y == m] <- engine_family_derivs(ptr, ifelse(y == 0, -40, 40))[y == 0 | y == m, 1]
  } else ll_sat <- sat_loglik(ptr, fam, y, m, fit$eta)
  sign(y - mu) * sqrt(pmax(2 * (ll_sat - ll_fit), 0))
}

# saturated log-likelihood per observation: the maximum over its own linear predictor with every other parameter
# (dispersion, shape, power) held at its estimate. Vectorized safeguarded Newton from the fitted value and from
# the link of y; for responses at a boundary of the mean (zero counts under a log link) the supremum is approached
# as eta -> -inf, reached to double precision inside [-40, 40].
sat_loglik <- function(ptr, fam, y, m, eta_fit) {
  lk <- fam$link; lo <- if (lk %in% c("log", "logit", "probit", "cloglog")) -40 else -Inf; hi <- if (lk %in% c("logit", "probit", "cloglog")) 40 else Inf
  ys <- y / m
  e2 <- suppressWarnings(tryCatch(fam$linkfun(ys), error = function(e) eta_fit))
  e2[!is.finite(e2)] <- ifelse(ys[!is.finite(e2)] <= 0 | (lk == "inverse" & ys[!is.finite(e2)] > 0), lo, hi)
  best_eta <- eta_fit; best <- engine_family_derivs(ptr, eta_fit)[, 1]
  for (e0 in list(eta_fit, pmin(pmax(e2, lo), hi))) {
    e <- e0; fd <- engine_family_derivs(ptr, e); l <- fd[, 1]
    for (it in 1:60) {
      g <- fd[, 2]; h <- fd[, 3]
      st <- ifelse(h < -1e-12, -g / h, sign(g) * pmin(1, abs(g)))
      st[!is.finite(st)] <- 0
      act <- abs(st) > 1e-12 * (1 + abs(e)) & abs(g) > 1e-12 * (1 + abs(l))
      if (!any(act)) break
      a <- rep(1, length(e)); en <- e; ln <- l
      for (k in 1:30) {
        trial <- pmin(pmax(e + a * st, lo), hi); ft <- engine_family_derivs(ptr, trial)
        okk <- act & is.finite(ft[, 1]) & ft[, 1] >= l - 1e-12 * (1 + abs(l))
        en[okk] <- trial[okk]; ln[okk] <- ft[okk, 1]
        act <- act & !okk
        if (!any(act)) break
        a[act] <- a[act] / 2
      }
      moved <- en != e
      if (!any(moved)) break
      e <- en; fd <- engine_family_derivs(ptr, e); l <- fd[, 1]
    }
    better <- is.finite(l) & l > best; best[better] <- l[better]; best_eta[better] <- e[better]
  }
  for (b in c(lo, hi)) if (is.finite(b)) {          # suprema approached at a boundary of the mean
    lb <- suppressWarnings(engine_family_derivs(ptr, rep(b, length(eta_fit)))[, 1])
    better <- is.finite(lb) & lb > best; best[better] <- lb[better] }
  invisible(engine_family_derivs(ptr, eta_fit))
  best
}

# variance of y given the random effects at the fitted values (count scale for binomial trials)
cond_var <- function(fit) {
  fam <- fit$family; mu <- fit$fitted; m <- if (!is.null(fit$trials)) fit$trials else 1
  dv <- disp_vec(fit); zp <- fit$zprob
  if (isTRUE(fam$jet) || identical(fam$zero, "hurdle") && !is.null(zp))
    return(resp_moments(fam, fit$eta, if (is.null(fit$disp_coef)) NULL else log(dv), fit$family_params$raw, fit$trials, zp)$var)
  muc <- if (is.null(zp)) mu else mu / (1 - zp)            # conditional (count-process) mean
  v <- switch(fam$family, gaussian = rep(fit$sigma^2, length(mu)), binomial = mu * (1 - mu / m), poisson = muc, nbinom2 = muc + muc^2 / dv,
              Gamma = mu^2 / dv, beta = mu * (1 - mu) / (1 + dv))
  if (!is.null(zp)) v <- (1 - zp) * v + zp * (1 - zp) * muc^2
  v
}

#' Simulate responses from a fitted model
#'
#' @param object a model fitted by reg()
#' @param nsim number of simulated responses
#' @param seed random seed
#' @param re.form NA (default: new random effects drawn from their distribution) or NULL
#'   (conditional on the estimated random effects)
#' @param ... unused
#' @export
simulate.regfit <- function(object, nsim = 1, seed = NULL, re.form = NA, ...) {
  sim_draws(object, nsim, seed, re.form, as_matrix = FALSE)
}

# the simulations as a data frame (simulate()) or, for internal use, an n x nsim matrix (numeric responses)
sim_draws <- function(object, nsim = 1, seed = NULL, re.form = NA, as_matrix = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  fit <- object; fam <- fit$family; n <- fit$nobs
  if (identical(fit$type, "gee")) stop("simulate() is not available for GEE fits (a marginal model does not define the joint distribution)")
  if (!is.null(fit$cratio)) stop("simulate() is not available for continuation-ratio models")
  out <- vector("list", nsim)
  eta0 <- smooth_eta(fit, fit$eta_fixed)
  # each part's predictor plus its random effects: the estimated ones (re.form = NULL) or new draws
  add_re <- function(base, idx) {
    if (!length(idx)) return(base)
    Bs <- lapply(idx, function(i) { r <- fit$re[[i]]; cn <- colnames(fit$re_Xt[[i]])
      if (is.null(re.form)) return(as.matrix(fit$ranef[[r$group]][, cn, drop = FALSE]))
      S <- fit$varcor[[r$group]]; ev <- eigen(S, symmetric = TRUE); Lh <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(S))
      matrix(stats::rnorm(length(r$levels) * nrow(S)), length(r$levels)) %*% t(Lh) })
    re_eta_add(base, lapply(fit$re_codes[idx], as.integer), lapply(fit$re_Xt[idx], as.matrix), Bs)
  }
  part_idx <- function(p) which(vapply(fit$re, function(r) r$kind == p && is.null(r$aux_smooth), NA))
  terms <- part_idx("term"); zterms <- part_idx("zi"); dterms <- part_idx("disp")
  aux_sm <- function(p) { v <- 0                     # smooths of the zero / dispersion model are population-level parts
    for (i in which(vapply(fit$re, function(r) r$kind == p && !is.null(r$aux_smooth), NA)))
      v <- v + drop(fit$re_Xt[[i]] %*% as.numeric(fit$smooth_coef[[fit$re[[i]]$group]]))
    v }
  zfix <- if (!is.null(fit$zi)) drop(fit$eng$Xz %*% fit$zi) + aux_sm("zi") else NULL
  dfix <- if (!is.null(fit$disp_coef)) drop(fit$eng$Xd %*% fit$disp_coef) + aux_sm("disp") else NULL
  # residual correlation structures: a lower-triangular factor of the (sparse, block-diagonal) residual covariance,
  # computed once for all simulations
  rsL <- if (identical(fam$family, "gaussian") && !is.null(fit$rs) && fit$rs$ncor > 0) {
    bd_chol_lower(rs_cov_dense(fit$rs, fit$rs_par, n)) } else NULL
  for (s in seq_len(nsim)) {
    eta <- add_re(eta0, terms)
    zp_s <- if (is.null(zfix)) NULL else stats::plogis(add_re(zfix, zterms))
    ld_s <- if (is.null(dfix)) NULL else add_re(dfix, dterms)
    m <- if (!is.null(fit$trials)) fit$trials else rep(1, n)
    y <- if (isTRUE(fam$jet)) {
      sp <- fit$family_params$raw
      family_rng(fam$code, fam$linkcode, eta, if (is.null(ld_s)) rep(0, n) else ld_s,
                 rep(if (length(sp) >= 1) sp[1] else 0, n), rep(if (length(sp) >= 2) sp[2] else 0, n), as.numeric(m))
    } else switch(fam$family,
      gaussian = { e <- stats::rnorm(n, 0, fit$sigma)
                   if (!is.null(rsL)) e <- as.numeric(bd_mul(rsL, e))                   # correlated residuals: sigma^2 S R S
                   else if (!is.null(fit$rs)) { sd <- rs_sd(fit$rs, fit$rs_par); if (!is.null(sd)) e <- e * sd }
                   if (!is.null(fit$weights)) e <- e / sqrt(fit$weights); eta + e },
      binomial = stats::rbinom(n, m, fam$linkinv(eta)),
      poisson = stats::rpois(n, exp(eta)),
      nbinom2 = stats::rnbinom(n, mu = exp(eta), size = disp_vec(fit)),
      Gamma = stats::rgamma(n, shape = disp_vec(fit), rate = disp_vec(fit) / exp(eta)),
      beta = { mu <- stats::plogis(eta); ph <- disp_vec(fit); stats::rbeta(n, mu * ph, (1 - mu) * ph) },
      cumulative = { P <- ordinal_probs(fit, eta); u <- stats::runif(n); factor(fit$ylevels[1 + rowSums(u > t(apply(P, 1, cumsum))[, -ncol(P), drop = FALSE])], levels = fit$ylevels) })
    if (!is.null(zp_s)) y[stats::runif(n) < zp_s] <- 0
    out[[s]] <- y
  }
  if (as_matrix && !is.factor(out[[1]])) return(matrix(as.double(unlist(out, use.names = FALSE)), n, nsim))
  out <- as.data.frame(out, col.names = paste0("sim_", seq_len(nsim)))
  out
}

# linear predictor of the zero ("zi") or dispersion ("disp") model for new data; random effects of the
# part's terms for levels seen in the fit are added when re_on
aux_lp <- function(fit, part, nd, re_on = TRUE) {
  coef <- if (part == "zi") fit$zi else fit$disp_coef
  lp <- drop(aux_new(fit, part, nd) %*% coef)
  for (i in which(vapply(fit$re, function(r) r$kind == part && !is.null(r$aux_smooth), NA))) {   # smooths of the part
    s <- fit$aux[[part]]$smooths[[fit$re[[i]]$aux_smooth]]
    xr <- smooth_rep_design(s, nd)[, s$rcols, drop = FALSE]; if (!is.null(s$post)) xr <- xr %*% s$post
    lp <- lp + drop(xr %*% as.numeric(fit$smooth_coef[[fit$re[[i]]$group]]))
  }
  idx <- which(vapply(fit$re, function(r) r$kind == part && is.null(r$aux_smooth), NA))
  if (re_on && length(idx)) {
    rd <- re_design(fit, nd, idx)
    for (key in names(rd)) {
      i <- as.integer(key); B <- fit$ranef[[fit$re[[i]]$group]]; if (is.null(B)) next
      cd <- rd[[key]]$codes; xt <- as.matrix(rd[[key]]$Xt[, colnames(B), drop = FALSE])
      v <- rowSums(xt * B[cd, , drop = FALSE]); v[is.na(v)] <- 0; lp <- lp + v
    }
  }
  unname(lp)
}
