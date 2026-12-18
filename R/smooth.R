# ---------------------------------------------------------------------------------------------
# Smooth terms: effective degrees of freedom and approximate significance tests.
#
# A smooth is fitted as unpenalized null-space columns (in X) plus penalized coefficients u with prior
# u ~ N(0, s2 I) (b = T u). With C the posterior covariance of all coefficients divided by s2, in the
# u scale, the influence matrix is F = I - C Pen (Pen = 1 on penalized rows, 0 elsewhere), so
#   edf  = sum over the smooth's rows of F_jj        = n_null + sum_j (1 - C_jj)
#   edf1 = sum over the smooth's rows of (2F - FF)_jj = n_null + sum_j (1 - sum_{k penalized} C_kj^2)
# (Wood 2017, sections 6.1.2 and 6.12). Tests follow Wood (2013, Biometrika 100, 221-228): a rank-r
# pseudo-inverse of the term's covariance with the fractional-rank treatment of the paper (wood_stat_cpp).
# ---------------------------------------------------------------------------------------------

# the smooth object behind random term i (conditional model or zero / dispersion model)
smooth_obj <- function(fit, i) { r <- fit$re[[i]]
  if (!is.null(r$aux_smooth)) fit$aux[[r$kind]]$smooths[[r$aux_smooth]] else fit$smooths[[r$smooth]] }

# coefficient names of a model part ("cond": fixed effects, "zi", "disp")
part_coef_names <- function(fit, part) switch(part, cond = colnames(fit$X), zi = names(fit$zi), disp = names(fit$disp_coef))

# smooth labels of a model part and their pieces: null-space column names (present among the part's
# coefficients) and random-term indices
smooth_index <- function(fit, part = "cond") {
  sm <- which(vapply(fit$re, function(r) if (part == "cond") identical(r$kind, "smooth") else identical(r$kind, part) && !is.null(r$aux_smooth), NA))
  if (!length(sm)) return(list())
  labs <- vapply(sm, function(i) smooth_obj(fit, i)$label, "")
  out <- list()
  for (lab in unique(labs)) {
    terms <- sm[labs == lab]
    fx <- intersect(smooth_obj(fit, terms[1])$fixnames, part_coef_names(fit, part))
    out[[lab]] <- list(terms = terms, fixnames = fx, part = part)
  }
  out
}

# map from the fit's coefficients of smooth `lab` (null-space columns, then each penalized block) to the
# smooth's basis positions in the fitted parameterization X_rep = X U D: X_rep %*% P gives their design
smooth_coef_map <- function(fit, lab, part = "cond") {
  s <- smooth_index(fit, part)[[lab]]
  s1 <- smooth_obj(fit, s$terms[1])
  ktot <- ncol(s1$sm$X)
  nm <- c(s$fixnames, unlist(lapply(s$terms, function(i) colnames(fit$re_Xt[[i]]))))
  P <- matrix(0, ktot, length(nm)); colnames(P) <- nm
  if (length(s$fixnames)) { fp <- setdiff(seq_len(ktot), s1$rind); P[cbind(fp[match(s$fixnames, s1$fixnames)], seq_along(s$fixnames))] <- 1 }
  o <- length(s$fixnames)
  for (i in s$terms) { sb <- smooth_obj(fit, i); m <- length(sb$rcols)
    P[sb$rcols, o + seq_len(m)] <- if (is.null(sb$post)) diag(m) else sb$post; o <- o + m }
  list(P = P, nm = nm, s1 = s1, ktot = ktot)
}

# columns of C (posterior covariance / s2, u scale) for the given u rows, over every u row; plus diag(C)
post_cov_cols <- function(fit, rows) {
  ptr <- engine_ptr(fit)
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); qq <- sum(k * nl)
  off <- c(0, cumsum(k * nl))
  E <- matrix(0, qq, length(rows)); E[cbind(rows, seq_along(rows))] <- 1
  Cr <- engine_solveM(ptr, E)
  mb <- engine_minv_blocks(ptr, fit$epar)
  dC <- unlist(lapply(seq_along(mb), function(t) { a <- mb[[t]]; kt <- dim(a)[1]
    if (kt == 1) as.numeric(a) else as.numeric(apply(a, 3, diag)) }))
  pen <- rep(TRUE, qq)
  if (isTRUE(fit$laplace_reml))
    for (i in which(vapply(fit$re, function(r) identical(r$kind, "fixed"), NA))) pen[off[i] + seq_len(k[i] * nl[i])] <- FALSE
  of <- outer_fixed(fit, ptr)                       # fixed effects outside the penalized system: add their uncertainty
  if (!is.null(of)) {
    s2 <- if (fit$family$code == 0) fit$sigma^2 else 1; Vs <- of$V / s2
    Cr <- Cr + of$A %*% Vs %*% t(of$A[rows, , drop = FALSE])
    dC <- dC + rowSums((of$A %*% Vs) * of$A)
  }
  list(C = Cr, diag = dC, pen = pen, off = off, k = k, nl = nl)
}

# edf and edf1 per smooth, and the total edf of the model
smooth_edf <- function(fit, part = "cond") {
  key <- paste0("sedf_", part)
  if (!is.null(fit$cache[[key]])) return(fit$cache[[key]])
  si <- smooth_index(fit, part)
  if (!length(si) || fit$nore) return(NULL)
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); off <- c(0, cumsum(k * nl))
  rows <- unlist(lapply(si, function(s) unlist(lapply(s$terms, function(i) off[i] + seq_len(k[i] * nl[i])))))
  pc <- post_cov_cols(fit, rows)
  Cpen <- pc$C[pc$pen, , drop = FALSE]
  e_row <- 1 - pc$diag[rows]; e1_row <- 1 - colSums(Cpen^2)
  owner <- rep(names(si), vapply(si, function(s) sum(k[s$terms] * nl[s$terms]), 0))
  nfix <- vapply(si, function(s) length(s$fixnames), 0L)
  edf <- nfix + tapply(e_row, factor(owner, names(si)), sum)
  edf1 <- nfix + tapply(e1_row, factor(owner, names(si)), sum)
  total <- ncol(fit$X) + sum(1 - pc$diag[pc$pen])
  out <- list(edf = c(edf), edf1 = c(edf1), total = total, index = si)
  fit$cache[[key]] <- out
  out
}

# Wood (2013) Wald test of a smooth at reference rank r (wood_stat_cpp); the null law of the statistic is a weighted
# sum of chi-squares, evaluated with mgcv::psum.chisq (Davies' algorithm), or F-type when the scale is estimated
smooth_test_stat <- function(p, X, V, rank, res.df = -1) {
  qx <- qr(as.matrix(X), tol = 0); piv <- qx$pivot                         # R factor of the smooth's model matrix
  r <- wood_stat_cpp(as.numeric(p)[piv], qr.R(qx), as.matrix(V)[piv, piv, drop = FALSE], rank)
  tail1 <- function(d) {
    if (r$fractional) {
      w <- r$weights
      if (res.df <= 0) mgcv::psum.chisq(d, w) else { k0 <- max(1, round(res.df)); mgcv::psum.chisq(0, c(w, -d / k0), df = c(rep(1, length(w)), k0)) }
    } else if (res.df <= 0) stats::pchisq(d, r$rank, lower.tail = FALSE) else stats::pf(d / r$rank, r$rank, res.df, lower.tail = FALSE)
  }
  pval <- (tail1(r$d) + tail1(r$d1)) / 2
  if (!is.finite(pval) || pval > 1) { rr <- if (r$fractional && length(r$weights) == 1) 1 else r$rank
    pval <- if (res.df <= 0) (stats::pchisq(r$d, rr, lower.tail = FALSE) + stats::pchisq(r$d1, rr, lower.tail = FALSE)) / 2 else
      (stats::pf(r$d / rr, rr, res.df, lower.tail = FALSE) + stats::pf(r$d1 / rr, rr, res.df, lower.tail = FALSE)) / 2 }
  list(stat = r$d, pval = min(1, pval), rank = r$rank)
}

# Wood's (2013) test for a fully penalized smooth (no unpenalized null space: select = TRUE, shrinkage
# bases), as mgcv's reTest: stat = b' Vp^- b, referred to sum_i ev_i chi2_1 with ev the eigenvalues of
# Vp^- Ve. Ve, the frequentist covariance with the other random effects kept random, is in the u scale
# Ve/s2 = C_mm - C_mS C_Sm (S: the penalized rows of all smooths).
smooth_re_test <- function(fit, lab, bsc, res.df, part = "cond") {
  s <- smooth_index(fit, part)[[lab]]
  k <- vapply(fit$re_Xt, ncol, 0L); nl <- vapply(fit$re, function(r) length(r$levels), 0L); off <- c(0, cumsum(k * nl))
  rows <- unlist(lapply(s$terms, function(i) off[i] + seq_len(k[i] * nl[i])))
  srows <- unlist(lapply(which(vapply(fit$re, function(r) identical(r$kind, "smooth") || !is.null(r$aux_smooth), NA)), function(i) off[i] + seq_len(k[i] * nl[i])))
  pc <- post_cov_cols(fit, rows)
  s2 <- if (fit$family$code == 0) fit$sigma^2 else 1
  Veu <- s2 * (pc$C[rows, , drop = FALSE] - crossprod(pc$C[srows, , drop = FALSE]))
  Tb <- blockdiag(lapply(s$terms, function(i) term_T(fit, i)))
  Ve <- Tb %*% Veu %*% t(Tb); Ve <- (Ve + t(Ve)) / 2
  nm <- unlist(lapply(s$terms, function(i) colnames(fit$re_Xt[[i]])))
  Vp <- bsc$V[nm, nm, drop = FALSE]; b <- bsc$est[nm]
  ep <- eigen((Vp + t(Vp)) / 2, symmetric = TRUE); keep <- ep$values > max(c(ep$values, 0)) * .Machine$double.eps^0.8
  if (!any(keep)) return(list(stat = 0, pval = 1, rank = 0))
  Wh <- ep$vectors[, keep, drop = FALSE] %*% diag(1 / sqrt(ep$values[keep]), sum(keep))     # Vp^- = Wh Wh'
  stat <- sum(drop(crossprod(Wh, b))^2)
  ee <- eigen(Ve, symmetric = TRUE); B <- ee$vectors %*% diag(sqrt(pmax(ee$values, 0)), length(ee$values))
  ev <- eigen(crossprod(crossprod(Wh, B)), symmetric = TRUE, only.values = TRUE)$values
  ev[ev < 0] <- 0
  rank <- sum(ev > max(ev) * .Machine$double.eps^0.8)
  if (!rank) return(list(stat = stat, pval = 1, rank = 0))
  pval <- if (res.df > 0) { k0 <- max(1, round(res.df)); mgcv::psum.chisq(0, c(ev, -stat / k0), df = c(rep(1, length(ev)), k0)) }
          else mgcv::psum.chisq(stat, ev)
  list(stat = stat, pval = pval, rank = rank)
}

#' Smooth-term table: effective degrees of freedom and approximate significance
#'
#' For each smooth, the effective degrees of freedom (edf), the reference df used by the test
#' (Ref.df), and Wood's (2013) Wald-type test that the whole smooth (null-space columns included)
#' is zero, as in \code{mgcv::summary.gam}. With an estimated scale (Gaussian) the statistic is an F
#' value; otherwise a chi-square value.
#' @param fit an regfit with smooth terms
#' @param part "cond" (the model for the mean), "zi" (zero-inflation or hurdle model) or "disp" (dispersion model)
#' @return a data frame: term, edf, ref.df, statistic, p.value (attribute "statistic": "F" or "Chi.sq")
#' @export
reg_smooths <- function(fit, part = c("cond", "zi", "disp")) {
  part <- match.arg(part); key <- paste0("stab_", part)
  if (!is.null(fit$cache[[key]])) return(fit$cache[[key]])
  se <- smooth_edf(fit, part)
  if (is.null(se)) return(NULL)
  bsc <- beta_smooth_cov(fit, part)
  est_disp <- fit$family$code == 0 && part == "cond"
  res.df <- if (est_disp) fit$nobs - se$total else -1
  # the test design is any R with R'R = the smooth's block of X'WX (summary.gam uses the fit's weighted R factor)
  ptr <- engine_ptr(fit)
  w <- if (fit$family$code != 0 || part != "cond") mean_weights(fit, ptr, part) else if (!is.null(fit$weights)) fit$weights else NULL
  Xpart <- switch(part, cond = fit$X, zi = fit$eng$Xz, disp = fit$eng$Xd)
  rows <- lapply(names(se$index), function(lab) {
    s <- se$index[[lab]]
    cm <- smooth_coef_map(fit, lab, part); nm <- cm$nm; sm1 <- cm$s1
    if (!length(s$fixnames) && sm1$nfix == 0) {        # fully penalized: the random-effects form of the test
      r <- smooth_re_test(fit, lab, bsc, res.df, part)
      return(data.frame(term = lab, edf = se$edf[[lab]], ref.df = r$rank, statistic = if (est_disp) r$stat / max(r$rank, 1) else r$stat,
                        p.value = r$pval))
    }
    p <- bsc$est[nm]; V <- bsc$V[nm, nm, drop = FALSE]
    if (length(s$fixnames) == sm1$nfix && !is.null(sm1$sm$X) && nrow(sm1$sm$X) == nrow(Xpart)) {
      # back to mgcv's basis (X_rep = X U D), so the statistic is the one summary.gam reports
      ktot <- cm$ktot
      Mt <- (if (is.null(sm1$trans.U)) diag(ktot) else sm1$trans.U) %*% diag(if (is.null(sm1$trans.D)) rep(1, ktot) else sm1$trans.D, ktot)
      MP <- Mt %*% cm$P
      p <- drop(MP %*% p); V <- MP %*% V %*% t(MP); Xs <- sm1$sm$X
    } else Xs <- cbind(Xpart[, s$fixnames, drop = FALSE], do.call(cbind, lapply(s$terms, function(i) fit$re_Xt[[i]])))
    if (!is.null(fit$rs)) Xs <- rs_whiten(fit$rs, fit$rs_par, Xs)
    XtWX <- if (is.null(w)) crossprod(Xs) else crossprod(Xs, Xs * w)
    Rs <- tryCatch(chol(XtWX), error = function(e) { ev <- eigen(XtWX, symmetric = TRUE)
      t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values))) })
    r <- smooth_test_stat(p, Rs, V, min(ncol(Xs), se$edf1[[lab]]), res.df)
    data.frame(term = lab, edf = se$edf[[lab]], ref.df = r$rank, statistic = if (est_disp) r$stat / r$rank else r$stat, p.value = r$pval)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  attr(out, "statistic") <- if (est_disp) "F" else "Chi.sq"
  attr(out, "residual.df") <- if (est_disp) res.df else NULL
  fit$cache[[key]] <- out
  out
}
