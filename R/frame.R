# ---------------------------------------------------------------------------------------------
# Model frame and design: fixed-effects matrix, response, random-effects terms (integer codes plus
# per-term model matrices; no sparse Z is formed), penalized smooths as random effects.
# ---------------------------------------------------------------------------------------------

cov_specials <- c("us", "diag", "homdiag", "cs", "homcs", "ar1", "hetar1", "toep", "homtoep", "propto", "exp", "gau", "mat", "ou", "rr")

# split the right-hand side into summands, keeping the sign of each
# the random-effects bars (x | g) and (x || g) anywhere in a formula or term, including inside structure wrappers
# such as ar1(0 + t | g)
find_bars <- function(e) {
  if (!is.call(e)) return(NULL)
  h <- e[[1]]
  if (identical(h, as.name("|")) || identical(h, as.name("||"))) return(list(e))
  unlist(lapply(as.list(e)[-1], find_bars), recursive = FALSE)
}

rhs_terms <- function(e, sign = 1) {
  if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) return(c(rhs_terms(e[[2]], sign), rhs_terms(e[[3]], sign)))
  if (is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 3) return(c(rhs_terms(e[[2]], sign), rhs_terms(e[[3]], -sign)))
  if (is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 2) return(rhs_terms(e[[2]], -sign))
  list(list(expr = e, sign = sign))
}
is_bar <- function(e) is.call(e) && (identical(e[[1]], as.name("|")) || identical(e[[1]], as.name("||")))
is_re_term <- function(e) {
  if (is.call(e) && identical(e[[1]], as.name("("))) return(is_re_term(e[[2]]))
  if (is_bar(e)) return(TRUE)
  is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% cov_specials && length(e) >= 2 && is_re_term(e[[2]])
}
is_smooth_term <- function(e) is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("s", "te", "ti", "t2")

# one random-effects term spec: lhs, group expression, structure (and its extra args)
parse_re <- function(e, structure = "us", args = list()) {
  if (is.call(e) && identical(e[[1]], as.name("("))) return(parse_re(e[[2]], structure, args))
  if (is_bar(e)) {
    if (identical(e[[1]], as.name("||"))) {
      if (structure != "us") stop("|| cannot be combined with a covariance structure; use diag()")
      structure <- "diag"
    }
    return(list(lhs = e[[2]], group = e[[3]], structure = structure, args = args))
  }
  fn <- as.character(e[[1]])
  extra <- if (length(e) > 2) as.list(e)[-(1:2)] else list()
  parse_re(e[[2]], fn, extra)
}

# nested grouping a/b/c -> a, a:b, a:b:c (as lme4)
expand_re_specs <- function(specs) {
  slash <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("("))) return(slash(e[[2]]))
    if (is.call(e) && identical(e[[1]], as.name("/"))) { Lg <- slash(e[[2]]); c(Lg, list(call(":", Lg[[length(Lg)]], e[[3]]))) }
    else list(e)
  }
  unlist(lapply(specs, function(r) { gs <- slash(r$group); lapply(rev(gs), function(g) { r$group <- g; r }) }), recursive = FALSE)
}

# random-effects term entries (grouping codes and the term's own model matrix) for the rows in d;
# kind "term" for the mean, "zi" / "disp" for the zero and dispersion models (labelled "zi:g", "disp:g")
build_re_terms <- function(re_specs, d, env, kind = "term") {
  n <- nrow(d); re <- list()
  for (r in re_specs) {
    gf <- group_codes(r$group, d)
    lhs <- r$lhs
    if (identical(lhs, 1) || identical(lhs, 1L)) {
      xt <- matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")); lt <- NULL
    } else {
      lf <- eval(substitute(~ foo, list(foo = lhs))); environment(lf) <- env
      mfl <- stats::model.frame(lf, data = d, drop.unused.levels = TRUE)
      lt <- attr(mfl, "terms")
      xt <- stats::model.matrix(lt, mfl); storage.mode(xt) <- "double"
      lt <- list(terms = lt, xlevels = stats::.getXlevels(lt, mfl), contrasts = attr(xt, "contrasts"))
      attr(xt, "assign") <- NULL; attr(xt, "contrasts") <- NULL
    }
    lab <- deparse(r$group); if (kind != "term") lab <- paste0(kind, ":", lab)
    re[[length(re) + 1]] <- list(kind = kind, group = lab, group_expr = r$group, lhs = lhs, lhs_info = lt,
                                 structure = r$structure, args = r$args, codes = gf$codes, levels = gf$levels, Xt = xt)
  }
  re
}

# mgcv basis of one smooth call, split into unpenalized columns (fixed effects) and penalized blocks (random
# effects). One penalty per block (s(), t2()): mgcv's smooth2random. Several overlapping penalties (te(), ti(),
# adaptive smooths): the penalized range space is one block whose precision is sum_j lambda_j P_j.
smooth_blocks <- function(sm, d, select = FALSE) {
  if (is.call(sm)) sm <- sl_smoothCon(sl_eval_spec(sm, d), d)[[1]]
  smooths <- list(); fixed <- list()
  for (sm in list(sm)) {
    if ((length(sm$S) > 1 || inherits(sm, "tensor.smooth")) && !inherits(sm, "t2.smooth")) {
      X <- sm$X
      St <- Reduce(`+`, lapply(sm$S, function(Sj) Sj / max(abs(Sj))))
      es <- eigen((St + t(St)) / 2, symmetric = TRUE)
      r <- es$values > max(es$values) * 1e-8
      Ur <- es$vectors[, r, drop = FALSE]; Un <- es$vectors[, !r, drop = FALSE]
      P <- lapply(sm$S, function(Sj) crossprod(Ur, Sj %*% Ur))
      Dsc <- 1 / sqrt(pmax(diag(Reduce(`+`, P)), 1e-12))          # unit average precision at lambda = 1
      P <- lapply(P, function(Pj) Dsc * t(Dsc * Pj))
      U <- cbind(Ur, Un); D <- c(Dsc, rep(1, ncol(Un)))
      if (length(P) == 2) {
        # two penalties: diagonalize them together (W'(P1 + P2)W = I, W'P1W = diag(mu), W'P2W = diag(nu)) so the
        # precision is diagonal for every pair of smoothing parameters and stays exact when one is far heavier
        A <- P[[1]] + P[[2]]; Ri <- backsolve(chol((A + t(A)) / 2), diag(ncol(A)))
        M1 <- crossprod(Ri, P[[1]] %*% Ri); W <- Ri %*% eigen((M1 + t(M1)) / 2, symmetric = TRUE)$vectors
        P <- lapply(P, function(Pj) diag(pmax(colSums(W * (Pj %*% W)), 0), ncol(W)))
        Ur <- (Ur * rep(Dsc, each = nrow(Ur))) %*% W; Dsc <- rep(1, ncol(W))
        U <- cbind(Ur, Un); D <- rep(1, ncol(U))
      }
      nf <- ncol(Un)
      if (nf) { xf <- X %*% Un; colnames(xf) <- paste0(sm$label, ".lin", seq_len(nf)); fixed[[length(fixed) + 1]] <- xf }
      Xr <- (X %*% Ur) * rep(Dsc, each = nrow(X)); colnames(Xr) <- paste0(sm$label, ".b", seq_len(ncol(Xr)))
      smooths[[length(smooths) + 1]] <- list(label = sm$label, sm = sm, trans.U = U, trans.D = D, rind = seq_len(ncol(Ur)), Xr = Xr,
                                             nfix = nf, fixnames = if (nf) colnames(xf) else character(0), block = 1,
                                             rcols = seq_len(ncol(Ur)), first = TRUE, penalties = P)
      next
    }
    r2 <- sl_smooth2random(sm)
    nf <- if (is.null(r2$Xf)) 0L else ncol(r2$Xf)
    if (nf) { xf <- r2$Xf; colnames(xf) <- paste0(sm$label, ".lin", seq_len(nf)); fixed[[length(fixed) + 1]] <- xf }
    rblk <- split(r2$rind, rep(seq_along(r2$rand), vapply(r2$rand, ncol, 0L)))
    for (j in seq_along(r2$rand)) {
      Xr <- r2$rand[[j]]; colnames(Xr) <- paste0(sm$label, if (length(r2$rand) > 1) paste0(".r", j) else "", ".b", seq_len(ncol(Xr)))
      smooths[[length(smooths) + 1]] <- list(label = sm$label, sm = sm, trans.U = r2$trans.U, trans.D = r2$trans.D,
                                             rind = r2$rind, Xr = Xr, nfix = nf, fixnames = if (nf) colnames(xf) else character(0),
                                             block = j, rcols = rblk[[j]], first = (j == 1))
    }
    if (!length(r2$rand)) smooths[[length(smooths) + 1]] <- list(label = sm$label, sm = sm, trans.U = r2$trans.U, trans.D = r2$trans.D,
                                                                 rind = integer(0), Xr = NULL, nfix = nf, fixnames = if (nf) colnames(xf) else character(0), first = TRUE)
  }
  if (select) {        # null-space penalty (mgcv's select = TRUE): the unpenalized columns become a penalized block
    s0 <- smooths[[1]]
    if (s0$nfix > 0) {
      St <- Reduce(`+`, lapply(sm$S, function(Sj) Sj / max(abs(Sj))))
      es <- eigen((St + t(St)) / 2, symmetric = TRUE)
      Un <- es$vectors[, es$values < max(es$values) * .Machine$double.eps^0.66, drop = FALSE]
      ktot <- ncol(sm$X); fixpos <- setdiff(seq_len(ktot), s0$rind)
      U0 <- if (is.null(s0$trans.U)) diag(ktot) else s0$trans.U; D0 <- if (is.null(s0$trans.D)) rep(1, ktot) else s0$trans.D
      Mf <- U0[, fixpos, drop = FALSE] * rep(D0[fixpos], each = ktot)
      if (ncol(Un) == length(fixpos)) {
        post <- solve(crossprod(Un, Mf))        # coefficients c = A b_f have penalty c'c, A = Un' M_f
        Xn <- fixed[[length(fixed)]] %*% post; colnames(Xn) <- paste0(sm$label, ".null", seq_len(ncol(Xn)))
        fixed[[length(fixed)]] <- NULL
        for (j in seq_along(smooths)) { smooths[[j]]$nfix <- 0L; smooths[[j]]$fixnames <- character(0) }
        smooths[[length(smooths) + 1]] <- list(label = sm$label, sm = sm, trans.U = s0$trans.U, trans.D = s0$trans.D, rind = s0$rind,
                                               Xr = Xn, nfix = 0L, fixnames = character(0), block = length(smooths) + 1, rcols = fixpos,
                                               post = post, first = FALSE)
      }
    }
  }
  list(smooths = smooths, fixed = fixed)
}

# Discretized covariates for one smooth (large data; as mgcv's bam(discrete = TRUE)): each numeric variable is
# rounded to an equal-spaced grid (1000 values for one-variable smooths, 200 per axis for two, 40 for more),
# so the basis has few distinct rows; returns the binned data and a key of distinct rows, or NULL when the
# smooth gains nothing (few rows, a numeric by-variable, non-numeric covariates).
discretize_smooth <- function(spec, d, discrete) {
  vars <- spec$term; byv <- if (!is.null(spec$by) && spec$by != "NA") spec$by else NULL
  if (!all(vars %in% names(d)) || (!is.null(byv) && is.numeric(d[[byv]]))) return(NULL)
  if (!all(vapply(vars, function(v) is.numeric(d[[v]]) && !is.matrix(d[[v]]), NA))) return(NULL)
  nb <- if (is.numeric(discrete) && !is.na(discrete[1]) && discrete[1] > 1) rep(discrete[1], length(vars)) else
    rep(c(1000, 200, 40)[min(length(vars), 3)], length(vars))
  db <- d; key <- 0; mult <- 1
  for (j in seq_along(vars)) { x <- d[[vars[j]]]; r <- range(x, finite = TRUE)
    code <- if (diff(r) > 0) { h <- diff(r) / (nb[j] - 1); round((x - r[1]) / h) } else rep(0, length(x))
    few <- length(unique(x[seq_len(min(length(x), 4L * nb[j]))])) <= nb[j] && length(unique(x)) <= nb[j]
    if (!few && diff(r) > 0) db[[vars[j]]] <- r[1] + code * h
    else { u <- sort(unique(x)); code <- match(x, u) - 1; nb[j] <- length(u) }   # few distinct values: keep them exactly
    key <- key + mult * code; mult <- mult * (nb[j] + 1) }
  if (!is.null(byv)) key <- key + mult * (as.integer(factor(d[[byv]])) - 1)
  uk <- unique(key)
  if (length(uk) > 0.5 * nrow(d)) return(NULL)
  list(data = db, key = key, ukey = uk)
}

# smoothCon on distinct rows with each row's count: the default sum-to-zero constraint is the count-weighted
# column mean (the column mean over the full data)
smooth_con_counts <- function(spec, du, cnt) sl_smoothCon(spec, du, cnt = cnt)

build_rhs <- function(pieces) {
  if (!length(pieces)) return("1")
  s <- vapply(seq_along(pieces), function(i) {
    p <- pieces[[i]]; txt <- paste(deparse(p$expr, width.cutoff = 500L, backtick = TRUE), collapse = " ")
    if (p$sign < 0) paste("-", txt) else if (i == 1) txt else paste("+", txt) }, "")
  s <- paste(s, collapse = " ")
  if (startsWith(s, "-")) s <- paste("1", s)
  s
}

# rows used, response, fixed design, random-effects terms
# any infinite value among the rows not dropped: a finite sum settles it without a pass that allocates (integers
# and logicals cannot be infinite); an infinite or NaN sum, or overflow, falls back to the elementwise check
has_inf <- function(v, drop = NULL) {
  v <- unclass(v)
  if (is.integer(v) || is.logical(v)) return(FALSE)
  if (!is.null(drop) && !any(drop)) drop <- NULL
  if (is.null(drop)) { if (is.finite(sum(v))) return(FALSE); return(any(is.infinite(v))) }
  v <- v[!drop]; is.finite(sum(v)) || return(any(is.infinite(v))); FALSE
}

build_frame <- function(formula, data, family, weights = NULL, offset = NULL, contrasts = NULL, env = environment(formula), extra_vars = character(0),
                        select = FALSE, discrete = FALSE) {
  if (is.null(env)) env <- parent.frame()
  if (!inherits(formula, "formula") || length(formula) != 3) stop("formula must be two-sided")
  if (missing(data) || is.null(data)) data <- environment(formula)
  pieces <- rhs_terms(formula[[3]])
  is_re <- vapply(pieces, function(p) is_re_term(p$expr), NA)
  is_sm <- vapply(pieces, function(p) is_smooth_term(p$expr), NA)
  if (any(is_re & vapply(pieces, function(p) p$sign < 0, NA))) stop("random-effects terms cannot be subtracted")
  re_specs <- expand_re_specs(lapply(pieces[is_re], function(p) parse_re(p$expr)))
  sm_calls <- lapply(pieces[is_sm], function(p) p$expr)
  fixed_rhs <- build_rhs(pieces[!is_re & !is_sm])
  fixed_f <- stats::as.formula(paste(paste(deparse(formula[[2]], width.cutoff = 500L, backtick = TRUE), collapse = " "), "~", fixed_rhs), env = env)

  # rows: complete cases over every variable the model uses
  vars <- unique(c(all.vars(fixed_f), unlist(lapply(re_specs, function(r) c(all.vars(r$lhs), all.vars(r$group)))),
                   unlist(lapply(sm_calls, all.vars)), extra_vars))
  # a response's own missing-value code (Surv(lower, upper, type = "interval2") marks censoring with NA)
  # is judged on the evaluated response, not on its variables
  lhs_only <- character(0); yna <- NULL
  if (length(fixed_f) == 3 && is.data.frame(data)) {
    rv <- unique(c(all.vars(fixed_f[[3]]), unlist(lapply(re_specs, function(r) c(all.vars(r$lhs), all.vars(r$group)))),
                   unlist(lapply(sm_calls, all.vars)), extra_vars))
    lhs_only <- setdiff(all.vars(fixed_f[[2]]), rv)
    if (length(lhs_only)) {
      yv <- tryCatch(eval(fixed_f[[2]], data, env), error = function(e) NULL)
      if (!is.null(yv) && NROW(yv) == nrow(data)) {
        yna <- if (is.matrix(yv)) rowSums(is.na(unclass(yv))) > 0 else is.na(yv)
        if (is.numeric(yv) && !inherits(yv, "Surv") && has_inf(yv, yna))
          stop("infinite values in the response ", deparse(fixed_f[[2]]), " (", sum(is.infinite(yv[!yna])), " value(s)); remove or recode them", call. = FALSE)
      }
      else lhs_only <- character(0)
    }
  }
  vars_cc <- setdiff(vars, lhs_only)
  if (is.data.frame(data)) {
    n0 <- nrow(data)
    # constants of the formula's environment (pi, a scalar k in I(x^k)) are not variables: only data columns and
    # vectors with one value per row take part in the complete-case rule
    vars_cc <- vars_cc[vapply(vars_cc, function(v) v %in% names(data) || {
      o <- tryCatch(get(v, envir = env), error = function(e) NULL); !is.null(o) && !is.function(o) && NROW(o) == n0 }, logical(1))]
    # every variable a column of data (the usual case): the columns themselves, without a model frame
    av <- if (length(vars_cc) && all(vars_cc %in% names(data))) .subset(data, vars_cc)
          else as.list(stats::model.frame(stats::reformulate(if (length(vars_cc)) paste0("`", vars_cc, "`") else "1", env = env),
                                          data = data, na.action = stats::na.pass))
  } else stop("data must be a data frame")
  ok <- if (!length(av) || !any(vapply(av, anyNA, NA, recursive = TRUE))) rep(TRUE, n0) else do.call(stats::complete.cases, unname(av))
  if (!is.null(yna)) ok <- ok & !yna
  # infinite values are errors, not missing values (as lm): a fit would otherwise return NaN estimates
  drop_rows <- if (all(ok)) NULL else !ok
  inf_v <- names(av)[vapply(av, function(v) is.numeric(v) && has_inf(v, drop_rows), logical(1))]
  if (length(inf_v)) stop("infinite values in ", paste(gsub("`", "", inf_v), collapse = ", "), " (", 
                          sum(vapply(av[inf_v], function(v) { v <- unclass(v); if (is.matrix(v)) sum(rowSums(is.infinite(v[ok, , drop = FALSE])) > 0) else sum(is.infinite(v[ok])) }, 0)),
                          " row(s)); remove or recode them", call. = FALSE)
  # rows with zero weight carry no information: they are left out like incomplete rows, so the fit equals the fit
  # without them (as lm, which also leaves them out of the residual degrees of freedom)
  if (!is.null(weights)) { if (length(weights) != n0) stop("weights must have one value per row of data"); ok <- ok & !is.na(weights) & weights != 0 }
  if (!is.null(offset)) { if (length(offset) != n0) stop("offset must have one value per row of data"); ok <- ok & !is.na(offset) }
  keepv <- intersect(names(data), vars)
  d <- if (all(ok)) data[, keepv, drop = FALSE] else data[ok, keepv, drop = FALSE]
  for (v in names(d)) if (is.factor(d[[v]]) && any(tabulate(as.integer(d[[v]]), nlevels(d[[v]])) == 0L)) d[[v]] <- droplevels(d[[v]])
  rows <- which(ok); n <- nrow(d)
  if (n == 0) stop("no complete observations")

  # fixed part
  # the rows are complete in every variable already; a transformation can still make a missing value (log of a
  # negative number), which the design or the response then shows
  mfx <- stats::model.frame(fixed_f, data = d, na.action = stats::na.pass, drop.unused.levels = TRUE)
  tt <- attr(mfx, "terms")
  X <- stats::model.matrix(tt, mfx, contrasts.arg = contrasts)
  if (anyNA(X) || (attr(tt, "response") > 0 && anyNA(unclass(mfx[[1L]]))) || anyNA(stats::model.offset(mfx))) stop("missing values in object")
  off <- stats::model.offset(mfx); off <- if (is.null(off)) rep(0, n) else as.numeric(off)
  if (!is.null(offset)) off <- off + as.numeric(offset[rows])
  yr <- if (attr(tt, "response") > 0) mfx[[1L]] else NULL
  w <- if (is.null(weights)) NULL else as.numeric(weights[rows])
  if (!is.null(w) && any(w < 0)) stop("negative weights")

  # smooths: basis split into an unpenalized part (added to X) and a penalized part (random effect)
  smooths <- list(); sm_X <- list()
  sml <- list(); skey <- list(); suniq <- list()
  specs <- lapply(sm_calls, function(sc) sl_eval_spec(sc, d, env))
  # smooths that share a variable need mgcv's side constraints on full-length designs
  svars <- lapply(specs, function(sp) c(sp$term, if (!is.null(sp$by) && sp$by != "NA") sp$by))
  shared <- length(specs) > 1 && anyDuplicated(unlist(lapply(svars, unique))) > 0
  for (spec in specs) {
    db <- d; key <- NULL; uq <- NULL
    if (!isFALSE(discrete)) { dz <- discretize_smooth(spec, d, discrete); if (!is.null(dz)) { db <- dz$data; key <- dz$key; ukey <- dz$ukey } }
    if (!is.null(key) && !shared && !select && !inherits(spec, "t2.smooth.spec") && !(inherits(spec, "tensor.smooth.spec") && any(spec$mc)) &&
        !isTRUE(getOption("omnireg.discrete_full"))) {
      # build on the distinct rows only, with the sum-to-zero constraint weighted by the row counts: the same
      # penalized space and constraint as mgcv's basis on the full binned data (the unpenalized columns can be a
      # different but equivalent parametrization, which leaves the fit unchanged). Not for select = TRUE or t2(),
      # whose penalties depend on that parametrization, nor for ti() margins (constrained inside mgcv's constructor)
      idx <- match(key, ukey); first <- which(!duplicated(idx)); cnt <- tabulate(idx, length(first))
      s1 <- smooth_con_counts(spec, db[first, , drop = FALSE], cnt)
      uq <- idx
    } else s1 <- sl_smoothCon(spec, db)
    sml <- c(sml, s1); skey <- c(skey, rep(list(key), length(s1))); suniq <- c(suniq, rep(list(uq), length(s1)))
  }
  # identifiability of nested smooths (s(x) + te(x, z), ...): mgcv's side constraints delete the aliased coefficients
  if (length(sml) > 1 && (shared || all(vapply(suniq, is.null, NA)))) sml <- sl_gam_side(sml, X, tol = .Machine$double.eps^0.5)
  for (j in seq_along(sml)) {
    sb <- smooth_blocks(sml[[j]], d, select)
    if (!is.null(suniq[[j]])) {                    # built on distinct rows: expand to the data rows
      idx <- suniq[[j]]
      sb$smooths <- lapply(sb$smooths, function(b) { if (!is.null(b$Xr)) { b$ridx <- idx; b$Xu <- unname(b$Xr); b$Xr <- b$Xr[idx, , drop = FALSE] }; b })
      sb$fixed <- lapply(sb$fixed, function(xf) xf[idx, , drop = FALSE])
    } else if (!is.null(skey[[j]])) {              # discretized: each block's distinct rows and the row map
      idx <- match(skey[[j]], unique(skey[[j]])); first <- !duplicated(idx)
      sb$smooths <- lapply(sb$smooths, function(b) { if (!is.null(b$Xr)) { b$ridx <- idx; b$Xu <- unname(b$Xr[first, , drop = FALSE][order(idx[first]), , drop = FALSE]) }; b })
    }
    smooths <- c(smooths, sb$smooths); sm_X <- c(sm_X, sb$fixed)
  }
  if (length(sm_X)) X <- cbind(X, do.call(cbind, sm_X))

  # rank deficiency: drop aliased fixed-effects columns (coef() reports them as NA, in the original column order)
  dropped <- character(0); xnames_all <- colnames(X)
  if (ncol(X)) {
    if (nrow(X) > 5000) {                       # rank from the scaled cross-product (cheap for tall X)
      XtX <- crossprod(X); sc <- sqrt(pmax(diag(XtX), 1e-300)); qx <- qr(XtX / tcrossprod(sc), tol = 1e-9)
    } else qx <- qr(X, tol = 1e-7)
    if (qx$rank < ncol(X)) {
      keep <- sort(qx$pivot[seq_len(qx$rank)]); dropped <- colnames(X)[-keep]
      asg <- attr(X, "assign"); ctr <- attr(X, "contrasts")
      X <- X[, keep, drop = FALSE]; attr(X, "assign") <- asg[keep]; attr(X, "contrasts") <- ctr
      message("fixed-effect model matrix is rank deficient; dropping ", length(dropped), " column(s): ", paste(dropped, collapse = ", "))
    }
  }

  # random-effects terms (formula terms, then smooth blocks)
  re <- build_re_terms(re_specs, d, env)
  for (j in seq_along(smooths)) {
    s <- smooths[[j]]; if (is.null(s$Xr)) next
    re[[length(re) + 1]] <- list(kind = "smooth", group = if (!is.null(s$block) && s$block > 1) paste0(s$label, ".r", s$block) else s$label,
                                 group_expr = NULL, lhs = NULL, lhs_info = NULL,
                                 structure = if (is.null(s$penalties)) "homdiag" else "penalty", args = list(P = s$penalties),
                                 codes = integer(n), levels = s$label, Xt = s$Xr, smooth = j, ridx = s$ridx, Xu = s$Xu)
  }

  list(formula = formula, fixed_formula = fixed_f, terms = tt, xlevels = stats::.getXlevels(tt, mfx),
       contrasts = attr(X, "contrasts"), X = X, assign = attr(X, "assign"), yr = yr, weights = w, offset = off,
       re = re, smooths = smooths, data = d, data_orig = data, rows = rows, n = n, dropped = dropped, xnames_all = xnames_all, env = env)
}

# 0-based integer codes and labels for a grouping expression (a, a:b, a:b:c, ...); interactions
# are coded from the combinations that occur, never from the full product of levels.
group_codes <- function(expr, fr, levels_from = NULL) {
  flat <- function(e) if (is.call(e) && identical(e[[1]], as.name(":"))) c(flat(e[[2]]), flat(e[[3]])) else list(e)
  as_codes <- function(f) {
    if (is.factor(f)) {
      cd <- as.integer(f); lv <- levels(f); used <- tabulate(cd, length(lv)) > 0L
      if (!all(used)) { map <- cumsum(used); cd <- map[cd]; lv <- lv[used] }
      list(cd = cd, lv = lv)
    } else { u <- sort(unique(f)); list(cd = match(f, u), lv = as.character(u)) }
  }
  fs <- lapply(flat(expr), function(e) as_codes(eval(e, fr, environment())))
  if (length(fs) == 1L) return(list(codes = fs[[1]]$cd - 1L, levels = fs[[1]]$lv))
  code <- as.numeric(fs[[1]]$cd - 1L)
  for (j in 2:length(fs)) code <- code * length(fs[[j]]$lv) + (fs[[j]]$cd - 1L)
  u <- sort(unique(code)); rep_row <- match(u, code)
  list(codes = match(code, u) - 1L,
       levels = do.call(paste, c(lapply(fs, function(f) f$lv[f$cd[rep_row]]), sep = ":")))
}

# labels of a grouping expression in new data (for prediction)
group_labels <- function(expr, nd) {
  flat <- function(e) if (is.call(e) && identical(e[[1]], as.name(":"))) c(flat(e[[2]]), flat(e[[3]])) else list(e)
  vals <- lapply(flat(expr), function(e) as.character(eval(e, nd, environment())))
  do.call(paste, c(vals, sep = ":"))
}
