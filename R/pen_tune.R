# Penalty selection for penalized fits.
#
# O'Connell's procedure ("The target and stability of cross-validated lasso"): the curves of many
# K-fold partitions are averaged before minimizing, the full data are refitted at the minimizing
# penalty times a_K = sqrt((K - 1) / K), and the number of partitions is chosen by the sequential
# rule that certifies, coefficient by coefficient, that a fresh analysis of the same data would
# report the same status. This file carries his cvlambda package's procedure and diagnostics on
# omnireg's engine (src/pen_cv.h). Equation names refer to the paper.
#
# Ordinary (repeated) K-fold cross-validation with the minimum and one-standard-error rules is
# here too, for penalties and families outside the procedure's theory.

# ------------------------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------------------------

# A path from the engine as an object: coefficients (rows: predictors, linear predictor by linear
# predictor), intercepts, penalties, fraction of deviance explained.
pen_path <- function(x, y, w, off, sp, lambda = NULL, nlambda = 100, lambda_min_ratio = NULL, extra = list(),
                     warm = NULL, nresp = 1L, vnames = NULL, lpnames = NULL) {
  res <- pen_run(x, y, w, off, sp, lambda, nlambda, lambda_min_ratio, extra, warm, nresp)
  as_pen_path(res, ncol(x), vnames %||% pen_colnames(x), lpnames, sum(w))
}

pen_colnames <- function(x) colnames(x) %||% paste0("V", seq_len(ncol(x)))

as_pen_path <- function(res, p, vnames, lpnames = NULL, sw = 1) {
  L <- length(res$lambda)
  nlp <- nrow(res$a0)
  rn <- if (nlp == 1) vnames else paste0(rep(lpnames %||% paste0("lp", seq_len(nlp)), each = p), ":", rep(vnames, nlp))
  sn <- paste0("s", seq_len(L) - 1)
  beta <- csc_new(res$beta_i, res$beta_p, res$beta_x, c(p * nlp, L), list(rn, sn))
  a0 <- if (nlp == 1) stats::setNames(as.numeric(res$a0[1, ]), sn) else matrix(res$a0, nlp, L, dimnames = list(lpnames, sn))
  if (res$err != 0)
    warning("path stopped at penalty ", -res$err, ": ", res$msg, "; solutions for larger penalties are returned", call. = FALSE)
  list(a0 = a0, beta = beta, lambda = res$lambda, dev.ratio = res$dev.ratio, df = res$df, nulldev = res$nulldev * sw,
       npasses = res$npasses, err = res$err, nlp = nlp, p = p, usable = res$usable)
}

path_subset <- function(f, k) {
  f$beta <- csc_cols(f$beta, k)
  f$a0 <- if (is.matrix(f$a0)) f$a0[, k, drop = FALSE] else f$a0[k]
  f$lambda <- f$lambda[k]; f$df <- f$df[k]; f$dev.ratio <- f$dev.ratio[k]
  f
}

# intercepts of the k-th fit of a path (one, or one per linear predictor)
a0_at <- function(f, k) if (is.matrix(f$a0)) f$a0[, k] else f$a0[[k]]

# Coefficients (intercepts first) at penalties s: a penalty between two fits of the path takes the
# combination of their coefficients that is linear in the penalty; one outside the path takes the
# nearest end.
interp_coef <- function(object, s) {
  nbeta <- if (is.matrix(object$a0)) {
    a0 <- object$a0
    rownames(a0) <- paste0(rownames(a0), ":(Intercept)")
    rbind(a0, as.matrix(object$beta))
  } else rbind(`(Intercept)` = object$a0, as.matrix(object$beta))
  if (is.null(s)) return(nbeta)
  lam <- object$lambda
  k <- length(lam)
  out <- matrix(0, nrow(nbeta), length(s), dimnames = list(rownames(nbeta), paste0("s", seq_along(s))))
  for (t in seq_along(s)) {
    v <- min(max(s[t], lam[k]), lam[1])
    up <- max(which(lam >= v))                 # the penalties decrease along the path
    dn <- min(k, up + 1L)
    wt <- if (dn == up || lam[up] == lam[dn]) 1 else (v - lam[dn]) / (lam[up] - lam[dn])
    out[, t] <- wt * nbeta[, up] + (1 - wt) * nbeta[, dn]
  }
  out
}

# status[j, k]: coefficient j is nonzero in the fit of column k of a path
status_matrix <- function(path) csc_status(path$beta)

pen_threads <- function(nthreads = NULL) {
  k <- nthreads %||% getOption("omnireg.threads", physical_cores())
  if (is.null(k) || is.na(k) || k < 1) 1L else as.integer(k)
}

pen_with_seed <- function(seed, expr) {
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = genv)
          else if (exists(".Random.seed", envir = genv, inherits = FALSE)) rm(".Random.seed", envir = genv))
  set.seed(seed)
  expr
}

# ------------------------------------------------------------------------------------------------
# Partitions
# ------------------------------------------------------------------------------------------------

check_foldid <- function(foldid, n) {
  foldid <- as.matrix(foldid)
  if (nrow(foldid) != n) stop("foldid must have one row per observation")
  if (anyNA(foldid)) stop("foldid has missing values")
  nk <- apply(foldid, 2, function(f) length(unique(f)))
  if (any(nk != nk[1]) || nk[1] < 2) stop("every column of foldid must use the same number (at least 2) of folds")
  if (any(apply(foldid, 2, function(f) !setequal(unique(f), seq_len(nk[1]))))) stop("fold labels must be 1, ..., K")
  storage.mode(foldid) <- "integer"
  foldid
}

# A function drawing k partitions: balanced folds, within strata, or of whole groups.
fold_drawer <- function(n, K, classes, y01, groups, stratify) {
  strata <- integer(0)
  if (is.null(stratify)) stratify <- FALSE
  if (length(stratify) == 1 && is.logical(stratify)) {
    if (isTRUE(stratify)) {
      if (!classes) stop("stratify = TRUE needs a binary or categorical outcome; give a vector of strata")
      if (!is.null(groups)) stop("with groups, give stratify as a vector of strata constant within groups")
      strata <- as.integer(y01)
    }
  } else {
    if (length(stratify) != n || anyNA(stratify)) stop("stratify must be TRUE, FALSE or one stratum per observation")
    strata <- as.integer(factor(stratify)) - 1L
  }
  if (is.null(groups)) {
    if (length(strata) && any(table(strata) < K)) warning("some strata have fewer observations than folds", call. = FALSE)
    return(function(k) pen_folds_cpp(n, as.integer(K), as.integer(k), strata))
  }
  if (length(groups) != n || anyNA(groups)) stop("groups must have one non-missing value per observation")
  g <- as.integer(factor(groups))
  G <- max(g)
  if (G < K) stop("there are fewer groups (", G, ") than folds")
  sg <- integer(0)
  if (length(strata)) {
    sg <- tapply(strata, g, function(s) if (length(unique(s)) == 1) s[1] else NA_integer_)
    if (anyNA(sg)) stop("strata must be constant within groups")
    sg <- as.integer(sg)
  }
  function(k) {
    f <- pen_folds_cpp(G, as.integer(K), as.integer(k), sg)
    f[g, , drop = FALSE]
  }
}

# Each training set needs at least two observations with positive weight in each class.
check_classes <- function(y01, w, foldid) {
  nc <- max(y01) + 1
  for (r in seq_len(ncol(foldid))) for (k in unique(foldid[, r])) {
    tr <- foldid[, r] != k & w > 0
    cnt <- tabulate(y01[tr] + 1, nc)
    if (min(cnt) < 2)
      stop("the training set of partition ", r, ", fold ", k, " has ", min(cnt), " observation(s) in one class; ",
           "there are too few events for this many folds (stratify = TRUE keeps the classes balanced across folds)")
  }
}

# ------------------------------------------------------------------------------------------------
# O'Connell's procedure
# ------------------------------------------------------------------------------------------------

# x: predictor matrix (dense or dgCMatrix); resp: list(y, off, classes) with y numeric (0/1 for
# binomial; squared error: any offset already taken out of y), off numeric(0) or an offset; w:
# weights; sp: engine settings (pen_settings). Returns the tuning object.
pen_oconnell <- function(x, resp, w, sp, nfolds = 2, nrep = 20, certify = TRUE, eta = 0.1, gamma = 0.05, budget = 640,
                         vars = NULL, candidates = NULL, at = NULL, lambda = NULL, nlambda = 100, lambda_min_ratio = NULL,
                         foldid = NULL, groups = NULL, stratify = FALSE, nthreads = NULL, nsim = 5000, vnames = NULL) {
  n <- nrow(x); p <- ncol(x)
  vnames <- vnames %||% pen_colnames(x)
  nthreads <- pen_threads(nthreads)
  if (!is.numeric(eta) || length(eta) != 1 || !(eta > 0 && eta < 0.5)) stop("eta must be in (0, 0.5)")
  if (!is.numeric(gamma) || length(gamma) != 1 || !(gamma > 0 && gamma < 1)) stop("gamma must be in (0, 1)")
  if (isTRUE(sp$alpha == 0)) stop("O'Connell's procedure is for the lasso and elastic net (alpha > 0); use tune = reg_tune(\"cv\") for ridge")
  if (any(is.finite(sp$lower)) || any(is.finite(sp$upper)))
    stop("coefficient limits are not covered by O'Connell's procedure; use tune = reg_tune(\"cv\")")
  qeta <- (1 - sqrt(1 - 2 * eta)) / 2
  if (!is.null(at) && (!is.numeric(at) || anyNA(at) || any(at <= 0))) stop("at must be positive penalties")
  y <- resp$y; off <- resp$off %||% numeric(0)
  binom <- sp$family == 1L

  # partitions
  fixed <- !is.null(foldid)
  if (fixed) {
    foldid <- check_foldid(foldid, n)
    nfolds <- max(foldid); nrep <- ncol(foldid)
    looks <- nrep; budget <- nrep
  } else {
    if (length(nfolds) != 1 || nfolds != round(nfolds) || nfolds < 2 || nfolds > n)
      stop("nfolds must be a whole number between 2 and the number of observations")
    if (length(nrep) != 1 || nrep != round(nrep) || nrep < 1) stop("nrep must be a whole number of at least 1")
    draw <- fold_drawer(n, nfolds, binom, y, groups, stratify)
    if (certify) {
      if (length(budget) != 1 || budget < nrep) stop("budget must be at least nrep")
      looks <- nrep * 2^(0:floor(log2(budget / nrep)))
    } else {
      looks <- nrep; budget <- nrep
    }
  }
  a <- sqrt((nfolds - 1) / nfolds)

  # the full-data path sets the grid; the path at a_K times the grid holds the model reported at
  # each grid point and, through its knots, the coefficients' status boundaries
  fit_engine <- function(lam, warm = NULL, spec = sp, nl = nlambda, lmr = lambda_min_ratio)
    pen_path(x, y, w, off, spec, lam, nl, lmr, warm = warm, vnames = vnames)
  if (is.null(lambda)) {
    if (nlambda < 3) stop("nlambda must be at least 3")
    full <- fit_engine(NULL)
  } else {
    lambda <- sort(unique(as.numeric(lambda)), decreasing = TRUE)
    if (length(lambda) < 2 || anyNA(lambda) || any(lambda < 0)) stop("the penalty grid needs at least two distinct nonnegative values")
    full <- fit_engine(lambda)
  }
  lambda <- full$lambda
  L <- length(lambda)
  if (L < 2) stop("the full-data path has fewer than two penalties")
  path <- suppressWarnings(fit_engine(a * lambda))
  if (path$err != 0)
    warning("the full-data path at the corrected penalties stopped early; penalties beyond it are excluded from the search", call. = FALSE)
  ok_path <- seq_len(L) <= ncol(path$beta)
  st <- matrix(FALSE, nrow(path$beta), L)
  st[, seq_len(ncol(path$beta))] <- status_matrix(path)
  rownames(st) <- vnames
  q <- length(vnames)
  pen <- !sp$exclude & sp$pf > 0
  vars <- resolve_vars(vars, vnames, q)
  cand <- resolve_candidates(candidates, lambda)
  bnd <- find_boundaries(lambda, a, x, y, off, w, sp, ok_path, nthreads = nthreads)
  nb <- nrow(bnd)

  warns <- c(maxit = 0, short = 0)
  run <- function(f, pts, grid = lambda, spec = sp, cache = NULL) {
    if (binom) check_classes(y, w, f)
    cv <- pen_cv_curves_cpp(x, y, w, spec, f, grid, nthreads, FALSE, off, pts, cache)
    warns["maxit"] <<- warns["maxit"] + sum(cv$maxit)
    warns["short"] <<- warns["short"] + sum(cv$short)
    cv
  }
  curves <- matrix(numeric(0), 0, L)
  slopes <- matrix(numeric(0), 0, nb)
  allfold <- matrix(integer(0), n, 0)
  # two folds, squared error: the full-data sums and cross-products are shared by every call below; the
  # partitions' own sums are kept only during the search, which evaluates the same partitions repeatedly
  bcache <- pen_block_cache_new(); pen_block_cache_keep(bcache, FALSE)
  add <- function(f, need) {
    cv <- run(f, bnd$b[need], cache = bcache)
    sl <- matrix(NA_real_, ncol(f), nb)
    if (length(need)) sl[, need] <- cv$slopes
    curves <<- rbind(curves, cv$curves)
    slopes <<- rbind(slopes, sl)
    allfold <<- cbind(allfold, f)
  }
  searchable <- function() colSums(is.na(curves)) == 0 & ok_path
  argmin <- function(ok) {
    cm <- colMeans(curves); cm[!ok] <- Inf
    if (all(!is.finite(cm))) stop("no penalty on the grid has a complete curve")
    which.min(cm)
  }
  in_search <- function(ok) {
    lo <- lambda[max(which(ok))]; hi <- lambda[min(which(ok))]
    bnd$b >= lo & bnd$b <= hi
  }

  # Sequential looks. Within one minimum: the slopes at the boundaries and eq. (R-rule). Between
  # minima: the candidates fixed after the previous look are compared with the minimizer on the
  # curves drawn since (certify_competition).
  Rcert <- rep(NA_real_, q)
  target <- integer(0)
  looklog <- data.frame(look = integer(0), partitions = integer(0), certified = integer(0), remaining = integer(0),
                        candidates = integer(0), settled = logical(0))
  comp_cert <- NULL
  pend <- list(w = NA_integer_, K = integer(0))
  single <- fixed || length(looks) == 1
  i <- 1
  prev <- 0L
  need <- seq_len(nb)
  repeat {
    k_new <- if (i == 1) looks[1] else looks[i] - ncol(allfold)
    add(if (fixed) foldid else draw(k_new), need)
    ok <- searchable()
    hasb <- tabulate(bnd$var[in_search(ok)], q) > 0
    target <- vars[hasb[vars] & pen[vars]]
    todo <- target[is.na(Rcert[target])]
    if (length(todo)) Rcert[todo] <- certify_look(slopes, bnd, todo, gamma * 2^-i, looks, max(looks), qeta)
    left <- target[is.na(Rcert[target])]
    r <- nrow(curves)
    if (is.null(comp_cert)) {
      if (single) {
        # one look: candidates from the first half of the partitions, bounds from the second
        h <- r %/% 2
        if (h >= 5)
          comp_cert <- certify_competition(curves[(h + 1):r, , drop = FALSE], competing_set(curves[seq_len(h), , drop = FALSE], ok, st, cand),
                                           gamma / 2, eta, looks, max(looks), lambda)
      } else if (length(pend$K)) {
        comp_cert <- certify_competition(curves[(prev + 1L):r, , drop = FALSE], pend, gamma * 2^-i, eta, looks, max(looks), lambda)
      }
      if (!is.null(comp_cert)) comp_cert$look <- i
      pend <- competing_set(curves, ok, st, cand)
    }
    pending <- is.null(comp_cert) && length(pend$K) > 0
    looklog[nrow(looklog) + 1, ] <- list(i, r, sum(!is.na(Rcert[target])), length(left),
                                         if (is.null(comp_cert)) length(pend$K) else length(comp_cert$K), !pending)
    if (fixed || (!length(left) && !pending) || i >= length(looks)) break
    i <- i + 1
    prev <- r
    need <- which(bnd$var %in% left)
  }
  # at least as many partitions as the largest certified requirement
  needR <- max(c(nrow(curves), Rcert[target], comp_cert$R), na.rm = TRUE)
  if (!fixed && needR > nrow(curves)) {
    left <- target[is.na(Rcert[target])]
    add(draw(needR - nrow(curves)), which(bnd$var %in% left))
  }

  # The search: over the interval the grid spans, on the grid refined around the minimum
  # (search_mesh), with curves at the refined penalties solved to high accuracy. lambda-hat
  # minimizes the averaged curve over this search set; ties go to the larger penalty.
  ok <- searchable()
  kgrid <- argmin(ok)
  okk <- which(ok)
  R <- nrow(curves)
  cvm <- colMeans(curves)
  # GLMs on dense data: each fit predicted from the exact fits before it and solved to rounding
  # accuracy by Newton's method on its free set (polish); the squared-error lasso with at least as many
  # training rows as predictors: the exact path; other squared-error and sparse problems: a strict
  # threshold
  strict <- sp
  if (inherits(x, "sparseMatrix") || sp$family == 0L) strict$thresh <- min(sp$thresh, 1e-14) else strict$polish <- TRUE
  # each fold fit starts from the full-data fit at the largest penalty asked for; the partitions' fold-block
  # sums (two folds, squared error) are kept from one round of the search to the next
  pen_block_cache_keep(bcache, TRUE)
  evaluate <- function(pts) {
    spec <- strict
    if (!(sp$family %in% c(4L, 5L, 6L))) spec$warm <- as.numeric(interp_coef(full, max(pts))[, 1])
    run(allfold, pts, max(pts), spec, bcache)
  }
  live <- in_search(ok)
  mesh <- search_mesh(evaluate, lambda, cvm, okk, kgrid, R, extra = bnd$b[live])
  lamS <- lambda[okk]
  CS <- curves[, okk, drop = FALSE]
  slaw <- NULL
  if (!is.null(mesh)) {
    outside <- !(lamS >= min(mesh$lambda) & lamS <= max(mesh$lambda))
    lamS <- c(lamS[outside], mesh$lambda)
    CS <- cbind(CS[, outside, drop = FALSE], mesh$values)
    o <- order(-lamS); lamS <- lamS[o]; CS <- CS[, o, drop = FALSE]
    slaw <- data.frame(lambda = mesh$lambda, mean.slope = mesh$mean.slope, sd.slope = mesh$sd.slope, prob = mesh$cdf)
  }
  spath <- suppressWarnings(fit_engine(a * lamS))
  if (ncol(spath$beta) < length(lamS)) {
    lamS <- lamS[seq_len(ncol(spath$beta))]; CS <- CS[, seq_len(ncol(spath$beta)), drop = FALSE]
  }
  dimnames(CS) <- NULL
  istar <- which.min(colMeans(CS))
  lam_hat <- lamS[istar]
  if (warns["maxit"] > 0) warning("the fit did not converge within maxit passes in ", warns["maxit"], " fold fits; increase maxit", call. = FALSE)
  if (warns["short"] > 0)
    warning("fold paths ended before the end of the grid in ", warns["short"], " fold fits; those penalties are excluded from the search", call. = FALSE)
  if (lam_hat <= min(lamS) * (1 + 1e-12))
    warning("the averaged curve is smallest at the smallest penalty of the search; supply a grid that extends lower ",
            "(lambda, or a smaller lambda_min_ratio)", call. = FALSE)
  if (lam_hat >= max(lamS) * (1 - 1e-12))
    warning("the averaged curve is smallest at the largest penalty of the search; the conditional law and the certification ",
            "rule assume a minimum inside it", call. = FALSE)

  # the reported model b_D(a_K lambda-hat), and the uncorrected fit b_D(lambda-hat)
  refit <- path_subset(spath, istar)
  status_hat <- as.numeric(refit$beta[, 1]) != 0
  selected <- {
    j <- max(c(1L, which(lambda > lam_hat)))
    fit_engine(lam_hat, warm = list(beta = as.numeric(full$beta[, j]), a0 = a0_at(full, j), lambda = full$lambda[j]))
  }

  # eq. (grid-law) on the search set: the law of the reported model over reruns
  okS <- rep(TRUE, length(lamS))
  prob <- grid_probs(CS, okS, R, nsim)
  prob1 <- single_probs(CS, okS)
  Bc <- as.matrix(spath$beta)
  pinc <- pmin(1, pmax(0, drop((Bc != 0) %*% prob)))
  mlam <- sum(prob * lamS)
  cdf <- cumsum(prob)

  # competing minima at the end
  fin <- competing_set(curves, ok, st, cand)
  pending <- is.null(comp_cert) && length(fin$K) > 0
  exposed <- rep(FALSE, q)
  if (pending) exposed <- rowSums(st[, fin$K, drop = FALSE] != st[, fin$w]) > 0
  members <- if (is.null(comp_cert)) c(fin$w, fin$K) else c(comp_cert$w, comp_cert$K)
  ctab <- NULL
  if (length(members) > 1) {
    o <- order(members); ms <- members[o]
    cut <- vapply(seq_len(length(ms) - 1), function(t) { seg <- ms[t]:ms[t + 1]; seg <- seg[ok[seg]]; seg[which.max(cvm[seg])] }, 1L)
    region <- 1L + vapply(lamS, function(v) sum(v < lambda[cut]), 1L)
    preg <- vapply(seq_along(ms), function(t) sum(prob[region == t]), 1)[order(o)]
    gr <- grid_R(curves, members[-1], members[1], eta, lambda)$table
    gr <- gr[match(members[-1], gr$index), , drop = FALSE]
    ctab <- data.frame(lambda = lambda[members], role = c("minimizer", rep("candidate", length(members) - 1)),
                       nonzero = colSums(st[, members, drop = FALSE]), differ = colSums(st[, members, drop = FALSE] != st[, members[1]]),
                       p.region = preg, gap = c(NA, gr$gap), sd = c(NA, gr$sd), R.estimate = c(NA, gr$R), stringsAsFactors = FALSE)
    if (!is.null(comp_cert)) { ctab$gap.lower <- c(NA, comp_cert$table$gap.lower); ctab$sd.upper <- c(NA, comp_cert$table$sd.upper) }
    rownames(ctab) <- NULL
  }
  competition <- list(candidates = length(members) - 1L, settled = !pending,
                      R.certified = if (is.null(comp_cert)) NA_real_ else comp_cert$R,
                      look = if (is.null(comp_cert)) NA_integer_ else comp_cert$look, table = ctab)

  # status of each coefficient
  hasb <- tabulate(bnd$var[live], q) > 0
  status <- rep("fixed", q)
  status[hasb & !pen] <- "unpenalized"
  status[hasb & pen] <- "not assessed"
  assessed <- hasb & pen & seq_len(q) %in% target
  status[assessed] <- ifelse(is.na(Rcert[assessed]), "unresolved", "certified")
  status[exposed & pen & status %in% c("certified", "not assessed", "fixed")] <- "unresolved"

  bs <- boundary_slopes(slopes[, live, drop = FALSE], bnd[live, , drop = FALSE], R)
  fp <- flip_probabilities(bs, q, R, lam_hat)
  fu <- flip_upper(slopes[, live, drop = FALSE], bnd[live, , drop = FALSE], q, R, gamma, looks)
  tab <- data.frame(variable = vnames, retained = status_hat, coef = as.numeric(refit$beta[, 1]),
                    sd = law_moments(Bc, prob)$sd, sd.single = law_moments(Bc, prob1)$sd, p.include = pinc,
                    p.disagree = 2 * pinc * (1 - pinc), boundaries = fp$boundaries, theta = fp$theta, p.flip = fp$p.flip,
                    p.flip.upper = fu, R.certified = Rcert, competing = exposed, status = status, stringsAsFactors = FALSE)
  rownames(tab) <- NULL
  bdf <- data.frame(variable = vnames[bs$var], penalty = bs$b, in.above = bs$above, in.below = bs$below, mean.slope = bs$m,
                    sd.slope = bs$sigma, theta = bs$theta, p.below = bs$p.below, partitions = bs$r, stringsAsFactors = FALSE)
  rownames(bdf) <- NULL
  atlaw <- NULL
  if (length(at)) {
    S <- evaluate(at)$slopes
    m <- colMeans(S, na.rm = TRUE); sdv <- apply(S, 2, stats::sd, na.rm = TRUE)
    atlaw <- data.frame(lambda = at, mean.slope = m, sd.slope = sdv, prob = stats::pnorm(sqrt(R) * m / sdv))
  }
  diag <- list(variables = tab, boundaries = bdf, law = data.frame(lambda = lamS, prob = prob, prob.single = prob1),
               slope.law = slaw, at = atlaw, sd.lambda = sqrt(max(sum(prob * lamS^2) - mlam^2, 0)),
               interval = c(lower = lamS[min(which(cdf >= 0.975))], upper = lamS[min(which(cdf >= 0.025))]),
               p.same = prob[istar], expected.disagreements = sum(tab$p.disagree[pen]),
               competition = competition, minima = curve_minima(curves, ok, kgrid, st, lambda))
  structure(list(method = "oconnell", lambda = a * lam_hat, lambda.hat = lam_hat, a = a, nfolds = nfolds, nrep = R,
                 lambda.grid = lambda, cvm = cvm, index = kgrid, curves = curves, slopes = slopes, searchable = ok,
                 foldid = allfold, fit = full, path = path, search = list(lambda = lamS, curves = CS, path = spath, index = istar),
                 refit = refit, selected = selected, diagnostics = diag,
                 certification = list(certify = certify && !fixed, eta = eta, gamma = gamma, budget = budget, looks = looklog,
                                      certified = vnames[status == "certified"], unresolved = vnames[status == "unresolved"]),
                 spec = sp),
            class = "reg_pen_tune")
}

# coefficients named in vars: by index or by name
resolve_vars <- function(vars, vnames, q) {
  if (is.null(vars)) return(seq_len(q))
  if (is.character(vars)) {
    idx <- match(vars, vnames)
    if (anyNA(idx)) stop("unknown variables in vars: ", paste(vars[is.na(idx)], collapse = ", "))
    return(sort(unique(idx)))
  }
  vars <- as.integer(vars)
  if (anyNA(vars) || any(vars < 1 | vars > q)) stop("vars is out of range")
  sort(unique(vars))
}

# candidates: penalties, each matched to the nearest grid point (on the log scale)
resolve_candidates <- function(candidates, lambda) {
  if (is.null(candidates)) return(NULL)
  if (!is.numeric(candidates) || anyNA(candidates) || any(candidates <= 0)) stop("candidates must be positive penalties")
  sort(unique(vapply(candidates, function(v) which.min(abs(log(lambda) - log(v))), 1L)))
}

# ------------------------------------------------------------------------------------------------
# The conditional analysis (Sections 3.4, 4 and 6 of the paper), from the stored curves, their
# exact right slopes and the full-data path. lambda-hat minimizes the averaged curve over the
# search; the reported model is b_D(a_K lambda-hat). Coefficient j of that model changes status
# where a_K lambda-hat crosses a status knot kappa_jl of the full-data path, i.e. where lambda-hat
# crosses b_jl = kappa_jl / a_K. At a penalty b every stored partition contributes its curve's
# exact right slope C_I'(b+) (eq. training-slope); m(b) and sigma(b) are the mean and standard
# deviation of these slopes over the partitions.
# ------------------------------------------------------------------------------------------------

# Status boundaries b_jl = kappa_jl / a_K over the search, from the knots of the full-data path on
# a_K times the search (pen_knots_cpp). Dense problems without limits are followed exactly: the
# squared-error lasso piece by affine piece, other losses and the elastic net by Newton's method
# on each smooth piece, with every knot located to about 1e-11 of the penalty. Otherwise, or where
# following fails, the knots are located by bisection between the points of a scan (the grid with
# nscan further points in each grid interval) to a relative width tol. One row per boundary:
# coefficient, b, status above and below.
find_boundaries <- function(lambda, a, x, y, off, w, sp, ok, nscan = 8L, tol = 1e-9, nthreads = 1L) {
  empty <- data.frame(var = integer(0), b = numeric(0), above = logical(0), below = logical(0))
  idx <- which(ok)
  if (length(idx) < 2) return(empty)
  g <- a * lambda[idx]
  affine <- sp$family == 0L && sp$alpha == 1
  if (!affine && nscan > 0) {
    m <- length(g)
    hi <- g[-m]; lo <- g[-1]
    fr <- seq_len(nscan) / (nscan + 1)
    inner <- unlist(lapply(seq_len(m - 1), function(i)
      if (lo[i] > 0) exp(log(hi[i]) + fr * (log(lo[i]) - log(hi[i]))) else hi[i] + fr * (lo[i] - hi[i])))
    g <- sort(unique(c(g, inner)), decreasing = TRUE)
  }
  # bisection: converged far past the default threshold, since a knot is located only as
  # accurately as the coefficients on either side of it
  strict <- sp; strict$thresh <- min(sp$thresh, 1e-18); strict$maxit <- max(sp$maxit, 1e7)
  kn <- pen_knots_cpp(x, y, w, strict, off, g, tol, 60L, as.integer(nthreads))
  if (!length(kn$var)) return(empty)
  out <- data.frame(var = kn$var + 1L, b = kn$lambda / a, above = as.logical(kn$above), below = as.logical(kn$below))
  out <- out[order(out$var, -out$b), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Moments of the columns of D (partitions in rows) used by the confidence bounds: mean, variance
# and Bonett's kurtosis estimate, with the trimmed mean of trim 1 / (2 sqrt(r - 4)).
col_moments <- function(D) {
  r <- nrow(D)
  m <- colMeans(D)
  dc <- sweep(D, 2, m)
  ss <- colSums(dc^2)
  s2 <- ss / (r - 1)
  k4 <- rep(NA_real_, ncol(D))
  if (r > 4) {
    tr <- apply(D, 2, mean, trim = 1 / (2 * sqrt(r - 4)))
    k4 <- r * colSums(sweep(D, 2, tr)^4) / ss^2
    k4[!(ss > 0)] <- 3
  }
  list(r = r, m = m, s2 = s2, k4 = k4)
}

# eq. (conf-bounds): m_L = |m-hat| - t_(r-1, 1-g) sigma-hat / sqrt(r), and sigma_U, the upper 1 - g
# confidence limit for sigma of Bonett (2006).
conf_bounds <- function(mo, g) {
  r <- mo$r
  mL <- abs(mo$m) - stats::qt(1 - g, r - 1) * sqrt(mo$s2 / r)
  z <- stats::qnorm(1 - g)
  sU <- rep(Inf, length(mo$m))
  if (r > 4 && all(r > z)) {
    cc <- r / (r - z)
    se <- cc * sqrt(pmax(mo$k4 - (r - 3) / r, 0) / (r - 1))
    sU <- sqrt(exp(log(cc * mo$s2) + z * se))
    sU[!(mo$s2 > 0)] <- 0
  }
  list(mL = mL, sU = sU)
}

# Smallest R >= lo with sum_l Phi(-R^(1/2) m_l / s_l) <= qeta, or NA if none up to hi.
smallest_R <- function(m, s, lo, hi, qeta) {
  if (!length(m) || any(!(m > 0))) return(NA_real_)
  tot <- function(R) sum(stats::pnorm(-sqrt(R) * m / s))
  if (hi < lo || tot(hi) > qeta) return(NA_real_)
  if (tot(lo) <= qeta) return(lo)
  a <- lo; b <- hi
  while (b - a > 1) {
    mid <- floor((a + b) / 2)
    if (tot(mid) <= qeta) b <- mid else a <- mid
  }
  b
}

# One look of the rule of Section 6. For each coefficient in vars with boundaries, at look i with r
# curves: gamma_ij = gamma_i / (4 L_j), the bounds of eq. (conf-bounds) at every boundary, and R_j
# of eq. (R-rule), rounded up to the grid of looks; NA when some m_L <= 0 or R_j exceeds the budget.
certify_look <- function(slopes, bnd, vars, gam, looks, budget, qeta) {
  out <- rep(NA_real_, length(vars))
  for (t in seq_along(vars)) {
    rows <- which(bnd$var == vars[t])
    if (!length(rows)) next
    D <- slopes[, rows, drop = FALSE]
    D <- D[stats::complete.cases(D), , drop = FALSE]
    r <- nrow(D)
    if (r < 5) next
    cb <- conf_bounds(col_moments(D), gam / (4 * length(rows)))
    Rj <- smallest_R(cb$mL, cb$sU, r, budget, qeta)
    if (is.na(Rj)) next
    Rl <- looks[looks >= Rj]
    out[t] <- if (length(Rl)) min(Rl) else NA_real_
  }
  out
}

# The boundaries with their slopes: mean, standard deviation, theta = m / sigma, the partitions
# behind them, and the slope law (Theorem 3(b)) at the boundary for an average of R curves,
# P(lambda-hat_R <= b) ~ Phi(R^(1/2) theta).
boundary_slopes <- function(slopes, bnd, R) {
  nb <- nrow(bnd)
  bnd$m <- bnd$sigma <- bnd$theta <- bnd$p.below <- rep(NA_real_, nb)
  bnd$r <- integer(nb)
  for (l in seq_len(nb)) {
    s <- slopes[, l]; s <- s[!is.na(s)]
    bnd$r[l] <- length(s)
    if (length(s) >= 2) {
      bnd$m[l] <- mean(s); bnd$sigma[l] <- stats::sd(s)
      bnd$theta[l] <- if (bnd$sigma[l] > 0) bnd$m[l] / bnd$sigma[l] else sign(bnd$m[l]) * Inf
      bnd$p.below[l] <- stats::pnorm(sqrt(R) * bnd$theta[l])
    }
  }
  bnd
}

# eq. (status) for each coefficient at R curves: the probability that a rerun gives it a status
# different from its status at the target, Phi(-R^(1/2) |theta|) for one boundary; with several
# boundaries the outward crossing probabilities are added, an upper bound (Appendix B.14). theta is
# reported at the boundary nearest lambda-hat.
flip_probabilities <- function(bnd, q, R, lam_hat) {
  out <- data.frame(boundaries = integer(q), theta = NA_real_, p.flip = 0)
  for (j in unique(bnd$var)) {
    rows <- which(bnd$var == j)
    out$boundaries[j] <- length(rows)
    t <- bnd$theta[rows]
    if (anyNA(t)) { out$p.flip[j] <- NA_real_; next }
    out$theta[j] <- t[which.min(abs(bnd$b[rows] - lam_hat))]
    out$p.flip[j] <- min(1, sum(stats::pnorm(-sqrt(R) * abs(t))))
  }
  out
}

# Upper confidence bound for eq. (status). On the event of Proposition 6 (probability at least
# 1 - gamma - sum delta_i), |m(b)| >= m_L and sigma(b) <= sigma_U at every boundary and look, so
# sum_l Phi(-R^(1/2) |m_l| / sigma_l) <= sum_l Phi(-R^(1/2) max(m_L,l, 0) / sigma_U,l) for every
# R. For each coefficient the bounds are those of the last look at which its slopes were computed,
# at that look's level gamma_i / (4 L_j).
flip_upper <- function(slopes, bnd, q, R, gamma, looks) {
  out <- rep(NA_real_, q)
  for (j in unique(bnd$var)) {
    rows <- which(bnd$var == j)
    D <- slopes[, rows, drop = FALSE]
    D <- D[stats::complete.cases(D), , drop = FALSE]
    r <- nrow(D)
    if (r < 5) next
    i <- max(1L, sum(looks <= r))
    cb <- conf_bounds(col_moments(D), gamma * 2^-i / (4 * length(rows)))
    out[j] <- min(1, sum(stats::pnorm(-sqrt(R) * pmax(cb$mL, 0) / cb$sU)))
  }
  out
}

# Competing minima (Section 4.2). From an averaged curve on the grid: w, its minimizer, and K, the
# other local minima whose reported support differs from the support reported at w, with any
# candidates named by the analyst. st[j, k]: status of coefficient j in the model reported when
# grid point k is selected.
competing_set <- function(C, ok, st, extra = NULL) {
  cm <- colMeans(C)
  idx <- which(ok)
  v <- cm[idx]; m <- length(v)
  w <- idx[which.min(v)]
  loc <- integer(0)
  if (m >= 3) {
    loc <- idx[c(TRUE, v[-1] < v[-m]) & c(v[-m] <= v[-1], TRUE)]
    loc <- setdiff(loc, w)
    loc <- loc[colSums(st[, loc, drop = FALSE] != st[, w]) > 0]
  }
  list(w = w, K = sort(setdiff(unique(c(loc, extra)), w)))
}

# Certified repetitions for competing minima. set = list(w, K) was fixed before the curves in Cnew
# were drawn. For each candidate k the contrasts C_k - C_w of the new curves give a t lower bound
# Delta_L for the gap and Bonett's upper limit s_U for its standard deviation, each at level
# gam / (2 |K|). If every Delta_L is positive, eq. (grid-R) with these bounds,
# R >= max_k (|K| / eta - 1) s_U^2 / Delta_L^2, keeps the probability that a rerun's averaged curve
# is lower at a candidate than at w at most eta. Rounded up to the looks; NULL when not certified
# within the budget.
certify_competition <- function(Cnew, set, gam, eta, looks, budget, lambda) {
  K <- set$K; n <- nrow(Cnew)
  if (!length(K) || n < 5) return(NULL)
  D <- Cnew[, K, drop = FALSE] - Cnew[, set$w]
  if (anyNA(D)) return(NULL)
  mo <- col_moments(D)
  g <- gam / (2 * length(K))
  dL <- mo$m - stats::qt(1 - g, n - 1) * sqrt(mo$s2 / n)
  sU <- conf_bounds(mo, g)$sU
  if (any(!(dL > 0)) || any(!is.finite(sU))) return(NULL)
  need <- max((length(K) / eta - 1) * sU^2 / dL^2)
  Rl <- looks[looks >= need]
  if (!length(Rl) || min(Rl) > budget) return(NULL)
  list(w = set$w, K = K, R = min(Rl), requirement = need,
       table = data.frame(index = K, lambda = lambda[K], gap = mo$m, sd = sqrt(mo$s2), gap.lower = dL, sd.upper = sU, curves = n))
}

# Refinement of the search around the minimum. Penalties are added across the basin of the grid
# minimizer (the grid points around it on which the averaged curve falls and then rises) until the
# slope law F(lambda) = Phi(R^(1/2) m / sigma) (Theorem 3(b)) is within delta of 0 and 1 at the
# ends of the mesh or the basin ends, and no interval between neighbouring penalties carries more
# than tol of probability under F. Penalties in `extra` inside the basin (the status boundaries)
# are included, so that the status of every coefficient is constant between neighbouring
# penalties. evaluate(pts) returns the partitions' exact curve values (slope.loss) and right slopes
# (slopes) at pts.
search_mesh <- function(evaluate, lambda, cvm, okk, index, R, extra = numeric(0), tol = 0.02, delta = 1e-3, maxpts = 300L,
                        maxround = 20L) {
  if (R < 2 || length(okk) < 2) return(NULL)
  pos <- match(index, okk); n <- length(okk)
  up <- pos; while (up > 1 && cvm[okk[up - 1]] >= cvm[okk[up]]) up <- up - 1
  dn <- pos; while (dn < n && cvm[okk[dn + 1]] >= cvm[okk[dn]]) dn <- dn + 1
  basin <- c(lower = lambda[okk[dn]], upper = lambda[okk[up]])
  lo <- min(dn, pos + 2L); hi <- max(up, pos - 2L)
  inside <- function(v) v[v >= basin[1] & v <= basin[2]]
  pts <- mm <- ss <- numeric(0)
  V <- matrix(numeric(0), R, 0)
  new <- sort(unique(lambda[okk[hi:lo]]))
  new <- sort(unique(c(new, inside(extra)[inside(extra) >= min(new) & inside(extra) <= max(new)])))
  cdf_of <- function(m, s) ifelse(s > 0, stats::pnorm(sqrt(R) * m / s), (m > 0) + 0.5 * (m == 0))
  cdf <- numeric(0)
  for (round in seq_len(maxround)) {
    if (!length(new)) break
    cv <- evaluate(new)
    keep <- colSums(is.na(cv$slopes)) == 0 & colSums(is.na(cv$slope.loss)) == 0
    pts <- c(pts, new[keep])
    mm <- c(mm, colMeans(cv$slopes[, keep, drop = FALSE]))
    ss <- c(ss, apply(cv$slopes[, keep, drop = FALSE], 2, stats::sd))
    V <- cbind(V, cv$slope.loss[, keep, drop = FALSE])
    o <- order(pts); pts <- pts[o]; mm <- mm[o]; ss <- ss[o]; V <- V[, o, drop = FALSE]
    cdf <- cdf_of(mm, ss)
    N <- length(pts)
    if (N >= maxpts || N < 2) break
    new <- numeric(0)
    if (cdf[1] > delta && lo < dn) { nx <- min(dn, lo + 2L); new <- c(new, lambda[okk[(lo + 1L):nx]]); lo <- nx }
    if (cdf[N] < 1 - delta && hi > up) { nx <- max(up, hi - 2L); new <- c(new, lambda[okk[nx:(hi - 1L)]]); hi <- nx }
    if (length(new)) { ex <- inside(extra); new <- c(new, ex[ex >= min(c(new, pts)) & ex <= max(c(new, pts))]) }
    jump <- abs(diff(cdf))
    wide <- which(jump > tol & pts[-1] / pts[-N] > 1 + 1e-4)     # a jump of F at a knot is not split further
    for (i in wide) {
      k <- min(8L, ceiling(jump[i] / tol))
      new <- c(new, pts[i] * (pts[i + 1L] / pts[i])^(seq_len(k - 1L) / k))
    }
    new <- setdiff(sort(unique(new)), pts)
    if (length(new) > maxpts - N) new <- new[seq_len(maxpts - N)]
  }
  if (length(pts) < 2) return(NULL)
  list(lambda = pts, values = V, mean.slope = mm, sd.slope = ss, cdf = cdf_of(mm, ss), basin = basin)
}

# Local minima of the averaged curve on the grid other than the selected point kt: the mean and
# standard deviation over partitions of C_k - C_kt, and how many coefficients of the reported
# model differ.
curve_minima <- function(C, ok, kt, st, lambda) {
  cm <- colMeans(C)
  idx <- which(ok)
  v <- cm[idx]; m <- length(v)
  empty <- data.frame(index = integer(0), lambda = numeric(0), gap = numeric(0), sd = numeric(0), support.diff = integer(0))
  if (m < 3) return(empty)
  loc <- idx[c(TRUE, v[-1] < v[-m]) & c(v[-m] <= v[-1], TRUE)]
  loc <- setdiff(loc, kt)
  if (!length(loc)) return(empty)
  D <- C[, loc, drop = FALSE] - C[, kt]
  data.frame(index = loc, lambda = lambda[loc], gap = colMeans(D), sd = if (nrow(C) > 1) apply(D, 2, stats::sd) else NA_real_,
             support.diff = colSums(st[, loc, drop = FALSE] != st[, kt]))
}

# eq. (grid-R): with the gaps Delta_k and variances s_k^2 of C_k - C_kt estimated from the stored
# curves, the repetitions that keep the probability of reporting any candidate at most eta are
# estimated by max_k (|K| / eta - 1) s_k^2 / Delta_k^2.
grid_R <- function(C, cand, kt, eta, lambda) {
  K <- setdiff(cand, kt)
  if (!length(K) || nrow(C) < 2)
    return(list(R = NA_real_, table = data.frame(index = integer(0), lambda = numeric(0), competitor = numeric(0),
                                                 gap = numeric(0), sd = numeric(0), R = numeric(0))))
  D <- C[, K, drop = FALSE] - C[, kt]
  gap <- colMeans(D); s2 <- apply(D, 2, stats::var)
  need <- (length(K) / eta - 1) * s2 / gap^2
  need[!(gap > 0)] <- Inf
  need[gap > 0 & s2 == 0] <- 0
  list(R = max(need), table = data.frame(index = K, lambda = lambda[K], competitor = lambda[kt], gap = gap, sd = sqrt(s2), R = need))
}

# eq. (grid-law): selection probabilities over the grid for an average of R curves, with the
# average replaced by N(mean, V / R), mean and V the partition mean and covariance of the stored
# curves; a Gaussian integral over the regions in which each grid point wins, by Monte Carlo with a
# fixed seed (the session's random number stream is left untouched). Ties go to the larger penalty.
grid_probs <- function(C, ok, R, nsim = 5000, seed = 1L) {
  r <- nrow(C); L <- ncol(C)
  idx <- which(ok)
  p <- numeric(L)
  if (r < 2 || length(idx) < 2) { p[idx[which.min(colMeans(C[, idx, drop = FALSE]))]] <- 1; return(p) }
  Ck <- C[, idx, drop = FALSE]
  mu <- colMeans(Ck)
  D <- sweep(Ck, 2, mu) / sqrt(r - 1)
  Z <- pen_with_seed(seed, matrix(stats::rnorm(nsim * r), nsim, r)) %*% D / sqrt(R)
  Z <- sweep(Z, 2, mu, "+")
  p[idx] <- tabulate(max.col(-Z, ties.method = "first"), length(idx)) / nsim
  p
}

# The grid points selected by the stored partitions one at a time: observed frequencies.
single_probs <- function(C, ok) {
  idx <- which(ok)
  sel <- idx[max.col(-C[, idx, drop = FALSE], ties.method = "first")]
  tabulate(sel, ncol(C)) / nrow(C)
}

# Mean and standard deviation of the rows of M (one column per grid point) under selection
# probabilities prob: M prob and the diagonal of M {diag(prob) - prob prob'} M' (eq. grid-law).
law_moments <- function(M, prob) {
  mean <- drop(M %*% prob)
  list(mean = mean, sd = sqrt(pmax(drop(M^2 %*% prob) - mean^2, 0)))
}

# ------------------------------------------------------------------------------------------------
# Ordinary repeated K-fold cross-validation (min and one-standard-error rules)
# ------------------------------------------------------------------------------------------------

# cvm: mean over partitions of each partition's curve (weighted mean validation loss); cvsd: the
# standard error of a partition's curve from its folds (weighted spread of the fold means over
# K - 1), root mean square over partitions.
# Ridge cross-validation for squared error (alpha = 0, an intercept, equal penalty factors, no limits or exclusions,
# a dense design with at most 500 columns and at least as many rows): every training set's whole path in closed form.
# The weighted sums of each fold (counts, sums and cross-products of the predictors and the response, taken once
# over the data after centering at the full-data means) give each training set's centered, standardized Gram matrix
# Z'Z and Z'y by subtraction; with Z'Z = V diag(d^2) V' the coefficients at every penalty are
# V diag(1 / (d^2 + n lambda / s_y)) V'Z'y. The engine, like glmnet, fits squared error on the response divided by its
# SD s_y, so its ridge penalty lambda acts as lambda / s_y on the response's own scale. A fold then costs one
# eigendecomposition of a p x p matrix instead of a coordinate-descent fit per penalty.
ridge_svd_ok <- function(x, sp, off) {
  isTRUE(getOption("omnireg.ridge_svd", TRUE)) && is.matrix(x) && ncol(x) <= 500 && nrow(x) >= 2 * ncol(x) &&
    sp$family == 0L && sp$penalty == 0L && sp$alpha == 0 && isTRUE(sp$intercept) && !any(sp$exclude) &&
    all(is.infinite(sp$lower)) && all(is.infinite(sp$upper)) && length(off) == 0 && diff(range(sp$pf)) < 1e-12
}

ridge_cv_svd <- function(x, y, w, sp, foldid, lambda) {
  n <- nrow(x); p <- ncol(x); K <- max(foldid); R <- ncol(foldid); L <- length(lambda)
  mx <- colSums(x * w) / sum(w); my <- sum(w * y) / sum(w)
  xc <- x - rep(mx, each = n); yc <- y - my                      # centered at the full-data means (less cancellation)
  FL <- array(0, c(L, K, R)); FW <- matrix(0, K, R)
  for (r in seq_len(R)) {
    f <- foldid[, r]
    S <- lapply(seq_len(K), function(k) {
      i <- which(f == k); wi <- w[i]; xi <- xc[i, , drop = FALSE]
      list(W = sum(wi), Sx = colSums(xi * wi), Sxx = crossprod(xi * sqrt(wi)), Sxy = drop(crossprod(xi, wi * yc[i])),
           Sy = sum(wi * yc[i]), Syy = sum(wi * yc[i]^2), n = length(i))
    })
    tot <- Reduce(function(a, b) Map(`+`, a, b), S)
    for (k in seq_len(K)) {
      te <- which(f == k)
      W <- tot$W - S[[k]]$W; nt <- tot$n - S[[k]]$n
      Sx <- tot$Sx - S[[k]]$Sx; Sy <- tot$Sy - S[[k]]$Sy
      xm <- Sx / W; ym <- Sy / W
      Cxx <- (tot$Sxx - S[[k]]$Sxx - tcrossprod(Sx) / W) * (nt / W)
      Cxy <- (tot$Sxy - S[[k]]$Sxy - Sx * Sy / W) * (nt / W)
      syy <- (tot$Syy - S[[k]]$Syy - Sy^2 / W) * (nt / W)
      sd <- if (sp$standardize) sqrt(pmax(diag(Cxx), 0) / nt) else rep(1, p)
      use <- which(sd > 1e-10 * pmax(1, abs(xm + mx)))
      G <- Cxx[use, use, drop = FALSE] / tcrossprod(sd[use])
      e <- eigen(G, symmetric = TRUE)
      d2 <- pmax(e$values, 0); V <- e$vectors
      vzy <- drop(crossprod(V, Cxy[use] / sd[use]))
      sy <- sqrt(syy / nt)
      B <- matrix(0, p, L)
      B[use, ] <- (V %*% (outer(vzy, rep(1, L)) / outer(d2, nt * lambda / sy, "+"))) / sd[use]
      a0 <- (ym + my) - drop(crossprod(xm + mx, B))
      pred <- x[te, , drop = FALSE] %*% B + rep(a0, each = length(te))
      FL[, k, r] <- colSums(w[te] * (y[te] - pred)^2)
      FW[k, r] <- sum(w[te])
    }
  }
  list(curves = t(apply(FL, c(1, 3), sum)) / colSums(FW), fold.loss = FL, fold.weight = FW)
}

pen_cvstd <- function(x, resp, w, sp, nfolds = 10, nrep = 1, rule = c("min", "1se"), lambda = NULL, nlambda = 100,
                      lambda_min_ratio = NULL, foldid = NULL, groups = NULL, stratify = FALSE, nthreads = NULL, vnames = NULL,
                      fitter = NULL, ycls = NULL, stop_after = 10) {
  rule <- match.arg(rule)
  n <- nrow(x); p <- ncol(x)
  vnames <- vnames %||% pen_colnames(x)
  nthreads <- pen_threads(nthreads)
  y <- resp$y; off <- resp$off %||% numeric(0)
  binom <- sp$family == 1L
  if (!is.null(foldid)) {
    foldid <- check_foldid(foldid, n); nfolds <- max(foldid); nrep <- ncol(foldid)
  } else {
    if (nfolds < 2 || nfolds > n) stop("nfolds must be between 2 and the number of observations")
    foldid <- fold_drawer(n, nfolds, !is.null(ycls), ycls, groups, stratify)(nrep)
  }
  if (binom && !is.null(y)) check_classes(y, w, foldid)
  ridge_svd <- is.null(fitter) && ridge_svd_ok(x, sp, off)
  if (!is.null(fitter)) {
    # families and penalties outside the single-response engine route (fitter does the folds)
    cv <- fitter(foldid, lambda)
  } else if (ridge_svd) {
    # squared-error ridge: the full path from the engine, and every fold's whole path in closed form
    full <- pen_path(x, y, w, NULL, sp, if (is.null(lambda)) NULL else sort(unique(as.numeric(lambda)), decreasing = TRUE),
                     nlambda, lambda_min_ratio, vnames = vnames)
    cv <- ridge_cv_svd(x, y, w, sp, foldid, full$lambda)
    cv$full <- full; cv$grid <- full$lambda; cv$maxit <- 0
  } else {
    # fold paths stop stop_after grid points past the minimum of each partition's curve (the C++ engine's
    # task_data_stop); if the averaged curve's minimum then lies within stop_after points of where the partitions
    # stopped, the curves are recomputed over the whole grid
    run_cv <- function(stop) {
      spc <- sp; spc$cv_stop <- as.integer(stop)
      if (is.null(lambda)) {
        lmr <- lambda_min_ratio %||% (if (n < p) 0.01 else 1e-4)
        cv <- pen_cv_default_cpp(x, y, w, spc, foldid, as.integer(nlambda), lmr, nthreads, off)
      } else {
        lam <- sort(unique(as.numeric(lambda)), decreasing = TRUE)
        cv <- pen_cv_curves_cpp(x, y, w, spc, foldid, lam, nthreads, TRUE, off, numeric(0))
        cv$grid <- lam[seq_len(ncol(cv$curves))]
      }
      cv$full <- as_pen_path(cv$full, p, vnames, sw = sum(w))
      cv
    }
    stop <- if (is.numeric(stop_after) && length(stop_after) == 1 && is.finite(stop_after) && stop_after >= 1) stop_after else 0
    cv <- run_cv(stop)
    if (stop > 0) {
      Lc <- min(ncol(cv$curves), length(cv$full$lambda))
      okc <- colSums(is.na(cv$curves[, seq_len(Lc), drop = FALSE])) == 0
      if (any(okc) && !all(okc)) {
        reach <- max(which(okc)); cm <- colMeans(cv$curves[, seq_len(reach), drop = FALSE])
        if (reach - which.min(cm) < stop) cv <- run_cv(0)
      }
    }
  }
  if (sum(cv$maxit) > 0) warning("the fit did not converge within maxit passes in ", sum(cv$maxit), " fold fits; increase maxit", call. = FALSE)
  curves <- cv$curves
  L <- min(ncol(curves), length(cv$full$lambda))
  curves <- curves[, seq_len(L), drop = FALSE]
  grid <- cv$grid[seq_len(L)]
  ok <- colSums(is.na(curves)) == 0
  cvm <- colMeans(curves)
  # fold-level standard error
  FL <- cv$fold.loss; FW <- cv$fold.weight
  K <- dim(FL)[2]; R <- dim(FL)[3]
  v <- matrix(NA_real_, R, L)
  for (r in seq_len(R)) {
    Wk <- FW[, r]
    mk <- FL[seq_len(L), , r, drop = FALSE] / rep(Wk, each = L)
    mk <- matrix(mk, L, K)
    cr <- curves[r, ]
    v[r, ] <- colSums(t((mk - cr)^2) * Wk) / sum(Wk) / (K - 1)
  }
  cvsd <- sqrt(colMeans(v))
  cm <- cvm; cm[!ok] <- Inf
  imin <- which.min(cm)
  i1se <- min(which(ok & cvm <= cvm[imin] + cvsd[imin]))
  pick <- if (rule == "min") imin else i1se
  structure(list(method = "cv", rule = rule, lambda = grid[pick], lambda.min = grid[imin], lambda.1se = grid[i1se],
                 index = c(min = imin, `1se` = i1se), lambda.grid = grid, cvm = cvm, cvsd = cvsd, cvup = cvm + cvsd,
                 cvlo = cvm - cvsd, curves = curves, nfolds = nfolds, nrep = R, foldid = foldid, fit = cv$full,
                 refit = path_subset(cv$full, pick), spec = sp),
            class = "reg_pen_tune")
}
