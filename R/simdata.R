# ---------------------------------------------------------------------------------------------
# Simulated data for power analyses and simulation studies: the structure of a study (subjects, clusters,
# repeated measures, randomized arms, covariates, dropout) and outcomes drawn from a model written as it is
# fitted (fixed effects, random effects given by SDs and correlations or by ICCs, and the family).
# ---------------------------------------------------------------------------------------------

# values of a covariate generator: a function of the number of units, or (when its first argument is named d or
# data) of the units' data frame so far; or a constant or vector
sim_gen <- function(g, n, d) {
  if (is.function(g)) { fa <- names(formals(g)); v <- if (length(fa) && fa[1] %in% c("d", "data")) g(d) else g(n) }
  else v <- g
  if (length(v) == 1) v <- rep(v, n)
  if (length(v) != n) stop("a covariate generator returned ", length(v), " values for ", n, " units")
  v
}

# exact allocation of m units to arms in the given ratio (largest remainders), in random order
sim_allocate <- function(m, labels, ratio) {
  ratio <- if (is.null(ratio)) rep(1, length(labels)) else rep_len(ratio, length(labels))
  share <- m * ratio / sum(ratio); k <- floor(share); r <- m - sum(k)
  if (r > 0) { o <- order(share - k, decreasing = TRUE)[seq_len(r)]; k[o] <- k[o] + 1 }
  sim_factor(sample(rep.int(seq_along(labels), k)), labels)
}
# a factor from its codes (no matching)
sim_factor <- function(codes, levels) structure(as.integer(codes), levels = as.character(levels), class = "factor")
# rows idx of a list of columns
sim_rows <- function(cols, idx) lapply(cols, function(v) if (is.factor(v)) { a <- attributes(v); v <- unclass(v)[idx]; attributes(v) <- a; v } else v[idx])
sim_df <- function(cols) structure(cols, class = "data.frame", row.names = .set_row_names(length(cols[[1]])))

#' Simulated study design
#'
#' Builds the rows of a simulated study: subjects, optionally within clusters and measured at several times, with
#' randomized arms (by subject or by cluster, in a given ratio, exactly balanced), covariates at the cluster, subject
#' and observation levels, and monotone dropout. The outcome is then added by [reg_simdata()]. Every random part is
#' drawn anew at each call, so a design inside a data-generating function is re-randomized at every replicate of a
#' simulation; drawn once outside, it stays fixed. Either way [reg_power_sim()] refits each replicate on the first
#' one's design when only the response and fixed-effect variables change (the same clusters, subjects and times).
#' @section Lifecycle:
#' Experimental: new in the development version; validated against exact results (the power of the t test, parameter recovery), and the interface may change.
#' @param n number of subjects (with `clusters`, the total, spread evenly when `cluster_size` is not given)
#' @param clusters number of clusters
#' @param cluster_size subjects per cluster: a number, a vector (one per cluster), or a function of the number of
#'   clusters returning the sizes (e.g. `function(k) 1 + rpois(k, 19)`)
#' @param times measurement times of each subject (repeated measures)
#' @param arms number of arms (2: "control", "treatment") or their labels, the first being the reference
#' @param allocation randomize "individual" subjects or whole "cluster"s
#' @param ratio allocation ratio of the arms (default equal)
#' @param covariates named list of subject-level covariates: functions of the number of subjects (or, when the first
#'   argument is named `d`, of the subjects' data so far, e.g. to depend on the arm), constants or vectors
#' @param cluster_covariates named list of cluster-level covariates (functions of the number of clusters)
#' @param time_covariates named list of observation-level covariates (functions of the number of rows, or of the
#'   rows' data)
#' @param dropout probability of dropping out after each time (one value, or one per time after the first); dropout
#'   is monotone and completely at random; for other missingness, remove rows in your own generator
#' @param names names of the cluster, subject, time and arm columns
#' @return a data frame, one row per observation
#' @examples
#' set.seed(1)
#' # a cluster-randomized trial: 20 clinics of about 15 patients, randomized 1:1, baseline age
#' reg_design(clusters = 20, cluster_size = function(k) 10 + rpois(k, 5), arms = 2,
#'            allocation = "cluster", covariates = list(age = function(n) round(rnorm(n, 60, 10))))
#' # a longitudinal trial: 100 patients randomized 2:1, four visits, 10% dropout per visit
#' reg_design(n = 100, times = 0:3, arms = c("placebo", "drug"), ratio = c(1, 2), dropout = 0.1)
#' @export
reg_design <- function(n = NULL, clusters = NULL, cluster_size = NULL, times = NULL, arms = NULL, allocation = c("individual", "cluster"),
                       ratio = NULL, covariates = list(), cluster_covariates = list(), time_covariates = list(), dropout = NULL,
                       names = list(cluster = "cluster", id = "id", time = "time", arm = "arm")) {
  allocation <- match.arg(allocation)
  nm <- list(cluster = "cluster", id = "id", time = "time", arm = "arm"); nm[base::names(names)] <- names
  if (is.null(n) && is.null(clusters)) stop("reg_design(): give n (subjects) or clusters")
  # subjects and clusters (columns are built as a list and become a data frame at the end)
  d <- list()
  if (!is.null(clusters)) {
    k <- as.integer(clusters)
    sz <- if (is.function(cluster_size)) cluster_size(k) else if (!is.null(cluster_size)) rep_len(cluster_size, k)
          else if (!is.null(n)) { b <- rep(n %/% k, k); r <- n - sum(b); if (r) b[seq_len(r)] <- b[seq_len(r)] + 1L; b }
          else stop("reg_design(): give cluster_size or n with clusters")
    sz <- as.integer(round(sz)); if (length(sz) != k || any(!is.finite(sz)) || any(sz < 1)) stop("reg_design(): cluster sizes must be positive integers, one per cluster")
    cl <- rep.int(seq_len(k), sz); N <- length(cl)
    d[[nm$id]] <- sim_factor(seq_len(N), seq_len(N)); d[[nm$cluster]] <- sim_factor(cl, seq_len(k))
    if (length(cluster_covariates)) {
      cd <- sim_df(list(.cl = seq_len(k)))
      for (v in base::names(cluster_covariates)) cd[[v]] <- sim_gen(cluster_covariates[[v]], k, cd)
      for (v in base::names(cluster_covariates)) d[[v]] <- cd[[v]][cl]
    }
  } else {
    k <- NULL; N <- as.integer(n); d[[nm$id]] <- sim_factor(seq_len(N), seq_len(N))
  }
  # arms
  if (!is.null(arms)) {
    labels <- if (is.numeric(arms) && length(arms) == 1) { if (arms == 2) c("control", "treatment") else paste0("arm", seq_len(arms)) } else as.character(arms)
    if (allocation == "cluster") { if (is.null(k)) stop("reg_design(): cluster allocation needs clusters"); a <- sim_allocate(k, labels, ratio)
      d[[nm$arm]] <- sim_factor(unclass(a)[cl], labels) }
    else d[[nm$arm]] <- sim_allocate(N, labels, ratio)
  }
  for (v in base::names(covariates)) d[[v]] <- sim_gen(covariates[[v]], N, sim_df(d))
  # repeated measures and dropout
  if (!is.null(times)) {
    nt <- length(times); idx <- rep(seq_len(N), each = nt)
    keep <- NULL
    if (!is.null(dropout)) {
      p <- rep_len(dropout, nt - 1)
      # the last visit of each subject: the first time after which it drops out (monotone, at random)
      drop <- matrix(stats::runif(N * max(nt - 1, 1)) < rep(p, each = N), N)
      last <- if (nt > 1) apply(cbind(drop[, seq_len(nt - 1), drop = FALSE], TRUE), 1, which.max) else rep(1L, N)
      keep <- rep(seq_len(nt), N) <= rep(last, each = nt)
    }
    d <- sim_rows(d, idx); d[[nm$time]] <- rep(times, N)
    if (!is.null(keep)) d <- sim_rows(d, which(keep))
  }
  if (length(time_covariates)) for (v in base::names(time_covariates)) d[[v]] <- sim_gen(time_covariates[[v]], length(d[[1]]), sim_df(d))
  structure(sim_df(d), design = list(n = N, clusters = k, times = times, arms = arms, allocation = allocation))
}

# the grouping of a random-effects term as codes 1..G (a:b: the combinations of a and b present)
sim_group <- function(e, d, env) {
  if (is.call(e) && identical(e[[1]], as.name("("))) return(sim_group(e[[2]], d, env))
  if (is.call(e) && identical(e[[1]], as.name(":"))) {
    a <- sim_group(e[[2]], d, env); b <- sim_group(e[[3]], d, env)
    key <- (a - 1) * max(b) + b; u <- unique(key); return(structure(match(key, u), G = length(u)))
  }
  v <- if (is.name(e) && !is.null(d[[as.character(e)]])) d[[as.character(e)]] else eval(e, d, env)
  if (is.factor(v)) return(structure(as.integer(v), G = nlevels(v)))
  u <- unique(v); structure(match(v, u), G = length(u))
}

# the parsed parts of a simulation formula, kept by its text: the fixed part and its terms, the random-effects terms
.sim_cache <- new.env(parent = emptyenv())
sim_parse <- function(formula) {
  key <- paste(deparse(formula, width.cutoff = 500L), collapse = " ")
  hit <- .sim_cache$parse[[key]]
  if (!is.null(hit)) return(hit)
  tl <- rhs_terms(formula[[3]])
  re_e <- Filter(function(t) is_re_term(t$expr), tl); fx_e <- Filter(function(t) !is_re_term(t$expr), tl)
  fx_rhs <- if (length(fx_e)) Reduce(function(a, b) call(if (b$sign > 0) "+" else "-", a, b$expr), fx_e[-1], fx_e[[1]]$expr) else 1
  if (length(fx_e) && fx_e[[1]]$sign < 0) fx_rhs <- call("-", fx_rhs)
  tt <- stats::terms(stats::as.formula(call("~", fx_rhs), env = environment(formula)))
  specs <- expand_re_specs(lapply(re_e, function(t) parse_re(t$expr)))
  z_int <- vapply(specs, function(r) identical(r$lhs, 1) || identical(r$lhs, 1L), NA)
  z_tt <- lapply(specs, function(r) stats::terms(stats::as.formula(call("~", r$lhs), env = environment(formula))))
  out <- list(key = key, tt = tt, has_off = length(attr(tt, "offset")) > 0, specs = specs, z_int = z_int, z_tt = z_tt,
              glab = vapply(specs, function(r) paste(deparse(r$group), collapse = ""), ""))
  if (length(.sim_cache$parse) > 200) .sim_cache$parse <- list()
  .sim_cache$parse[[key]] <- out
  out
}
# a model matrix of terms tt on d: by a builder checked against model.matrix for the types and levels of these
# variables (kept by the formula and that signature), else by model.frame and model.matrix
sim_design <- function(ps, part, tt, d, env) {
  environment(tt) <- env
  vars <- intersect(all.vars(tt), names(d))
  sig <- paste(ps$key, part, paste(vapply(vars, function(v) { x <- d[[v]]
    paste(class(x)[1], if (is.factor(x)) paste(levels(x), collapse = "\r") else "") }, ""), collapse = "\n"), sep = "\t")
  b <- .sim_cache$build[[sig]]
  if (is.null(b)) {
    b <- list(mm_builder(tt, d))
    if (length(.sim_cache$build) > 200) .sim_cache$build <- list()
    .sim_cache$build[[sig]] <- b
  }
  X <- if (!is.null(b[[1]])) b[[1]](d) else NULL
  if (is.null(X)) X <- stats::model.matrix(tt, stats::model.frame(tt, d, na.action = stats::na.pass))
  X
}

# latent-scale residual variance of a family and link (for ICCs of non-gaussian models)
sim_latent_var <- function(fam, link, sigma) switch(fam,
  gaussian = sigma^2,
  binomial = , ordinal = switch(link, logit = pi^2 / 3, probit = 1, cloglog = pi^2 / 6, stop("ICC: give sd for the ", link, " link")),
  survival = pi^2 / 6,
  stop("ICC: there is no latent residual variance for the ", fam, " family; give the random-effect sd instead"))

#' Simulate an outcome from a model
#'
#' Adds a response drawn from the model `formula` to `data` (typically from [reg_design()]), the model written as it
#' would be fitted: fixed effects, and random effects in lme4's syntax (`(1 | cluster)`, `(1 + time | id)`,
#' `(1 | site/clinic)`). The linear predictor is X beta + Z b (+ offsets), with b normal with the given SDs and
#' correlations; the response is drawn from the family.
#'
#' Families: `"gaussian"` (sd `sigma`); `"binomial"` (logit, probit or cloglog; `trials`, a number, vector or column
#' name, with the formula's left side `cbind(successes, failures)` when it exceeds 1); `"poisson"`; `"nbinom2"`
#' (negative binomial, variance mu + mu^2 / theta); `"ordinal"` (cumulative logit or probit: a latent response
#' cut at `thresholds`, an ordered factor); `"survival"` (left side `Surv(time, status)`: Weibull event times with
#' baseline hazard `rate * shape * t^(shape - 1)` and hazard ratio exp(eta), i.e. a proportional-hazards model, the
#' intercept being the baseline; censored at `followup` and by exponential drop-out at `censor_rate`). Family
#' objects (`binomial("probit")`, `nbinom2()`, `cumulative()`) are accepted.
#'
#' `coef` gives the fixed effects by the names of the model-matrix columns (an unnamed vector in column order also
#' works); every column must be given, and an error lists the names expected. Random effects: `sd` is a named list
#' by grouping factor (`list(cluster = 0.5, id = c(1, 0.2))`, one SD per column of the term) and `cor` the
#' correlations (one value for all pairs, or a matrix). Alternatively `icc` sets random-intercept SDs from intraclass
#' correlations on the latent scale, icc_g = tau_g^2 / (sum of tau^2 + residual variance), the residual variance being
#' sigma^2 (gaussian), pi^2 / 3 (logit), 1 (probit) or pi^2 / 6 (cloglog, survival); one number for a single term,
#' or a named list.
#' @section Lifecycle:
#' Experimental: new in the development version; validated against exact results (the power of the t test, parameter recovery), and the interface may change.
#' @param data data frame of the design (or a design from reg_design())
#' @param formula model of the outcome, left side the response name(s)
#' @param coef fixed effects, named by model-matrix columns
#' @param sd random-effect SDs, a named list by grouping factor
#' @param cor random-effect correlations, a named list by grouping factor
#' @param icc intraclass correlations of random intercepts (instead of their sd)
#' @param sigma residual SD (gaussian)
#' @param family "gaussian", "binomial", "poisson", "nbinom2", "ordinal" or "survival", or a family object
#' @param link link function (default the family's)
#' @param trials binomial trials (a number, a vector or a column name)
#' @param theta negative binomial shape
#' @param thresholds ordinal thresholds (increasing); the categories are 1, ..., K
#' @param rate,shape Weibull baseline hazard of survival outcomes
#' @param followup administrative censoring time
#' @param censor_rate rate of exponential random censoring
#' @return `data` with the response column(s) added
#' @examples
#' set.seed(1)
#' d <- reg_design(clusters = 20, cluster_size = 15, arms = 2, allocation = "cluster")
#' d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c("(Intercept)" = 0, armtreatment = 0.4),
#'                  icc = 0.05)
#' fit <- reg(y ~ arm + (1 | cluster), d)
#' # a binary outcome with a random intercept and slope over time
#' dl <- reg_design(n = 200, times = 0:3, arms = 2)
#' dl <- reg_simdata(dl, yb ~ arm * time + (1 + time | id), family = "binomial",
#'                   coef = c(-1, 0, 0.2, 0.3), sd = list(id = c(1, 0.3)), cor = list(id = -0.2))
#' @export
reg_simdata <- function(data, formula, coef, sd = NULL, cor = NULL, icc = NULL, sigma = 1, family = "gaussian", link = NULL,
                        trials = 1, theta = 1, thresholds = NULL, rate = 0.1, shape = 1, followup = Inf, censor_rate = 0) {
  d <- if (is.data.frame(data)) data else as.data.frame(data); n <- nrow(d)
  if (is.character(family)) { fam <- family } else { fam <- family$family; if (is.null(link)) link <- family$link }
  fam <- switch(fam, cumulative = , ordinal = "ordinal", cox = , weibull = , survival = "survival", gaussian = "gaussian", binomial = "binomial",
                poisson = "poisson", nbinom2 = , negbin = "nbinom2", stop("reg_simdata(): family '", fam, "' is not simulated here; write the response in your own generator"))
  if (is.null(link)) link <- switch(fam, gaussian = "identity", binomial = "logit", ordinal = "logit", poisson = , nbinom2 = "log", survival = "log")
  if (length(formula) != 3) stop("reg_simdata(): the formula needs a left side (the response)")
  lhs <- formula[[2]]; env <- environment(formula)
  ps <- sim_parse(formula)
  X <- sim_design(ps, "fixed", ps$tt, d, env)
  off <- if (ps$has_off) { o <- stats::model.offset(stats::model.frame(ps$tt, d, na.action = stats::na.pass)); if (is.null(o)) 0 else o } else 0
  if (fam == "survival") X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (is.null(names(coef)) && length(coef) == ncol(X)) names(coef) <- colnames(X)
  miss <- setdiff(colnames(X), names(coef)); bad <- setdiff(names(coef), colnames(X))
  if (length(miss) || length(bad)) stop("reg_simdata(): coef must give every fixed effect by its model-matrix name: ",
                                        paste0("\"", colnames(X), "\"", collapse = ", "),
                                        if (length(bad)) paste0("; not columns: ", paste0("\"", bad, "\"", collapse = ", ")), call. = FALSE)
  eta <- drop(X %*% coef[colnames(X)]) + off
  # random effects
  specs <- ps$specs
  if (length(specs)) {
    glab <- ps$glab
    Zs <- lapply(seq_along(specs), function(j) if (ps$z_int[j]) matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")) else sim_design(ps, paste0("z", j), ps$z_tt[[j]], d, env))
    if (!is.null(icc)) {
      iccl <- if (is.list(icc)) icc else { if (length(specs) != 1) stop("reg_simdata(): with several random-effect terms give icc as a named list"); stats::setNames(list(icc), glab) }
      if (any(unlist(iccl) < 0) || sum(unlist(iccl)) >= 1) stop("reg_simdata(): ICCs must be non-negative and sum to less than 1")
      lv <- sim_latent_var(fam, link, sigma); tot <- lv / (1 - sum(unlist(iccl)))
      sd <- if (is.null(sd)) list() else sd
      for (g in names(iccl)) { j <- match(g, glab); if (is.na(j)) stop("reg_simdata(): icc for '", g, "', which is not a grouping factor: ", paste(glab, collapse = ", "))
        if (ncol(Zs[[j]]) != 1 || colnames(Zs[[j]]) != "(Intercept)") stop("reg_simdata(): icc applies to random intercepts; give sd for '", g, "'")
        sd[[g]] <- sqrt(iccl[[g]] * tot) }
    }
    for (j in seq_along(specs)) {
      g <- glab[j]; s <- sd[[g]]
      if (is.null(s)) stop("reg_simdata(): give sd (or icc) for the random effects of '", g, "'")
      q <- ncol(Zs[[j]]); s <- rep_len(s, q)
      grp <- sim_group(specs[[j]]$group, d, env); G <- attr(grp, "G")
      if (q == 1) { eta <- eta + Zs[[j]][, 1] * (s * stats::rnorm(G))[grp]; next }
      R <- diag(q); cj <- cor[[g]]
      if (!is.null(cj)) { if (is.matrix(cj)) R <- cj else { R[] <- cj; diag(R) <- 1 } }
      if (identical(specs[[j]]$structure, "diag")) R <- diag(q)
      S <- R * outer(s, s); L <- tryCatch(t(chol(S)), error = function(e) { ev <- eigen(S, symmetric = TRUE); ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), q) })
      B <- matrix(stats::rnorm(G * q), G, q) %*% t(L)
      eta <- eta + rowSums(Zs[[j]] * B[grp, , drop = FALSE])
    }
  }
  inv <- switch(link, identity = identity, logit = stats::plogis, probit = stats::pnorm, cloglog = function(x) -expm1(-exp(x)), log = exp,
                stop("reg_simdata(): link '", link, "' is not available"))
  lhs_names <- function() if (is.name(lhs)) as.character(lhs) else vapply(as.list(lhs)[-1], function(e) paste(deparse(e), collapse = ""), "")
  switch(fam,
    gaussian = { d[[lhs_names()[1]]] <- eta + stats::rnorm(n, 0, sigma) },
    binomial = { tr <- if (is.character(trials)) d[[trials]] else rep_len(trials, n); y <- stats::rbinom(n, tr, inv(eta)); nmv <- lhs_names()
      if (length(nmv) == 2) { d[[nmv[1]]] <- y; d[[nmv[2]]] <- tr - y } else { if (any(tr != 1)) stop("reg_simdata(): with trials > 1 the left side is cbind(successes, failures)"); d[[nmv]] <- y } },
    poisson = { d[[lhs_names()[1]]] <- stats::rpois(n, exp(eta)) },
    nbinom2 = { d[[lhs_names()[1]]] <- stats::rnbinom(n, size = theta, mu = exp(eta)) },
    ordinal = { if (is.null(thresholds) || is.unsorted(thresholds, strictly = TRUE)) stop("reg_simdata(): give increasing thresholds for the ordinal outcome")
      e <- if (link == "probit") stats::rnorm(n) else stats::rlogis(n)
      d[[lhs_names()[1]]] <- factor(findInterval(eta + e, thresholds) + 1L, levels = seq_len(length(thresholds) + 1), ordered = TRUE) },
    survival = { nmv <- lhs_names(); if (length(nmv) != 2) stop("reg_simdata(): a survival outcome has left side Surv(time, status)")
      T <- (-log(stats::runif(n)) / (rate * exp(eta)))^(1 / shape)
      C <- rep(followup, n); if (censor_rate > 0) C <- pmin(C, stats::rexp(n, censor_rate))
      d[[nmv[1]]] <- pmin(T, C); d[[nmv[2]]] <- as.integer(T <= C) })
  d
}
