# ---------------------------------------------------------------------------------------------
# Complex survey designs: point estimates from the design-weighted (pseudo-likelihood) fit, standard errors by
# Taylor linearization of the estimating equations over strata and sampling units (Binder 1983), with finite
# population corrections and multistage designs (Sarndal, Swensson and Wretman 1992); validated against survey::svyglm().
# ---------------------------------------------------------------------------------------------

#' Survey design specification
#'
#' Passed to `reg(..., design = svy_design(...))`. Sampling units by stage (`ids = ~ psu` or `~ psu + ssu`, `~ 1`
#' for none), strata (`~ stratum`, one per stage at most), sampling weights, and finite population corrections
#' (population sizes or sampling fractions, one per stage). `nest = TRUE` relabels PSUs within strata.
#' `lonely_psu` sets what a stratum with one PSU contributes (as options(survey.lonely.psu)).
#' @param ids,strata,weights,fpc one-sided formulas (or NULL)
#' @param nest relabel PSU ids within strata
#' @param lonely_psu "fail", "adjust", "average", "remove" or "certainty"
#' @param subset optional logical expression (evaluated in the data): a domain; the variance keeps every PSU
#' @param scale models with random effects: how the unit weights are scaled within each cluster before they enter the
#'   cluster's likelihood: "size" (to sum to the cluster's sample size, the default), "effective" (to its effective
#'   sample size, (sum w)^2 / sum w^2) or "none"
#' @details With random effects in the formula (two-level designs: every term on one grouping factor), `weights` takes
#'   two variables, `~ cluster_weight + unit_weight`: the clusters' sampling weights and the units' weights given their
#'   cluster. The model is fitted by multilevel pseudo-likelihood (Pfeffermann et al. 1998; Rabe-Hesketh and Skrondal
#'   2006) for gaussian, binomial and Poisson families (closed form for gaussian, Laplace or `nAGQ` adaptive quadrature
#'   otherwise), with design-based standard errors; the PSUs default to the clusters.
#' @export
svy_design <- function(ids = ~1, strata = NULL, weights = NULL, fpc = NULL, nest = FALSE,
                       lonely_psu = c("fail", "adjust", "average", "remove", "certainty"), subset = NULL,
                       scale = c("size", "effective", "none")) {
  structure(list(ids = ids, strata = strata, weights = weights, fpc = fpc, nest = nest, lonely = match.arg(lonely_psu),
                 subset = substitute(subset), scale = match.arg(scale)), class = "svy_spec")
}

# design pieces for the rows of data: cluster and strata matrices (one column per stage), nPSU and population sizes
svy_build <- function(spec, data) {
  ev <- function(f) if (is.null(f)) NULL else stats::model.frame(f, data, na.action = stats::na.pass)
  n <- nrow(data)
  idf <- ev(spec$ids); cl <- if (is.null(idf) || !ncol(idf)) matrix(seq_len(n), n, 1) else as.matrix(as.data.frame(lapply(idf, function(z) as.integer(factor(z)))))
  ns <- ncol(cl)
  stf <- ev(spec$strata)
  st <- if (is.null(stf) || !ncol(stf)) matrix(1L, n, ns) else { s <- as.matrix(as.data.frame(lapply(stf, function(z) as.integer(factor(z)))))
    if (ncol(s) < ns) s <- cbind(s, matrix(1L, n, ns - ncol(s))); s }
  if (spec$nest) for (k in seq_len(ns)) cl[, k] <- as.integer(factor(paste(st[, k], cl[, k])))
  # stages below the first: ids nested in the higher-stage units
  if (ns > 1) for (k in 2:ns) { cl[, k] <- as.integer(factor(paste(cl[, k - 1], cl[, k]))); st[, k] <- as.integer(factor(paste(cl[, k - 1], st[, k]))) }
  w <- if (is.null(spec$weights)) rep(1, n) else as.numeric(ev(spec$weights)[[1]])
  nPSU <- vapply(seq_len(ns), function(k) { key <- if (k == 1) st[, 1] else paste(cl[, k - 1], st[, k]); u <- tapply(cl[, k], key, function(z) length(unique(z))); as.numeric(u[as.character(key)]) }, numeric(n))
  nPSU <- matrix(nPSU, n)
  pop <- NULL
  if (!is.null(spec$fpc)) { fp <- as.matrix(ev(spec$fpc)); pop <- matrix(Inf, n, ns)
    for (k in seq_len(ncol(fp))) pop[, k] <- if (all(fp[, k] <= 1)) nPSU[, k] / fp[, k] else fp[, k] }
  # no weights given: the inverse of the sampling probabilities implied by the fpc's (as svydesign)
  if (is.null(spec$weights) && !is.null(pop)) w <- apply(pop / nPSU, 1, prod)
  list(cluster = cl, strata = st, weights = w, nPSU = nPSU, pop = pop, lonely = spec$lonely,
       degf = length(unique(cl[, 1])) - length(unique(st[, 1])))
}

# linearization covariance of the coefficients of a weighted GLM-type fit: influence of each row, x_i r_i w_i A^-1
svy_vcov <- function(fit, des, keep) {
  n_all <- nrow(des$cluster)
  fam <- fit$family; X <- fit$X
  if (!fit$type %in% c("lm", "glm")) stop("survey designs: linear and generalized linear models without random effects")
  w <- fit$weights; if (is.null(w)) w <- rep(1, nrow(X))
  if (fam$code == 0) { r <- fit$y - fit$fitted; ww <- w } else {
    m <- if (!is.null(fit$trials)) fit$trials else 1
    mu <- fit$fitted / m; eta <- fit$eta; dme <- fam$mu.eta(eta)
    vf <- switch(fam$family, binomial = mu * (1 - mu), poisson = mu, Gamma = mu^2, gaussian = rep(1, length(mu)), inverse.gaussian = mu^3,
                 stop("survey designs: gaussian, binomial, poisson, Gamma or inverse gaussian families"))
    yy <- fit$y / m
    r <- (yy - mu) / dme; ww <- w * m * dme^2 / vf
  }
  A <- solve(crossprod(X, X * ww))
  U <- matrix(0, n_all, ncol(X)); U[keep, ] <- (X * (r * ww)) %*% A
  cl <- des$cluster - 1L; st <- des$strata - 1L; storage.mode(cl) <- storage.mode(st) <- "integer"
  pop <- if (is.null(des$pop)) matrix(0, 0, 0) else des$pop
  V <- svy_var_cpp(U, cl, st, des$nPSU, pop, match(des$lonely, c("fail", "adjust", "average", "remove", "certainty")) - 1L)
  dimnames(V) <- list(colnames(X), colnames(X))
  V
}

fit_survey <- function(formula, data, family, spec, cl, env, offset = NULL, ...) {
  if (!inherits(spec, "svy_spec")) stop("design must come from svy_design()")
  data <- as.data.frame(data)
  des <- svy_build(spec, data)
  dom <- if (is.null(spec$subset)) rep(TRUE, nrow(data)) else { z <- eval(spec$subset, data, env); z & !is.na(z) }
  d2 <- data; d2$.svy_w <- des$weights
  if (!is.null(offset)) { if (length(offset) != nrow(data)) stop("offset must have one value per row of data"); d2$.svy_o <- as.numeric(offset) }
  fit <- do.call(reg, c(list(formula = formula, data = d2[dom, , drop = FALSE], family = family, weights = quote(.svy_w)),
                        if (!is.null(offset)) list(offset = quote(.svy_o)), list(...)))
  if (!fit$type %in% c("lm", "glm")) stop("survey designs: linear and generalized linear models without random effects")
  # the domain's rows inside the full design, then the rows the model used
  rows <- fit$frame$rows; if (is.logical(rows)) rows <- which(rows); if (is.character(rows)) rows <- match(rows, rownames(d2[dom, , drop = FALSE]))
  keep <- which(dom)[rows]
  V <- svy_vcov(fit, des, keep)
  # degrees of freedom: PSUs minus strata among the units with positive weight in the domain (as survey's degf)
  degf <- if (any(!dom)) length(unique(des$cluster[dom, 1])) - length(unique(des$strata[dom, 1])) else des$degf
  fit$svy <- list(V = V, degf = degf, df = degf + 1 - length(fit$beta), nPSU = length(unique(des$cluster[, 1])),
                  nstrata = length(unique(des$strata[, 1])), stages = ncol(des$cluster), lonely = des$lonely, domain = !is.null(spec$subset))
  fit$vcov_model <- fit$vcov; fit$vcov <- V; fit$call <- cl
  fit
}
