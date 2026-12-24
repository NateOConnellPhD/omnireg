# ---------------------------------------------------------------------------------------------
# Bayesian fits (NUTS) for models outside the mixed-model engine: Cox (with frailties / random effects),
# multinomial and adjacent-category logit (with random effects), quantile regression (asymmetric Laplace working
# likelihood, with random effects) and nonlinear (mixed) models. Random effects are sampled non-centred: b = T u,
# T = diag(sd) chol(R), log SDs and the correlation's canonical partial correlations (tanh scale, LKJ prior).
# ---------------------------------------------------------------------------------------------

prior_lp_r <- function(pr, x) {
  switch(as.character(pr$type),
    "0" = list(lp = 0, d = 0),
    "1" = { z <- (x - pr$a) / pr$b; list(lp = -0.5 * z^2, d = -z / pr$b) },
    "2" = { z <- (x - pr$a) / pr$b; list(lp = -0.5 * (pr$c + 1) * log1p(z^2 / pr$c), d = -(pr$c + 1) * z / (pr$b * (pr$c + z^2))) },
    "3" = { z <- (x - pr$a) / pr$b; list(lp = -log1p(z^2), d = -2 * z / (pr$b * (1 + z^2))) },
    "4" = { z <- x / pr$b; list(lp = -0.5 * z^2, d = -z / pr$b) },
    "5" = { z <- x / pr$b; list(lp = -0.5 * (pr$c + 1) * log1p(z^2 / pr$c), d = -(pr$c + 1) * z / (pr$b * (pr$c + z^2))) },
    "6" = { z <- x / pr$b; list(lp = -log1p(z^2), d = -2 * z / (pr$b * (1 + z^2))) },
    "7" = list(lp = -pr$a * x, d = -pr$a + 0 * x))
}

# Cholesky factor of a correlation matrix from unconstrained y (CPCs z = tanh(y)), with the LKJ(eta) log density of
# the correlation plus the log Jacobian of y -> W (Stan's lkj_corr_cholesky with the CPC transform)
cpc_W <- function(y, k, eta = 1) {
  W <- diag(k); lj <- 0; lk <- 0
  if (k > 1) { z <- tanh(y); m <- 0
    for (i in 2:k) { ss <- 0
      for (j in 1:(i - 1)) { m <- m + 1; W[i, j] <- z[m] * sqrt(1 - ss); lj <- lj + log1p(-z[m]^2) + 0.5 * log1p(-ss); ss <- ss + W[i, j]^2 }
      W[i, i] <- sqrt(1 - ss); lk <- lk + (k - i + 2 * eta - 2) * log(W[i, i]) } }
  list(W = W, lp = lj + lk)
}
cor_to_y <- function(R) { k <- nrow(R); if (k < 2) return(numeric(0)); W <- t(chol(R)); y <- numeric(0)
  for (i in 2:k) { ss <- 0; for (j in 1:(i - 1)) { z <- W[i, j] / sqrt(1 - ss); y <- c(y, atanh(max(min(z, 0.999999), -0.999999))); ss <- ss + W[i, j]^2 } }; y }

# the model pieces: log-likelihood and gradient in (beta, extra, b), random-effects terms, a constructor for workers
bg_model <- function(fit) {
  if (!is.null(fit$nl)) return(bg_nonlinear(fit))
  switch(fit$type, cox = bg_cox(fit), categorical = bg_categorical(fit), rq = bg_quantile(fit), lqmm = bg_quantile(fit),
         stop("Bayesian refits for this model type are not available"))
}
bg_terms_from <- function(re, dims, offs, colnames_list) lapply(seq_along(re), function(t) list(group = re[[t]]$group, d = dims[t], L = length(re[[t]]$levels),
  off = offs[t], cn = colnames_list[[t]], levels = re[[t]]$levels))
bg_cox <- function(fit) {
  a <- fit$cox$new_args; terms <- if (fit$nore) list() else bg_terms_from(fit$re, vapply(fit$re, function(r) ncol(r$Xt), 0L), fit$cox$offs, lapply(fit$re, function(r) colnames(r$Xt)))
  list(make = function() { ptr <- do.call(cox_new, a)
         function(beta, extra, b) { o <- cox_lg(ptr, beta, b); p <- length(beta); list(ll = o$loglik, gb = o$gradient[seq_len(p)], ge = numeric(0), gbb = o$gradient[-seq_len(p)]) } },
       p = length(fit$beta), extra = numeric(0), extra_names = character(0), terms = terms, b = if (fit$nore) numeric(0) else fit$cox$b, intercept = NA)
}
bg_categorical <- function(fit) {
  cc <- fit$categorical; terms <- if (fit$nore) list() else bg_terms_from(fit$re, cc$dims, cc$offs, lapply(fit$varcor, colnames))
  A <- cc$A; zr <- cc$zrows; Y <- cc$Y; w <- cc$w; q <- length(cc$b); K1 <- ncol(Y) - 1
  list(make = function() { ptr <- mnl_new(A, zr, q, Y, rep(0, if (is.list(A)) A$nrow else nrow(A)), w)
         function(beta, extra, b) { o <- mnl_lg(ptr, beta, b); list(ll = o$loglik, gb = o$gradient, ge = numeric(0), gbb = o$grad_b) } },
       p = length(fit$beta), extra = numeric(0), extra_names = character(0), terms = terms, b = cc$b, intercept = grep("(Intercept)", names(fit$beta), fixed = TRUE))
}
bg_quantile <- function(fit) {
  tau <- if (fit$type == "rq") fit$rq$tau else fit$lqmm$tau
  X <- fit$X; y <- fit$y - fit$offset; n <- length(y)
  if (fit$type == "lqmm") {
    mf <- build_frame(fit$formula, fit$frame$data_orig, family_info(stats::gaussian()), env = fit$frame$env); re <- mf$re[[1]]
    Z <- as.matrix(re$Xt); cd <- re$codes; G <- length(re$levels); d <- ncol(Z)
    terms <- list(list(group = re$group, d = d, L = G, off = 0L, cn = colnames(Z), levels = re$levels))
    sig0 <- fit$lqmm$sigma; b0 <- numeric(G * d)
  } else { terms <- list(); sig0 <- mean((y - drop(X %*% fit$beta)) * (tau - ((y - drop(X %*% fit$beta)) < 0))); b0 <- numeric(0) }
  list(make = function() function(beta, extra, b) {
         s <- exp(extra[1]); e <- y - drop(X %*% beta)
         if (length(b)) { B <- matrix(b, ncol = d, byrow = TRUE); e <- e - rowSums(Z * B[cd + 1L, , drop = FALSE]) }
         psi <- tau - (e < 0); rho <- e * psi
         ll <- n * log(tau * (1 - tau) / s) - sum(rho) / s
         gb <- drop(crossprod(X, psi)) / s; ge <- -n + sum(rho) / s
         gbb <- if (length(b)) as.numeric(t(rowsum(Z * (psi / s), cd + 1L, reorder = TRUE))) else numeric(0)
         list(ll = ll, gb = gb, ge = ge, gbb = gbb) },
       p = ncol(X), extra = log(sig0), extra_names = "sigma (AL scale)", terms = terms, b = b0, intercept = which(colnames(X) == "(Intercept)"))
}
bg_nonlinear <- function(fit) {
  nl <- fit$nl; y <- nl$y; n <- length(y); q <- length(nl$rpn); rj <- match(nl$rpn, nl$pnames); cd <- as.integer(nl$group) - 1L
  G <- if (q) nlevels(nl$group) else 0
  terms <- if (q) list(list(group = names(fit$varcor)[1], d = q, L = G, off = 0L, cn = nl$rpn, levels = levels(nl$group))) else list()
  list(make = function() function(beta, extra, b) {
         s <- exp(extra[1]); B <- if (q) matrix(b, ncol = q, byrow = TRUE) else NULL
         Ph <- nl$phi_of(beta, B); fv <- nl$f_of(Ph, TRUE); r <- y - fv$f
         ll <- -n * log(s) - 0.5 * n * log(2 * pi) - 0.5 * sum(r^2) / s^2
         gphi <- fv$J * (r / s^2)                       # d ll / d phi (n x parameters)
         gb <- unlist(lapply(seq_along(nl$pnames), function(j) drop(crossprod(nl$A[[j]], gphi[, j]))))
         gbb <- if (q) as.numeric(t(rowsum(gphi[, rj, drop = FALSE], cd + 1L, reorder = TRUE))) else numeric(0)
         list(ll = ll, gb = gb, ge = -n + sum(r^2) / s^2, gbb = gbb) },
       p = length(fit$beta), extra = log(fit$sigma), extra_names = "sigma", terms = terms, b = if (q) as.numeric(t(nl$B)) else numeric(0), intercept = integer(0))
}

#' Bayesian refit by NUTS for Cox, multinomial, quantile and nonlinear models
#'
#' Samples the posterior of a fitted Cox model (with random effects / frailties), multinomial or adjacent-category
#' model (with random effects), quantile regression or quantile mixed model (asymmetric Laplace working likelihood;
#' Yu and Moyeed 2001; its posterior SDs are not calibrated for the quantile, use the likelihood fit's sandwich or
#' bootstrap for that), or nonlinear (mixed) model from `reg_nl()`. `reg(..., method = "bayes")` calls this for the
#' first three. Random effects are sampled non-centred, with SD and LKJ correlation priors from `prior`.
#' @section Lifecycle:
#' Experimental: validated by simulation-based calibration, finite-difference gradients, exact posteriors and the likelihood fits, not against another Bayesian package; the interface (priors in particular) and some defaults may change.
#' @param fit a likelihood fit of one of these types
#' @param prior `reg_prior()`: `b` and `intercept` for the coefficients, `sd` for random-effect SDs, `cor` (lkj) for
#'   their correlations, `sigma` for the AL scale or the nonlinear model's residual SD
#' @param chains,iter,warmup,adapt_delta,max_treedepth,seed sampler settings (`iter` includes warmup)
#' @param dense_max largest dimension for a dense metric
#' @param .setup internal: return the log posterior and initial values instead of sampling
#' @export
reg_bayes <- function(fit, prior = reg_prior(), chains = 4, iter = 2000, warmup = floor(iter / 2), adapt_delta = 0.8, max_treedepth = 10,
                      seed = NULL, dense_max = 40, .setup = FALSE) {
  if (!inherits(prior, "reg_prior")) stop("prior must come from reg_prior()")
  if (iter <= warmup) stop("iter must exceed warmup")
  M <- bg_model(fit); p <- M$p; ne <- length(M$extra); terms <- M$terms; nT <- length(terms)
  bn <- names(fit$beta)
  pb <- lapply(seq_len(p), function(j) { s <- if (is.list(prior$b)) { if (!is.null(prior$b[[bn[j]]])) prior$b[[bn[j]]] else if (!is.null(prior$b$.default)) prior$b$.default else "flat" } else prior$b
    if (j %in% M$intercept && !is.null(prior$intercept)) s <- prior$intercept; parse_prior(s, "b") })
  psd <- parse_prior(prior$sd, "sd"); psig <- parse_prior(prior$sigma, "sd"); lkj_eta <- parse_prior(prior$cor, "cor")$a
  # layout of the unconstrained vector
  o <- p + ne; lay <- vector("list", nT)
  for (t in seq_len(nT)) { d <- terms[[t]]$d; nc <- d * (d - 1) / 2
    lay[[t]] <- list(s = o + seq_len(d), y = o + d + seq_len(nc), u = o + d + nc + seq_len(terms[[t]]$L * d)); o <- o + d + nc + terms[[t]]$L * d }
  dim <- o; q <- sum(vapply(terms, function(t) t$L * t$d, 0))
  Tof <- function(x, t) { d <- terms[[t]]$d; sd <- exp(x[lay[[t]]$s]); cw <- cpc_W(x[lay[[t]]$y], d, lkj_eta); list(T = sd * cw$W, sd = sd, W = cw$W, lp = cw$lp) }
  make_logp <- function() {
    llg <- M$make()
    function(x) {
      beta <- x[seq_len(p)]; ex <- x[p + seq_len(ne)]; g <- numeric(dim); lp <- 0
      b <- numeric(q); Ts <- vector("list", nT)
      for (t in seq_len(nT)) { Ts[[t]] <- Tof(x, t); U <- matrix(x[lay[[t]]$u], ncol = terms[[t]]$d, byrow = TRUE)
        b[terms[[t]]$off + seq_len(length(U))] <- as.numeric(t(U %*% t(Ts[[t]]$T))) }
      r <- llg(beta, ex, b); if (!is.finite(r$ll)) return(list(lp = -Inf, grad = g))
      lp <- r$ll; g[seq_len(p)] <- r$gb; if (ne) g[p + seq_len(ne)] <- r$ge
      for (j in seq_len(p)) { pr <- prior_lp_r(pb[[j]], beta[j]); lp <- lp + pr$lp; g[j] <- g[j] + pr$d }
      if (ne) { s <- exp(ex[1]); pr <- prior_lp_r(psig, s); lp <- lp + pr$lp + ex[1]; g[p + 1] <- g[p + 1] + pr$d * s + 1 }
      for (t in seq_len(nT)) { d <- terms[[t]]$d; L <- terms[[t]]$L; u <- x[lay[[t]]$u]; U <- matrix(u, ncol = d, byrow = TRUE)
        Gb <- matrix(r$gbb[terms[[t]]$off + seq_len(L * d)], ncol = d, byrow = TRUE)        # d ll / d b (levels x d)
        T_ <- Ts[[t]]$T
        g[lay[[t]]$u] <- as.numeric(t(Gb %*% T_)) - u; lp <- lp - 0.5 * sum(u^2)
        GT <- crossprod(Gb, U)                                                            # d ll / d T (d x d)
        sd <- Ts[[t]]$sd
        g[lay[[t]]$s] <- rowSums(GT * T_)
        for (a in seq_len(d)) { pr <- prior_lp_r(psd, sd[a]); lp <- lp + pr$lp + log(sd[a]); g[lay[[t]]$s[a]] <- g[lay[[t]]$s[a]] + pr$d * sd[a] + 1 }
        if (d > 1) { yv <- x[lay[[t]]$y]; lp <- lp + Ts[[t]]$lp
          for (m in seq_along(yv)) { h <- 1e-6; a1 <- b1 <- yv; a1[m] <- a1[m] + h; b1[m] <- b1[m] - h
            ca <- cpc_W(a1, d, lkj_eta); cb <- cpc_W(b1, d, lkj_eta)
            g[lay[[t]]$y[m]] <- sum(GT * (sd * (ca$W - cb$W) / (2 * h))) + (ca$lp - cb$lp) / (2 * h) } } }
      list(lp = lp, grad = g)
    }
  }
  # initial values from the likelihood fit
  x0 <- numeric(dim); x0[seq_len(p)] <- fit$beta; if (ne) x0[p + seq_len(ne)] <- M$extra
  vc <- if (fit$type == "lqmm") list(fit$lqmm$Psi) else if (!is.null(fit$nl)) fit$varcor else fit$varcor
  for (t in seq_len(nT)) { S <- as.matrix(vc[[t]]); d <- terms[[t]]$d; sd <- pmax(sqrt(diag(S)), 0.05 * max(sqrt(diag(S)), 0.1))
    R <- if (d > 1) stats::cov2cor(S + diag(1e-8, d)) else matrix(1)
    x0[lay[[t]]$s] <- log(sd); if (d > 1) x0[lay[[t]]$y] <- cor_to_y(R + diag(1e-6, d)) / (1 + 1e-6)
    Tm <- Tof(x0, t)$T; B <- matrix(M$b[terms[[t]]$off + seq_len(terms[[t]]$L * d)], ncol = d, byrow = TRUE)
    U <- tryCatch(t(solve(Tm, t(B))), error = function(e) matrix(0, terms[[t]]$L, d)); x0[lay[[t]]$u] <- as.numeric(t(U)) }
  if (.setup) return(list(make_logp = make_logp, x0 = x0, dim = dim))
  if (!is.null(seed)) set.seed(seed)
  lp0 <- make_logp()
  Minv0 <- NULL
  if (dim <= dense_max) {
    Hs <- vapply(seq_len(dim), function(j) { h <- 1e-4 * max(1, abs(x0[j])); a <- b <- x0; a[j] <- a[j] + h; b[j] <- b[j] - h
      (lp0(a)$grad - lp0(b)$grad) / (2 * h) }, numeric(dim))
    Hs <- -(Hs + t(Hs)) / 2; ev <- eigen(Hs, symmetric = TRUE)
    if (all(is.finite(ev$values)) && min(ev$values) > 1e-8) Minv0 <- ev$vectors %*% (t(ev$vectors) / ev$values)
  }
  seeds <- sample.int(.Machine$integer.max, chains); nsave <- iter - warmup
  inits <- lapply(seq_len(chains), function(ch) { set.seed(seeds[ch]); x <- x0 + stats::rnorm(dim, 0, 0.05); if (!is.finite(lp0(x)$lp)) x0 else x })
  t0 <- as.numeric(Sys.time())
  run <- function(ch) { set.seed(seeds[ch]); nuts_r_chain(make_logp(), inits[[ch]], as.integer(warmup), as.integer(nsave), adapt_delta, as.integer(max_treedepth),
                                                        dim <= dense_max, Minv0) }
  par <- requireNamespace("future.apply", quietly = TRUE) && requireNamespace("future", quietly = TRUE) && future::nbrOfWorkers() > 1
  res <- if (par) future.apply::future_lapply(seq_len(chains), run, future.seed = TRUE) else lapply(seq_len(chains), run)
  t1 <- as.numeric(Sys.time())
  # reported parameters
  rep_names <- c(bn, M$extra_names, unlist(lapply(seq_len(nT), function(t) { tt <- terms[[t]]; cn <- tt$cn
    c(sprintf("sd(%s: %s)", tt$group, cn), if (tt$d > 1) { pr <- which(lower.tri(diag(tt$d)), arr.ind = TRUE); sprintf("cor(%s: %s,%s)", tt$group, cn[pr[, 2]], cn[pr[, 1]]) }) })))
  report <- function(x) { out <- c(x[seq_len(p)], if (ne) exp(x[p + seq_len(ne)]))
    for (t in seq_len(nT)) { Tt <- Tof(x, t); out <- c(out, Tt$sd); if (terms[[t]]$d > 1) { R <- tcrossprod(Tt$W); out <- c(out, R[lower.tri(R)]) } }; out }
  arr <- array(NA_real_, c(nsave, chains, length(rep_names)), dimnames = list(NULL, paste0("chain", seq_len(chains)), rep_names))
  bsum <- numeric(q); bsq <- numeric(q)
  for (ch in seq_len(chains)) { D <- res[[ch]]$draws; arr[, ch, ] <- t(apply(D, 1, report))
    for (t in seq_len(nT)) { d <- terms[[t]]$d; L <- terms[[t]]$L
      for (i in seq_len(nsave)) { Tm <- Tof(D[i, ], t)$T; U <- matrix(D[i, lay[[t]]$u], ncol = d, byrow = TRUE); bb <- as.numeric(t(U %*% t(Tm)))
        ix <- terms[[t]]$off + seq_len(L * d); bsum[ix] <- bsum[ix] + bb; bsq[ix] <- bsq[ix] + bb^2 } } }
  S <- nsave * chains
  diag_tab <- t(vapply(rep_names, function(nm) mcmc_diag(matrix(arr[, , nm], nsave)), numeric(3)))
  allm <- matrix(arr, S, length(rep_names), dimnames = list(NULL, rep_names))
  post <- function(v) utils::tail(v, nsave)
  ndiv <- sum(sapply(res, function(r) sum(post(r$divergent)))); ntd <- sum(sapply(res, function(r) sum(post(r$treedepth) >= max_treedepth)))
  ebfmi <- sapply(res, function(r) { e <- post(r$energy); sum(diff(e)^2) / sum((e - mean(e))^2) })
  out <- fit; base <- fit$type
  out$type <- "bayes"
  out$beta <- stats::setNames(colMeans(allm[, bn, drop = FALSE]), bn); out$vcov <- stats::cov(allm[, bn, drop = FALSE]); dimnames(out$vcov) <- list(bn, bn)
  if (nT) { rf <- list(); vcn <- list()
    for (t in seq_len(nT)) { tt <- terms[[t]]; ix <- tt$off + seq_len(tt$L * tt$d)
      rf[[tt$group]] <- matrix(bsum[ix] / S, ncol = tt$d, byrow = TRUE, dimnames = list(tt$levels, tt$cn))
      sdm <- colMeans(allm[, sprintf("sd(%s: %s)", tt$group, tt$cn), drop = FALSE]); R <- diag(tt$d)
      if (tt$d > 1) { pr <- which(lower.tri(R), arr.ind = TRUE)
        for (a in seq_len(nrow(pr))) R[pr[a, 1], pr[a, 2]] <- R[pr[a, 2], pr[a, 1]] <- mean(allm[, sprintf("cor(%s: %s,%s)", tt$group, tt$cn[pr[a, 2]], tt$cn[pr[a, 1]])]) }
      vcn[[tt$group]] <- outer(sdm, sdm) * R; dimnames(vcn[[tt$group]]) <- list(tt$cn, tt$cn) }
    out$ranef <- rf; out$varcor <- vcn }
  out$bayes <- list(draws = arr, lp = sapply(res, function(r) post(r$lp)), diagnostics = diag_tab, prior = prior, chains = chains, iter = iter, warmup = warmup,
                    adapt_delta = adapt_delta, max_treedepth = max_treedepth, divergences = ndiv, treedepth_hits = ntd, ebfmi = ebfmi,
                    stepsize = sapply(res, `[[`, "stepsize_final"), time = t1 - t0, generic = TRUE, base_type = base, collapsed = FALSE,
                    layout = list(collapsed = FALSE, nx = ne), mle = fit[c("beta", "varcor")])
  out$deviance <- NA_real_; out$logLik <- NA_real_; out$cache <- new.env(parent = emptyenv())
  if (ndiv > 0) warning(sprintf("%d divergent transitions after warmup; raise adapt_delta (now %.2f)", ndiv, adapt_delta))
  bad <- which(diag_tab[, "rhat"] > 1.01)
  if (length(bad)) warning(sprintf("R-hat above 1.01 for %s; run longer chains", paste(rownames(diag_tab)[bad], collapse = ", ")))
  out
}
