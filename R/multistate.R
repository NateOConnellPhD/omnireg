# Markov multi-state models: data preparation, transition hazards from a Cox model stratified by transition, and
# Aalen-Johansen transition probabilities with their covariances (Andersen, Borgan, Gill and Keiding 1993;
# Putter, Fiocco and Geskus 2007; de Wreede, Fiocco and Putter 2010).

#' Transition matrix of a multi-state model
#'
#' `reg_transmat(list(c(2, 3), 3, integer(0)))` numbers the possible transitions: element i of the list holds the
#' states reachable directly from state i. Shortcuts: `"illness-death"` (healthy -> illness, healthy -> death,
#' illness -> death) and `"competing"` (state 1 to each of `ncause` absorbing causes). The result is an S x S
#' matrix with the transition numbers and `NA` where no direct transition exists.
#' @param x a list of reachable states, or "illness-death" or "competing"
#' @param names state names
#' @param ncause number of causes for "competing"
#' @export
reg_transmat <- function(x, names = NULL, ncause = 2) {
  if (is.character(x)) {
    x <- match.arg(x, c("illness-death", "competing"))
    if (x == "illness-death") { x <- list(c(2L, 3L), 3L, integer(0)); if (is.null(names)) names <- c("healthy", "illness", "death") }
    else { x <- c(list(1L + seq_len(ncause)), rep(list(integer(0)), ncause)); if (is.null(names)) names <- c("event-free", paste0("cause", seq_len(ncause))) }
  }
  S <- length(x); if (is.null(names)) names <- paste0("state", seq_len(S))
  m <- matrix(NA_integer_, S, S, dimnames = list(from = names, to = names)); k <- 0L
  for (i in seq_len(S)) for (j in sort(as.integer(x[[i]]))) { if (j < 1 || j > S || j == i) stop("reg_transmat(): invalid target state ", j, " from ", i); k <- k + 1L; m[i, j] <- k }
  m
}

#' Multi-state data in long (counting-process) format
#'
#' From one row per subject with, for each state, the time it was reached (or the censoring time) and an indicator
#' that it was, builds one row per subject and transition at risk (as mstate's `msprep()`): `id`, `from`, `to`,
#' `trans`, `Tstart`, `Tstop`, `time` (= Tstop - Tstart) and `status`, plus the `keep` columns. From each state the
#' next is the reachable state with the earliest observed time (ties: the lower-numbered state); with none observed
#' the subject is censored at the earliest of the reachable states' times. Fit the transition hazards with
#' `reg(Surv(Tstart, Tstop, status) ~ ... + strata(trans), data)` (clock forward, Markov) or
#' `Surv(time, status)` (clock reset); covariate effects per transition come from [reg_expand_covs()].
#' @param data one row per subject
#' @param trans transition matrix from [reg_transmat()]
#' @param time,status column names (or matrices) per state; NA for the starting state
#' @param keep columns of `data` to carry along
#' @param id subject identifier column (default 1, 2, ...)
#' @param start_state,start_time starting state (default 1) and time (default 0), scalars or column names
#' @return a data frame of class `reg_msdata` with attribute `trans`
#' @export
reg_msprep <- function(data, trans, time, status, keep = NULL, id = NULL, start_state = 1L, start_time = 0) {
  S <- nrow(trans); n <- nrow(data)
  getm <- function(v) { if (is.matrix(v)) return(v); m <- matrix(NA_real_, n, S)
    for (j in seq_len(S)) if (!is.na(v[j])) m[, j] <- as.numeric(data[[v[j]]]); m }
  Tm <- getm(time); Sm <- getm(status)
  ids <- if (is.null(id)) seq_len(n) else data[[id]]
  st <- if (is.character(start_state)) as.integer(data[[start_state]]) else rep(as.integer(start_state), n)
  t0 <- if (is.character(start_time)) as.numeric(data[[start_time]]) else rep(start_time, n)
  out <- list(); active <- seq_len(n); warned <- character(0)
  for (step in seq_len(S)) {
    if (!length(active)) break
    nxt <- rep(NA_integer_, length(active)); tstop <- rep(NA_real_, length(active))
    for (s in unique(st[active])) {
      ii <- which(st[active] == s); r <- which(!is.na(trans[s, ]))
      if (!length(r)) { nxt[ii] <- 0L; next }
      tt <- Tm[active[ii], r, drop = FALSE]; ss <- Sm[active[ii], r, drop = FALSE]
      te <- tt; te[ss != 1 | is.na(ss)] <- Inf
      best <- apply(te, 1, function(z) if (all(!is.finite(z))) NA_integer_ else which.min(z))
      ev <- !is.na(best)
      tmin <- apply(tt, 1, min, na.rm = TRUE)
      if (any(ev & te[cbind(seq_along(ii), ifelse(ev, best, 1))] > tmin)) warned <- c(warned, s)
      nxt[ii[ev]] <- r[best[ev]]; tstop[ii[ev]] <- te[cbind(which(ev), best[ev])]
      nxt[ii[!ev]] <- -1L; tstop[ii[!ev]] <- tmin[!ev]
      for (j in seq_along(r)) {
        out[[length(out) + 1]] <- data.frame(.row = active[ii], id = unname(ids[active[ii]]), from = s, to = r[j], trans = unname(trans[s, r[j]]),
                                             Tstart = unname(t0[active[ii]]), Tstop = unname(tstop[ii]), status = as.numeric(nxt[ii] == r[j]),
                                             row.names = NULL)
      }
    }
    go <- nxt > 0L
    t0[active[go]] <- tstop[go]; st[active[go]] <- nxt[go]; active <- active[go]
  }
  if (length(warned)) warning("reg_msprep(): from state(s) ", paste(unique(warned), collapse = ", "),
                              " some subjects have a censoring time below their observed transition time; the transition was used")
  res <- do.call(rbind, out); res <- res[order(res$.row, res$Tstart, res$trans), , drop = FALSE]
  if (any(res$Tstop < res$Tstart)) stop("reg_msprep(): a state's time is before the time the previous state was reached")
  res$time <- res$Tstop - res$Tstart
  if (length(keep)) res <- cbind(res, data[res$.row, keep, drop = FALSE])
  res$.row <- NULL; rownames(res) <- NULL
  res <- res[, c("id", "from", "to", "trans", "Tstart", "Tstop", "time", "status", keep), drop = FALSE]
  structure(res, class = c("reg_msdata", "data.frame"), trans = trans)
}

#' Transition-specific covariates
#'
#' For each covariate, one column per transition equal to the covariate on that transition's rows and 0
#' elsewhere (factors: one column per contrast of their treatment coding), named `cov.k` (as mstate's
#' `expand.covs()`), so that `reg(Surv(Tstart, Tstop, status) ~ age.1 + age.2 + strata(trans), msdata)` has a
#' separate effect per transition. Factor columns are named from the variable and level (`longnames = TRUE`,
#' made syntactic: level "20-40" of `age` gives `age20.40.k`) or the contrast's number (`age1.k`).
#' @param msdata a `reg_msdata` data frame
#' @param covs covariate names
#' @param longnames name factor columns by their levels (TRUE) or by number
#' @return the data with the new columns; attribute `expanded` lists them by covariate
#' @export
reg_expand_covs <- function(msdata, covs, longnames = TRUE) {
  tr <- msdata$trans; K <- max(tr); made <- list()
  for (cv in covs) {
    x <- msdata[[cv]]
    M <- if (is.numeric(x) || is.logical(x)) { m <- matrix(as.numeric(x)); colnames(m) <- make.names(cv); m }
         else { f <- factor(x); m <- stats::model.matrix(~ f)[, -1, drop = FALSE]
           colnames(m) <- if (longnames) make.names(paste0(cv, levels(f)[-1])) else paste0(make.names(cv), seq_len(ncol(m))); m }
    for (j in seq_len(ncol(M))) for (k in seq_len(K)) { nm <- paste0(colnames(M)[j], ".", k); msdata[[nm]] <- M[, j] * (tr == k); made[[cv]] <- c(made[[cv]], nm) }
  }
  attr(msdata, "expanded") <- made
  msdata
}

#' Cumulative transition hazards of a multi-state Cox model
#'
#' From a Cox model stratified by transition (`strata(trans)`), the cumulative hazard of each transition for a
#' covariate profile, on the union of all transitions' event times, with the covariances of every pair: the
#' Breslow (or Efron) martingale part, plus the coefficients' part through their joint covariance (as mstate's
#' `msfit()`, `vartype = "aalen"`).
#' @param fit a Cox model from reg() with `strata(trans)`
#' @param newdata one row per transition (in transition order), with the transition-specific covariates; NULL:
#'   all covariates 0
#' @param trans transition matrix
#' @param variance compute the covariances
#' @export
reg_msfit <- function(fit, newdata = NULL, trans, variance = TRUE) {
  if (!identical(fit$type, "cox") || is.null(fit$cox$strata)) stop("reg_msfit(): a Cox model stratified by transition (strata(trans))")
  if (!isTRUE(fit$nore)) stop("reg_msfit(): Cox models without random effects")
  K <- max(trans, na.rm = TRUE); det <- fit$cox$details
  slev <- levels(factor(fit$cox$strata)); snum <- suppressWarnings(as.integer(sub(".*?([0-9]+)$", "\\1", slev)))
  if (anyNA(snum) || !all(seq_len(K) %in% snum)) stop("reg_msfit(): the strata must be the transition numbers 1..", K)
  p <- length(fit$beta)
  if (is.null(newdata)) { X0 <- matrix(0, K, p); eta <- rep(0, K) }
  else { nd <- as.data.frame(newdata); if (nrow(nd) != K) stop("reg_msfit(): newdata needs one row per transition (", K, ")")
    X0 <- if (p) pop_L(fit, nd)$L else matrix(0, K, 0); eta <- if (p) drop(X0 %*% fit$beta) else rep(0, K) }
  U <- sort(unique(det$time)); nu <- length(U)
  dA <- dV <- matrix(0, nu, K); Dq <- matrix(0, nu, K * p)
  for (k in seq_len(K)) {
    j <- which(det$stratum == match(k, snum) - 1L); if (!length(j)) next
    pos <- match(det$time[j], U); r0 <- exp(eta[k] - det$shift)
    dA[pos, k] <- det$hazard[j] * r0; dV[pos, k] <- det$hazard2[j] * r0^2
    if (p) Dq[pos, (k - 1) * p + seq_len(p)] <- r0 * (outer(det$hazard[j], X0[k, ]) - det$xbar_h[j, , drop = FALSE])
  }
  V <- if (p) fit$cox$V$model else matrix(0, 0, 0)
  Haz <- data.frame(time = rep(U, K), Haz = as.vector(apply(dA, 2, cumsum)), trans = rep(seq_len(K), each = nu))
  clock <- if (identical(fit$cox$surv$type, "counting") || (!is.null(fit$cox$surv$start) && any(is.finite(fit$cox$surv$start) & fit$cox$surv$start != 0))) "forward" else "reset"
  out <- list(Haz = Haz, trans = trans, clock = clock, increments = list(time = U, dA = dA, dV = dV, Dq = Dq, V = V, p = p))
  if (variance) {
    Q <- if (p) apply(Dq, 2, cumsum) else NULL; if (p && !is.matrix(Q)) Q <- matrix(Q, nrow = nu)
    vh <- list()
    for (g in seq_len(K)) for (h in g:K) {
      v <- if (g == h) cumsum(dV[, g]) else rep(0, nu)
      if (p) { Qg <- Q[, (g - 1) * p + seq_len(p), drop = FALSE]; Qh <- Q[, (h - 1) * p + seq_len(p), drop = FALSE]; v <- v + rowSums((Qg %*% V) * Qh) }
      vh[[length(vh) + 1]] <- data.frame(time = U, varHaz = v, trans1 = g, trans2 = h)
    }
    out$varHaz <- do.call(rbind, vh)
  }
  structure(out, class = "reg_msfit")
}

#' Transition probabilities of a Markov multi-state model
#'
#' Aalen-Johansen estimates P(s, t) of being in each state at times t > s given the state at `predt` = s, as the
#' product integral of the transition hazards from [reg_msfit()] (forward in time), with standard errors from the
#' martingale recursion of Andersen et al. (1993) (Aalen or Greenwood type) plus, for Cox models with covariates, the
#' coefficients' part through the derivative of the product integral (de Wreede, Fiocco and Putter 2010). One pass
#' over the event times in C++. Valid for clock-forward (Markov) models.
#' @param msfit a `reg_msfit` object
#' @param predt the starting time s
#' @param method "aalen" (default; each step's noise is also propagated through I + dA(t)) or "greenwood" (the
#'   first-order delta method), as mstate's `probtrans()`
#' @param covariance also return each starting state's full covariance matrices
#' @param beta for Cox models with covariates: "exact" (default) carries the derivative of the product integral in
#'   the coefficients, so their covariance enters at every pair of times; "increments" adds each time's increment of
#'   the hazards' covariance (coefficients' part included) to the step's noise, which drops that covariance across
#'   times (mstate's `probtrans()`)
#' @return a list with one data frame per starting state (time, pstate1..S, se1..S), class `reg_probtrans`
#' @export
reg_probtrans <- function(msfit, predt = 0, method = c("aalen", "greenwood"), covariance = FALSE, beta = c("exact", "increments")) {
  method <- match.arg(method); beta <- match.arg(beta)
  trm <- msfit$trans; fromst <- unique(which(!is.na(trm), arr.ind = TRUE)[, 1]); entered <- unique(which(!is.na(trm), arr.ind = TRUE)[, 2])
  if (identical(msfit$clock, "reset") && any(fromst %in% entered)) stop("reg_probtrans(): the Aalen-Johansen estimator needs a clock-forward (Markov) model, Surv(Tstart, Tstop, status); a clock-reset (semi-Markov) model has no product-integral transition probabilities")
  inc <- msfit$increments; tr <- msfit$trans; S <- nrow(tr)
  k <- which(!is.na(tr), arr.ind = TRUE); k <- k[order(tr[k]), , drop = FALSE]
  use <- inc$time > predt
  V <- if (inc$p) inc$V else matrix(0, 0, 0); Tn <- ncol(inc$dA)
  dC <- matrix(0, 0, 0)
  if (beta == "increments" && inc$p) {
    # increments of the full covariance of the cumulative hazards: martingale part plus the coefficients' part
    Q <- apply(inc$Dq, 2, cumsum); if (!is.matrix(Q)) Q <- matrix(Q, nrow = nrow(inc$Dq)); p <- inc$p
    full <- matrix(0, nrow(Q), Tn * Tn)
    for (g in seq_len(Tn)) for (h in seq_len(Tn)) full[, g + Tn * (h - 1)] <- rowSums((Q[, (g - 1) * p + seq_len(p), drop = FALSE] %*% V) * Q[, (h - 1) * p + seq_len(p), drop = FALSE])
    dC <- full - rbind(0, full[-nrow(full), , drop = FALSE])
    for (g in seq_len(Tn)) dC[, g + Tn * (g - 1)] <- dC[, g + Tn * (g - 1)] + inc$dV[, g]
    dC <- dC[use, , drop = FALSE]
  }
  r <- aj_probtrans_cpp(S, as.integer(k[, 1] - 1L), as.integer(k[, 2] - 1L), inc$dA[use, , drop = FALSE], inc$dV[use, , drop = FALSE],
                        inc$Dq[use, , drop = FALSE], V, covariance, if (method == "aalen") 0L else 1L, dC)
  tt <- c(predt, inc$time[use]); nm <- rownames(tr)
  res <- lapply(seq_len(S), function(i) {
    cols <- i + S * (seq_len(S) - 1)
    Pm <- rbind(as.numeric(seq_len(S) == i), r$P[, cols, drop = FALSE]); Vm <- rbind(0, r$var[, cols, drop = FALSE])
    d <- data.frame(time = tt, Pm, sqrt(pmax(Vm, 0))); names(d) <- c("time", paste0("pstate", seq_len(S)), paste0("se", seq_len(S))); d })
  names(res) <- nm
  if (covariance) attr(res, "cov") <- lapply(seq_len(S), function(i) array(t(r$cov[, (i - 1) * S * S + seq_len(S * S), drop = FALSE]), c(S, S, sum(use))))
  structure(res, class = "reg_probtrans", trans = tr, predt = predt)
}

#' @export
print.reg_msfit <- function(x, ...) {
  K <- max(x$trans, na.rm = TRUE)
  cat(sprintf("Cumulative transition hazards: %d transitions, %d event times\n", K, length(x$increments$time)))
  last <- x$Haz[!duplicated(x$Haz$trans, fromLast = TRUE), ]
  print(data.frame(trans = last$trans, final_time = last$time, cumhaz = signif(last$Haz, 4)), row.names = FALSE)
  invisible(x)
}

#' @export
print.reg_probtrans <- function(x, from = 1, digits = 4, ...) {
  d <- x[[from]]; cat(sprintf("Transition probabilities from state '%s' at s = %s (Aalen-Johansen)\n", names(x)[from], attr(x, "predt")))
  idx <- unique(round(seq(1, nrow(d), length.out = min(10, nrow(d)))))
  y <- d[idx, ]; y[] <- lapply(y, signif, digits); print(y, row.names = FALSE); invisible(x)
}

#' @export
plot.reg_probtrans <- function(x, from = 1, ...) {
  d <- x[[from]]; S <- (ncol(d) - 1) / 2; nm <- names(x)
  long <- data.frame(time = rep(d$time, S), state = factor(rep(nm, each = nrow(d)), levels = rev(nm)),
                     p = unlist(d[paste0("pstate", seq_len(S))]))
  ggplot2::ggplot(long, ggplot2::aes(.data$time, .data$p, fill = .data$state)) +
    ggplot2::geom_area(position = "stack", stat = "identity", alpha = 0.85) +
    ggplot2::labs(x = "Time", y = "Probability", fill = "State", title = sprintf("State occupation from '%s'", nm[from])) +
    ggplot2::theme_minimal()
}

#' Expected length of stay in each state
#'
#' The area under the transition probability curves of [reg_probtrans()] from s to `tau`: for each starting state,
#' the expected time spent in each state before `tau` (the restricted mean time in state), exact for the step
#' functions.
#' @param probtrans a `reg_probtrans` object
#' @param tau horizon
#' @return a matrix, starting states by states
#' @export
reg_elos <- function(probtrans, tau) {
  s0 <- attr(probtrans, "predt"); if (tau <= s0) stop("tau must be after the starting time")
  out <- t(vapply(probtrans, function(d) {
    S <- (ncol(d) - 1) / 2; k <- d$time <= tau; tt <- c(d$time[k], tau)
    colSums(as.matrix(d[k, 1 + seq_len(S), drop = FALSE]) * diff(tt)) }, numeric((ncol(probtrans[[1]]) - 1) / 2)))
  dimnames(out) <- list(from = names(probtrans), in_state = names(probtrans)); out
}

#' Simulation-based prediction for multi-state models (Markov and semi-Markov)
#'
#' Samples `M` paths through the multi-state model from the cumulative transition hazards of [reg_msfit()] (or an
#' mstate `msfit` object), as mstate's `mssample()` (Fiocco, Putter and van Houwelingen 2008): from each state the
#' next transition time follows the state's discrete hazard (product-limit), on calendar time for clock-forward models
#' or on the time since entering the state for clock-reset (semi-Markov) models, where [reg_probtrans()]'s product
#' integral does not apply; the transition is drawn in proportion to the transition hazards' increments. For a Markov
#' model the simulated state occupation probabilities have the Aalen-Johansen estimates as their mean. `beta_state`
#' (states x transitions) adds log-hazard effects of the times at which earlier states were entered (`tstate`). The
#' simulation runs in C++ over threads, each path with its own generator, so `M` in the hundreds of thousands takes a
#' fraction of a second; the Monte Carlo SE of each probability is returned.
#' @param msfit cumulative hazards from [reg_msfit()] or `mstate::msfit()`
#' @param trans transition matrix (default: the one in `msfit`)
#' @param tvec times at which to give the state occupation (or path) probabilities
#' @param history list of the starting `state` and `time` (scalars or vectors recycled over the paths) and `tstate`
#'   (entry times of earlier states, for `beta_state`)
#' @param M number of paths
#' @param clock "forward" or "reset" (default: from `msfit`)
#' @param beta_state optional states x transitions matrix of effects of earlier states' entry times
#' @param output "state" (occupation probabilities), "path" (probabilities of each sequence of visited states) or
#'   "data" (the sampled paths in long format, as mssample's "data")
#' @param seed seed of the paths' generators (default: drawn from R's generator, so `set.seed()` applies)
#' @return an object of class `"reg_mssample"`
#' @export
reg_mssample <- function(msfit, trans = NULL, tvec, history = list(state = 1, time = 0, tstate = NULL), M = 1e5,
                         clock = NULL, beta_state = NULL, output = c("state", "path", "data"), seed = NULL) {
  output <- match.arg(output)
  if (is.null(trans)) trans <- msfit$trans
  if (is.null(trans)) stop("reg_mssample(): give the transition matrix")
  if (inherits(msfit, "reg_msfit")) { U <- msfit$increments$time; dA <- msfit$increments$dA; if (is.null(clock)) clock <- msfit$clock }
  else { H <- msfit$Haz; if (is.null(H)) stop("reg_mssample(): msfit from reg_msfit() or mstate::msfit()")
    K <- max(trans, na.rm = TRUE); U <- sort(unique(H$time)); dA <- matrix(0, length(U), K)
    for (k in seq_len(K)) { h <- H[H$trans == k, ]; h <- h[order(h$time), ]; inc <- diff(c(0, h$Haz)); dA[match(h$time, U), k] <- dA[match(h$time, U), k] + inc }
    if (is.null(clock)) clock <- "forward" }
  clock <- match.arg(clock, c("forward", "reset"))
  K <- ncol(dA); S <- nrow(trans); tr_idx <- which(!is.na(trans), arr.ind = TRUE)
  ord <- order(trans[tr_idx]); from <- tr_idx[ord, 1]; to <- tr_idx[ord, 2]
  if (length(from) != K) stop("reg_mssample(): the transition matrix has ", length(from), " transitions, the hazards ", K)
  if (any(dA < 0)) stop("reg_mssample(): negative hazard increments")
  st0 <- as.integer(history$state); tm0 <- as.numeric(if (is.null(history$time)) 0 else history$time)
  if (!is.null(beta_state)) { beta_state <- as.matrix(beta_state); if (!identical(dim(beta_state), c(S, K))) stop("reg_mssample(): beta_state is states x transitions") }
  ts0 <- if (!is.null(history$tstate)) as.numeric(history$tstate) else NULL
  if (is.null(seed)) seed <- floor(stats::runif(1) * 2^31)
  M <- as.integer(M)
  sim <- ms_simulate_cpp(U, dA, as.integer(from), as.integer(to), S, st0, tm0, clock == "reset", sort(as.numeric(tvec)), M,
                         beta_state, ts0, as.numeric(seed), output != "state", omni_threads())
  tv <- sort(as.numeric(tvec)); snames <- if (!is.null(rownames(trans))) rownames(trans) else paste0("state", seq_len(S))
  P <- sim$P; colnames(P) <- paste0("pstate", seq_len(S))
  out <- list(probabilities = data.frame(time = tv, P), se = data.frame(time = tv, sqrt(P * (1 - P) / M)), M = M, clock = clock,
              trans = trans, states = snames, seed = seed)
  if (output != "state") {
    pa <- sim$paths
    if (output == "path") {
      key <- tapply(seq_len(nrow(pa)), pa$id, function(ix) ix)
      pp <- lapply(tv, function(t0) { lab <- vapply(key, function(ix) { s <- pa$state[ix][pa$time[ix] <= t0]; paste(s, collapse = "-") }, "")
        tb <- table(lab[nzchar(lab)]) / M; data.frame(time = t0, path = names(tb), prob = as.numeric(tb)) })
      out$paths <- do.call(rbind, pp)
    } else {
      nxt <- c(pa$id[-1] == pa$id[-nrow(pa)], FALSE)
      i <- which(nxt)
      out$data <- data.frame(id = pa$id[i], Tstart = pa$time[i], Tstop = pa$time[i + 1], duration = pa$time[i + 1] - pa$time[i],
                             from = pa$state[i], to = pa$state[i + 1], status = 1L, trans = pa$trans[i + 1])
    }
  }
  structure(out, class = "reg_mssample")
}

#' @export
print.reg_mssample <- function(x, digits = 4, ...) {
  cat(sprintf("State occupation probabilities from %d sampled paths (clock %s)\n\n", x$M, x$clock))
  p <- x$probabilities; p[-1] <- lapply(p[-1], round, digits); print(p, row.names = FALSE)
  cat(sprintf("\nLargest Monte Carlo SE: %.2g\n", max(as.matrix(x$se[-1]))))
  invisible(x)
}
