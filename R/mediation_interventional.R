# ---------------------------------------------------------------------------------------------
# Interventional direct and indirect effects (VanderWeele, Vansteelandt and Robins 2014; Vansteelandt and Daniel 2017).
# The mediators are set to random draws from their distribution given treatment and covariates, so a mediator-outcome
# confounder affected by treatment (L) is allowed: it is drawn under the outcome's treatment, independently of the
# mediator draws. The mean potential outcome
#   theta(a_y, G) = E_C sum_{l, m} E[Y | a_y, l, m, C] P(l | a_y, C) G(m | C)
# with G the mediators' joint distribution under one treatment value (joint effects) or the product of their marginal
# distributions, each under its own treatment value (effects through each mediator). Integration is exact, by the
# mediation kernel over an augmented chain of draws: a mediator whose model contains earlier mediators gets its own
# copies of them (drawn under its treatment value) when its marginal distribution is needed. Effects (outcome scale
# `scale`):
#   interventional indirect effect (treated) = theta(a, G_a) - theta(a, G_a*)       [joint, through all mediators]
#   interventional direct effect (control)   = theta(a, G_a*) - theta(a*, G_a*)
#   overall effect                            = theta(a, G_a) - theta(a*, G_a*)      (their sum)
#   and the control/treated counterparts theta(a*, G_a) - theta(a*, G_a*), theta(a, G_a) - theta(a*, G_a);
#   with several mediators, through mediator k: theta(a, G1_a..Gk_a, G(k+1)_a*..) - theta(a, G1_a..G(k-1)_a, Gk_a*..)
#   (independent marginals) and through the mediators' mutual dependence: the joint indirect effect minus their sum.
# ---------------------------------------------------------------------------------------------

med_interventional <- function(fms, fy, conf, treatment, a, a_star, at, compare, scale, ci, sims, B, boot_type, cluster, level, weights,
                               nodes, random, time, outcome_level, seed, population) {
  J <- length(conf); K <- length(fms)
  base <- med_setup(c(conf, fms), fy, treatment, a, a_star, at, weights, random, time, outcome_level, NULL)
  ln <- seq_len(J); mn <- J + seq_len(K)
  cn <- base$mnames[ln]; mnm <- base$mnames[mn]
  for (k in mn) if (any(base$parents[[k]] %in% ln))
    stop("reg_mediate(): interventional effects draw each mediator from its distribution given treatment and covariates; fit the mediator models without the exposure-induced confounders (",
         paste(intersect(cn, all.vars(base$allf[[k]]$formula[[3]])), collapse = ", "), ")")
  for (j in ln) if (any(mnm %in% all.vars(conf[[j]]$formula[[3]]))) stop("reg_mediate(): an exposure-induced confounder's model cannot contain a mediator")
  # mediator ancestors of each mediator (among mediators)
  anc <- function(k) { p <- base$parents[[k]][base$parents[[k]] %in% mn]; unique(c(unlist(lapply(p, anc)), p)) }
  needs_copies <- K > 1 && any(vapply(mn, function(k) length(anc(k)) > 0, NA))
  # an augmented chain: nodes (original model index, parents among nodes) and the outcome's parents
  aug <- function(orig, npar, ypar) {
    s <- base
    s$allf <- c(base$allf[orig], list(fy)); s$K <- length(orig); s$mnames <- base$mnames[orig]; s$mk <- base$mk[orig]
    s$parents <- c(npar, list(ypar)); s$bpos <- c(base$bpos[orig], list(base$bpos[[base$K + 1]]))
    s$gidx <- c(base$gidx[orig], list(base$gidx[[base$K + 1]])); s$cache <- new.env(parent = emptyenv()); s
  }
  # joint structure: the base chain (confounders, then mediators with their mediator parents)
  joint <- base
  joint$cache <- new.env(parent = emptyenv())
  # marginal structure: confounders, then for each mediator its own copies of its mediator ancestors and itself
  if (needs_copies) {
    orig <- ln; npar <- base$parents[ln]; grp <- rep(0L, J); final <- integer(K)
    for (k in seq_len(K)) {
      kk <- mn[k]; ch <- c(sort(anc(kk)), kk); map <- stats::setNames(length(orig) + seq_along(ch), ch)
      for (c0 in ch) { p <- base$parents[[c0]]
        pm <- c(stats::setNames(ln, ln), map)[as.character(p)]       # confounder parents are the shared confounder nodes
        orig <- c(orig, c0); npar <- c(npar, list(unname(pm))); grp <- c(grp, k) }
      final[k] <- map[[as.character(kk)]]
    }
    ymap <- c(stats::setNames(ln, ln), stats::setNames(final, mn))
    marg <- aug(orig, npar, unname(ymap[as.character(base$parents[[base$K + 1]])]))
  } else { marg <- joint; grp <- c(rep(0L, J), seq_len(K)) }
  # requests: per setting and contrast, theta for each (outcome treatment, mediator treatments)
  key <- function(...) paste(..., sep = "|")
  jreq <- list(); mreq <- list()
  for (s in seq_along(base$settings)) for (ai in seq_along(base$a)) {
    A <- base$a[[ai]]; As <- base$a_star
    addj <- function(ay, am, kind) jreq[[key(s, ai, kind)]] <<- list(setting = s, ay = ay, am = c(rep(list(ay), J), rep(list(am), K)), kind = kind, ai = ai)
    addj(A, A, "J_a_a"); addj(A, As, "J_a_as"); addj(As, A, "J_as_a"); addj(As, As, "J_as_as")
    if (K > 1) for (ay_lab in c("a", "as")) { ay <- if (ay_lab == "a") A else As
      for (k in 0:K) {                               # the first k mediators' marginals under a, the rest under a*
        tk <- c(rep(list(A), k), rep(list(As), K - k))
        am <- lapply(grp, function(gk) if (gk == 0L) ay else tk[[gk]])
        mreq[[key(s, ai, paste0("M_", ay_lab, "_", k))]] <- list(setting = s, ay = ay, am = am, kind = paste0("M_", ay_lab, "_", k), ai = ai) }
    }
  }
  joint$cache$reqs <- jreq
  ej <- med_estimate(joint, nodes, scale, deriv = TRUE)
  em <- NULL
  if (K > 1) { marg$cache$reqs <- mreq; em <- med_estimate(marg, ej$gh, scale, deriv = TRUE) }
  q <- c(ej$q, if (!is.null(em)) em$q); G <- rbind(ej$G, if (!is.null(em)) em$G); Rows <- cbind(ej$Rows, if (!is.null(em)) em$Rows)
  w <- base$w; sw <- sum(w); n <- base$n
  Rq <- sweep(Rows, 2, q) * (w / sw); Vx <- crossprod(Rq) * n / max(n - 1, 1)
  # effects
  eff <- function(qq, meta = FALSE) {
    names(qq) <- names(q)
    tr <- switch(scale, difference = function(u, v) u - v, ratio = function(u, v) log(u / v), `odds ratio` = function(u, v) log(u / (1 - u)) - log(v / (1 - v)))
    out <- c(); lab <- c(); kind <- c(); sett <- c(); kk <- c()
    for (s in seq_along(base$settings)) for (ai in seq_along(base$a)) {
      g <- function(kd) qq[[key(s, ai, kd)]]
      e <- c(iie_t = tr(g("J_a_a"), g("J_a_as")), iie_c = tr(g("J_as_a"), g("J_as_as")), ide_c = tr(g("J_a_as"), g("J_as_as")),
             ide_t = tr(g("J_a_a"), g("J_as_a")), oe = tr(g("J_a_a"), g("J_as_as")))
      e <- c(e, pm = if (scale == "difference") e[["iie_t"]] / e[["oe"]] else { r <- exp(e); r[["ide_c"]] * (r[["iie_t"]] - 1) / (r[["oe"]] - 1) })
      mlab <- if (K == 1) "" else " (joint, through all mediators)"
      l <- c(paste0("Interventional indirect effect (treated)", mlab), paste0("Interventional indirect effect (control)", mlab),
             "Interventional direct effect (control)", "Interventional direct effect (treated)", "Overall effect", "Proportion mediated")
      kd <- names(e)
      if (K > 1) for (al in c("a", "as")) {
        parts <- vapply(seq_len(K), function(k) tr(g(paste0("M_", al, "_", k)), g(paste0("M_", al, "_", k - 1))), 0)
        dep <- e[[if (al == "a") "iie_t" else "iie_c"]] - sum(parts)
        e <- c(e, parts, dep)
        arm <- if (al == "a") "treated" else "control"
        l <- c(l, paste0("Interventional indirect effect through ", mnm, " (", arm, ")"),
               paste0("Interventional indirect effect through the mediators' mutual dependence (", arm, ")"))
        kd <- c(kd, paste0("via_", seq_len(K), "_", al), paste0("dep_", al))
      }
      ctr <- if (length(base$a) > 1) paste0(treatment, " = ", format(base$a[[ai]]), " vs ", format(base$a_star)) else ""
      st <- base$settings[[s]]; stl <- if (is.null(st)) "" else paste(names(st), unlist(lapply(st, format)), sep = " = ", collapse = ", ")
      out <- c(out, e); lab <- c(lab, l); kind <- c(kind, kd); sett <- c(sett, rep(paste(c(stl, ctr)[nzchar(c(stl, ctr))], collapse = "; "), length(e)))
      kk <- c(kk, key(s, ai, kd))
    }
    if (compare && length(base$settings) > 1) {
      for (s in 2:length(base$settings)) for (ai in seq_along(base$a)) for (kd0 in unique(kind)) {
        k1 <- match(key(1, ai, kd0), kk); k2 <- match(key(s, ai, kd0), kk)
        out <- c(out, out[k2] - out[k1]); lab <- c(lab, paste0(lab[k2], ": difference")); kind <- c(kind, paste0("diff_", kd0))
        sett <- c(sett, paste0(sett[k2], " minus ", sett[k1])); kk <- c(kk, key(s, ai, paste0("diff_", kd0))) } }
    if (meta) list(est = stats::setNames(out, kk), label = lab, kind = kind, setting = sett) else unname(out)
  }
  if (scale != "difference" && any(q <= 0)) stop("reg_mediate(): ratio scales need positive mean outcomes")
  if (scale == "odds ratio" && any(q >= 1)) stop("reg_mediate(): the odds-ratio scale needs a binary outcome")
  m0 <- eff(q, TRUE); pt <- m0$est
  Jm <- vapply(seq_along(q), function(j) { h <- 1e-6 * max(abs(q[j]), 1e-3); u <- q; d <- q; u[j] <- u[j] + h; d[j] <- d[j] - h; (eff(u) - eff(d)) / (2 * h) }, pt)
  if (!is.matrix(Jm)) Jm <- matrix(Jm, nrow = length(pt))
  Vq <- G %*% base$V %*% t(G) + (if (population) Vx else 0)
  se <- sqrt(pmax(diag(Jm %*% Vq %*% t(Jm)), 0)); z <- stats::qnorm(1 - (1 - level) / 2)
  lo <- pt - z * se; hi <- pt + z * se; pv <- 2 * stats::pnorm(-abs(pt / se)); draws <- NULL
  if (ci != "delta") {
    if (!is.null(seed)) set.seed(seed)
    al <- (1 - level) / 2
    if (ci == "sims") {
      R <- chol(base$V + diag(1e-14 * max(diag(base$V)), nrow(base$V)))
      Phi <- matrix(stats::rnorm(sims * nrow(R)), sims) %*% R + rep(base$phi, each = sims)
      Q <- t(apply(Phi, 1, function(ph) c(med_estimate(joint, ej$gh, scale, deriv = FALSE, phi = ph)$q,
                                           if (K > 1) med_estimate(marg, ej$gh, scale, deriv = FALSE, phi = ph)$q)))
      if (population && length(Vx) > 1) { ev <- eigen(Vx, symmetric = TRUE)
        Q <- Q + matrix(stats::rnorm(sims * ncol(Q)), sims) %*% t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), ncol(Q))) }
      draws <- t(apply(Q, 1, eff))
    } else {
      args <- list(treatment = treatment, a = a, a_star = a_star, at = at, compare = compare, scale = scale, ci = "delta", weights = NULL,
                   nodes = length(ej$gh$z), random = random, time = time, outcome_level = outcome_level, population = FALSE, estimand = "interventional")
      bt <- med_boot(fms, fy, base, args, B, cluster, weights, boot_type == "bca", conf = conf)
      draws <- bt$draws
    }
    if (ci == "boot" && boot_type == "bca") {
      ci2 <- vapply(seq_along(pt), function(j) bca_interval(draws[, j], pt[j], bt$jack[, j], level), c(0, 0)); lo <- ci2[1, ]; hi <- ci2[2, ]
    } else { lo <- apply(draws, 2, stats::quantile, al, na.rm = TRUE); hi <- apply(draws, 2, stats::quantile, 1 - al, na.rm = TRUE) }
    se <- apply(draws, 2, stats::sd, na.rm = TRUE)
    pv <- apply(draws, 2, function(v) { v <- v[is.finite(v)]; min(1, 2 * min(mean(v <= 0), mean(v >= 0))) })
    colnames(draws) <- names(pt)
  }
  tab <- data.frame(setting = m0$setting, effect = m0$label, estimate = unname(pt), std.error = unname(se), conf.low = unname(lo),
                    conf.high = unname(hi), p.value = unname(pv), stringsAsFactors = FALSE)
  base_kind <- sub("^diff_", "", m0$kind)
  lg <- scale != "difference" & base_kind != "pm" & !grepl("^diff_", m0$kind)
  tab$estimate[lg] <- exp(tab$estimate[lg]); tab$conf.low[lg] <- exp(tab$conf.low[lg]); tab$conf.high[lg] <- exp(tab$conf.high[lg])
  tab$std.error[lg] <- tab$estimate[lg] * tab$std.error[lg]
  tab$p.value[base_kind == "pm"] <- NA
  if (all(!nzchar(tab$setting))) tab$setting <- NULL
  structure(list(effects = tab, estimates = pt, potential = q, vcov_potential = Vq, treatment = treatment, mediator = mnm, confounders = cn,
                 a = base$a, a_star = base$a_star, scale = scale, ci = ci, level = level, n = base$n, at = at, draws = draws,
                 mediator_type = base$mtypes[mn], outcome_link = fy$family$link, outcome_type = base$ylabel, nodes = length(ej$gh$z),
                 random = random, keys = names(pt), estimand = "interventional"), class = "reg_mediate")
}
