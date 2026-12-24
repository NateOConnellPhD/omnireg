# Randomized sweep: problems no one chose. Each draw makes a random design (number and size of groups, a crossed or
# nested second grouping factor, numeric and factor covariates, interactions), a random model (random intercepts,
# correlated or uncorrelated random slopes), a random family (gaussian, binomial, Poisson) and random true values,
# with variance components set to zero in some draws so that boundary fits occur, and covariates with large means
# or small or large SDs. omnireg and lme4 fit the same data; harness.R evaluates each package's objective at both
# packages' estimates, so a difference is settled by which package found the better optimum, under its own objective
# and under the other's. A draw fails when lme4 finds a better optimum than omnireg under either objective (by more
# than 1e-6 relative), when the two objectives do not agree at omnireg's estimates, or when omnireg errors where lme4
# fits. Draws where omnireg's own check (reg_convergence()) flags a fit at the same or a better optimum, and
# separated binomial data, are listed apart.
# Run from the package root:  Rscript tools/validation/random_sweep.R [draws] [seed]
source(file.path("tools", "validation", "harness.R"))
args <- commandArgs(TRUE)
ndraw <- if (length(args) >= 1) as.integer(args[1]) else 200L
seed0 <- if (length(args) >= 2) as.integer(args[2]) else 20261224L
options(omnireg.threads = 1L, width = 220)

draw_problem <- function(i) {
  set.seed(seed0 + i)
  G <- sample(c(4:10, 15, 20, 40, 80), 1); m <- sample(c(2:6, 10, 20), 1)
  sizes <- if (runif(1) < 0.3) pmax(1L, rpois(G, m)) else rep(m, G)
  g <- rep(seq_len(G), sizes); n <- length(g)
  d <- data.frame(g = factor(g), x = rnorm(n, sample(c(0, 5, 100), 1), sample(c(1, 0.1, 10), 1)))
  terms <- "x"
  if (runif(1) < 0.5) { d$f <- factor(sample(letters[1:sample(2:4, 1)], n, TRUE)); terms <- c(terms, "f") }
  if (runif(1) < 0.4) { d$z <- rbinom(n, 1, 0.5); terms <- c(terms, "z") }
  if (length(terms) > 1 && runif(1) < 0.3) terms <- c(terms, paste(terms[1:2], collapse = ":"))
  second <- if (n >= 30 && runif(1) < 0.25) "crossed" else if (runif(1) < 0.15) "nested" else "none"
  if (second == "crossed") d$h <- factor(sample(seq_len(sample(c(3, 5, 10, 20), 1)), n, TRUE))
  if (second == "nested") d$h <- factor(paste(d$g, sample(1:sample(2:3, 1), n, TRUE), sep = "_"))
  slope <- if (runif(1) < 0.35) sample(c("corr", "uncorr"), 1) else "none"
  re <- switch(slope, none = "(1 | g)", corr = "(1 + x | g)", uncorr = "(1 + x || g)")
  if (second != "none") re <- paste(re, "+ (1 | h)")
  form <- stats::as.formula(paste("y ~", paste(terms, collapse = " + "), "+", re))
  fam <- sample(c("gaussian", "binomial", "poisson"), 1, prob = c(0.45, 0.3, 0.25))
  sd_g <- if (runif(1) < 0.2) 0 else runif(1, 0.1, 1.5); sd_s <- if (runif(1) < 0.3) 0 else runif(1, 0.05, 0.6); sd_h <- if (runif(1) < 0.2) 0 else runif(1, 0.1, 1)
  xs <- (d$x - mean(d$x)) / sd(d$x)
  eta <- 0.3 * xs + (if ("f" %in% terms) 0.4 * (as.integer(d$f) - 1) else 0) + (if ("z" %in% terms) -0.3 * d$z else 0) +
         rnorm(G, 0, sd_g)[g] + (if (slope != "none") rnorm(G, 0, sd_s)[g] * xs else 0) + (if (second != "none") rnorm(nlevels(d$h), 0, sd_h)[as.integer(d$h)] else 0)
  d$y <- switch(fam, gaussian = 1 + eta + rnorm(n, 0, runif(1, 0.2, 2)), binomial = rbinom(n, 1, plogis(-0.3 + eta)), poisson = rpois(n, exp(0.2 + 0.5 * eta)))
  list(form = form, data = d, family = fam, label = sprintf("%d: %s, %s, G=%d, n=%d", i, fam, deparse(form, width.cutoff = 200), G, n))
}

run_draw <- function(i) {
  p <- draw_problem(i); fam <- switch(p$family, gaussian = NULL, binomial = binomial(), poisson = poisson())
  fl <- tryCatch(suppressMessages(suppressWarnings(if (is.null(fam)) lmer(p$form, p$data) else glmer(p$form, p$data, family = fam))), error = function(e) NULL)
  sep <- FALSE; unid <- FALSE
  fo <- tryCatch(withCallingHandlers(if (is.null(fam)) reg(p$form, p$data) else reg(p$form, p$data, family = fam),
                                     warning = function(w) { if (grepl("separated", conditionMessage(w))) sep <<- TRUE
                                                             if (grepl("not separately identifiable", conditionMessage(w))) unid <<- TRUE; invokeRestart("muffleWarning") }),
                 error = function(e) e)
  base <- data.frame(draw = i, problem = p$label, row.names = NULL)
  if (is.null(fl) && inherits(fo, "error")) return(cbind(base, result = "both error", detail = conditionMessage(fo)))
  if (inherits(fo, "error")) return(cbind(base, result = "FAIL: omnireg error, lme4 fits", detail = conditionMessage(fo)))
  if (is.null(fl)) return(cbind(base, result = if (unid) "not identifiable: lme4 stops, omnireg warns" else "lme4 error, omnireg fits",
                                detail = if (unid) "" else paste("omnireg:", reg_convergence(fo)$status)))
  r <- tryCatch(verdict(if (is.null(fam)) cross_lmm(p$label, fo, fl) else cross_glmm(p$label, fo, fl, p$form, p$data, fam)), error = function(e) NULL)
  if (is.null(r)) return(cbind(base, result = "cross-evaluation not possible", detail = ""))
  cv <- reg_convergence(fo)
  on_boundary <- isTRUE(reg_singular(fo)) || isSingular(fl)
  bad <- c(if (!r$omni_better_own || !r$omni_better_ref) sprintf("lme4 better by %.3g (omnireg's objective) / %.3g (lme4's)", r$omni_dev_at_omni - r$omni_dev_at_ref, r$ref_dev_at_omni - r$ref_dev_at_ref),
           if (!r$evaluators_agree) sprintf("objectives differ at omnireg's estimates by %.3g", r$omni_dev_at_omni - r$ref_dev_at_omni))
  flag <- if (!grepl("^converged", cv$status)) paste("omnireg:", cv$status)
  detail <- paste(c(bad, flag, sprintf("dev diff (lme4 objective) %.2g; beta diff %.2g SE", r$ref_dev_at_omni - r$ref_dev_at_ref, r$max_beta_diff_SE)), collapse = "; ")
  # separated binomial data have no finite optimum (both packages climb toward it); omnireg warns
  result <- if (sep) "separated data (no finite optimum; omnireg warns)" else if (length(bad)) "FAIL"
            else if (length(flag)) "same or better optimum, flagged by reg_convergence()" else if (on_boundary) "agree (boundary)" else "agree"
  cbind(base, result = result, detail = detail)
}

t0 <- proc.time()[[3]]
res <- do.call(rbind, lapply(seq_len(ndraw), run_draw))
# failures whose cause is known and recorded as open issues in DISCREPANCIES.md (seed:draw), listed rather than counted
known <- c("20261224:289")
kn <- grepl("^FAIL", res$result) & paste0(seed0, ":", res$draw) %in% known
res$result[kn] <- "known open issue (DISCREPANCIES.md)"
cat(sprintf("Randomized sweep: %d draws (seed %d), omnireg %s vs lme4 %s, %.0f s\n\n", ndraw, seed0, utils::packageVersion("omnireg"), utils::packageVersion("lme4"), proc.time()[[3]] - t0))
print(table(res$result))
bad <- res[grepl("^FAIL", res$result), ]
if (nrow(bad)) { cat("\nFailures:\n"); print(bad, row.names = FALSE) }
if (any(kn)) { cat("\nKnown open issues:\n"); print(res[kn, ], row.names = FALSE) }
fl <- res[grepl("flagged", res$result), ]
if (nrow(fl)) { cat("\nFlagged by reg_convergence() (same or better optimum than lme4):\n"); print(fl, row.names = FALSE) }
cat(sprintf("\nfailed: %d of %d\n", nrow(bad), ndraw))
