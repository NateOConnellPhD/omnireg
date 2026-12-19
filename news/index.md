# Changelog

## omnireg (development version)

### Speed

Times below are on a 2-core Linux machine with OpenBLAS, against omnireg
1.0.0 on the same data; the results are the same unless stated.

- Linear mixed models are fitted by Newton’s method with the
  average-information matrix (Gilmour, Thompson and Cullis 1995) and the
  exact gradient, in place of L-BFGS-B: 4 to 8 iterations instead of 20
  to 35. The information comes from the random-effects cross-products
  (no pass over the data), with the residual variance profiled out. A
  standard deviation heading to zero, where its information vanishes,
  hands the fit to L-BFGS-B. Over 120 simulated models, many with zero
  variances, the deviance agreed with L-BFGS-B’s in 112; in the other 8
  (over-parameterized `(x + z | g)` models with several optima) lme4
  reached the same optimum as the new path in 5 and as the old one in 3.
- Generalized mixed models (Laplace, no dispersion or other extra
  parameters) use the same iterations on fixed effects and covariance
  parameters together, with the information of the working linear mixed
  model at the conditional modes. Structured covariances (through the
  parameter map’s Jacobian) use them too.
- The engine’s inner loops over random-effects blocks are written out
  for small blocks (2 x 1, 2 x 2, 3 x 3, …) and run in threads where
  they are independent; crossed designs update the Schur complement
  column by column and read each level’s block of its inverse through
  symmetry.
- Dense linear algebra in the engine uses the BLAS and LAPACK that R
  links or Eigen’s own kernels, whichever is faster on the machine
  (timed once per session; `options(omnireg.blas = "blas" | "eigen")`
  chooses). R’s reference BLAS, the default on macOS and Windows, is
  several times slower than Eigen.
- Together: an LMM with `(1 + x | g) + (1 | h)` on 1,000,000 rows fits
  in 2.1 s (was 9.0) and its Satterthwaite summary takes 1.0 s (2.7); a
  crossed LMM with 1,000 x 1,500 levels on 200,000 rows fits in 3.0 s
  (15.6; lme4 22.7); binomial and Poisson GLMMs with
  `(1 + x | g) + (1 | h)` on 200,000 rows fit in 2.4 and 2.2 s (7.8 and
  8.2); sleepstudy fits in 2.3 ms (6.5; lmer 13).
- O’Connell’s tuning procedure with two folds (squared error): each
  partition computes the sums and cross-products of one fold only, the
  other fold’s being the full data’s minus these, and the validation
  losses and slopes come from those sums; the full-data cross-products
  are shared by every call of the procedure, and the partitions’ own
  sums are kept between the rounds of the final search, which evaluates
  the same partitions at new penalties. The default lasso tuning on
  10,000 rows and 100 predictors takes 6.8 s (23.4), with the same
  penalty.
- Bayesian fits run their chains in threads, each with its own random
  stream (xoshiro256\*\*, seeded from R’s generator, so `seed` still
  makes a fit reproducible; the draws do not depend on the number of
  threads, but they are not those of 1.0.0 for the same seed). The
  binomial-logit and Poisson-log likelihoods are evaluated with vector
  exp and log1p. A logistic regression on 2,000 rows (4 chains x 2,000
  iterations) takes 0.42 s with 2 threads (2.2).
- GLMs without random effects are fitted by Newton’s method with the
  exact observed information X’WX (extra parameters by differences of
  the exact gradient) and one full step after convergence: binomial, n =
  100,000, 21 coefficients, 0.18 s (0.69; glm 0.29); Poisson 0.17
  (0.52); Gamma 0.30 (1.7); NB2 0.49 (glm.nb 1.5).
- Multinomial models store their design by rows (compressed) and
  accumulate the information from each row’s nonzeros: 20,000 rows with
  a 100-level factor in 0.28 s (5.96; nnet 3.9).
- Cox models with random effects: without delayed entry the information
  comes from sums over pairs of observations (suffix sums of the risk
  sets) and the gradient from the martingale residuals, so the line
  search skips both. Random intercept, n = 5,000 in 200 groups, 0.84 s
  (3.17); random slope on `eortc` 0.77 s (1.64).
- Simulated residuals draw and summarize all simulations in one pass in
  C++.
- Cluster-deletion influence refits from the kept model frame instead of
  rebuilding it from the data.
- Small fits: the physical core count is read once per session (it ran a
  system command on every fit).

## omnireg 1.0.0

### Fixes for the first release

- [`reg_influence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_influence.md)
  for GLMs: DFBETA is the one-step change from deleting a case, from the
  working residuals and weights, and DFBETAS use the model’s dispersion
  where it is fixed (binomial, Poisson). These are the definitions stats
  uses from R 4.6; earlier R (and omnireg before this) used deviance
  residuals and a leave-one-out scale for every family.
- Every argument given to
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  now acts on the fit: an argument the chosen kind of model cannot use
  is an error instead of being silently dropped (for example `offset`
  was dropped, and `method = "bayes"`, `weights`, `correlation` and the
  like were ignored, with `design = svy_design(...)`; `REML` with Cox
  models; `prior` or `chains` without `method = "bayes"`). Defaults and
  settings of the computation (`start`, `control`, `factorization`) are
  accepted.
- Survey designs use an `offset` argument (validated against
  [`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html), also
  in domains).
- Piecewise-exponential models
  ([`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md))
  expand per-subject `weights` and `offset` to the split intervals
  (validated against `glm` on `survSplit` data).
- Tests that compared optima one-sidedly (“omnireg’s is at least as
  good”) now also check that the objectives agree at the same
  parameters: lme4’s and glmer’s deviance functions at omnireg’s
  estimates and the reverse, mgcv’s REML criterion at omnireg’s
  smoothing parameters, and an independent Laplace evaluation of the Cox
  random-slope likelihood that reproduces both omnireg and coxme. This
  showed that glmer’s reported deviance sits up to 1e-3 above its
  converged value at its default inner tolerance, and that for one
  nested smooth model (a near-zero `te()` penalty) omnireg’s and mgcv’s
  REML criteria differ by 2e-6 relative.
- Windows: penalized cross-validation for binomial and Poisson models no
  longer crashes R. Its worker threads kept scratch vectors in
  `thread_local` storage, which MinGW-w64 frees before running their
  destructors when a thread ends; the scratch now belongs to each task.
- The log-factorial table of the Conway-Maxwell-Poisson family is built
  once and then only read, so observations evaluated in parallel threads
  no longer race on its growth.
- The spherical correlation (`corSpher`) is checked against gls by the
  likelihood at the same parameters: on macOS arm64 gls stops at a lower
  optimum (-179.6 against -174.3).
- Builds on macOS with Apple clang (`lgamma_r` is declared where the
  system headers leave it out), and compiles there without warnings.
- The marginal-effects test against marginaleffects uses data without
  separation; the mtcars model it used before has no finite maximum
  likelihood estimate, so its standard errors are not defined.

### Penalized regression

- `reg(..., penalty = lasso())` and
  [`elastic_net()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`mcp()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`scad()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  (lasso, MCP or SCAD of the group norm),
  [`sparse_group_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  and
  [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  for gaussian, binomial, Poisson and other GLM families, multinomial
  (grouped or not), several gaussian responses and Cox models (Breslow
  or Efron, strata, counting-process data);
  [`reg_penalized()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalized.md)
  for matrices and sparse matrices. Formula terms are the default groups
  of the group penalties.
- A new C++ engine written from the published algorithms (coordinate
  descent with strong rules and bound-based optimality checks, IRLS with
  step halving, exact-Hessian Newton steps for Cox models). Paths agree
  with glmnet, ncvreg and grpreg at strict thresholds; MCP and SCAD fits
  of binomial and Poisson models meet the stated optimality conditions,
  which ncvreg’s and grpreg’s adaptively rescaled fits do not.
- The penalty is chosen by the procedure of O’Connell, “The target and
  stability of cross-validated lasso” (averaged repeated
  cross-validation, the sqrt((K - 1) / K) correction, certified number
  of partitions, status boundaries with exact curve slopes, grid law,
  competing minima) for the lasso and elastic net, and by
  cross-validation otherwise
  ([`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)).
  [`reg_grid_law()`](https://nateoconnellphd.github.io/omnireg/reference/reg_grid_law.md)
  and
  [`reg_sampling_law()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sampling_law.md)
  give the law of the reported model over reruns and over datasets.
- Methods: [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (path,
  curves, law, stability), `tidy()`, `glance()`.
- The status knots of the path are followed exactly instead of bisected
  between converged fits: the squared-error lasso piece by affine piece
  with an updated Cholesky factor, GLMs and the elastic net by Newton’s
  method on each smooth piece. This is 7 to 140 times faster and locates
  every knot to about 1e-11 of the penalty; with p \> n, bisection
  between coordinate-descent fits was off by up to a few parts in a
  million. Where following fails, bisection takes over, in parallel.
- The slopes of the curves are those of exact fold fits. For GLMs on
  dense data, the fold fit at each slope point is predicted from the
  exact fits before it (their path derivatives, a cubic through the last
  two) and solved to rounding accuracy by simplified Newton steps
  through a kept Cholesky factor of the Hessian, with Anderson
  acceleration and active-set corrections; its path derivative is solved
  by conjugate gradients preconditioned by the same factor, starting
  from the extrapolated derivative. Coordinate-descent fits at the
  default threshold had put slope errors of 1e-4 (median) and up to the
  size of the slope itself (near-zero slopes) into the certification;
  the curves at the grid points are unchanged. The exact slopes cost
  about what the inexact ones did (6% fewer instructions to 12% more),
  and the refined search runs on the same machinery, 1.7 times faster
  than before. Fold fits of the search start from the full-data fit.
- Squared error: where slope points lie along much of the grid and there
  are at least as many training rows as predictors, the lasso’s fold
  paths are followed exactly, piece by piece, with the cross-products of
  the free predictors kept (each step costs p times the free set). This
  is cheaper than coordinate descent there and makes those curves and
  slopes exact; elsewhere squared error keeps coordinate descent. The
  status knots of the full-data path use the same kept cross-products.
  The whole procedure for a gaussian model with n = 2,000 and p = 200
  takes 12% fewer instructions.
- Engine speed: the squared-error covariance updates compute
  cross-products in cache blocks; sparse inner products use several
  accumulators and skip the weights when they are equal.
- MCP and SCAD fits of GLMs stop the path where the deviance ratio
  passes 0.99 (the fit running to separation), instead of exhausting
  `maxit`.

## omnireg 0.8.0

### Bug fixes

- Linear mixed models that combine a random-effects term with more than
  one column (random slopes, `(0 + factor | g)`, multi-response terms)
  and a residual correlation or variance structure (nlme `correlation =`
  / `weights =`,
  [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md)
  and the other repeated-measures structures) were fitted to the wrong
  likelihood in 0.7.0 and earlier: the engine kept copies of the
  random-effects design that were not updated when the data were
  whitened by the residual structure. Some of these fits stopped with an
  error, others converged to wrong estimates. Random-intercept models
  with residual structures and models without residual structures were
  not affected. Fits with a residual structure and a multi-column
  random-effects term should be rerun.
- The engine’s Bayesian sampler now keeps R’s random-number state in
  step when a covariance structure is sampled through its R-level map
  (the “generic” path); before, the momentum draws could repeat.

### New models

- Conditional logistic regression, `family = clogistic()` (exact, Efron
  or Breslow conditional likelihood).
- Interval-censored Cox models, `family = ic_cox()` (semiparametric,
  Turnbull intervals).
- Royston-Parmar flexible parametric survival models,
  `family = flexsurv_rp(k, scale)`, and piecewise-exponential models,
  `family = pw_exp(cuts)`.
- Robust regression, `family = robust("MM" / "M")`: M and MM estimators
  for linear models and the robust quasi-likelihood of Cantoni and
  Ronchetti (2001) for binomial and Poisson GLMs.
- Design-based (survey) inference:
  `reg(..., design = svy_design(ids, strata, weights, fpc))`, with
  multistage designs, finite-population corrections and domain
  estimation.
- Linear quantile mixed models: `quantile_reg(tau)` with a
  random-effects term. One random effect per group has an exact marginal
  likelihood; with several, the random intercept is integrated exactly
  and the others by an adaptive Gauss-Hermite rule.
- Joint longitudinal-survival models,
  [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)
  (current-value and slope associations, piecewise-constant or Weibull
  baseline hazard).
- Multi-response linear mixed models,
  [`reg_multi()`](https://nateoconnellphd.github.io/omnireg/reference/reg_multi.md),
  with random effects and residuals correlated across outcomes.

### New results

- Survival:
  [`reg_rmst()`](https://nateoconnellphd.github.io/omnireg/reference/reg_rmst.md)
  (restricted mean survival time),
  [`reg_cif()`](https://nateoconnellphd.github.io/omnireg/reference/reg_cif.md)
  (cumulative incidence and Gray’s test),
  [`reg_surv_ate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_surv_ate.md)
  (standardized survival and RMST contrasts from a Cox model with exact
  influence-function SEs),
  [`reg_td_accuracy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_td_accuracy.md)
  (time-dependent AUC and Brier score).
- Causal inference:
  [`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md)
  (IPW for the ATE, ATT, ATC and overlap weights, with M-estimation SEs
  that include the propensity model),
  [`reg_aipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_aipw.md)
  (augmented IPW),
  [`reg_evalue()`](https://nateoconnellphd.github.io/omnireg/reference/reg_evalue.md)
  (E-values).
- Mediation:
  [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)
  (natural direct and indirect effects, controlled direct effects,
  proportion mediated; delta-method, quasi-Bayesian or bootstrap
  intervals; difference, ratio or odds-ratio scales).
- Bayesian fits of Cox, multinomial / adjacent-category, quantile and
  nonlinear models: `reg(..., method = "bayes")` or `reg_bayes(fit)`.

### Speed

- `options(omnireg.threads)` sets the threads for the C++ loops
  (default: physical cores). The per-observation loops of generalized
  mixed models run in parallel without changing results; `lgamma` calls
  no longer serialize threads.
- Multinomial mixed models: exact gradient of the Laplace approximation
  (block-diagonal by group when every term shares one grouping factor),
  about 5 times faster.
- Fast refits for simulation power and bootstrap
  ([`reg_power()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power.md)
  reuses the model frame and warm starts); cluster-deletion influence
  warm-starts its refits and runs them in parallel under `future`.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
  [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)
  work with residual correlation structures.
- Robust GLMs fit in C++ (about 4 times faster than before at n =
  100,000); the MM-estimator’s fast-S search runs on a subsample for n
  \> 2,000 before refining on all the data; the survey variance and the
  non-gaussian CR2 cluster loop are in C++.

### Implementation

- Pieces that had followed other packages’ code were rewritten from the
  published methods, in C++ where it is faster: Gray’s test and the
  cumulative-incidence variance (Gray 1988; Aalen 1978), the
  design-based survey variance (Binder 1983; Sarndal, Swensson and
  Wretman 1992), the MM-estimator covariance (Croux, Dhaene and
  Hoorelbeke 2003), the robust-GLM expectations (Cantoni and Ronchetti
  2001), the Kenward-Roger adjustment (Kenward and Roger 1997), the
  smooth-term tests (Wood 2013), the Type I hypotheses, the
  Moore-Penrose inverse and the quantile-regression bandwidths (Koenker
  2005). Results are unchanged; Dunnett adjustments now use the exact
  multivariate t.

### Infrastructure

- Vignettes (getting started; survival, causal inference and mediation;
  Bayesian fits), a pkgdown configuration and GitHub Actions workflows
  for R CMD check on Linux, macOS and Windows.
