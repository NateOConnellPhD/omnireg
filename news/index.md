# Changelog

## omnireg (development version)

### Bootstrap, simulation studies, power and sample size

- [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)
  bootstraps any model fitted by
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  (linear, generalized, mixed, ordinal, multinomial, GEE, Cox and other
  survival models, quantile, robust) and any quantity computed from the
  refit (`statistic`, a function of the refit or of the refit and its
  data), or a whole analysis given a data frame and a function of the
  data. The default resampling is nonparametric: rows, or whole clusters
  for mixed models and GEE (each copy of a cluster and of the grouping
  variables nested in it relabeled). `type = "parametric"`, `"residual"`
  and `"wild"` (Rademacher, Mammen or Webb weights; the wild cluster
  bootstrap with `cluster`) are the alternatives. Percentile, BCa
  (acceleration from the jackknife over the resampling units), basic and
  normal intervals, a bootstrap p value per statistic,
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and `tidy()`
  methods. The percentile, basic and normal intervals equal
  [`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html)’s on
  the same replicates to 1e-8 and BCa to 1e-4.
  `confint(fit, method = "boot")` uses it, with the same default.
  Replicates run in chunks with their own seeds (in parallel under
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)),
  so the results depend on the seed and not on the number of workers.
  This replaces the parametric-only
  [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md).
- [`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
  lays out a simulated study: subjects, clusters of fixed, given or
  random sizes, repeated measures with monotone dropout, arms randomized
  by subject or by cluster in a given ratio with exact balance, and
  covariates at the cluster, subject and observation levels (functions
  of the number of units or of the data so far).
- [`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
  draws an outcome from a model written as it is fitted: fixed effects
  named by their model-matrix columns (an error lists them), random
  effects in lme4’s syntax with SDs and correlations or with ICCs on the
  latent scale, and gaussian, binomial (with trials), Poisson, negative
  binomial, ordinal (latent logit or probit, thresholds) or Weibull
  proportional-hazards survival outcomes with administrative and random
  censoring.
- [`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md)
  runs a data-generating function and a model over a grid of parameters
  and gives the power of each test (coefficients by Wald tests, terms by
  Type III tests, or any function of the fit returning p values) at
  every alpha, with Clopper-Pearson intervals for the Monte Carlo error,
  the power to reject all or any of several tests, and the failed and
  warned fits. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws power against any parameter (sample size, clusters, ICC, effect,
  alpha). A two-sample t test’s simulated power covers
  [`power.t.test()`](https://rdrr.io/r/stats/power.t.test.html)’s at
  every point checked.
- [`reg_sample_size()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sample_size.md)
  solves for the sample size, number of clusters, cluster size or
  detectable effect at a target power: power at a few values over a
  range, a probit curve of power fitted on the square-root scale for
  counts, further simulations where the curve crosses the target until
  the solution’s interval is narrow enough, and a final simulation at
  the answer. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  shows the power curve or the sample size for each target power. For
  the two-sample t test with d = 0.5 it gives 130 (exact 128; interval
  124 to 136).
- [`reg_simstudy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simstudy.md)
  runs simulation studies over conditions and estimators and reports
  bias, relative bias, empirical and model SEs, the relative error of
  the model SE, MSE, coverage, bias-eliminated coverage and rejection
  rates, each with its Monte Carlo SE (Morris, White and Crowther 2019),
  with failed analyses kept and counted.
- Refits in these loops reuse the first replicate’s design when only the
  response and the fixed-effect variables change: the random-effects
  codes and design, covariance structures and parsed model, with the
  fixed-effects matrix rebuilt directly (checked against
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) and used
  only where it reproduces it exactly). The refits equal fits from
  scratch to 1e-6. A cluster-randomized power simulation (12 grid
  points, 3,600 fits) went from 29 s to 11 s on one core; data
  generation takes about 0.1 ms for a design and 0.3 ms for an outcome.
- Refits to a new response
  ([`reg_power()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power.md),
  the parametric bootstrap) keep the family, covariance structures,
  zero-inflation and dispersion designs and identifiability checks of
  the fit they start from, which halves their time (1.3 ms to 0.7 ms for
  a random-intercept model with 300 rows).
- `confint(fit, method = "boot")` passes further arguments to
  [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)
  (`type`, `ci`, `cluster`, `statistic`) and works for GEE fits (cluster
  bootstrap over the id).

### Renamed arguments and functions

Made before the first CRAN release, with no aliases: code written for
1.0.0 that uses the old names needs the new ones.

- Replicate counts: `B` for bootstrap replicates (`reg_boot(nsim =)` and
  `confint(method = "boot", nsim =)` are now `B =`), `nsim` for
  simulation draws (`reg_kcheck(n.rep =)` is `nsim =`), `nrep` for
  cross-validation partitions (`reg_grid_law(R =)` is `nrep =`).
- The fitted model is the first argument `fit` of
  [`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md),
  [`reg_tidy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tidy.md),
  [`reg_equivalence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_equivalence.md),
  [`reg_mi_effects()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mi.md),
  [`reg_grid_law()`](https://nateoconnellphd.github.io/omnireg/reference/reg_grid_law.md)
  and
  [`reg_sampling_law()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sampling_law.md)
  (it was `x` or `object`).
- Arguments omnireg defines are in snake case: `scale_fix` and
  `scale_value` (GEE, in
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md));
  `conf_type`
  ([`reg_km_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_km_table.md),
  [`reg_plot_km()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_km.md)),
  `conf_int` and `risk_table`
  ([`reg_plot_km()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_km.md));
  `too_far`
  ([`reg_smooth_estimates()`](https://nateoconnellphd.github.io/omnireg/reference/reg_smooth_estimates.md)
  and the smooth plots); and the penalty arguments `penalty_factor`,
  `lower_limits`, `upper_limits`, `lambda_min_ratio`, `type_gaussian`,
  `early_stop` and `ranef_factor`. Names that are R-wide conventions are
  unchanged: `na.action`, `re.form`, `Boundary.knots`, `warn.outside`
  ([`bs()`](https://rdrr.io/r/splines/bs.html), as in splines) and
  broom’s `conf.int`, `conf.level` and `type.predict` in `tidy()` and
  `augment()`.
- Model-type families without the `_reg` suffix, as the other model
  families
  ([`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md),
  [`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md),
  [`robust()`](https://nateoconnellphd.github.io/omnireg/reference/robust.md),
  [`fine_gray()`](https://nateoconnellphd.github.io/omnireg/reference/fine_gray.md)):
  [`cure()`](https://nateoconnellphd.github.io/omnireg/reference/cure.md),
  [`rmst()`](https://nateoconnellphd.github.io/omnireg/reference/rmst.md),
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
  and
  [`meta()`](https://nateoconnellphd.github.io/omnireg/reference/meta.md)
  (were `cure_reg()`, `rmst_reg()`, `aalen_reg()`, `meta_reg()`);
  [`pseudo_obs()`](https://nateoconnellphd.github.io/omnireg/reference/pseudo_obs.md)
  (was `pseudo_reg()`; `pseudo()` is a function of survival); and
  [`quantile_family()`](https://nateoconnellphd.github.io/omnireg/reference/quantile_family.md)
  (was `quantile_reg()`;
  [`quantile()`](https://rdrr.io/r/stats/quantile.html) would mask
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html), as
  [`beta_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
  and
  [`t_family()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
  avoid masking [`beta()`](https://rdrr.io/r/base/Special.html) and
  [`t()`](https://rdrr.io/r/base/t.html)).
- In
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  and
  [`reg_penalized()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalized.md),
  a family or penalty written as a call to its constructor
  (`family = cox()`, `penalty = ridge()`) is omnireg’s even when a
  package attached later masks the name: survival
  ([`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)),
  timereg
  ([`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md),
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)),
  metafor
  ([`robust()`](https://nateoconnellphd.github.io/omnireg/reference/robust.md)),
  glmmTMB and VGAM
  ([`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`tweedie()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
  [`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md),
  [`multinomial()`](https://nateoconnellphd.github.io/omnireg/reference/multinomial.md)
  and the other families of the same names). Before,
  [`library(survival)`](https://github.com/therneau/survival) after
  [`library(omnireg)`](https://github.com/NateOConnellPhD/omnireg) made
  `penalty = ridge()` call
  [`survival::ridge()`](https://rdrr.io/pkg/survival/man/ridge.html) and
  fail.
- [`reg_medspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medspec.md)
  (was `reg_med()`), matching the other specifications for
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  ([`reg_nlspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md),
  [`reg_mvspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md),
  [`reg_jmspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md),
  [`reg_causalspec()`](https://nateoconnellphd.github.io/omnireg/reference/reg_specs.md)),
  whose names are those of the fitters they call.
- [`tidy.regfit()`](https://nateoconnellphd.github.io/omnireg/reference/tidy.regfit.md),
  [`glance.regfit()`](https://nateoconnellphd.github.io/omnireg/reference/glance.regfit.md),
  [`augment.regfit()`](https://nateoconnellphd.github.io/omnireg/reference/augment.regfit.md)
  and
  [`tidy.reg_pen()`](https://nateoconnellphd.github.io/omnireg/reference/plot.reg_pen.md)
  are registered methods of the generics and no longer exported as
  functions; `generics::tidy(fit)` and `broom::tidy(fit)` are unchanged.

### Faster Satterthwaite degrees of freedom

- The Hessian of the REML criterion in the variance parameters, which
  the Satterthwaite df need, now takes one gradient evaluation per
  parameter (forward differences of the exact gradient, step 1e-6
  relative) instead of two, for models without a residual correlation or
  variance structure (with one, part of the gradient is itself a
  difference quotient, and central differences stay). The coefficient
  table of the maximal crossed model of the benchmarks (64,000 rows, 21
  covariance parameters) went from 4.0 s to 2.2 s; the df agree with the
  central differences to about 4e-6 relative and with lmerTest within
  the tolerances of the tests. `options(omnireg.vp_hessian = "central")`
  restores central differences.

### Convergence, optimization and identifiability

- `reg_convergence(fit)` reports how a fit ended: the optimizer’s
  message, the largest gradient component in units of its standard
  error, the smallest eigenvalue of the unit-diagonal (scaled) Hessian,
  and the covariance parameters on a boundary (left out of the two
  checks). The status reads “converged”, “converged on the boundary”, or
  names the problem (a gradient that is not flat, a Hessian that is not
  positive definite, as at a saddle point or with separated data, or a
  singular one). [`summary()`](https://rdrr.io/r/base/summary.html)
  prints the same line for every model with an iterative fit.
- Random slopes on covariates far from zero or on very large or small
  scales, in unstructured terms, are now re-optimized with those
  covariates centered and scaled (the model is invariant to that change,
  so only the path of the optimizer differs), mapped back, and the
  better of the two optima is kept. Fits whose covariance estimate has a
  standard deviation at zero, among two or more covariance parameters,
  are restarted from points away from that boundary (the deviance is
  symmetric in a Cholesky diagonal at zero, so its gradient there is
  zero and the optimizer can stop at a saddle). Both changes come from
  `tools/validation/random_sweep.R` (below), where 51 of 1,000 random
  models had stopped short of lme4’s optimum, by up to 82 deviance
  units.
- Linear mixed models with very large n: when the Newton decrement falls
  below the resolution of the deviance (the deviance of 1,000,000 rows
  is not known to more than about 1e-10 relative), the step is taken
  without a line search. Before, steps of length zero were accepted
  until the iteration limit and the fit went on to L-BFGS-B:
  `y ~ x1 + x2 + (1 | g)` with 1,000,000 rows took 2.05 s on one thread
  and now takes 0.27 s (2 Newton iterations; with the next change); a
  crossed Poisson GLMM with 100,000 rows went from 2.97 s to 0.74 s.
- The identifiability check of random-effect terms no longer computes a
  QR decomposition of the fixed-effects matrix when the grouping factor
  has more levels than the fixed effects have columns (0.15 s of a
  1,000,000-row fit).
- Gaussian models whose random effects have at least as many
  coefficients as there are observations now warn that the random-effect
  and residual variances are not separately identifiable (lme4 stops
  with an error).

### Lava

- [`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  adds the lava estimator of Chernozhukov, Hansen and Liao (2017) to the
  penalized-regression framework: coefficients that are the sum of a
  dense part with a ridge penalty and a sparse part with a lasso
  penalty, for squared-error regression with weights and offsets,
  through `reg(y ~ ., d, penalty = lava())` or
  [`reg_penalized()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalized.md).
  The dense part is profiled out exactly (the paper’s Theorem 3.1),
  which leaves one lasso per value of the ridge penalty on transformed
  data with as many rows as the rank of the design, solved along a path
  by the coordinate-descent engine. Both penalties are chosen by K-fold
  cross-validation over the grid (repeated partitions, fixed folds and
  grouped folds as for the other penalties) or by Stein’s unbiased risk
  estimate with the paper’s degrees of freedom (Theorem 3.2;
  `tune = "sure"`). [`coef()`](https://rdrr.io/r/stats/coef.html) gives
  the total, dense or sparse part, `which = "relaxed"` gives post-lava,
  and [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) refit exactly at
  any `lambda1` and `lambda2`. Checked against the optimality conditions
  of the lava objective (1e-8), the lasso and ridge limits, the
  divergence of the fitted values (the degrees of freedom, 1e-4), the
  paper’s post-lava identity and refits of the cross-validation folds.
  At each value of the ridge penalty the fold paths advance together in
  blocks and stop past the minimum (`reg_tune(stop_after)`), and the
  folds keep their coordinate-descent solutions while the reported fits
  are solved exactly on their support; 10-fold CV over a 10 x 100 grid
  with n = 250 and p = 314 takes about 2 s.

### Penalized regression

- Cross-validation (`tune = "cv"`, all penalties fitted by the
  single-response engine: lasso, elastic net, ridge, MCP, SCAD, adaptive
  lasso; squared error and GLM families) stops each partition’s fold
  paths once the minimum of its curve lies `reg_tune(stop_after = 10)`
  grid points behind them. The first fold runs until its own validation
  loss has passed its minimum by that margin, the other folds to the
  same point, and all folds continue from their last solutions while the
  partition’s curve has its minimum within the margin of the end. The
  small-penalty end of the grid, where coordinate descent is slowest, is
  then fitted only when it can hold the minimum. Where the averaged
  curve of several partitions has its minimum within the margin of where
  they stopped, the whole grid is fitted. 10-fold lasso CV took 1.4x to
  3.0x less time in the problems timed (n = 1,000, p = 2,000 gaussian
  and binomial; n = 5,000, p = 300 binomial and Poisson, dense and
  sparse), with the same selected penalty and coefficients;
  `stop_after = Inf` fits the whole grid. O’Connell’s procedure fits the
  whole grid, because its certification compares the minimum with every
  competing local minimum of the averaged curve, wherever it lies.
- Squared-error ridge cross-validation with an intercept, equal penalty
  factors, no limits and at least twice as many rows as columns (up
  to 500) computes every training set’s whole path in closed form: one
  pass over the data gives each fold’s sums and cross-products, each
  training set’s standardized Gram matrix follows by subtraction, and
  one eigendecomposition gives its coefficients at every penalty.
  10-fold ridge CV with n = 5,000 and p = 300 went from 0.83 s to 0.38
  s; the curves equal the coordinate-descent ones to 1e-7 (relative).
- Fixed: a penalty given `lambda_min_ratio` but no `lambda` (for example
  `lasso(lambda_min_ratio = 0.01)`) read `lambda_min_ratio` as a fixed
  penalty, by R’s partial matching of `$`, and skipped the tuning. The
  same applied to penalized mixed models. A missing or negative `lambda`
  is now an error.

### Interoperability

- emmeans and marginaleffects methods for omnireg fits
  (`recover_data()`, `emm_basis()`; `get_coef()`, `set_coef()`,
  `get_vcov()`, `get_predict()`), registered only when those packages
  are loaded, so `emmeans()`, `contrast()`, `avg_slopes()`,
  `avg_comparisons()` and the rest work on linear, generalized and mixed
  models and GAMs fitted by
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md).
  emmeans uses omnireg’s df method for each estimate
  (`ddf = "kenward-roger"` and the like) and its cluster-robust
  covariances (`vcov_type`, `cluster`). omnireg’s own
  [`reg_means()`](https://nateoconnellphd.github.io/omnireg/reference/reg_means.md),
  [`reg_contrasts()`](https://nateoconnellphd.github.io/omnireg/reference/reg_contrasts.md),
  [`reg_slopes()`](https://nateoconnellphd.github.io/omnireg/reference/reg_slopes.md)
  and [`effects()`](https://rdrr.io/r/stats/effects.html) do not depend
  on them.

### Benchmarks, validation and documentation

- `tools/validation/random_sweep.R` fits 1,000 random models (random
  designs, crossed and nested grouping, covariates on different scales,
  interactions, correlated and uncorrelated slopes, zero variances;
  gaussian, binomial and Poisson) with omnireg and lme4 and evaluates
  each package’s objective at both sets of estimates. It runs in the
  weekly validation, and its results are in the validation article and
  `tools/validation/DISCREPANCIES.md`.

- A coverage workflow (`.github/workflows/coverage.yaml`, covr) reports
  the share of lines of each R and C++ file run by the tests in its job
  summary.

- The README’s speed tables were rerun with one thread for every package
  (the earlier tables ran omnireg with its default threads), with the
  fit and the fit with its coefficient table and p values timed
  separately and the criterion each package reached beside its time.

- A Lifecycle section on the help page of each experimental function,
  and a versioning and deprecation policy in the README and the
  developer guide, which also maps each C++ file to the algorithm and
  papers it implements and the tests that check it.

- `tools/benchmarks`: `bench_fits.R` (single fits) and
  `bench_simulation.R` (many small cluster-randomized trials: time per
  fit, failures, warnings, boundary fits, bias, empirical SE, coverage
  and rejection rates with Monte Carlo SEs) against lme4, lmerTest and
  glmmTMB, with one thread everywhere, shared data, the same requested
  output (the fit and its coefficient table with p values) and each
  fit’s log-likelihood printed beside its time. Results are in the
  README’s Speed section.

- A weekly GitHub Actions run (`.github/workflows/validation.yaml`) of
  the validation scripts and benchmarks, reported in the job summary,
  and a log of known differences from reference packages with their
  causes (`tools/validation/DISCREPANCIES.md`).

- Maturity labels (stable, experimental) for each part of the package in
  the README, with the criteria.

- A validation report and a developer guide among the site’s articles;
  `inst/CITATION` and `CITATION.cff`; contributing guidelines and issue
  templates.

- The vignettes that use the survival package’s data skip those chunks
  when it is not installed.

### Publication tables and figures

- [`reg_table1()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table1.md):
  the table of characteristics by group. Mean (SD) or median \[Q1, Q3\],
  n (%) of the non-missing values per level, a missing row where values
  are missing, an overall column, p values (Welch’s t test or one-way
  ANOVA; Wilcoxon rank-sum or Kruskal-Wallis; chi-square, or Fisher’s
  exact test where an expected count is below 5; none suppressed for
  small groups) and standardized mean differences (Yang and Dalton’s for
  categorical variables). With `weights` the summaries and SMDs are
  weighted and the tests dropped (a balance table for weighting
  methods).
- [`reg_km_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_km_table.md):
  per group N, events, median survival with its confidence interval and
  survival at chosen times, with the log-rank test; the medians, limits
  and probabilities equal
  [`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)’s
  to 1e-10 (log, log-log and plain intervals).
- [`reg_plot_km()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_km.md):
  Kaplan-Meier curves or cumulative incidence with confidence bands,
  censoring marks, the log-rank p value and the numbers at risk under
  the time axis, as one ggplot (the table is a second panel on the same
  axis).
- [`reg_subgroups()`](https://nateoconnellphd.github.io/omnireg/reference/reg_subgroups.md):
  the treatment effect within each level of each subgroup variable from
  the model with the treatment-by-subgroup interaction, sizes and
  events, and the Wald test of the interaction, for any model that
  [`effects()`](https://rdrr.io/r/stats/effects.html) takes (odds, rate
  and hazard ratios on the ratio scale);
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  forest plot.
- All three tables render through
  [`reg_table()`](https://nateoconnellphd.github.io/omnireg/reference/reg_table.md)
  (HTML, LaTeX, markdown, data frame) and go into Word with
  [`reg_docx()`](https://nateoconnellphd.github.io/omnireg/reference/reg_docx.md).

### Speed

- Multivariate-t multiplicity adjustments (`adjust = "dunnett"`, the
  default of `contrast = "trt.vs.ctrl"`, and `"mvt"`) compute every p
  value and the critical value in one call. When the contrasts’
  correlation is a diagonal plus a matrix of rank at most three (found
  from its off-diagonal blocks; treatment versus control in a model
  additive in the factor has rank 1 + the number of covariates), the
  probabilities come from Gauss-Hermite quadrature over the common
  factors on a grid of thresholds, with no Monte Carlo. Otherwise one
  lattice rule with shared points serves all thresholds. Treatment
  versus control among 10 levels with a covariate took 12.5 s and now
  takes 0.07 s; among 20 levels it did not finish in 10 minutes and now
  takes 0.13 s; 80 levels take 0.7 s. In a mixed model (no such
  structure) 10 levels take 0.8 s.
- Tukey adjustments compute the studentized-range quantile once per
  distinct df (a spline in 1/df through 24 of them when every contrast
  has its own Satterthwaite df). All pairwise comparisons of 80 means:
  1.8 s to 0.2 s.
- Type II hypotheses invert the information once instead of once per
  term (the Schur complement of each term’s marginal block from the
  inverse): 160 terms, 3.5 s to 0.3 s, identical tables.
- Kenward-Roger df of single coefficients and contrasts are computed for
  all rows at once, by the rank-one form of the adjustment:
  `summary(fit, ddf = "KR")` with 160 coefficients, 0.73 s to 0.23 s,
  identical to 1e-13.
- Calibration plots and the loess smooths of diagnostic and
  partial-residual plots use loess’s approximate trace (the curve is the
  same; the exact trace is quadratic in n): 32,000 rows, 3.1 s to 0.01
  s.

### Bug fixes

- `adjust = "mvt"` with linearly dependent contrasts (all pairwise
  differences) failed (“f() values at end points not of opposite sign”):
  the integrator now handles singular correlations, a dependent contrast
  becoming a constraint on the variables before it (Genz and Bretz 2009,
  section 2.3.3).

- Small multivariate-t p values were computed to an absolute error of
  1e-4, so p values below about 1e-3 carried little precision (and could
  print as 0): they are now bracketed by exact bivariate bounds
  (Hunter’s and Dawson and Sankoff’s) or computed term by term to 1%
  relative accuracy.

- Scheffe adjustments of `"eff"` and `"del.eff"` contrasts counted the
  dependent contrasts as independent (rank k instead of k - 1), making p
  values too large; the rank now comes from the singular values.
  Multi-df Wald tests and Kenward-Roger tests use the same rank.

- `contrast = "revpairwise"` lists the comparisons in emmeans’s order
  (2 - 1, 3 - 1, 3 - 2, …).

- [`reg_plot_spaghetti()`](https://nateoconnellphd.github.io/omnireg/reference/reg_plot_spaghetti.md)
  with a time variable that is not in the model stopped with “undefined
  columns selected”; it now draws the observed trajectories without the
  model’s mean curve, and says why.

- A gaussian model of an ordered-factor response (the default family)
  fitted the level codes without saying so. It still models the codes 1,
  …, K as a continuous score, now with a warning that names the coding
  and points to `family = cumulative()` for the ordinal model (no
  warning when `family = gaussian()` is given). An unordered factor or
  character response with the gaussian family, which has no numeric
  scale, now stops with the families that fit it instead of fitting
  arbitrary codes.

- Models without random effects that have parameters beyond the
  coefficients (ordinal thresholds, dispersion and shape parameters) use
  the exact observed information in their Newton iterations. One pass
  over the data per iteration gives the gradient and every block of the
  Hessian: jets along the dispersion and shape directions, analytic
  second derivatives for the negative binomial, Gamma and beta families,
  and the latent density and its derivative for cumulative-link models.
  Before, each extra parameter cost two more passes for central
  differences of the gradient; zero-inflated, COM-Poisson and Tweedie
  models keep those. Cumulative-link fits are 3-5x faster (30,000 rows:
  0.11 s to 0.03 s;
  [`ordinal::clm()`](https://rdrr.io/pkg/ordinal/man/clm.html) 0.10 s),
  the Weibull AFT about 2.3x (50,000 rows: 0.40 s to 0.17 s; `survreg()`
  0.12-0.19 s), and the t, lognormal, skew-normal, NB1, generalized
  Poisson, beta-binomial, ordered beta, truncated count and tobit
  families 2-4x. Estimates are unchanged to 1e-13; standard errors move
  by at most 1e-10, now from the exact information rather than its
  differences.

- Nonlinear mixed models: the PNLS step solves its least-squares problem
  group by group, each group’s block reduced by its own QR
  (src/nlmm.cpp), instead of one dense QR of n + Gq rows by p + Gq
  columns, so its cost is linear in the number of groups. With 400
  groups of 30 observations a fit takes 0.17 s instead of 10.9 s with
  one random effect (`nlme()` 0.16 s) and 0.27 s instead of 57 s with
  two. The step equals the dense one to 1e-15.

- Tweedie: the Dunn-Smyth series is summed on a stride of a quarter of
  its width once that width passes 32 terms (power near 2, or y large
  against phi). By Poisson summation this changes the sum only at
  rounding level (1e-13 relative for its derivatives), and fits whose
  power runs to 2 take 0.2-0.4 s instead of 3-15 s; such a fit stops at
  a slightly different point of the flat ridge towards the gamma limit.
  The walk over the series is capped near its mode, and where its index
  passes 1e12 (a dispersion far below any fitted value, which an
  optimizer can still try) the Laplace approximation of the sum stands
  in. A fit to integer data, whose power runs towards 1, had hung there
  in an endless loop; it now ends with the optimizer’s warning, the
  likelihood being unbounded. The digamma recurrence returns NaN for an
  argument of -Inf instead of looping.

- Data preparation: the complete-case and infinite-value checks read the
  data’s columns directly and try a sum before scanning values, and the
  list of omitted rows no longer comes from
  [`setdiff()`](https://rdrr.io/r/base/sets.html). A 200,000-row linear
  model fits in 0.12 s instead of 0.20 s
  ([`lm()`](https://rdrr.io/r/stats/lm.html) 0.16-0.19 s), a logistic
  regression in 0.30 s instead of 0.45 s
  ([`glm()`](https://rdrr.io/r/stats/glm.html) 0.9-1.2 s).

- [`summary()`](https://rdrr.io/r/base/summary.html) and `tidy()` build
  their tables without
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html) and
  [`rbind()`](https://rdrr.io/r/base/cbind.html), with identical
  results: [`summary()`](https://rdrr.io/r/base/summary.html) of a small
  linear model takes 0.25 ms (1.1 ms before), of a mixed model 1.4 ms
  (2.9 ms), and `tidy()` of a mixed model 1.6 ms (2.8 ms).

### Nested quadrature, survey-weighted mixed models, Kenward-Roger at scale, multi-marker joint models

- `nAGQ > 1` with nested grouping factors
  (`(1 | school) + (1 | school:class)`, random slopes at any level):
  adaptive Gauss-Hermite quadrature level by level, each inner level
  integrated given the outer ones (block elimination over the nesting
  tree, as Pinheiro & Chao 2006). One node equals the Laplace
  approximation exactly; 25 nodes equal a 100-point fixed rule to 1e-9.
  Threads split the outermost groups and the sums keep their order, so
  results are the same for any thread count. Crossed factors still use
  the Laplace approximation, with an error that says so.
- Survey-weighted two-level mixed models:
  `reg(y ~ x + (1 | school), data, design = svy_design(ids = ~ school, weights = ~ w_school + w_pupil))`
  for Gaussian, binomial (logit, probit, cloglog) and Poisson models, by
  multilevel pseudo-likelihood (Pfeffermann et al. 1998; Rabe-Hesketh &
  Skrondal 2006) with the level-1 weights scaled to the cluster size
  (default), the effective size, or left as given
  (`svy_design(scale = )`). The covariance is the design-based sandwich
  with the design’s PSUs and strata (by default the clusters). Gaussian
  fits are in closed form; the others integrate by adaptive
  Gauss-Hermite quadrature (`nAGQ`). The pseudo-log-likelihood and
  estimates equal WeMix’s to 1e-8, in 0.05-0.25 s against WeMix’s 3 s;
  the sandwich equals the explicit formula to 8 digits (WeMix’s own
  standard errors differ from it by 0.02-0.3%).
- Kenward-Roger with residual structures beyond 4,000 observations. V
  splits into the blocks that the residual clusters and the
  random-effect levels connect, and every piece of Kenward and Roger’s
  adjustment is a sum over the blocks (src/krblock.cpp, threaded).
  Random-effect terms that join the blocks, such as a site effect over
  subjects with their own residual structure, crossed factors or
  smooths, go through the Woodbury identity on their columns. On 18,000
  observations an MMRM’s Kenward-Roger takes 0.02-0.12 s (it stopped at
  4,000 before); the block and Woodbury results equal the dense
  computation to 1e-10 (1e-8 where both use second differences of a
  structure). Plain mixed models with more random effects than the dense
  limit (6,000) now get Kenward-Roger too when their factors are nested.
- Satterthwaite with residual structures uses the same block algebra for
  the information of the variance parameters and the Jacobian of the
  coefficients’ covariance.
  [`summary()`](https://rdrr.io/r/base/summary.html) of a
  40,000-observation MMRM with a site effect went from 5.2 s to 0.6 s,
  and the df are closer to mmrm’s (5e-8 relative at a common optimum,
  against 6e-5 before, when the deviance was differentiated twice
  numerically).
- Kenward-Roger with prior weights and a residual structure (or `map`)
  now puts the weights in V (residual variance sigma^2 / w_i); the dense
  path had left them out, and its observed information had used the
  weighted response. Weighted mixed models without residual structures
  were right before and are unchanged.
- [`reg_joint()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint.md)
  takes several markers:
  `reg_joint(list(sbp = fit1, hiv = fit2), Surv(T, d) ~ x, ...)`, with
  the random effects of all markers jointly normal (unstructured
  covariance) and an association per marker
  (`association = c("both", "value")`). Markers may be binomial (logit)
  or Poisson (log) GLMMs as well as Gaussian; the hazard then depends on
  the marker’s linear predictor. The likelihood equals a brute-force
  product rule to 1e-10 for Gaussian markers, and the score is zero at
  the estimates. The C++ evaluation now works on all nodes at once and
  factorizes the hazard’s exponentials over the tensor grid: a
  two-marker model with four random effects on 300 subjects fits in 6 s
  (46 s with the earlier loop).
- Robust linear mixed models:
  `reg(y ~ x + (1 | g), data, family = robust())` fits Koller’s (2016)
  DAS-tau estimating equations. A smoothed Huber psi (k = 1.345) is
  applied to the residuals and to the spherical random effects in the
  Henderson equations. The residual SD and each variance component come
  from design-adaptive scale equations with Proposal II weights
  (`scale_tuning = 2.28` gives them 95% efficiency). Terms may be
  scalar, [`diag()`](https://rdrr.io/r/base/diag.html) or `homdiag()`,
  on crossed or nested factors; correlated random effects stop with an
  error. The fixed effects get the sandwich covariance of the linearized
  equations, with Wald z tests; there is no likelihood. The paper leaves
  the linear approximation behind its scale equations (the tau_i) to
  Koller (2013); here it is derived from the paper’s eq. 5 and
  integrated by Gauss-Legendre rules split at the kinks of psi.
  - With psi the identity, the equations reproduce REML to 1e-8 (lme4
    converged tightly).
  - On the paper’s contaminated Penicillin data, the robustness weights
    match the printed ones to 0.002 and the intercept to 1e-4. The
    variance components are 0.3-0.5% below robustlmm’s, which only
    Koller’s 2013 formulas would settle.
  - The outer iteration is accelerated by SQUAREM. tau is interpolated
    on a Chebyshev grid in (h, sqrt(v)) checked to 1e-10. One grouping
    factor uses a Schur complement on the fixed effects; other designs a
    sparse Cholesky. A 20,000-observation fit with 4,000 random effects
    takes 2.3 s.
- Profile-likelihood intervals for a random-intercept SD: over 400
  simulated data sets (30 groups of 5), the endpoints of
  [`reg_profile()`](https://nateoconnellphd.github.io/omnireg/reference/reg_profile.md)
  equal lme4’s `confint(method = "profile")` to 2.4e-6, and both cover
  the true value 93.8% of the time. The under-coverage with 30 groups
  belongs to the likelihood-ratio interval, not to omnireg.
- [`reg_mcf()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mcf.md)’s
  example lines are shorter (R CMD check note).

### Validation suite and what it fixed

- `tools/validation/` (not part of the built package) checks omnireg
  against lme4, glmmTMB, nlme, ordinal, glm, lm, logistf, brglm2,
  sandwich, lmerTest, pbkrtest, emmeans, GLMMadaptive and MASS. Where
  packages disagree, each package’s likelihood is evaluated at both sets
  of estimates, and gradients and Hessian eigenvalues confirm the
  optimum. Independent Laplace evaluators written in the scripts settle
  cbpp and wine, where omnireg’s estimates are the better ones. The
  suite also covers invariances, boundary fits, known-truth simulations
  (coverage, type I error, bias), random starts, and results across
  thread counts (identical to the last bit). `fingerprint.R` prints a
  fixed set of fits and compares two machines. Fast versions of the
  checks are in `tests/testthat/test-validation.R`.
- Zero weights now drop their rows, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html). Before, a linear mixed
  model with zero weights gave a residual SD different from the fit
  without those rows.
- `nbinom2(theta = )`: a negative binomial with its dispersion held at a
  given value, native to omnireg (variance, unit deviance, links and AIC
  written here). Penalized negative binomial fits take it, and agree
  with glmnet on the same family to 5e-8. A negative binomial family
  object from another package is read the same way, so its theta is held
  fixed. Before, such a theta was ignored and theta was estimated.
- Random effects that the data cannot identify now stop the fit with a
  reason, where before they returned an arbitrary estimate: a grouping
  factor with one level per observation in a Gaussian model, or a term
  whose groups also enter the fixed part.
- Infinite values in the response or a covariate are now errors, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html). Before, they gave NaN
  estimates. Constants used in a formula (`sin(2 * pi * t)`) no longer
  break the model frame.
- Fitted probabilities of 0 or 1, or fitted Poisson means of 0, now warn
  that the data are probably separated (the rule
  [`glm()`](https://rdrr.io/r/stats/glm.html) uses).
- Firth’s penalty: the estimates are now refined by Fisher scoring on
  the modified score, to 1e-12, with or without random effects. The
  covariance is now the inverse information at the penalized estimate,
  as in brglm2 and Heinze & Schemper (2002); it was the inverse of the
  penalized Hessian.
- The Poisson log-likelihood now takes y log y - y out of each term, so
  it keeps its digits with counts of 1e5 and more. It had lost about six
  digits through cancellation.
- [`reg_singular()`](https://nateoconnellphd.github.io/omnireg/reference/reg_singular.md)
  reports a standard deviation at zero or a correlation at +/-1.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) note singular fits.
  [`anova()`](https://rdrr.io/r/stats/anova.html) comparing nested
  random-effect structures uses the chi-bar-square mixture for a
  variance on its boundary (Self & Liang 1987; Stram & Lee 1994),
  refitting REML fits by ML where needed.
- `vcov(fit, "CR3")`: the cluster jackknife covariance of Bell &
  McCaffrey (2002) for models without random effects. CR2 for linear
  models equals Bell & McCaffrey’s, and for GLMs the Pustejovsky &
  Tipton working-model form; both are checked against those formulas
  written out.
- The Fai-Cornelius Satterthwaite df of multi-df F tests no longer
  depend on how the hypothesis matrix is written: its rows are made
  orthonormal first. They match lmerTest’s on every type III test
  checked.
- `ranef(fit, condVar = TRUE)`: conditional covariances of the random
  effects, as lme4’s.
- `reg(na.action = na.exclude)` pads residuals, fitted values and
  predictions with NA, as [`lm()`](https://rdrr.io/r/stats/lm.html);
  `na.fail` stops.
- Conventions now follow glm and lme4. Aliased coefficients are `NA` in
  [`coef()`](https://rdrr.io/r/stats/coef.html)
  ([`fixef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md)
  keeps the estimable ones, as lme4). Binomial models with trials give
  fitted values and response residuals as proportions. Pearson and
  deviance residuals of Gaussian models are no longer divided by sigma
  (`type = "normalized"` is). Models without random effects return empty
  lists from
  [`VarCorr()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md)
  and
  [`ranef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md).
  `lm`-type intervals from
  [`predict()`](https://rdrr.io/r/stats/predict.html) use t quantiles on
  the residual df, as
  [`predict.lm()`](https://rdrr.io/r/stats/predict.lm.html).
- A Gaussian model whose fixed effects fit the response exactly (for
  example two complete rows for two coefficients) crashed R. It now
  stops with a message.
- A fit whose optimizer stops before convergence now warns.
- One test used numDeriv, which is not a declared dependency; it now
  uses central differences.

### Meta-analysis

- `reg(yi ~ mods, data, family = meta(~ vi))`: random-effects (or
  fixed-effect) meta-analysis and meta-regression with known sampling
  variances, as metafor’s `rma()`: tau^2 by REML, ML (Fisher scoring on
  the exact score), DerSimonian-Laird, Hedges, Sidik-Jonkman,
  Paule-Mandel, empirical Bayes or Hunter-Schmidt; Knapp-Hartung tests;
  Q, I^2 and H^2 with Q-profile intervals
  ([`confint()`](https://rdrr.io/r/stats/confint.html)); pooled and
  moderator-specific predictions with prediction intervals; forest
  ([`plot()`](https://rdrr.io/r/graphics/plot.default.html)) and funnel
  ([`reg_funnel()`](https://nateoconnellphd.github.io/omnireg/reference/reg_egger.md))
  plots, Egger’s regression test
  ([`reg_egger()`](https://nateoconnellphd.github.io/omnireg/reference/reg_egger.md))
  and leave-one-out analysis
  ([`reg_leave1out()`](https://nateoconnellphd.github.io/omnireg/reference/reg_leave1out.md)).
  Equal to metafor to 1e-8 for every estimator (Paule-Mandel solves its
  equation exactly, where metafor stops at 2e-5). O(k p^2): no k x k
  matrices.
- `reg(cbind(ai, bi, ci, di) ~ 1, data, family = meta_mh("OR"))`:
  Mantel-Haenszel pooling of 2 x 2 tables (odds ratio with the
  Robins-Breslow-Greenland variance, risk ratio, risk difference) and
  Peto’s odds ratio, with Cochran’s Q, I^2, the CMH test and Tarone’s
  test; equal to metafor’s `rma.mh()` and `rma.peto()` to 1e-14, zero
  cells included.
- Multilevel and multivariate meta-analysis:
  `meta(~ vi, random = ~ 1 | study/estimate)` (nested), a list of terms
  (crossed), or a known sampling covariance `V =`, by REML or ML with
  the exact gradient, as metafor’s `rma.mv()` (equal to its convergence
  tolerance, log-likelihoods equal or higher). Levels with one row each
  join the diagonal of the sampling covariance and the rest enter
  through the Woodbury identity without forming the random-effect
  design; with one grouped level every step is O(k p): 20,000 estimates
  in 2,000 studies in 0.17 s (rma.mv would need 20,000 x 20,000
  matrices).
- Structured random effects in multilevel meta-analysis:
  `~ inner | outer` terms with `struct =` “CS”, “HCS”, “UN”, “ID”,
  “DIAG”, “AR”, “HAR”, “CAR”, the spatial “SPEXP”, “SPGAU”, “SPLIN”,
  “SPRAT”, “SPSPH” (`x + y | outer`) and “GEN” (random intercepts and
  slopes, e.g. dose-response), any number of them; known correlation
  matrices for `~ 1 | id` terms (`R =`, phylogenetic or genetic, with
  `Rscale`); fixed components (`fix =`). The marginal covariance is
  block diagonal over the clusters the terms link; each block is
  factored in C++ and the REML or ML likelihood is maximized with its
  exact gradient (several starts for spatial ranges). Equal to
  `rma.mv()` to its tolerance for every structure (log-likelihoods equal
  or higher); 1,000 studies with 2,002 estimates and an unstructured 3 x
  3 covariance: 0.5 s (rma.mv 178 s, 45 s with `sparse = TRUE`).
- [`reg_trimfill()`](https://nateoconnellphd.github.io/omnireg/reference/reg_trimfill.md):
  Duval and Tweedie’s trim and fill (L0, R0 and Q0 estimators, their SEs
  and the R0 test), equal to metafor’s `trimfill()`.

### Residual structures

- omnireg’s own constructors for the residual structures that needed
  nlme’s objects:
  [`car1()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`arma()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`symm()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_exp()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_gau()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_lin()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_ratio()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md),
  [`sp_sph()`](https://nateoconnellphd.github.io/omnireg/reference/car1.md)
  for `correlation =`, and
  [`var_ident()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_power()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_exp()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_constpower()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_fixed()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md),
  [`var_comb()`](https://nateoconnellphd.github.io/omnireg/reference/var_ident.md)
  for `weights =`. They give the same fits as nlme’s objects
  (log-likelihoods equal), which are still accepted.
- Fix: fixed variance weights with no free variance parameter
  (`varFixed()` alone) were ignored; the fit now equals
  `gls(weights = varFixed())` (1e-13).
- Fix: an nlme `varComb()` containing `varIdent()` failed to find the
  grouping variable.

### GEE

- Ordinal GEE:
  `reg(y ~ x, data, family = cumulative(link), id =, corstr =)` fits a
  cumulative-link marginal model to clustered ordinal responses
  (Lipsitz, Kim and Zhao 1994). The working covariance of the cumulative
  indicators uses Plackett global odds ratios between the responses of a
  cluster: `"independence"` (the cumulative-link ML estimates with a
  cluster-robust covariance), `"exchangeable"` (one odds ratio) or
  `"unstructured"` (one per pair of waves), estimated by moment
  equations that alternate with Fisher scoring in C++ (OpenMP over
  clusters). Thresholds get the same robust, CR1 or model-based
  covariance as the slopes; predictions, marginal means and contrasts
  work as for other fits. Validated against an independent
  implementation of the estimating equations and sandwich (to 1e-7) and
  by simulation (coverage 0.935-0.968, smaller variance than
  independence for within-cluster covariates); 80,000 responses in
  0.8 s. geepack’s `ordgee()` was not used as a benchmark: it disagrees
  with the cumulative-link ML fit under independence.
- [`reg_ipw_gee()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw_gee.md):
  inverse-probability-weighted GEE for monotone dropout that is missing
  at random (Robins, Rotnitzky and Zhao 1995). A logistic model for
  remaining at each wave gives the weights; the weighted GEE uses an
  independence working correlation; the default covariance accounts for
  the estimated weights through the stacked estimating equations (the
  naive sandwich stays available as `vcov(fit, "robust")`). Stabilized
  weights (`stabilize = ~ baseline`) and quantile truncation are
  available; the numerator model enters the sandwich as well. Equal to a
  brute-force stacked M-estimation sandwich to 1e-10; 300-replicate
  simulations give coverage 0.94-0.96 for gaussian and binary outcomes.
- `vcov = "MBN"`: the Morel, Bokossa and Neerchal (2003) small-sample
  covariance, c x V_robust + delta x phi x V_model, with the sample-size
  factor c, the design effect phi = max(1, trace(V_robust V_model^-1)
  / k) and delta = k / (m - k) (1/2 when m \<= 3k), as SAS’s
  `EMPIRICAL=MBN` defaults; it keeps full rank with fewer clusters than
  coefficients.

### Marginal means

- `reg_means(type = "response", bias_adjust = TRUE, sigma =)`: the
  second-order bias adjustment for averaging over a normal effect on the
  link scale (emmeans’ `bias.adjust`), with exact link derivatives for
  the log, logit, probit, cloglog, inverse and sqrt links (emmeans
  differentiates numerically); sigma defaults to the random intercepts’
  total SD.

### Dependencies

omnireg no longer imports mgcv, survival, nlme, Matrix, mvtnorm or loo;
every computation they did for it is now omnireg’s own code.

- Smooth terms use omnireg’s own bases: thin plate (Wood 2003; knot
  kernel eigenvectors by block Lanczos), shrinkage thin plate, Duchon,
  cubic and cyclic cubic regression, P-spline and cyclic P-spline,
  B-spline, adaptive, Gaussian process (Kammann and Wand 2003), splines
  on the sphere (Wendelberger 1981; Wahba 1981), random effect,
  factor-smooth (`fs`, `sz`) and Markov random field bases, with `te()`,
  `ti()`, `t2()`, by-variables, sum-to-zero constraints, side
  constraints for nested smooths and prediction. They follow mgcv’s
  conventions, so the bases equal mgcv’s to rounding (thin plate and
  Gaussian process bases: the same space and penalty, in a different
  parametrization). Basis construction at n = 100,000 is 1.2 to 13 times
  faster than mgcv’s.

- Smooth-term p-values come from Imhof’s inversion of the characteristic
  function with a saddlepoint approximation in the far tail (in place of
  Davies’ algorithm).

- `s(..., id = )` and `s(..., sp = )` are now errors; they were ignored
  before. Soap film smooths are not available.

- [`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
  is omnireg’s own: right, left, interval, `interval2`, counting-process
  and multi-state responses, with the same arguments and codes as
  survival’s. Fits also accept survival’s `Surv` objects.

- [`fine_gray()`](https://nateoconnellphd.github.io/omnireg/reference/fine_gray.md)
  expands the data itself (Fine & Gray 1999; Geskus 2011): censoring
  weights from the Kaplan-Meier estimate of the censoring distribution
  per stratum, rows split at censoring times. The expanded data agree
  with survival’s `finegray()` in 200 of 200 random designs (with case
  weights and strata together, survival assigns the weights to the wrong
  rows; omnireg does not).

- [`fixef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md),
  [`ranef()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md)
  and
  [`VarCorr()`](https://nateoconnellphd.github.io/omnireg/reference/fixef.md)
  are omnireg’s generics, also registered as methods of nlme’s when nlme
  is loaded, so either package’s generic works on a fit.

- Sparse and block-diagonal matrices (random-effects covariances, Cox
  and multinomial information, the penalized-regression interface) use
  omnireg’s own compressed-column and block-diagonal code.

- Simultaneous intervals and multiplicity-adjusted p-values use
  omnireg’s multivariate t probabilities: exact two-dimensional
  quadrature when the correlations have one-factor structure
  (Dunnett-type comparisons), and Genz’s lattice quasi-Monte Carlo with
  a fixed internal generator otherwise (results no longer change with
  R’s seed).

- [`reg_loo()`](https://nateoconnellphd.github.io/omnireg/reference/reg_loo.md)
  computes PSIS-LOO itself (Vehtari, Gelman and Gabry 2017; Vehtari et
  al. 2024): it matches the loo package’s elpd, Pareto k and effective
  sample sizes to 1e-14. Its `...` argument is gone.

### Survival

- Population-averaged survival and RMST from frailty Cox models:
  `reg_survfit(fit, newdata, marginal = TRUE)` and
  `reg_rmst(fit, newdata, tau)` for random-intercept (log-normal) and
  shared gamma frailty fits integrate the conditional survival over the
  frailty distribution of a new cluster ((1 + theta H)^(-1/theta);
  Gauss-Hermite for log-normal, with the baseline weighted by the
  frailties’ posterior means exp(b + v / 2), the Laplace-EM baseline,
  which removes the bias of the plug-in baseline). Delta-method SEs from
  the baseline’s martingale variance, the inverse penalized information
  of the coefficients and frailties, and the frailty variance’s sampling
  variance with its total effect (implicit-function shift of the
  coefficients and frailties). In simulations: unbiased, coverage
  93-97%.
- [`reg_mssample()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mssample.md):
  simulation-based prediction for multi-state models, Markov (clock
  forward) and semi-Markov (clock reset), as mstate’s `mssample()`:
  state occupation probabilities with Monte Carlo SEs, path
  probabilities, or the sampled paths; optional effects of earlier
  states’ entry times (`beta_state`). Paths are sampled in C++ over
  threads (binary search on each state’s cumulated log stay
  probabilities; a hashed generator per path, so results do not depend
  on the threads): 1,000,000 paths of the EBMT illness-death model in
  0.1 s (mssample: 44 s for 20,000). For a Markov model the occupation
  probabilities agree with the Aalen-Johansen estimates within Monte
  Carlo error; for a clock-reset model with mssample’s.
- Shared gamma frailty Cox models: `cox(frailty = "gamma")` with a
  random intercept `(1 | g)` is coxph’s
  `frailty(g, distribution = "gamma")`, with strata, counting-process
  data, case weights and Breslow or Efron ties. Each Newton step for the
  penalized partial likelihood takes one pass over the data: the exact
  gradient and coefficient information, the exact coefficient-by-frailty
  block from the score and Schoenfeld residuals, and the frailty block
  as its diagonal less one rank-one term per stratum (exact along the
  common shift that the partial likelihood cannot see), solved by the
  Schur complement and the Woodbury identity. The variance is the root
  of the profile score of the integrated likelihood (the envelope
  theorem gives it with the cumulative hazards fixed). At a fixed
  variance the estimates equal coxph’s to 1e-8 and the SEs equal coxph’s
  exact (`sparse = FALSE`) information to 1e-12; with the variance
  estimated, the integrated likelihood is equal to or higher than
  coxph’s. 2,000 groups and n = 40,000: 1.6 s (coxph 5.0 s).
  `cox(frailty = "gamma", theta =)` fixes the variance.
- The score test against the null model of a mixed Cox model no longer
  forms the (p + q)^2 information.
- [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md)
  now takes any mix of exact, left-, right- and interval-censored times,
  left truncation (`entry =` or counting-process data), `strata()`, case
  weights, offsets and a normal random intercept `(1 | g)` (log-normal
  frailty by adaptive Gauss-Hermite quadrature). Exact times enter with
  the Breslow likelihood, so exact and right-censored data give the Cox
  estimate. The baseline is fitted by a constrained Newton method: each
  step solves the Newton subproblem with the masses kept nonnegative
  exactly (an active-set method on sparse graph-Laplacian systems), from
  the smallest set of masses that meets every observation interval;
  masses whose likelihood only rises are infinite and are handled in
  closed form. With 14 inspection times and n = 20,000 a fit takes 0.06
  s (icenReg 4.8 s); with continuous inspection times and n = 100,000
  (45,878 Turnbull intervals) 1.5 s (icenReg 22 s), with a
  log-likelihood equal or higher. Standard errors from the profile
  likelihood (now fast enough to be the default) or the bootstrap.
- [`reg_logrank()`](https://nateoconnellphd.github.io/omnireg/reference/reg_logrank.md):
  log-rank, Peto-Peto and Fleming-Harrington G(rho, gamma) tests for k
  groups, stratified, with delayed entry, case weights and a trend test;
  it matches survival’s `survdiff()` to 1e-10 and is 2.6 times faster at
  n = 2,000,000.
- `cox(ties = "exact")`: the exact partial likelihood for tied event
  times (Kalbfleisch and Prentice 1973; coxph’s `ties = "exact"`), with
  strata and delayed entry. Without delayed entry the risk sets are
  nested, so one sweep builds the elementary symmetric polynomials of
  every risk set, each degree on its own scale: n = 20,000 with 50 tied
  times takes 0.2 s, where coxph overflows (returns NA). Matches coxph
  to 1e-13 where coxph works.
- `cox(tt = )` with `tt()` terms: time-transformed covariates as coxph’s
  `tt`, one function or a list (one per term); matches coxph to 1e-9.
- [`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  takes left truncation: `Surv(start, stop, event)` data or
  `aft(dist, entry = ~ e)` with any censoring type; the likelihood is
  conditional on survival to entry (as flexsurv, whose maximum it equals
  or exceeds), with random effects too.
- `psurv("gengamma" / "genf" / "gompertz")`: the generalized gamma
  (Prentice 1974), generalized F (Prentice
  1975. and Gompertz models, with right, left and interval censoring,
        left truncation, weights and offsets, in flexsurv’s
        parametrization; the coefficients’ score and information are
        exact. They reach flexsurv’s maximum or a higher one (by up to
        1.6e-3 for the generalized F, whose maximum here is on the gamma
        boundary).
- `rmst(tau, link)`: regression on the restricted mean survival time
  (Tian, Zhao and Wei 2014), identity (differences) or log (ratios)
  link, with inverse-probability-of-censoring weights from the
  Kaplan-Meier estimate of censoring and sandwich standard errors that
  include the term for that estimate (they agree with the bootstrap;
  with an intercept only the estimate is the Kaplan-Meier restricted
  mean and its SE that of the restricted mean).
- `pseudo_obs("survival", times) / pseudo_obs("rmst", tau)`:
  pseudo-observation regression (Andersen, Hansen and Klein
  2004. through a GEE with robust standard errors. The leave-one-out
        Kaplan-Meier estimates for all subjects take O(n log n) in all
        (closed-form factors before, at and after each subject’s time)
        and equal the refits to 1e-13.
- [`addhaz()`](https://nateoconnellphd.github.io/omnireg/reference/addhaz.md):
  the Lin-Ying (1994) additive hazards model, in closed form from one
  sweep over the sorted entry and exit times, with robust and
  model-based covariances and the cumulative baseline hazard;
  right-censored and counting-process data. Equal to timereg’s
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
  with `const()` terms to 1e-10 (estimates and both covariances).
- `Surv(type = "interval2")` treats infinite limits as open ends, as
  survival does.
- `pseudo_obs("cif", times, cause =)` and
  `pseudo_obs("rmtl", tau, cause =)`: pseudo-observations of the
  Aalen-Johansen cumulative incidence of a cause and of the restricted
  mean time lost to it, for competing-risks data `Surv(time, cause)`;
  the leave-one-out estimators are exact closed forms in O(n log n),
  equal to refits to 1e-15.
- [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md):
  Aalen’s nonparametric additive hazards model (cumulative coefficients
  with model-based and robust variances), equal to timereg’s
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
  to 1e-14, with delayed entry.
- [`reg_surv_ate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_surv_ate.md)
  takes parametric survival models
  ([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md)
  with Weibull, exponential, lognormal or log-logistic errors,
  [`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
  [`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
  [`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)):
  standardized survival, risk and RMST with delta-method SEs from the
  parameters’ joint covariance plus the variance of the covariate
  sample. The RMST uses adaptive Gauss-Kronrod quadrature in log time
  shared by all rows; one C++ pass per arm gives every row’s values and
  the gradient in every parameter. Equal to brute-force integration to
  1e-13 with exact gradients; the parameter-only SEs equal flexsurv’s
  `standsurv()`. 0.5-0.8 s at n = 100,000 for every model (the
  generalized gamma and F tabulate their incomplete gamma and beta
  functions over the range of the standardized log time, with Hermite
  interpolation to 1e-12).
- `reg_rmst(..., cluster =)`: cluster-robust SEs for the Kaplan-Meier
  RMST and its contrasts from the estimator’s influence function summed
  within clusters (equal to the cluster bootstrap).
- `reg_rmst(fit, newdata, tau)`: model-based RMST for covariate
  profiles, for parametric and Cox models (Cox: the integral of the
  Breslow curve, equal to survfit’s restricted mean; its SEs include the
  coefficients’ uncertainty and agree with the bootstrap, where
  survfit’s `se(rmean)` does not).
- [`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
  draws AFT models’ survival curves, with delta-method intervals in
  (beta, log sigma) equal to the delta method on survreg’s covariance.
- Markov multi-state models:
  [`reg_transmat()`](https://nateoconnellphd.github.io/omnireg/reference/reg_transmat.md)
  (transition matrices; illness-death and competing-risks shortcuts),
  [`reg_msprep()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msprep.md)
  (wide to long counting-process data, the same rows as mstate’s
  `msprep()`),
  [`reg_expand_covs()`](https://nateoconnellphd.github.io/omnireg/reference/reg_expand_covs.md)
  (transition-specific covariates),
  [`reg_msfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_msfit.md)
  (each transition’s cumulative hazard for a profile from a Cox model
  stratified by transition, with every pair’s covariance, coefficients’
  part included; equal to mstate’s `msfit()`),
  [`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)
  (Aalen-Johansen transition probabilities from any starting time, with
  Aalen- or Greenwood-type SEs, equal to mstate’s `probtrans()` to
  1e-16) and
  [`reg_elos()`](https://nateoconnellphd.github.io/omnireg/reference/reg_elos.md)
  (expected length of stay, equal to mstate’s `ELOS()`). For Cox models
  with covariates,
  [`reg_probtrans()`](https://nateoconnellphd.github.io/omnireg/reference/reg_probtrans.md)
  carries the derivative of the product integral in the coefficients, so
  their covariance enters across times; `beta = "increments"` gives
  mstate’s approximation, which drops it (the exact form is closer to
  the bootstrap). One C++ pass over the event times; fit, hazards and
  probabilities for the EBMT data (5,577 rows, 18 coefficients) in 0.05
  s.
- Fine-Gray models no longer expand the data over censoring times: the
  competing-cause weight G(t-) / G(T-) factors into G(t-) times 1 /
  G(T-), so each competing-cause subject gets one extra row with weight
  1 / G(T-) and the Cox engine multiplies those rows by G(t-) at each
  event time. Two rows per subject at most, the same estimates, SEs,
  curves, residuals and proportional-hazards tests as coxph on
  survival’s `finegray()` data (to 1e-14): 0.05 s at n = 10,000 where
  finegray + coxph takes 15 s on 2 million rows, 0.36 s at n = 100,000
  (where the expansion no longer fits in memory) and 6 s at n =
  1,000,000.
- Fine-Gray with delayed entry, `Surv(entry, time, status)`: the weights
  carry the truncation distribution (Geskus 2011), so the null model’s
  cumulative incidence equals the Aalen-Johansen estimate with delayed
  entry (to 1e-15). The censoring and truncation distributions use the
  case weights: integer weights give the fit of replicated rows.
  Fine-Gray models with random effects equal coxme on finegray data.
- [`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
  for Cox models uses the fit’s default covariance (robust with
  `cluster()` or Fine-Gray), as survfit.coxph does.
- Relative survival: `flexsurv_rp(bhazard = ~ h)` and
  `psurv(bhazard = ~ h)` model the excess hazard over an expected
  (life-table) hazard, as flexsurv’s and rstpm2’s `bhazard`;
  log-likelihoods equal or above flexsurv’s.
- [`cure()`](https://nateoconnellphd.github.io/omnireg/reference/cure.md):
  parametric cure models. Mixture (logit cure probability) and
  promotion-time (non-mixture) models with Weibull, lognormal,
  log-logistic or exponential AFT latency and separate covariates for
  the cure part; right-, left- and interval-censored times, left
  truncation, weights and offsets. Exact score and information from one
  C++ pass, so Newton converges in 5-7 iterations: 0.7 s at n = 100,000.
  Equal to direct maximization of the likelihood (log-likelihoods equal
  to 1e-8, the inverse information equal to the numerical Hessian’s).
  [`summary()`](https://rdrr.io/r/base/summary.html) shows the latency,
  cure and scale parts; `predict(type = "cure")` and
  [`reg_survfit()`](https://nateoconnellphd.github.io/omnireg/reference/reg_survfit.md)
  give cure probabilities and population survival with delta-method
  intervals.
- [`summary()`](https://rdrr.io/r/base/summary.html) now shows the
  ancillary parameters of
  [`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md)
  models and the baseline spline of
  [`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md)
  models.
- Cox models with no covariates (`~ 1`, `~ strata(x)`) no longer crash.
- Formulas with non-syntactic names (`` `a b` ``, `` `x>1` ``) work.
- [`reg_mcf()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mcf.md):
  the mean cumulative function of recurrent events by group, with the
  Lawless-Nadeau robust variance and group differences; equal to
  timereg’s clustered
  [`aalen()`](https://nateoconnellphd.github.io/omnireg/reference/aalen.md)
  to 1e-14.

### Joint and nested gamma frailty models

- [`reg_joint_frailty()`](https://nateoconnellphd.github.io/omnireg/reference/reg_joint_frailty.md):
  the joint frailty model for recurrent events and a terminal event
  (Rondeau et al. 2007): a gamma frailty u multiplies the recurrent
  intensity and, as u^gamma, the terminal hazard; both baselines are
  nonparametric (jumps at the event times, as Liu, Wolfe and Huang
  2004), counting-process data with time-varying recurrent covariates
  and left truncation. `gamma = NULL` estimates gamma; a fixed value (1:
  the shared frailty model) is allowed.
- `reg(Surv(time, status) ~ x + (1 | a/b), data, family = cox(frailty = "gamma"))`:
  nested gamma frailties (Rondeau, Filleul and Joly 2006) with a
  nonparametric baseline, cluster and subgroup frailty variances
  estimated.
- Both maximize the marginal likelihood by profiling: for fixed
  parameters the baseline jumps solve their stationarity equations
  (Breslow-type ratios with posterior frailty means), iterated with
  SQUAREM; the profile log-likelihood is maximized by projected Newton
  with its gradient from the envelope theorem and its Hessian from
  central differences of that gradient, which also gives
  profile-likelihood standard errors. Posterior integrals: adaptive
  Gauss-Hermite quadrature on the log-frailty scale (log-concave), one
  fixed rule so the profile is smooth in the parameters; closed forms
  where the data or a fixed gamma allow.
- Checks: with gamma fixed at 0 the joint model splits exactly into the
  gamma-frailty Andersen-Gill model and a Cox model for the terminal
  event (coefficients and variance to 1e-7); the nested model’s limits
  as either variance goes to zero equal the shared gamma frailty fits
  (1e-7 and 2e-6); the profile score equals numerical derivatives of the
  profile log-likelihood (1e-5); simulations give coverage 0.95-0.98
  (joint, 150 replicates) and 0.93-0.97 (nested).

### Interval-censored competing risks

- `reg(Surv(left, right, type = "interval2") ~ x, data, family = fine_gray(cause, event = ~ type))`:
  proportional subdistribution hazards for interval-censored competing
  risks, all causes jointly, by nonparametric maximum likelihood (Mao,
  Lin and Zeng 2017). Each cause’s cumulative subdistribution hazard is
  a step function with masses at the right ends of its events; masses
  and coefficients are found jointly by projected Levenberg-Marquardt
  Newton (the likelihood has saddles: the event-free term log(sum_k
  exp(-h_k) - (K - 1)) is not concave for K \> 1), with the Hessian’s
  mass blocks assembled in C++ from reverse cumulative sums over each
  cause’s support (O(n + m_k m_l)). Standard errors from the profile
  likelihood (Zeng, Mao and Lin 2016), here from central differences of
  the profile score (2 K p profile maximizations). With one cause the
  fit equals
  [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md)’s
  NPMLE (coefficients 7e-9, log-likelihood 1e-13); gradient and Hessian
  equal numerical derivatives to 1e-7; 160-replicate simulation under
  proportional subdistribution hazards for both causes: bias within
  Monte Carlo error, coverage 0.95-0.98. 3,000 subjects (1,536 support
  points) in 11 s. [`predict()`](https://rdrr.io/r/stats/predict.html)
  gives cumulative incidences; `coef(fit, "all")` every cause.

### Penalized mixed models

- With random-effects terms in the formula, `penalty = lasso()`,
  [`elastic_net()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`ridge()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`adaptive_lasso()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md),
  [`mcp()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  and
  [`scad()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
  penalize the fixed effects of linear mixed models (the penalized
  marginal likelihood of Schelldorfer, Buhlmann and van de Geer 2011,
  solved exactly) and of binomial and Poisson mixed models (penalized
  quasi-likelihood, as glmmLasso and rPQL). Any random-effects terms and
  covariance structures of
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  (slopes, nested, crossed,
  [`diag()`](https://rdrr.io/r/base/diag.html)), prior weights and
  offsets.
- Two exact steps: coordinate descent in the fixed effects on the Gram
  matrix X’V^-1 X, built block by block over the connected components of
  observations and levels by Woodbury (a sweep costs nothing in the
  number of observations; columns are formed only for coefficients that
  move), and a Newton iteration in the covariance parameters on their
  profile, which is continuously differentiable with an analytic
  gradient (envelope theorem; on the pattern of active coefficients,
  signs and MCP/SCAD pieces, the fixed effects and residual variance
  have closed forms). The Hessian carries over along the path. At the
  solution the KKT conditions hold to 1e-15 against dense formulas, and
  the covariance parameters are the ML of the residuals to 1e-13.
- With no penalty the fit equals the ML mixed model (log-likelihood to
  1e-12); PQL equals a dense PQL to 1e-8 and its Laplace deviance equals
  the mixed-model engine’s to 1e-12.
- The penalty is chosen by BIC (default), AIC or, for linear mixed
  models, cross-validation over whole blocks scored by their marginal
  likelihood (`reg_tune("bic")`, `"aic"`, `"cv"`).
- GLMMs (any family of the mixed-model engine) now minimize the Laplace
  deviance of
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  plus the penalty, by proximal Newton: the quadratic model has the
  Laplace fixed-effect information and differences of the exact gradient
  in the covariance parameters, made positive by absolute eigenvalues;
  coordinate descent in C++ solves it with the lasso, elastic net, MCP
  or SCAD (each coordinate’s problem solved exactly, piece by piece); an
  Armijo search on the penalized Laplace deviance accepts the step. At
  `lambda = 0` the fit equals
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)’s
  Laplace fit (deviance to 1e-11); along the path the KKT conditions
  hold to 1e-8 relative to the gradient. `pql = TRUE` keeps penalized
  quasi-likelihood.
- `ranef = TRUE` selects random effects together with the fixed effects:
  the variances of independent components (`(1 | g)`, `(1 + x || g)`,
  [`diag()`](https://rdrr.io/r/base/diag.html)) get an adaptive linear
  penalty on the variance scale (relative variances for linear mixed
  models), so a variance is zero exactly when its one-sided score at
  zero is below its penalty. The penalty is chosen on relaxed fits:
  every pair of a fixed-effect and a random-effect support on the path
  is refitted without penalty and scored by BIC (or AIC), and the
  selected model is reported by its unpenalized fit. Simulations (100
  replicates, 80 clusters of 10, 8 candidate fixed effects, 4 candidate
  random effects): the correct random effects in 100% (Poisson) and 89%
  (gaussian), the exact fixed-effect set in 95% and 94%, unbiased SDs.
  Equal to a dense brute-force minimization of the penalized likelihood
  on the support (objective to 1e-10).
- Methods: `print`, `coef` (any penalty of the path), `predict` (with or
  without the random effects; new levels get zero), `fitted`,
  `residuals`, `logLik`, `ranef`, `VarCorr`, `plot`.
- A 50-penalty lasso path for a linear mixed model with random
  intercepts and slopes, 100,000 observations in 5,000 groups and 50
  predictors takes 1.6 s (an unpenalized fit takes 0.3 s); the binomial
  path, 21 s.

### Mediation

- Interventional effects:
  `reg_mediate(..., estimand = "interventional", confounders = )`
  (VanderWeele, Vansteelandt and Robins 2014; Vansteelandt and Daniel
  2017). Mediators are drawn from their distribution given treatment and
  covariates, exposure-induced mediator-outcome confounders under the
  outcome’s treatment; joint indirect and direct effects (treated and
  control versions), the overall effect and the proportion mediated, and
  with several mediators the effect through each and through their
  mutual dependence. Exact integration by the mediation kernel over an
  augmented chain of draws (separate draws of earlier mediators for a
  later mediator’s marginal distribution); delta, quasi-Bayesian or
  bootstrap intervals; difference, ratio and odds-ratio scales. Without
  confounders and with one mediator they equal the natural effects
  (1e-12); with linear models they equal the closed forms (1e-8); with a
  logistic outcome, binary confounder and correlated mediators they
  equal brute-force Monte Carlo of the definitions.
- [`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md)
  with a probit mediator and/or a probit outcome (bivariate normal
  errors with correlation rho): a linear mediator with a probit outcome
  inverts the fitted probit exactly at each rho; a probit mediator
  refits the outcome given M by maximum likelihood (the conditional
  density of the error given the mediator’s sign; for a probit outcome
  the bivariate normal probability), by Newton’s method with the exact
  Hessian. Probit mediator with probit outcome is new (the mediation
  package has no such case). Control and treated ACMEs and the direct
  effects, delta-method bands with the exact gradient and the two-step
  (Murphy-Topel) covariance, the rho at which each ACME is zero and
  McKelvey-Zavoina R^2 products. At rho = 0 the curves equal
  [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)’s
  estimates (1e-8); in simulations with confounding the estimate at the
  true rho is unbiased with 94-98% coverage. A treatment-mediator
  interaction is allowed. The bivariate normal distribution function is
  omnireg’s own (Plackett’s identity with Gauss-Legendre rules, adaptive
  near \|rho\| = 1; equal to mvtnorm’s TVPACK to 6e-16).
- [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)
  takes several mediators in causal order (a list of fits; a mediator’s
  model may contain earlier mediators): joint natural effects and the
  path-specific split of the indirect effect along the order
  (VanderWeele and Vansteelandt 2014; Daniel et al. 2015), equal to the
  product-of-coefficients forms for linear models and to direct
  numerical integration otherwise.
- New mediator models: ordinal
  ([`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md))
  and binary factors; new outcomes: ordinal (P(Y \>= `outcome_level`)),
  Cox (survival probability at `time`; the delta method includes the
  Breslow baseline’s covariance with the coefficients, Tsiatis 1981) and
  AFT (survival probability, or mean log time).
- Mixed-model mediators and outcomes: `random = "conditional"` adds each
  row’s predicted random effects, `"marginal"` integrates them over
  their fitted distribution (equal to direct integration to 1e-8).
- Moderated mediation: `at` takes a list of settings, and
  `compare = TRUE` adds each effect’s difference from the first setting;
  `a` takes several values (contrasts of a continuous treatment);
  `m_cde` takes values for several mediators.
- Bootstrap intervals: percentile or BCa (`boot_type`), resampling rows
  or whole clusters (`cluster`).
- [`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md):
  sensitivity analysis for sequential ignorability (Imai, Keele and
  Yamamoto 2010), with and without a treatment-mediator interaction;
  equal to the mediation package’s `medsens()` at rho = 0 and to 1e-4
  elsewhere (residual-variance conventions).
- `reg(..., mediation = reg_medspec(...))` fits the mediator models
  alongside the outcome model and returns the mediation analysis.
- One general kernel in C++ integrates any chain exactly; a chain of
  linear Gaussian mediators collapses to one Gauss-Hermite sum over the
  outcome’s linear predictor. Two Gaussian mediators with a logistic
  outcome at 100,000 rows take 2.3 s with delta-method intervals.

### Documentation

- [`vignette("reference")`](https://nateoconnellphd.github.io/omnireg/articles/reference.md):
  the reference manual. Part I is a guide by task (models and how to
  call them, every family with the links it accepts, covariance
  structures, smooths, penalties, priors, survival, causal methods, the
  methods of every result class, the computational engines), with its
  tables generated from the package’s code; Part II is every help page,
  grouped by topic, with a table of contents.
- Help pages are written in markdown (roxygen `markdown = TRUE`): code,
  links between pages and lists now render; before, they showed raw
  backticks and brackets.

### One entry point

- [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  fits every model: `nonlinear = reg_nlspec()` (nonlinear mixed models),
  `multi = reg_mvspec()` (several responses with shared random effects),
  `joint = reg_jmspec()` (joint longitudinal and survival models),
  `causal = reg_causalspec()` (IPW and AIPW) and
  `mediation = reg_medspec()`, each giving the same fit as its dedicated
  function. Arguments that do not apply to the model are errors.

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
