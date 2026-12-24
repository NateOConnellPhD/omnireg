# Developer guide

This guide is for anyone changing omnireg’s code: where things are, how
a fit runs from the formula to the result, and what a change needs
before it is merged.

## Rules of the code base

- Every method is implemented in omnireg from its published description
  (the paper, book or technical report is cited in the help page and in
  the comments). No code is taken from another package, whatever its
  license. Other packages appear only as references in the tests and in
  `tools/validation`, where omnireg’s results are compared with theirs.
- Every capability is native. A model is never fitted by calling another
  package’s fitting function or by passing through another package’s
  family objects; family objects of `stats` and other packages are
  accepted as input and translated into omnireg’s own family codes.
- `Imports` stay minimal (Rcpp, ggplot2 and base R’s packages). Packages
  that a feature can use when installed (future.apply for parallel runs,
  kableExtra for formatted tables, officer for Word files, mice for
  imputed data) are in `Suggests` and are called only after
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html). Reference
  packages are in `Suggests` for the tests and are skipped when absent.
- Results do not depend on the number of threads: sums over observations
  are formed in row order after the parallel part. Simulation and
  bootstrap results depend on the seed and not on the number of future
  workers.

## Layout

| Where | What |
|----|----|
| `R/fit.R` | [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md): argument resolution and dispatch to the model types; `fit_model()`, the likelihood pipeline |
| `R/frame.R` | the formula parser (random-effects terms, smooths, specials) and `build_frame()`: complete cases, the fixed-effects matrix, the random-effects codes and designs |
| `R/families.R` | `family_info()`: the family and link codes the engine works with |
| `R/covstruct.R`, `R/residstruct.R` | random-effects covariance structures and residual correlation and variance structures |
| `R/assemble.R` | `assemble_fit()`: estimates, covariances, random effects and the `regfit` object |
| `R/summary.R`, `R/inference.R` | coefficient tables, Satterthwaite and Kenward-Roger df, cluster-robust covariances, Wald tests, ANOVA |
| `R/effects.R` | marginal means, contrasts, slopes and multiplicity adjustments |
| `R/refit.R` | refits on an existing design: `refit_fast()` (a new response) and `refit_data()` (a new response and fixed-effect variables) |
| `R/boot.R`, `R/power.R`, `R/simdata.R`, `R/simstudy.R` | bootstrap, simulation power, simulated designs and outcomes, simulation studies and sample size |
| `R/survival.R`, `R/surv*.R`, `R/iccox.R`, … | Cox, AFT and other survival models and their tools |
| `R/penalized.R`, `R/pen_*.R` | penalized regression and its tuning |
| `R/bayes*.R` | Bayesian fits (No-U-Turn sampler) |
| `src/lmm.cpp` | the mixed-model engine: penalized least squares, block and sparse Cholesky, Laplace and adaptive quadrature, analytic gradients |
| `src/*.cpp` | the other engines (Cox, GEE, penalized coordinate descent, multivariate t, NUTS, …) |
| `tests/testthat` | unit tests, run by `R CMD check` |
| `tools/validation`, `tools/benchmarks` | comparisons with reference packages and timings (in the repository, not the built package) |

## The C++ code, file by file

Each file’s header comment states the method and the papers it follows;
this table collects them. Every file was written from those sources (see
the rules above), and the tests named in the last column compare it with
a reference implementation, an exact result or finite differences.

| File | What it computes | Sources | Checked by |
|----|----|----|----|
| `lmm.cpp` | The mixed-model engine. Z’WZ in dense blocks between random-effect levels; a sparse Cholesky with a fixed AMD pattern, or block elimination of the largest factor with a dense Schur complement for crossed designs; the selected inverse of M (Takahashi recurrences) for every trace term of the gradients. Linear models: profiled ML/REML deviance, its exact gradient and the average-information Newton iterations. GLMMs: penalized IRLS for the modes, the Laplace deviance and its gradient (envelope theorem plus one adjoint solve), adaptive Gauss-Hermite quadrature (also over nested factors). Models without random effects by Newton’s method. The No-U-Turn sampler for Bayesian fits. | Bates, Mächler, Bolker and Walker (2015) for the profiled criterion; Gilmour, Thompson and Cullis (1995) for average information; Takahashi, Fagan and Chin (1973); Pinheiro and Chao (2006) for nested quadrature; Hoffman and Gelman (2014) and Betancourt (2017) for NUTS; Lewandowski, Kurowicka and Joe (2009) for correlation matrices | `test-lmm*.R`, `test-glmm*.R`, `test-agq*.R`, `test-bayes*.R`; `tools/validation` |
| `omni_la.h`, `omni_sp.h` | Dense linear algebra by R’s BLAS/LAPACK or Eigen’s kernels, whichever is faster (timed once per session); sparse matrices as triplets |  | engine tests |
| `resid.cpp` | Block whitening for residual correlation structures (unstructured, Toeplitz/ARMA, spatial) | Pinheiro and Bates (2000) | `test-resid*.R`, `tools/validation/covstruct_nlme.R` |
| `krblock.cpp`, `inference.cpp`, `linalg_tests.cpp` | Kenward-Roger and Satterthwaite pieces over blocks; the CR2 (Bell-McCaffrey) covariance; pseudo-inverses, Type I factors, the rank-r Wald test of a smooth | Kenward and Roger (1997); Bell and McCaffrey (2002); Wood (2013) | `test-kr*.R`, `test-inference*.R` |
| `mvt.cpp`, `bvn.cpp` | Multivariate normal and t probabilities (multiplicity adjustment); the bivariate normal | Genz (1992); Genz and Bretz (2002); Drezner and Wesolowsky (1990) | `test-multiplicity.R` |
| `cox.cpp`, `fg.cpp`, `survtools.cpp`, `survstd.cpp`, `multistate.cpp`, `mssim.cpp` | Cox partial likelihood (Breslow, Efron ties, strata, counting process) with random effects by the Laplace approximation; Fine-Gray weights; standardized survival and RMST with influence functions; Aalen-Johansen transition probabilities and multi-state simulation | Therneau and Grambsch (2000); Ripatti and Palmgren (2000); Fine and Gray (1999); Geskus (2011); Andersen, Borgan, Gill and Keiding (1993); Fiocco, Putter and van Houwelingen (2008) | `test-cox*.R`, `test-finegray*.R`, `test-multistate.R` |
| `iccox.cpp`, `icfg.cpp` | Proportional hazards and subdistribution hazards for interval-censored data, with the nonparametric baseline | Groeneboom and Wellner (1992); Jongbloed (1998); Mao, Lin and Zeng (2017) | `test-iccox*.R` |
| `cure.cpp`, `psurv.cpp`, `frailty_em.cpp`, `joint.cpp` | Cure models; generalized gamma, generalized F and Gompertz likelihoods; posterior integrals of gamma-frailty models (joint frailty for recurrent and terminal events); joint longitudinal-survival likelihoods by adaptive Gauss-Hermite rules | Farewell (1982); Yakovlev and Tsodikov (1996); Prentice (1974, 1975); Rondeau et al. (2007); Rizopoulos (2012) | `test-cure.R`, `test-psurv*.R`, `test-frailty*.R`, `test-joint*.R` |
| `gee.cpp`, `ordgee.cpp` | GEE with working correlations; ordinal GEE | Liang and Zeger (1986); Lipsitz, Kim and Zhao (1994) | `test-gee.R` |
| `mnl.cpp` | Multinomial and adjacent-category logits, with random effects by the Laplace approximation | Agresti (2013); Hartzel, Agresti and Caffo (2001) | `test-multinomial*.R` |
| `nlmm.cpp` | The penalized nonlinear least-squares step of nonlinear mixed models | Lindstrom and Bates (1990) | `test-nlmm*.R` |
| `lqmm.cpp`, `rq.cpp`, `robust.cpp`, `rlmm.cpp` | Quantile mixed models (asymmetric Laplace); quantile regression by Frisch-Newton; M, MM and robust GLM estimation; robust mixed models (DAS-tau) | Geraci and Bottai (2014); Koenker and Portnoy (1997); Yohai (1987); Salibian-Barrera and Yohai (2006); Cantoni and Ronchetti (2001); Koller (2016) | `test-quantile*.R`, `test-robust*.R` |
| `pen*.cpp`, `pen_*.h`, `penmm.cpp`, `penglmm.cpp` | Pathwise coordinate descent for the elastic net, MCP, SCAD and group penalties; repeated cross-validation; penalized mixed models (whitening, proximal Newton). Lava (`R/lava.R`) and closed-form ridge cross-validation (`R/pen_tune.R`) run in R on this engine and on eigendecompositions of the design | Friedman, Hastie and Tibshirani (2010); Breheny and Huang (2011, 2015); Yuan and Lin (2006); Simon et al. (2013); O’Connell (cross-validated lasso); Chernozhukov, Hansen and Liao (2017) | `test-penalized*.R`, `test-lava.R` |
| `smooth.cpp` | Thin plate regression splines, Duchon splines and Gaussian-process smooths | Wood (2003); Miller and Wood (2014); Kammann and Wand (2003) | `test-gam*.R` |
| `mediate.cpp` | Mean potential outcomes of the mediation formula, integrated exactly | VanderWeele (2015); Imai, Keele and Tingley (2010) | `test-mediation.R` |
| `metastruct.cpp` | Multilevel and multivariate meta-analysis likelihoods and gradients | Viechtbauer (2010) | `test-meta.R` |
| `survey.cpp`, `svymixed.cpp` | Design-based variance of totals; survey-weighted mixed-model pseudo-likelihood | Särndal, Swensson and Wretman (1992); Pfeffermann et al. (1998); Rabe-Hesketh and Skrondal (2006) | `test-survey*.R` |
| `psis.cpp`, `nuts_r.cpp` | Pareto-smoothed importance sampling LOO; NUTS for log densities given in R | Vehtari, Gelman and Gabry (2017); Hoffman and Gelman (2014) | `test-bayes*.R` |
| `utils.cpp` | Vectorized kernels for predictions, simulation and residuals |  |  |

## Versioning

omnireg follows semantic versioning from its first CRAN release. From
then on, within a major version, a stable function keeps its arguments
and the meaning of its results; a change that would break code is made
only after a deprecation that warns for at least one minor release.
Experimental parts (the README’s Maturity table and the Lifecycle
section of their help pages) may change in a minor release, with a NEWS
entry. Numerical results of stable functions change only when a bug is
fixed or an optimum is found more accurately, and NEWS says so.

## How a fit runs

1.  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
    resolves the family and arguments and sends GEE, Cox and the other
    special types to their own fitting functions. Likelihood models go
    to `fit_model()`.
2.  `build_frame()` parses the formula, keeps the complete cases, builds
    the fixed-effects matrix (dropping aliased columns), the
    random-effects codes and designs, and the smooth bases (split into
    an unpenalized part added to the fixed effects and a penalized part
    fitted as a random effect).
3.  `fit_model()` forms the engine inputs, the covariance structures
    (`cov_struct()`) and the map from the optimization parameters to the
    relative covariance factors (`make_map()`), and creates the C++
    engine (`engine_new()`).
4.  `fit_lmm()` (gaussian) or `fit_glmm()` optimizes: Newton’s method
    with the average-information matrix and the exact gradient, with
    L-BFGS-B as the fallback; GLMMs run penalized iteratively reweighted
    least squares inside the Laplace or adaptive-quadrature likelihood.
    Two checks follow. Random slopes on uncentered or badly scaled
    covariates in unstructured terms are re-optimized with those
    covariates centered and scaled (an affine change the model is
    invariant to), and the better fit is kept (`slope_transforms()`,
    `recentered_fit()`). A fit with a standard deviation at zero among
    several covariance parameters is restarted from points away from
    that boundary (`singular_restarts()`). Both were added after
    `tools/validation/random_sweep.R` found fits that stopped short of
    lme4’s optimum.
5.  `assemble_fit()` collects the estimates, covariances and random
    effects. The fit keeps its model frame and the resolved arguments
    (`refit_args`), so that refits can skip steps 2 and 3.

Refits to a new response (`refit_fast()`) reuse the frame and the
design-only pieces of step 3, which the fit stores in `fit$cache$pre`.
`refit_data()` also rebuilds the fixed-effects matrix when only
variables of the fixed effects change (a re-randomized treatment, new
covariates), with a builder checked against
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) on the
fit’s own data. The bootstrap, the power functions and the simulation
tools use them.

## Adding a family

A family needs a code in `family_info()`, its log-likelihood and the
derivatives the engine uses (first and second derivatives in the linear
predictor, the derivatives in any extra parameters) in `src/lmm.cpp`,
starting values, and residuals and simulation methods. The tests compare
the log-likelihood and estimates with a reference package where one
exists, and the analytic gradients with finite differences in every
case.

## Tests

- Reference values from packages in `Suggests` are either computed in
  the test after `skip_if_not_installed()`, or computed once in a clean
  session and written into the test with the session’s package version
  in a comment.
- Tests that take more than a few seconds or start parallel workers use
  `skip_on_cran()`.
- A tolerance is the agreement the methods allow: machine precision for
  the same closed form, the reference’s convergence tolerance for an
  optimum, the Monte Carlo error for simulations. A looser tolerance
  needs a comment that says why.
- Stochastic tests set their seed, so that they pass or fail the same
  way on every run.

## Validation and benchmarks

`tools/validation` compares omnireg with reference packages on reference
data sets and simulated ones. When two packages disagree, `harness.R`
evaluates each package’s likelihood at both sets of estimates and checks
omnireg’s projected gradient and Hessian at its own. A difference whose
cause is established goes into `tools/validation/DISCREPANCIES.md`. The
scripts and the benchmarks in `tools/benchmarks` run every week in
`.github/workflows/validation.yaml`, which reports in the run’s job
summary.

The benchmarks hold the threads, data and requested output equal across
packages and print each fit’s log-likelihood beside its time
(`tools/benchmarks/README.md`).

## Before a pull request

- `R CMD check --as-cran` with no errors or warnings, and the full test
  suite with `NOT_CRAN=true`.
- Help pages regenerated with roxygen2 (`roxygen2::roxygenise()`), and
  every exported function in a section of `_pkgdown.yml`;
  `vignettes/reference-sections.yml` is a copy of it for the reference
  vignette.
  [`pkgdown::check_pkgdown()`](https://pkgdown.r-lib.org/reference/check_pkgdown.html)
  must pass.
- A NEWS entry that says what changed and, for a new method, what it was
  validated against and to what tolerance.
- For speed work, timings before and after on the same machine, and a
  test that the results are unchanged.
