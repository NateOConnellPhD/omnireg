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
