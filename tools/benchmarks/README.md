# Benchmarks

Two scripts, run from the package root. Both refuse to run unless BLAS and OpenMP are limited to one thread, so that
no package gains from threads another does not use:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript tools/benchmarks/bench_fits.R [scale] [reps]
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript tools/benchmarks/bench_simulation.R [nsim]
```

`OMNIREG_LIB=<library>` puts a library with a development build of omnireg first on the library path.

## What is held equal

| | omnireg | lme4 / lmerTest | glmmTMB |
|---|---|---|---|
| threads | `options(omnireg.threads = 1)` | single-threaded | `glmmTMBControl(parallel = 1)` |
| BLAS / OpenMP | one thread (environment) | same | same |
| data | one data set per scenario or replicate, shared by all packages | same | same |
| estimation | REML for linear models, Laplace for GLMMs | same | same (`REML = TRUE` for linear models) |
| output timed | fit and fixed-effects table with p values (Satterthwaite df for linear mixed models) | `lmerTest::lmer()` and `coef(summary())` (Satterthwaite); `glmer()` and `coef(summary())` | fit and `summary()` |
| convergence | package defaults | package defaults | package defaults |

The packages keep their own default stopping rules. Each timing is printed with the log-likelihood the fit reached
minus the best of the three (`logLik_vs_best`), so a package that stopped early shows a negative value next to its
time. `bench_fits.R` reports the median of `reps` runs after a warm-up run; `bench_simulation.R` reports the mean
time per fit over its replicates.

## bench_fits.R

Single fits of growing size: random intercepts, correlated random slopes, crossed intercepts (linear, REML), and
binomial and Poisson GLMMs (Laplace). `scale = 1` uses 10,000 rows; `scale = 100` gives the million-row runs of the
package README.

## bench_simulation.R

Many small models, as in a power analysis: cluster-randomized trials with 10 or 30 clusters, ICC 0.05 or 0.2 and a
treatment effect of 0 or 0.3 (linear), and binomial trials with an odds ratio of 1 or 1.5. Each replicate's data set
is fitted by all three packages. For each package and condition the script reports milliseconds per fit, the share
of fits that failed, warned (convergence) or ended with a zero cluster variance, and the bias, empirical SE, coverage
of the 95% interval and rejection rate of the treatment effect, each with its Monte Carlo SE. Where the effect is 0
the rejection rate is the type I error.

Data come from `reg_design()` and `reg_simdata()` with a fixed seed per condition.
