# How the penalty level is chosen

`method = "oconnell"` carries out the procedure of O'Connell ("The
target and stability of cross-validated lasso"): the cross-validation
curves of many random K-fold partitions are averaged before minimizing,
the model is refitted at the selected penalty multiplied by \\a_K =
\\(K-1)/K\\^{1/2}\\, which corrects for training sets smaller than the
full sample, and the number of partitions is chosen by a sequential rule
that certifies, coefficient by coefficient, that an independent analysis
of the same data would report the same status (with probability of
disagreement at most `eta`). The penalty is searched on the grid refined
around the minimum of the averaged curve; status boundaries and the
exact right slopes of the curves there give each coefficient's flip
probability, an upper confidence bound for it and its certification; the
grid law gives the law of the reported model over reruns. It covers the
lasso and elastic net (alpha \> 0) with a smooth loss used for fitting
and validation: squared error, and the deviance of binomial, Poisson and
other GLM families (noncanonical links included), without coefficient
limits.

## Usage

``` r
reg_tune(
  method = c("auto", "oconnell", "cv", "none", "bic", "aic", "sure"),
  nfolds = NULL,
  nrep = NULL,
  certify = TRUE,
  eta = 0.1,
  gamma = 0.05,
  budget = 640,
  rule = c("min", "1se"),
  vars = NULL,
  candidates = NULL,
  at = NULL,
  foldid = NULL,
  groups = NULL,
  stratify = FALSE,
  nsim = 5000,
  nthreads = NULL,
  stop_after = 10
)
```

## Arguments

- method:

  "auto", "oconnell", "cv", "none", or "sure"
  ([`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md));
  for penalized mixed models also "bic" (what "auto" and "oconnell" mean
  there) and "aic"; mixed-model cross-validation leaves out whole blocks
  (default 5 folds)

- nfolds:

  number of folds K (default 2 for O'Connell's procedure, 10 for
  cross-validation)

- nrep:

  partitions: the pilot of the certification, or the number used
  (default 20 for O'Connell's procedure, 1 for cross-validation)

- certify:

  choose the number of partitions by the certification rule (O'Connell)

- eta:

  tolerated probability that two independent analyses disagree about a
  coefficient, and that a rerun reports a competing minimum (O'Connell)

- gamma:

  error probability of each certification, spent over the looks
  (O'Connell)

- budget:

  largest number of partitions; looks at `nrep`, `2 nrep`, `4 nrep`, ...
  (O'Connell)

- rule:

  "min" or "1se" (cross-validation)

- vars:

  coefficients (names or indices) whose certification stops the
  repetitions (O'Connell)

- candidates:

  penalties to treat as competing candidates (O'Connell)

- at:

  penalties at which to report the slope law (O'Connell)

- foldid:

  optional n x R matrix (or vector) of fold labels 1..K: fixed
  partitions

- groups:

  optional grouping of the observations: each group is kept in one fold

- stratify:

  `TRUE` to assign folds within outcome classes, or a vector of strata

- nsim:

  Monte Carlo draws for the grid law (O'Connell)

- nthreads:

  number of threads (default `getOption("omnireg.threads")`, else the
  physical cores)

- stop_after:

  cross-validation (`"cv"`, and lava's): the fold paths of a partition
  stop once the minimum of its curve lies this many grid points behind
  them, so the small-penalty end of the grid, where the fits are
  slowest, is fitted only when it can hold the minimum; if the averaged
  curve's minimum then falls within this many points of where the
  partitions stopped, the whole grid is fitted. `Inf` fits the whole
  grid. Not used by O'Connell's procedure, whose certification reads the
  whole grid.

## Value

a tuning specification (class `"reg_tune"`)

## Details

`method = "cv"`: ordinary (optionally repeated) K-fold cross-validation,
with the penalty that minimizes the averaged curve (`rule = "min"`) or
the largest within one standard error of the minimum (`rule = "1se"`).
The validation loss is the deviance (squared error for gaussian; the
multinomial deviance; the cross-validated partial likelihood of Verweij
and van Houwelingen (1993) for Cox models).

`method = "auto"` (default) uses `"oconnell"` where it applies and
`"cv"` otherwise (ridge, MCP, SCAD, group penalties, adaptive lasso,
multinomial, several responses and Cox models). `method = "none"`
returns the whole path; coefficients and predictions are then requested
at a penalty level.

`method = "sure"` (for
[`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)
only) minimizes Stein's unbiased estimate of the prediction risk,
\\RSS/n + 2\sigma^2 df/n\\, over the grid of both penalties, with the
degrees of freedom of Chernozhukov, Hansen and Liao (2017, Theorem 3.2).
\\\sigma\\ is `lava(sigma = )` if given, else the least-squares residual
SD when the design has full column rank and at least 10 residual degrees
of freedom, else the residual SD of the cross-validated lasso with its
number of nonzero coefficients as degrees of freedom (Reid, Tibshirani
and Friedman 2016). For lava, `"auto"` means `"cv"`; the 1-SE rule takes
the largest \\\lambda_1\\ within one standard error of the minimum at
the selected \\\lambda_2\\.

Partitions are drawn with R's random number generator (set a seed for
reproducibility) and fold paths run in `nthreads` threads; results do
not depend on the number of threads.

## References

O'Connell, N. The target and stability of cross-validated lasso. Bonett,
D. G. (2006). Approximate confidence interval for standard deviation of
nonnormal distributions. Computational Statistics and Data Analysis 50,
775-782. Verweij, P. J. M. and van Houwelingen, H. C. (1993).
Cross-validation in survival analysis. Statistics in Medicine 12,
2305-2314. Reid, S., Tibshirani, R. and Friedman, J. (2016). A study of
error variance estimation in lasso regression. Statistica Sinica 26,
35-67.
