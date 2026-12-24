# Simulation study

Runs a simulation study: for each condition of `conditions` and each of
`nsim` replicates, `generate` draws a data set and `analyze` estimates;
[`summary()`](https://rdrr.io/r/base/summary.html) gives the performance
of every estimator (bias, empirical and model SEs, MSE, coverage,
rejection rate) with Monte Carlo SEs, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws any of
them against the conditions.

## Usage

``` r
reg_simstudy(
  generate,
  analyze,
  conditions = NULL,
  nsim = 1000,
  truth = NULL,
  level = 0.95,
  seed = NULL,
  parallel = TRUE,
  packages = NULL
)

# S3 method for class 'reg_simstudy'
summary(object, alpha = 0.05, ...)

# S3 method for class 'reg_simstudy'
plot(
  x,
  measure = "bias",
  x_var = NULL,
  colour = NULL,
  facet = NULL,
  alpha = 0.05,
  ...
)
```

## Arguments

- generate:

  function of the condition (a list) returning a data set

- analyze:

  function of the data set and the condition returning estimates (see
  Details)

- conditions:

  data frame of conditions, or a named list of values crossed into one
  (NULL: one condition)

- nsim:

  replicates per condition

- truth:

  true values: a named vector by term, or a function of the condition

- level:

  confidence level of the intervals extracted from fits

- seed:

  random seed

- parallel:

  run in parallel under the current future plan

- packages:

  packages the generator and analysis need in parallel workers

- object, x:

  a reg_simstudy object

- alpha:

  significance level of the rejection rates

- ...:

  unused

- measure:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): "bias",
  "rel_bias", "emp_se", "mod_se", "rel_se_error", "mse", "coverage",
  "be_coverage", "rejection" or "time"

- x_var, colour, facet:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  condition (or "method", "term") along the x axis, by colour and by
  panel; by default the conditions that vary, in their order

## Value

an object of class "reg_simstudy": `results` (one row per replicate,
method and term), `conditions`, and the settings

[`summary()`](https://rdrr.io/r/base/summary.html): one row per
condition, method and term, with `n_ok` (analyses that gave the
estimate), `failed`, `warned`, `mean`, `bias`, `rel_bias` (percent of
the true value), `emp_se` (SD of the estimates), `mod_se` (root mean of
the squared model SEs), `rel_se_error` (percent error of the model SE),
`mse`, `coverage`, `be_coverage` (bias-eliminated coverage, the
intervals' coverage of the mean estimate), `rejection` (share of p \<=
alpha) and `time` (seconds per replicate), each measure with its Monte
Carlo SE (`*_mcse`) as given by Morris et al. (2019)

## Details

`generate(p)` gets the condition as a list (`p$n`, `p$icc`, ...) and
returns a data set;
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
and
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
build one from a model. `analyze(data, p)` returns a fit from
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(its fixed effects are taken, with model SEs, intervals and p values), a
named list of fits or results (the names label the methods compared), a
data frame with columns `estimate` and optionally `term`, `std.error`,
`conf.low`, `conf.high`, `p.value`, `method`, or a named numeric vector
of estimates. Replicates whose analysis fails are kept as failures (with
the error message); those with warnings are flagged.

`truth` gives the true values by term: a named vector, or a function of
the condition returning one. Replicates run in chunks with their own
seeds (in parallel under the current future::plan() when future.apply is
installed), so the results depend on `seed` only.

## Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

## References

Morris TP, White IR, Crowther MJ (2019). Using simulation studies to
evaluate statistical methods. Statistics in Medicine 38, 2074-2102.

## Examples

``` r
gen <- function(p) {
  d <- reg_design(clusters = p$k, cluster_size = 10, arms = 2, allocation = "cluster")
  reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, 0.3), icc = p$icc)
}
ana <- function(d, p) list(mixed = reg(y ~ arm + (1 | cluster), d), naive = reg(y ~ arm, d))
s <- reg_simstudy(gen, ana, conditions = list(k = c(10, 30), icc = c(0.02, 0.1)), nsim = 50,
                  truth = c(armtreatment = 0.3), seed = 1)
summary(s)
#> Simulation performance: 50 replicates per condition; rejection at alpha = 0.05; 95% intervals; MCSE = Monte Carlo SE
#>   k  icc method         term truth n_ok    bias bias_mcse emp_se mod_se
#>  10 0.02  mixed  (Intercept)    NA   50      NA    0.0198  0.140 0.1630
#>  10 0.02  mixed armtreatment   0.3   50  0.0340    0.0333  0.235 0.2310
#>  10 0.02  naive  (Intercept)    NA   50      NA    0.0198  0.140 0.1430
#>  10 0.02  naive armtreatment   0.3   50  0.0340    0.0333  0.235 0.2020
#>  30 0.02  mixed  (Intercept)    NA   50      NA    0.0133  0.094 0.0912
#>  30 0.02  mixed armtreatment   0.3   50 -0.0241    0.0195  0.138 0.1290
#>  30 0.02  naive  (Intercept)    NA   50      NA    0.0133  0.094 0.0824
#>  30 0.02  naive armtreatment   0.3   50 -0.0241    0.0195  0.138 0.1160
#>  10 0.10  mixed  (Intercept)    NA   50      NA    0.0267  0.189 0.2140
#>  10 0.10  mixed armtreatment   0.3   50 -0.0414    0.0471  0.333 0.3020
#>  10 0.10  naive  (Intercept)    NA   50      NA    0.0267  0.189 0.1490
#>  10 0.10  naive armtreatment   0.3   50 -0.0414    0.0471  0.333 0.2110
#>  30 0.10  mixed  (Intercept)    NA   50      NA    0.0157  0.111 0.1210
#>  30 0.10  mixed armtreatment   0.3   50  0.0484    0.0194  0.137 0.1710
#>  30 0.10  naive  (Intercept)    NA   50      NA    0.0157  0.111 0.0865
#>  30 0.10  naive armtreatment   0.3   50  0.0484    0.0194  0.137 0.1220
#>  rel_se_error coverage coverage_mcse rejection rejection_mcse
#>         16.30       NA            NA      0.02         0.0198
#>         -1.91     0.92        0.0384      0.28         0.0635
#>          1.61       NA            NA      0.04         0.0277
#>        -14.30     0.88        0.0460      0.36         0.0679
#>         -2.99       NA            NA      0.08         0.0384
#>         -6.70     0.90        0.0424      0.52         0.0707
#>        -12.30       NA            NA      0.10         0.0424
#>        -15.70     0.90        0.0424      0.66         0.0670
#>         13.20       NA            NA      0.04         0.0277
#>         -9.23     0.94        0.0336      0.12         0.0460
#>        -21.20       NA            NA      0.12         0.0460
#>        -36.80     0.76        0.0604      0.34         0.0670
#>          8.89       NA            NA      0.08         0.0384
#>         24.80     1.00        0.0000      0.50         0.0707
#>        -22.20       NA            NA      0.18         0.0543
#>        -10.80     0.88        0.0460      0.82         0.0543
plot(s, "coverage", x_var = "k", colour = "method", facet = "icc")
```
