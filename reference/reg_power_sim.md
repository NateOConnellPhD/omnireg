# Power by simulation over a grid of design parameters

For each combination of the parameters in `grid` (numbers of subjects or
clusters, cluster sizes, ICCs, effect sizes, dropout, ...), simulates
`nsim` data sets from `dgm`, fits `model` to each and tests; the power
of each test is the share of replicates with p \<= alpha, with a
Clopper-Pearson interval for its Monte Carlo error, at every alpha in
`alpha` (from the same replicates). A grid point with no effect gives
the type I error. With several tests, the power to reject all of them
(co-primary endpoints) and any of them is added.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws power
against any parameter (power by sample size, by ICC, by effect, by
alpha), and [`summary()`](https://rdrr.io/r/base/summary.html) adds bias
and coverage of tested coefficients when `truth` is given.

## Usage

``` r
reg_power_sim(
  dgm,
  model,
  test = NULL,
  grid = NULL,
  nsim = 500,
  alpha = 0.05,
  truth = NULL,
  seed = NULL,
  parallel = TRUE,
  packages = NULL,
  ...
)

# S3 method for class 'reg_power_sim'
plot(
  x,
  x_var = NULL,
  colour = NULL,
  facet = NULL,
  alpha = x$alpha[1],
  target = 0.8,
  test = NULL,
  ...
)
```

## Arguments

- dgm:

  function of the parameters returning a data set

- model:

  formula (fitted by reg() with `...`) or function of the data returning
  a fit

- test:

  terms (tested by Type III ANOVA), coefficients (Wald tests), or a
  function of a fit returning named p values; default the model's last
  term

- grid:

  data frame or named list of parameter values

- nsim:

  replicates per grid point

- alpha:

  significance level(s)

- truth:

  true values of tested coefficients (a named vector or a function of
  the parameters), for bias and coverage

- seed:

  random seed

- parallel:

  run in parallel under the current future plan

- packages:

  packages the generator needs in parallel workers

- ...:

  arguments to reg() when `model` is a formula

- x:

  a reg_power_sim object

- x_var, colour, facet:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the grid
  parameter (or "test", or "alpha" for power by alpha) along the x axis,
  by colour and by panel; by default the parameters that vary, in their
  order. `alpha` picks the level plotted and `test` the tests

- target:

  power drawn as a reference line

## Value

an object of class "reg_power_sim" (and "reg_simstudy"): `power` (grid
point, test, alpha, power, conf.low, conf.high, n_ok, failed), `results`
and the settings

## Details

`dgm(p)` returns a simulated data set for the parameters `p` (a list:
`p$n`, `p$icc`, ...);
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)
and
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md)
build one, or write your own. `model` is a formula fitted by
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
with the arguments in `...`, or a function of the data (and `p`)
returning a fit. When replicates share their design (only the response
is drawn anew), refits reuse the first replicate's model frame and
design.

## Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

## Examples

``` r
dgm <- function(p) {
  d <- reg_design(clusters = p$k, cluster_size = p$m, arms = 2, allocation = "cluster")
  reg_simdata(d, y ~ arm + (1 | cluster), coef = c(0, p$delta), icc = p$icc)
}
pw <- reg_power_sim(dgm, y ~ arm + (1 | cluster), test = "armtreatment",
                    grid = list(k = c(10, 20, 30), m = 10, icc = c(0.02, 0.1), delta = 0.4),
                    nsim = 100, seed = 1)
pw
#> Simulation power: 6 grid points x 100 replicates (1.2 s); 95% Clopper-Pearson intervals
#>   k  m  icc delta power conf.low conf.high n_ok failed
#>  10 10 0.02   0.4  0.47    0.369     0.572  100      0
#>  20 10 0.02   0.4  0.68    0.579     0.770  100      0
#>  30 10 0.02   0.4  0.85    0.765     0.914  100      0
#>  10 10 0.10   0.4  0.25    0.169     0.347  100      0
#>  20 10 0.10   0.4  0.48    0.379     0.582  100      0
#>  30 10 0.10   0.4  0.64    0.538     0.734  100      0
plot(pw)                      # power by number of clusters, one curve per ICC
```
