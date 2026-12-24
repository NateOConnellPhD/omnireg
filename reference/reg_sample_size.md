# Sample size (or detectable effect) for a target power, by adaptive simulation

Finds the value of the parameter `solve_for` (the number of subjects or
clusters, the cluster size, the number of visits, or the effect size) at
which the power of `test` reaches `target`, by simulation: power is
first simulated at a few values spread over `range`, a probit curve of
power against the parameter (on the square-root scale for counts, linear
for effects) is fitted to the rejections, and further simulations go
where the curve crosses the target, until the solution is known to
within `precision` (relative half-width of its 95% interval) or the
budget `nsim` is spent. The answer (rounded up for counts) is then
checked by a final simulation at that value.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
simulated points, the fitted curve and the solution;
`plot(x, "sample_size")` the value needed for each target power.

## Usage

``` r
reg_sample_size(
  dgm,
  model,
  test = NULL,
  solve_for = "n",
  range,
  target = 0.8,
  alpha = 0.05,
  fixed = list(),
  nsim = 3000,
  precision = 0.05,
  integer = NULL,
  combine = c("all", "any"),
  seed = NULL,
  parallel = TRUE,
  packages = NULL,
  ...
)

# S3 method for class 'reg_sample_size'
plot(x, type = c("power", "sample_size"), ...)
```

## Arguments

- dgm, model, test, packages, ...:

  as reg_power_sim()

- solve_for:

  the parameter of `dgm` to solve for

- range:

  search interval of `solve_for`

- target:

  target power

- alpha:

  significance level

- fixed:

  named list of the other parameters of `dgm`

- nsim:

  total simulation budget

- precision:

  stop when the 95% interval of the solution is within this relative
  half-width

- integer:

  round the solution up to a whole number (counts)

- combine:

  with several tests: power to reject "all" of them (co-primary
  endpoints) or "any"

- seed:

  random seed

- parallel:

  run in parallel under the current future plan

- x:

  a reg_sample_size object

- type:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html): "power"
  (simulated power against the parameter, the fitted curve and the
  solution) or "sample_size" (the value needed for each target power,
  from the fitted curve)

## Value

an object of class "reg_sample_size": the solution, its interval, the
simulated points, the fitted curve and the check

## Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

## Examples

``` r
dgm <- function(p) { d <- reg_design(n = p$n, arms = 2); reg_simdata(d, y ~ arm, coef = c(0, 0.5)) }
ss <- reg_sample_size(dgm, y ~ arm, test = "armtreatment", solve_for = "n", range = c(20, 300),
                      nsim = 1500, seed = 1)
ss                            # about 128 (two-sample t test, d = 0.5, power 0.80)
#> Simulation sample size: n for power 0.8 at alpha = 0.05 (1500 simulations)
#>   n = 130 (fitted curve crosses the target at 130; 95% interval 123.2 to 137.7)
#>   check at n = 130: power 0.807 (95% CI 0.757 to 0.850, 300 replicates)
#> Simulated points:
#>    n nsim power conf.low conf.high
#>   21   75 0.147    0.076     0.247
#>   50   75 0.360    0.252     0.479
#>   93   75 0.573    0.454     0.687
#>  125  100 0.790    0.697     0.865
#>  127   50 0.880    0.757     0.955
#>  130  300 0.807    0.757     0.850
#>  132  150 0.807    0.734     0.867
#>  133  100 0.770    0.675     0.848
#>  137   50 0.840    0.709     0.928
#>  138  100 0.870    0.788     0.929
#>  140  100 0.760    0.664     0.840
#>  143  100 0.870    0.788     0.929
#>  149   75 0.840    0.737     0.914
#>  218   75 0.973    0.907     0.997
#>  301   75 1.000    0.952     1.000
plot(ss)
```
