# Simulation-based (scaled quantile) residuals

Simulates `nsim` responses from the fitted model (new random effects by
default, as DHARMa) and returns each observation's quantile in its
simulated distribution: uniform on (0, 1) under a correctly specified
model, whatever the family. Discrete responses get the randomized
probability integral transform.
[`reg_simtests()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simtests.md)
tests uniformity, dispersion, zero-inflation and outliers;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
uniform QQ plot and the residuals against the predictions with quantile
regression lines.

## Usage

``` r
reg_simres(fit, nsim = 250, seed = NULL, re.form = NA, integer = NULL)
```

## Arguments

- fit:

  a fitted model

- nsim:

  number of simulations

- seed:

  random seed

- re.form:

  NA (new random effects, default) or NULL (the estimated ones)

- integer:

  treat the response as discrete; default from the simulations
