# One-page model check

Gathers the diagnostics that fit the model into one page of panels:
residuals against fitted values, normal QQ and scale-location plots
(linear models), simulated quantile residuals (QQ and against the
predictions) for every likelihood model, Cook's distances (per
observation, or per cluster with \`influence = TRUE\` for mixed models),
collinearity (GVIF) and, for Bayesian fits, the posterior predictive
check. The tests on the simulated residuals are returned as the "tests"
attribute.

## Usage

``` r
reg_check(fit, nsim = 250, influence = FALSE, seed = 1)
```

## Arguments

- fit:

  a fitted model

- nsim:

  simulations for the quantile residuals

- influence:

  compute leave-one-cluster-out influence for mixed models (refits)

- seed:

  random seed
