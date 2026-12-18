# Partial-residual and added-variable plots

\`reg_plot_partial()\`: component + residual plots (as car::crPlots) for
numeric predictors: the working residual plus the centered contribution
of all terms that involve the variable (so spline and polynomial terms
are shown whole), against the variable, with the fitted component (line)
and a loess smooth of the partial residuals (dashed). For mixed models
the residuals are conditional on the random effects. \`reg_plot_av()\`:
added-variable plots (as car::avPlots) for each coefficient of models
without random effects: the response and the coefficient's column, each
residualized on the other columns (with the IRLS working weights for
generalized linear models); the fitted line has slope equal to the
coefficient.

## Usage

``` r
reg_plot_partial(fit, vars = NULL, span = 0.75)

reg_plot_av(fit, vars = NULL)
```

## Arguments

- fit:

  a fitted model

- vars:

  variables (partial) or coefficient names (added-variable); default all
  numeric ones

- span:

  loess span
