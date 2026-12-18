# Survival curves from a Cox model

Model-based survival curves with pointwise CIs (reg_survfit) for the
rows of \`newdata\`, or for each level of \`by\` with the other
covariates at typical values (means; reference levels); with \`by\` the
Kaplan-Meier curves of the groups are overlaid (dashed) to compare model
and data.

## Usage

``` r
reg_plot_survival(fit, newdata = NULL, by = NULL, km = TRUE, level = 0.95)
```

## Arguments

- fit:

  a Cox model

- newdata:

  rows to draw curves for

- by:

  a factor of the model whose levels define the curves

- km:

  overlay Kaplan-Meier curves by \`by\`

- level:

  confidence level
