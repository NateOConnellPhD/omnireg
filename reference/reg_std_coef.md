# Standardized coefficients

\`method = "refit"\` standardizes the numeric predictors (and a gaussian
response) in the data and refits, so interactions and polynomials are
standardized consistently (effectsize's default); \`"basic"\` scales
each coefficient by the SD of its model-matrix column (and of the
response for gaussian models), and \`"posthoc"\` does the same for
numeric columns only (numeric interactions by the product of their
variables' SDs, which reproduces the refit coefficient), leaving factor
contrasts on the response-SD scale. Confidence intervals use the model's
df rule.

## Usage

``` r
reg_std_coef(fit, method = c("refit", "basic", "posthoc"), level = 0.95, ...)
```

## Arguments

- fit:

  a fitted model

- method:

  "refit", "basic" or "posthoc"

- level:

  confidence level

- ...:

  passed to summary() (ddf, vcov, cluster)
