# Standardized mean differences for contrasts

Cohen's d for the contrasts of \`effects(fit, specs)\`: each contrast
and its CI divided by sigma. For mixed models sigma is by default the
total SD, the square root of the residual variance plus the
random-intercept variances (Westfall, Kenny and Judd 2014); \`sigma =
"residual"\` uses the residual SD only, or give a number. The SE treats
sigma as known, as emmeans::eff_size(edf = Inf).

## Usage

``` r
reg_cohens_d(fit, specs, sigma = c("total", "residual"), ...)
```

## Arguments

- fit:

  a fitted gaussian model

- specs:

  passed to effects()

- sigma:

  "total", "residual" or a positive number

- ...:

  passed to effects()
