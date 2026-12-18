# Delta-method inference for functions of the coefficients

\`reg_hypothesis(fit, "b_wt / b_hp")\` or with a function: estimate,
delta-method SE (numerical Jacobian), z (or t with the model's df rule)
test of equality to \`null\`, and CI, as car::deltaMethod /
marginaleffects::hypotheses. In a string, coefficients are referred to
by name (backticks for names that are not syntactic) or as b1, b2, ...
in order.

## Usage

``` r
reg_hypothesis(fit, expr, null = 0, vcov = NULL, cluster = NULL, level = 0.95)
```

## Arguments

- fit:

  a fitted model

- expr:

  a string expression or a function of the coefficient vector

- null:

  value under the null hypothesis

- vcov, cluster:

  covariance options as summary()

- level:

  confidence level
