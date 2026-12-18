# Effect sizes for model terms

From the Wald F tests of \`anova(fit, type)\`: partial eta squared F df1
/ (F df1 + df2); partial epsilon squared (F - 1) df1 / (F df1 + df2);
partial omega squared (F - 1) df1 / (F df1 + N - df1) for linear models
(the sums-of-squares definition) and (F - 1) df1 / (F df1 + df2 + 1)
otherwise, as effectsize's F_to_omega2 for mixed models; Cohen's f^2 =
eta^2 / (1 - eta^2). Confidence intervals by inverting the noncentral F
(one-sided, as the effectsize package, so the upper limit is 1).
Negative epsilon and omega estimates are truncated at 0.

## Usage

``` r
reg_eta2(fit, type = "III", level = 0.95, ...)
```

## Arguments

- fit:

  a fitted model

- type:

  ANOVA type ("III", "II" or "I")

- level:

  confidence level

- ...:

  passed to anova() (ddf, vcov, cluster)
