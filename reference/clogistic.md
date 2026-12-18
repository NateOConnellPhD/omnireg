# Conditional logistic regression

\`reg(case ~ x + strata(set), data, family = clogistic())\` fits the
conditional likelihood of matched sets (as survival's \`clogit()\`):
with \`method = "exact"\` (default) the exact conditional likelihood,
which handles sets with several cases; "efron" and "breslow" are the
Cox-model approximations (identical to the exact likelihood when every
set has one case). Coefficients are log odds ratios within sets.

## Usage

``` r
clogistic(method = c("exact", "efron", "breslow"))
```

## Arguments

- method:

  "exact", "efron" or "breslow"
