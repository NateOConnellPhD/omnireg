# Analysis of variance / deviance

With one model: Type III tests of each fixed-effect term
(coding-invariant), with the chosen denominator df. With several models:
likelihood-ratio tests (REML fits of linear mixed models with different
fixed effects are refitted by ML).

## Usage

``` r
# S3 method for class 'regfit'
anova(
  object,
  ...,
  type = c("III", "II", "I"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL
)
```

## Arguments

- object:

  a model fitted by reg()

- ...:

  further regfit objects for likelihood-ratio tests

- type:

  "III" (default; tests that do not depend on the contrast coding), "II"
  (hierarchical, SAS / lmerTest containment) or "I" (sequential); also
  3, 2, 1

- ddf, vcov, cluster:

  as in summary.regfit
