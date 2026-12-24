# Mediator models for reg()

The mediation specification for
`reg(outcome_formula, data, mediation = reg_medspec(...))`: the mediator
models in causal order, the treatment, and the options of
[`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md).

## Usage

``` r
reg_medspec(
  ...,
  treatment,
  family = gaussian(),
  args = list(),
  options = list()
)
```

## Arguments

- ...:

  mediator formulas, in causal order (a later mediator's formula may
  contain earlier mediators); they may have random-effects terms

- treatment:

  name of the treatment variable

- family:

  the mediators' families: one for all, or a list with one per mediator
  (default gaussian)

- args:

  named list of further arguments of each mediator fit (e.g.
  `list(REML = FALSE)`)

- options:

  further arguments of
  [`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)
  (`a`, `a_star`, `scale`, `ci`, `at`, ...), given by name

## Value

a specification of class `"reg_med"`

## Examples

``` r
set.seed(1); n <- 300
d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
d$m <- 0.5 * d$t + rnorm(n); d$y <- d$t + d$m + rnorm(n)
reg(y ~ t + m + x, d, mediation = reg_medspec(m ~ t + x, treatment = "t"))
#> Causal mediation: t -> m -> outcome; t = 1 vs 0
#> Gaussian mediator; outcome mean (identity link); differences; 95% CI (delta method); 300 rows
#> 
#>                                 Effect Estimate      SE  Lower  Upper      p
#>  Indirect effect (treated) [total NIE]   0.6483 0.13450 0.3846 0.9120 <1e-04
#>   Indirect effect (control) [pure NIE]   0.6483 0.13450 0.3846 0.9120 <1e-04
#>     Direct effect (control) [pure NDE]   0.9924 0.12650 0.7445 1.2400 <1e-04
#>    Direct effect (treated) [total NDE]   0.9924 0.12650 0.7445 1.2400 <1e-04
#>                           Total effect   1.6410 0.17780 1.2920 1.9890 <1e-04
#>                    Proportion mediated   0.3951 0.06006 0.2774 0.5129       
```
