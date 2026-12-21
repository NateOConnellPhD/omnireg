# Survey design specification

Passed to `reg(..., design = svy_design(...))`. Sampling units by stage
(`ids = ~ psu` or `~ psu + ssu`, `~ 1` for none), strata (`~ stratum`,
one per stage at most), sampling weights, and finite population
corrections (population sizes or sampling fractions, one per stage).
`nest = TRUE` relabels PSUs within strata. `lonely_psu` sets what a
stratum with one PSU contributes (as options(survey.lonely.psu)).

## Usage

``` r
svy_design(
  ids = ~1,
  strata = NULL,
  weights = NULL,
  fpc = NULL,
  nest = FALSE,
  lonely_psu = c("fail", "adjust", "average", "remove", "certainty"),
  subset = NULL,
  scale = c("size", "effective", "none")
)
```

## Arguments

- ids, strata, weights, fpc:

  one-sided formulas (or NULL)

- nest:

  relabel PSU ids within strata

- lonely_psu:

  "fail", "adjust", "average", "remove" or "certainty"

- subset:

  optional logical expression (evaluated in the data): a domain; the
  variance keeps every PSU

- scale:

  models with random effects: how the unit weights are scaled within
  each cluster before they enter the cluster's likelihood: "size" (to
  sum to the cluster's sample size, the default), "effective" (to its
  effective sample size, (sum w)^2 / sum w^2) or "none"

## Details

With random effects in the formula (two-level designs: every term on one
grouping factor), `weights` takes two variables,
`~ cluster_weight + unit_weight`: the clusters' sampling weights and the
units' weights given their cluster. The model is fitted by multilevel
pseudo-likelihood (Pfeffermann et al. 1998; Rabe-Hesketh and Skrondal
2006) for gaussian, binomial and Poisson families (closed form for
gaussian, Laplace or `nAGQ` adaptive quadrature otherwise), with
design-based standard errors; the PSUs default to the clusters.
