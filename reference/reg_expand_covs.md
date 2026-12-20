# Transition-specific covariates

For each covariate, one column per transition equal to the covariate on
that transition's rows and 0 elsewhere (factors: one column per contrast
of their treatment coding), named `cov.k` (as mstate's `expand.covs()`),
so that
`reg(Surv(Tstart, Tstop, status) ~ age.1 + age.2 + strata(trans), msdata)`
has a separate effect per transition. Factor columns are named from the
variable and level (`longnames = TRUE`, made syntactic: level "20-40" of
`age` gives `age20.40.k`) or the contrast's number (`age1.k`).

## Usage

``` r
reg_expand_covs(msdata, covs, longnames = TRUE)
```

## Arguments

- msdata:

  a `reg_msdata` data frame

- covs:

  covariate names

- longnames:

  name factor columns by their levels (TRUE) or by number

## Value

the data with the new columns; attribute `expanded` lists them by
covariate
