# Cox proportional hazards models

\`reg(Surv(time, status) ~ x + strata(s) + (1 \| g), data)\` fits a Cox
model; a \`Surv()\` response with no family gives \`cox()\`. The
baseline hazard is left unspecified and the coefficients maximize the
partial likelihood. Random-effects terms (frailties, random slopes, any
covariance structure) are integrated out by the Laplace approximation of
the partial likelihood, as coxme.

## Usage

``` r
cox(ties = c("efron", "breslow"))
```

## Arguments

- ties:

  "efron" (default, as coxph) or "breslow"

## Value

a family object for \`reg()\`

## Details

Formula specials: \`strata(...)\` gives each stratum its own baseline
hazard; \`cluster(id)\` gives cluster-robust (sandwich) standard errors.
\`Surv(start, stop, event)\` counting-process data give time-varying
covariates and delayed entry.
