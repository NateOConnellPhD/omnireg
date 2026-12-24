# Pseudo-observation regression for survival, restricted mean survival, cumulative incidence and time lost

`reg(Surv(time, status) ~ x, data, family = pseudo_obs("survival", times = c(1, 2, 3)))`
replaces each subject's outcome by its jackknife pseudo-observation of
the Kaplan-Meier estimate (Andersen, Hansen and Klein 2004): n S(t) -
(n - 1) S\_(-i)(t), at each time, or of the restricted mean (the
integral of S from 0 to tau) with `pseudo_obs("rmst", tau =)`. With
competing risks, `Surv(time, cause)` (a factor whose first level is
censoring) and `pseudo_obs("cif", times, cause =)` use the
Aalen-Johansen cumulative incidence of the cause (Andersen, Klein and
Rosthoj 2003; Klein and Andersen 2005), and
`pseudo_obs("rmtl", tau =, cause =)` the restricted mean time lost to
the cause (the integral of its cumulative incidence to tau; Andersen
2013). The leave-one-out estimators are exact closed forms in O(n log
n). The pseudo-observations are fitted by a GEE with independence
working correlation over subjects (robust standard errors), with a
separate intercept per time when several times are given. Links:
"cloglog" (default for survival: proportional hazards at the times),
"logit", "log", "identity"; for the restricted mean "identity" (default)
or "log". The leave-one-out estimates for all subjects take O(n log n)
in all.

## Usage

``` r
pseudo_obs(
  type = c("survival", "rmst", "cif", "rmtl"),
  times = NULL,
  tau = NULL,
  link = NULL,
  cause = NULL
)
```

## Arguments

- type:

  "survival", "rmst", "cif" or "rmtl"

- times:

  time points (survival, cif)

- tau:

  restriction time (rmst, rmtl)

- link:

  link function of the mean model

- cause:

  the cause of interest (cif, rmtl): a level of the status factor
