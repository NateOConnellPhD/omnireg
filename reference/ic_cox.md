# Proportional hazards model for interval-censored data

`reg(Surv(left, right, type = "interval2") ~ x, data, family = ic_cox())`
fits the semiparametric proportional hazards model for any mix of exact,
left-, right- and interval-censored times. The baseline is the
nonparametric maximum likelihood estimate: a step cumulative hazard with
jumps on the Turnbull intervals of each stratum, estimated jointly with
the coefficients.
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md)
dispatches here for
`Surv(..., type = "interval" / "interval2" / "left")` responses.

## Usage

``` r
ic_cox(vcov = c("profile", "boot"), B = 200, entry = NULL, nAGQ = 9L)
```

## Arguments

- vcov:

  "profile" (default) or "boot"

- B:

  bootstrap samples

- entry:

  one-sided formula giving each subject's entry (left truncation) time

- nAGQ:

  quadrature nodes for the random intercept

## Details

- Observation intervals are (left, right\]; left = 0, -Inf or NA means
  left-censored, right = Inf or NA right-censored, left = right an exact
  time. `Surv(time, status)` and `Surv(start, stop, status)` data are
  accepted too (the start time is the entry time).

- Likelihood: an interval-censored time contributes S(left) - S(right),
  a right-censored time S(left), an exact time the hazard jump at the
  time times S(time) (the Breslow form, so with exact and right-censored
  data only the estimate is the Cox partial-likelihood estimate with
  Breslow ties), each conditional on survival to the entry time under
  left truncation (`entry = ~ e`, or counting-process data).

- `strata()` terms give each stratum its own baseline; case weights and
  offsets; a random intercept `(1 | g)` (normal on the log-hazard scale:
  log-normal frailty), integrated by adaptive Gauss-Hermite quadrature
  with `nAGQ` nodes at each cluster's posterior mode.

- Computation: a constrained Newton method on the masses and the
  coefficients (and log frailty SD) jointly; each step solves the Newton
  subproblem under the constraint that masses are nonnegative exactly,
  by an active-set method on sparse (graph-Laplacian) systems, starting
  from the smallest set of masses that meets every observation interval.
  Masses whose likelihood only rises are infinite (the survival function
  drops to zero there) and are handled in closed form.

- Standard errors from the profile likelihood (Zeng, Mao and Lin 2016):
  its second differences at the estimate, each profile maximized over
  the baseline (and the frailty SD); or `vcov = "boot"` (bootstrap over
  subjects, or over clusters with random effects; in parallel under
  future.apply).
