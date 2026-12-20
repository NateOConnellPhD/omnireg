# Fine-Gray competing-risks regression

`reg(Surv(time, cause) ~ x, data, family = fine_gray("relapse"))` fits
the proportional subdistribution hazards model of Fine and Gray (1999)
for one cause of failure, where `cause` is a factor whose first level
means censored. Subjects who fail from a competing cause stay in the
risk set with inverse-probability-of-censoring weights: the data are
expanded (Geskus 2011) and fitted as a weighted Cox model, so strata and
random effects work as in
[`cox()`](https://nateoconnellphd.github.io/omnireg/reference/cox.md).
Standard errors are robust by subject (models without random effects).

## Usage

``` r
fine_gray(
  cause,
  ties = c("efron", "breslow"),
  event = NULL,
  vcov = c("profile", "none")
)
```

## Arguments

- cause:

  the failure type of interest (a level of the status factor)

- ties:

  "efron" (default) or "breslow" (cmprsk::crr's estimating equations)

- event:

  interval-censored data: one-sided formula of the variable giving the
  cause of each observed event

- vcov:

  interval-censored data: "profile" (profile-likelihood standard errors)
  or "none"

## Details

Delayed entry: `Surv(entry, time, status)` (one row per subject). The
weights then also carry the truncation distribution (Geskus 2011): r(t)
/ r(T) with r(t) = Y(t) / S(t-), the number under observation over the
all-cause product-limit survival, which is n G(t-) without truncation;
the null model's cumulative incidence is then the Aalen-Johansen
estimate with delayed entry. The censoring and truncation distributions
use the case weights. The expanded data have one row per subject plus,
for each competing-cause subject, one row per run of event times with a
common weight (built in C++). Interval-censored competing risks:
`reg(Surv(left, right, type = "interval2") ~ x, data, family = fine_gray(cause, event = ~ type))`,
with `type` the cause of each observed event (ignored for right-censored
rows), fits proportional subdistribution hazards for every cause
jointly, F_k(t \| x) = 1 - exp(-Lambda_k(t) exp(x'beta_k)), by
nonparametric maximum likelihood (Mao, Lin and Zeng 2017): an event of
cause k in (left, right\] contributes F_k(right) - F_k(left), a subject
event-free at left 1 - sum_k F_k(left), an exact time (left = right) the
jump of F_k there. Each Lambda_k is a step function with masses at the
right ends of the cause's events; the masses and coefficients are found
jointly by projected Newton, with the Hessian's mass blocks assembled
from reverse cumulative sums over the time grid (C++). Standard errors
come from the profile likelihood (Zeng, Mao and Lin 2016). The result
(class `"reg_icfg"`) reports the coefficients of every cause;
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) give the cause of interest
(`cause = "all"` for all), `predict(fit, newdata, times)` the cumulative
incidence.
