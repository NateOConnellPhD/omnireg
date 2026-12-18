# Proportional hazards model for interval-censored data

\`reg(Surv(left, right, type = "interval2") ~ x, data, family =
ic_cox())\` fits the semiparametric proportional hazards model for
interval-censored times (as icenReg's \`ic_sp(model = "ph")\`): the
baseline survival is the nonparametric maximum likelihood estimate on
the Turnbull intervals, estimated jointly with the coefficients.
Observation intervals are (left, right\]; left = 0 means left-censored,
right = Inf right-censored, left = right an exact time. Standard errors
from the observed information of the coefficients and the baseline jumps
(Zeng, Mao and Lin 2016), or \`vcov = "boot"\` (bootstrap, in parallel
under future.apply).

## Usage

``` r
ic_cox(vcov = c("information", "boot"), B = 200)
```

## Arguments

- vcov:

  "information" or "boot"

- B:

  bootstrap samples
