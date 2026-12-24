# Simulate an outcome from a model

Adds a response drawn from the model `formula` to `data` (typically from
[`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md)),
the model written as it would be fitted: fixed effects, and random
effects in lme4's syntax (`(1 | cluster)`, `(1 + time | id)`,
`(1 | site/clinic)`). The linear predictor is X beta + Z b (+ offsets),
with b normal with the given SDs and correlations; the response is drawn
from the family.

## Usage

``` r
reg_simdata(
  data,
  formula,
  coef,
  sd = NULL,
  cor = NULL,
  icc = NULL,
  sigma = 1,
  family = "gaussian",
  link = NULL,
  trials = 1,
  theta = 1,
  thresholds = NULL,
  rate = 0.1,
  shape = 1,
  followup = Inf,
  censor_rate = 0
)
```

## Arguments

- data:

  data frame of the design (or a design from reg_design())

- formula:

  model of the outcome, left side the response name(s)

- coef:

  fixed effects, named by model-matrix columns

- sd:

  random-effect SDs, a named list by grouping factor

- cor:

  random-effect correlations, a named list by grouping factor

- icc:

  intraclass correlations of random intercepts (instead of their sd)

- sigma:

  residual SD (gaussian)

- family:

  "gaussian", "binomial", "poisson", "nbinom2", "ordinal" or "survival",
  or a family object

- link:

  link function (default the family's)

- trials:

  binomial trials (a number, a vector or a column name)

- theta:

  negative binomial shape

- thresholds:

  ordinal thresholds (increasing); the categories are 1, ..., K

- rate, shape:

  Weibull baseline hazard of survival outcomes

- followup:

  administrative censoring time

- censor_rate:

  rate of exponential random censoring

## Value

`data` with the response column(s) added

## Details

Families: `"gaussian"` (sd `sigma`); `"binomial"` (logit, probit or
cloglog; `trials`, a number, vector or column name, with the formula's
left side `cbind(successes, failures)` when it exceeds 1); `"poisson"`;
`"nbinom2"` (negative binomial, variance mu + mu^2 / theta); `"ordinal"`
(cumulative logit or probit: a latent response cut at `thresholds`, an
ordered factor); `"survival"` (left side `Surv(time, status)`: Weibull
event times with baseline hazard `rate * shape * t^(shape - 1)` and
hazard ratio exp(eta), i.e. a proportional-hazards model, the intercept
being the baseline; censored at `followup` and by exponential drop-out
at `censor_rate`). Family objects (`binomial("probit")`,
[`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
[`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md))
are accepted.

`coef` gives the fixed effects by the names of the model-matrix columns
(an unnamed vector in column order also works); every column must be
given, and an error lists the names expected. Random effects: `sd` is a
named list by grouping factor (`list(cluster = 0.5, id = c(1, 0.2))`,
one SD per column of the term) and `cor` the correlations (one value for
all pairs, or a matrix). Alternatively `icc` sets random-intercept SDs
from intraclass correlations on the latent scale, icc_g = tau_g^2 / (sum
of tau^2 + residual variance), the residual variance being sigma^2
(gaussian), pi^2 / 3 (logit), 1 (probit) or pi^2 / 6 (cloglog,
survival); one number for a single term, or a named list.

## Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

## Examples

``` r
set.seed(1)
d <- reg_design(clusters = 20, cluster_size = 15, arms = 2, allocation = "cluster")
d <- reg_simdata(d, y ~ arm + (1 | cluster), coef = c("(Intercept)" = 0, armtreatment = 0.4),
                 icc = 0.05)
fit <- reg(y ~ arm + (1 | cluster), d)
# a binary outcome with a random intercept and slope over time
dl <- reg_design(n = 200, times = 0:3, arms = 2)
dl <- reg_simdata(dl, yb ~ arm * time + (1 + time | id), family = "binomial",
                  coef = c(-1, 0, 0.2, 0.3), sd = list(id = c(1, 0.3)), cor = list(id = -0.2))
```
