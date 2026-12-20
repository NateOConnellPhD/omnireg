# Cox proportional hazards models

`reg(Surv(time, status) ~ x + strata(s) + (1 | g), data)` fits a Cox
model; a
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
response with no family gives `cox()`. The baseline hazard is left
unspecified and the coefficients maximize the partial likelihood.
Random-effects terms (frailties, random slopes, any covariance
structure) are integrated out by the Laplace approximation of the
partial likelihood, as coxme.

## Usage

``` r
cox(
  ties = c("efron", "breslow", "exact"),
  tt = NULL,
  frailty = c("lognormal", "gamma"),
  theta = NULL
)
```

## Arguments

- ties:

  "efron" (default, as coxph), "breslow" or "exact"

- tt:

  function (or list of functions) for `tt()` terms

- frailty:

  distribution of a random intercept's frailty: "lognormal" (default) or
  "gamma"

- theta:

  for `frailty = "gamma"`, a fixed frailty variance (default `NULL`:
  estimated)

## Value

a family object for
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

## Details

Formula specials: `strata(...)` gives each stratum its own baseline
hazard; `cluster(id)` gives cluster-robust (sandwich) standard errors.
`Surv(start, stop, event)` counting-process data give time-varying
covariates and delayed entry.

Tied event times: "efron" (default, as coxph) and "breslow" approximate
the partial likelihood; "exact" is the exact partial likelihood of the
discrete-time model (Kalbfleisch and Prentice 1973; coxph's "exact"): at
each time the tied events against the risk set form one matched set,
computed by the recursion for elementary symmetric polynomials. With
"exact", martingale and deviance residuals and survival curves use the
Breslow form at the exact estimate (as survival does); case weights,
`cluster()` and random effects are not available.

Time-transformed covariates (coxph's `tt()`): a term `tt(x)` enters as
`tt(x, t, ...)` evaluated at each event time t for every subject at risk
then, with `tt` given here (one function, or a list with one per `tt()`
term, called as `f(x, t, riskset, weights)` with vectors over the
expanded rows). The data are split at the event times of each stratum
(one row per subject per event time it is at risk for), as coxph does.

Nested gamma frailties: `frailty = "gamma"` with nested random
intercepts `(1 | a/b)` fits the model of Rondeau, Filleul and Joly
(2006), hazard Z_a W_ab lambda0(t) exp(x'beta) with independent gamma
frailties of mean 1 and variances alpha (clusters) and eta (subgroups),
a nonparametric baseline, the marginal likelihood maximized with the
baseline profiled out and profile-likelihood standard errors (class
`"reg_nestedfrailty"`).

Shared gamma frailty (`frailty = "gamma"`, coxph's
`frailty(g, distribution = "gamma")`): with one random intercept
`(1 | g)`, the frailties exp(omega_g) are gamma with mean 1 and variance
theta. For fixed theta the penalized partial likelihood PL(beta,
omega) - (1 / theta) sum(exp(omega_g) - omega_g) is maximized by Newton
steps that need one pass over the data each: the exact gradient, the
exact information of beta and of beta with omega (from the score and
Schoenfeld residuals), and the omega block as its diagonal less one
rank-one term per stratum (exact along the common shift of omega, which
the partial likelihood cannot see), solved by the Schur complement and
the Woodbury identity in O(n p + p^2 q); a line search keeps each step
an ascent, so the limit is the exact maximum. That maximum is the EM
fixed point of the marginal likelihood (Klein 1992; Therneau, Grambsch
and Pankratz 2003), and theta maximizes the integrated likelihood on the
partial-likelihood scale (coxph's "I-likelihood"): PL(beta, omega) plus,
over groups g, lgamma(1/theta + D_g) - lgamma(1/theta) + D_g log theta -
(1/theta + D_g) log(1 + theta A_g) - D_g omega_g + exp(omega_g) A_g,
with D_g the group's events and A_g its cumulative hazard. By the
envelope theorem its derivative in theta is the partial derivative with
A held fixed, so theta is the root of that score (bracketed, then
Brent's root finder, each inner fit warm-started); theta = 0 (no
frailty) when that is larger. Coefficient SEs are from the inverse of
the exact penalized information (coxph's `se(coef)` uses a diagonal
approximation of the frailty block when there are more than 5 groups, so
it differs slightly). With `theta` given, it is held fixed. The default
lognormal frailty is the Gaussian random intercept of the
Laplace-approximated integrated partial likelihood (coxme).
