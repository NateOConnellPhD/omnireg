# Joint frailty model for recurrent events and a terminal event

Fits the joint frailty model of Rondeau, Mathoulin-Pelissier,
Jacqmin-Gadda, Brouste and Soubeyran (2007): given a subject's frailty
\\u \sim\\ Gamma(mean 1, variance \\\theta\\), recurrent events occur
with intensity \\u\\ r_0(t) \exp(x'\beta)\\ and the terminal event with
hazard \\u^\gamma \lambda_0(t) \exp(z'\alpha)\\, so \\\gamma\\ measures
how the frailty that drives recurrences also drives the terminal event
(\\\gamma = 0\\: the terminal event is unrelated to it). Both baselines
are nonparametric (step functions with jumps at the event times), as in
Liu, Wolfe and Huang (2004), and are profiled out: the estimates
maximize the marginal likelihood.

## Usage

``` r
reg_joint_frailty(
  formula,
  data,
  terminal = ~1,
  id,
  death,
  gamma = NULL,
  nAGQ = 50L,
  control = list()
)
```

## Arguments

- formula:

  `Surv(start, stop, event) ~ x` for the recurrent events

- data:

  data frame in counting-process form

- terminal:

  one-sided formula of the terminal-event covariates

- id:

  subject identifier (name of a column, or a vector)

- death:

  terminal-event indicator (name of a column, or a vector), 1 on the row
  where the terminal event occurs

- gamma:

  `NULL` to estimate \\\gamma\\, or a fixed value (1: the shared frailty
  model of Liu et al.)

- nAGQ:

  number of quadrature nodes

- control:

  list: `maxit`, `tol`

## Value

an object of class `"reg_jointfrailty"` with `coef`, `vcov`, `theta`,
`gamma`, the baseline cumulative hazards and the posterior frailty means

## Details

Data are in counting-process form, one row per at-risk interval of a
subject (`Surv(start, stop, event)`, or `Surv(stop, event)` with
consecutive intervals), with the recurrent-event covariates on each row
(they may change between rows); the terminal indicator `death` is 1 on
the subject's last row when the follow-up ended with the terminal event,
and the terminal-event covariates are taken from that row. Follow-up for
the terminal event starts at the subject's first start time (left
truncation).

The posterior integrals over the frailty use adaptive Gauss-Hermite
quadrature on the log scale (`nAGQ` nodes; the integrand is log-concave
there), and closed forms when a subject has no terminal hazard or a
fixed \\\gamma\\ is 0 or 1. Standard errors come from the profile
likelihood (central differences of the profile score; Murphy and van der
Vaart 2000).

## Lifecycle

Experimental: validated against limiting cases (no frailty effect on the
terminal event: the gamma-frailty Andersen-Gill and Cox models; the
shared gamma frailty), numerical profile derivatives and simulation
(coverage); the interface and some defaults may change.
