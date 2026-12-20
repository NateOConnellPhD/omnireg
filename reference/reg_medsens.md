# Sensitivity analysis for causal mediation

How the average causal mediation effect changes when the mediator and
outcome errors are correlated, as an unmeasured confounder of the
mediator-outcome relation would make them (Imai, Keele and Yamamoto
2010, Theorem 2): for linear mediator and outcome models,
\$\$\bar\delta(\rho) = \beta_2
\frac{\sigma_1}{\sigma_2}\left\\\tilde\rho - \rho\sqrt{(1 -
\tilde\rho^2)/(1 - \rho^2)}\right\\,\$\$ with \\\beta_2\\ the treatment
coefficient of the mediator model, \\\sigma_2\\ its residual SD,
\\\sigma_1\\ the residual SD of the outcome model without the mediator,
and \\\tilde\rho\\ the correlation of the two residuals; both follow
from the fitted models (the residual of the outcome without the mediator
is \\\gamma \epsilon_2 + \epsilon_3\\, \\\gamma\\ the outcome's slope in
the mediator). With a treatment-mediator interaction, each arm uses its
own slope. Sequential ignorability is \\\rho = 0\\. Also returned: the
\\\rho\\ at which each effect is zero, and the corresponding products of
partial \\R^2\\ (\\R^2_M R^2_Y = \rho^2\\, residual variance explained
by the confounder) and of total \\R^2\\ (\\\rho^2 (1 - R^2_M)(1 -
R^2_Y)\\). Bands are delta-method intervals in \\\beta_2\\.

## Usage

``` r
reg_medsens(
  mediator,
  outcome,
  treatment,
  rho = seq(-0.9, 0.9, by = 0.01),
  level = 0.95
)
```

## Arguments

- mediator, outcome:

  fitted mediator and outcome models
  ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md))
  without random effects: linear (gaussian, identity link) or probit
  (binomial, probit link)

- treatment:

  name of the binary treatment variable

- rho:

  grid of error correlations

- level:

  confidence level of the bands

## Value

an object of class `"reg_medsens"` with the curves (`curve`), the
zero-crossings and the R^2 products

## Details

With a binary mediator or outcome fitted by probit regression (Imai,
Keele and Tingley 2010), the errors of the latent probit index and of
the other model are bivariate normal with correlation \\\rho\\. The
mediator model does not depend on \\\rho\\; the outcome's structural
coefficients do. A linear mediator with a probit outcome: given M, the
outcome error is \\\rho \epsilon_2/\sigma_2\\ plus independent noise, so
the fitted probit gives the structural index in closed form for each
\\\rho\\. A probit mediator: the outcome is refitted at each \\\rho\\ by
maximum likelihood given M (the conditional density of the outcome error
given the sign of the mediator's latent index; with a probit outcome the
bivariate normal probability of both signs), by Newton's method with the
exact Hessian. A probit mediator with a probit outcome (not in the
mediation package) is included. Effects are the mean potential outcomes
over the rows' covariates under the joint model, for both arms (control
and treated), with the direct effects (`$direct`); at \\\rho = 0\\ they
equal
[`reg_mediate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_mediate.md)'s.
Bands are delta-method intervals with the exact gradient and the
two-step (Murphy-Topel) covariance of the outcome's parameters. The
outcome may contain a treatment-mediator interaction; the \\R^2\\
products use McKelvey and Zavoina's \\R^2\\ for probit models.
