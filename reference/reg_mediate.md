# Causal mediation analysis

Natural direct and indirect effects of a treatment through one mediator,
from a fitted mediator model and a fitted outcome model (the outcome
model includes the mediator and the treatment, and may include their
interaction and interactions with covariates). Effects are differences
(or ratios) of mean potential outcomes averaged over the rows of the
data (or set at covariate values with \`at\`), by the mediation formula:
Gaussian mediators are integrated by Gauss-Hermite quadrature, binary
mediators exactly, Poisson and negative binomial mediators by summing
their probabilities, so no Monte Carlo error enters the estimates. With
linear mediator and outcome models the estimates are VanderWeele's
closed forms and, without interaction, the delta-method SE of the
indirect effect is Sobel's.

## Usage

``` r
reg_mediate(
  mediator,
  outcome,
  treatment,
  a = NULL,
  a_star = NULL,
  m_cde = NULL,
  at = NULL,
  scale = c("difference", "ratio", "odds ratio"),
  ci = c("delta", "sims", "boot"),
  sims = 1000,
  B = 1000,
  level = 0.95,
  weights = NULL,
  nodes = "auto",
  seed = NULL,
  population = TRUE
)
```

## Arguments

- mediator:

  fitted mediator model (\`reg()\`), response = the mediator

- outcome:

  fitted outcome model (\`reg()\`) containing the mediator and the
  treatment

- treatment:

  name of the treatment variable

- a, a_star:

  treatment and reference values (defaults: 1 and 0, or the second and
  first factor levels)

- m_cde:

  mediator values for controlled direct effects

- at:

  named list of covariate values to condition on (default: average over
  the data)

- scale:

  "difference", "ratio" (risk or rate ratio) or "odds ratio" (binary
  outcomes)

- ci:

  "delta", "sims" (quasi-Bayesian, as \`mediation::mediate()\`) or
  "boot" (nonparametric bootstrap refits)

- sims, B:

  number of parameter draws or bootstrap samples

- level:

  confidence level

- weights:

  optional weights for averaging over the rows (e.g. survey weights)

- nodes:

  Gauss-Hermite nodes for Gaussian mediators with a nonlinear outcome
  link; "auto" takes the fewest that agree with a rule of twice as many
  to 1e-10 on the rows where the mediator matters most

- seed:

  random seed for \`sims\` and \`boot\`

- population:

  include the sampling variability of the covariate distribution the
  effects average over (as the bootstrap does); FALSE gives intervals
  conditional on the observed covariates (as \`mediation::mediate()\`)

## Details

Effects returned (mediation package names in brackets): indirect effect
under treatment (total NIE, ACME treated), indirect effect under control
(pure NIE, ACME control), direct effect under control (pure NDE, ADE
control), direct effect under treatment (total NDE, ADE treated), total
effect, proportion mediated (total NIE / TE; on the ratio scale
VanderWeele's RR_NDE (RR_NIE - 1) / (RR_TE - 1)), and controlled direct
effects at \`m_cde\`.

Supported models: mediator lm, LMM (with an identity-link outcome),
binary glm (any link), Poisson or nbinom2; outcome lm, glm (identity,
logit, probit, cloglog, log or inverse link), or LMM. The identification
assumptions (no unmeasured treatment-outcome, mediator-outcome or
treatment-mediator confounding, and no mediator-outcome confounder
affected by treatment) are not testable; \`reg_evalue()\` and
sensitivity analysis address them.
