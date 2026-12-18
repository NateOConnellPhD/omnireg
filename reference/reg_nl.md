# Nonlinear mixed-effects models

\`reg_nl(height ~ SSlogis(age, Asym, xmid, scal), data, fixed = Asym +
xmid + scal ~ 1, random = Asym ~ 1 \| Tree, start = c(Asym = 200, xmid =
700, scal = 350))\` fits the model of nlme::nlme by the same
Lindstrom-Bates algorithm (ML by default, as nlme; REML = TRUE for
REML). Without \`random\` it is nonlinear least squares (nls). The
model's right-hand side is any R expression in the data and the
parameters; selfStart models supply their own gradient, other
expressions are differentiated numerically.

## Usage

``` r
reg_nl(
  model,
  data,
  fixed,
  random = NULL,
  start,
  REML = FALSE,
  cov = c("us", "diag"),
  control = list()
)
```

## Arguments

- model:

  two-sided formula: response ~ nonlinear expression

- data:

  data frame

- fixed:

  formula \`p1 + p2 ~ 1\`, or a list of formulas \`p ~ covariates\`, one
  per parameter

- random:

  NULL, or \`p1 + p2 ~ 1 \| group\` (general covariance), or with \`cov
  = "diag"\` independent effects

- start:

  named starting values of the fixed effects (one per parameter, or per
  coefficient)

- REML:

  REML (TRUE) or ML (FALSE, default as nlme)

- cov:

  "us" (general, nlme's pdSymm) or "diag" (pdDiag) covariance of the
  random effects

- control:

  list: maxit (outer iterations, 50), tol (relative change, 1e-6)

## Value

an omnireg fit (the linear mixed model at convergence, with the
nonlinear model attached as \$nl)
