# Penalties for penalized regression

Penalty specifications for the \`penalty\` argument of \[reg()\] (and
for \[reg_penalized()\]). The fit minimizes the (weighted) average
negative log-likelihood of the model plus the penalty, along a path of
penalty levels \\\lambda\\, by coordinate descent on standardized
predictors (Friedman, Hastie and Tibshirani 2010), with strong-rule
screening (Tibshirani et al. 2012). The penalty level is chosen as set
by \`tune\` in \[reg()\] (see \[reg_tune()\]).

## Usage

``` r
lasso(...)

elastic_net(alpha = 0.5, ...)

ridge(...)

mcp(gamma = 3, alpha = 1, ...)

scad(gamma = 3.7, alpha = 1, ...)

group_lasso(
  groups = NULL,
  penalty = c("lasso", "mcp", "scad"),
  gamma = NULL,
  alpha = 1,
  multiplier = NULL,
  ...
)

sparse_group_lasso(groups = NULL, mix = 0.5, multiplier = NULL, ...)

adaptive_lasso(
  weights = NULL,
  init = c("ridge", "unpenalized"),
  power = 1,
  alpha = 1,
  ...
)
```

## Arguments

- ...:

  shared penalty arguments listed above

- alpha:

  elastic-net mixing parameter (1 lasso, 0 ridge)

- gamma:

  concavity parameter of MCP (default 3) or SCAD (default 3.7)

- groups:

  group of each column of the design matrix (excluding the intercept): a
  vector, or \`NULL\` for one group per formula term

- penalty:

  for \`group_lasso()\`: \`"lasso"\`, \`"mcp"\` or \`"scad"\` of the
  group norm

- multiplier:

  optional penalty multiplier of each group (default square root of its
  size)

- mix:

  share of the lasso part in the sparse group lasso

- weights:

  adaptive lasso: the penalty factors' base estimates (one per column)

- init:

  adaptive lasso: initial estimate when \`weights\` is not given

- power:

  adaptive lasso: exponent of the weights

## Value

a penalty specification (class \`"reg_penalty"\`)

## Details

\* \`lasso()\`: \\\lambda \sum_j f_j \|\beta_j\|\\. \*
\`elastic_net(alpha)\`: \\\lambda \sum_j f_j \\\alpha\|\beta_j\| +
(1-\alpha)\beta_j^2/2\\\\. \* \`ridge()\`: the elastic net with \`alpha
= 0\`. \* \`mcp(gamma)\`, \`scad(gamma)\`: the minimax concave (Zhang
2010) and smoothly clipped absolute deviation (Fan and Li 2001)
penalties (Breheny and Huang 2011), with an optional ridge part (\`alpha
\< 1\`). The objective is that of ncvreg: for squared error the response
is not standardized. \* \`group_lasso(groups)\`: \\\lambda \sum_g m_g
\\\theta_g\\\\, with \\\theta_g\\ the coefficients of the group's
columns orthonormalized with respect to the observation weights (Yuan
and Lin 2006; Breheny and Huang 2015), so a group enters or leaves as a
whole; \`penalty\` \`"mcp"\` or \`"scad"\` gives the group MCP or SCAD
of the group norm. By default each term of the formula (a factor's dummy
columns, a spline basis) is one group and \\m_g\\ is the square root of
the group's size. \* \`sparse_group_lasso(groups, mix)\`:
\\\lambda\\\tau\sum_j f_j\|\beta_j\| + (1-\tau)\sum_g m_g
\\\beta_g\\\\\\ with \\\tau\\ = \`mix\` (Simon, Friedman, Hastie and
Tibshirani 2013): sparse groups that are themselves sparse. \*
\`adaptive_lasso()\`: the lasso with penalty factors
\\1/\|\tilde\beta_j\|^{power}\\ from an initial estimate (Zou 2006): a
ridge fit tuned by cross-validation (\`init = "ridge"\`), or the
unpenalized fit (\`init = "unpenalized"\`), or \`weights\` given
directly.

Arguments shared by all penalties (passed through \`...\`):
\`penalty.factor\` (relative penalty of each column, rescaled to sum to
the number of columns as in glmnet; 0 leaves a column unpenalized,
\`Inf\` excludes it), \`exclude\`, \`lower.limits\`, \`upper.limits\`,
\`standardize\` (default \`TRUE\`; coefficients are reported on the
original scale), \`thresh\` (convergence threshold, default \`1e-7\`),
\`maxit\`, \`dfmax\`, \`pmax\`, \`nlambda\` (default 100),
\`lambda.min.ratio\`, \`lambda\` (a penalty level, which fixes the fit,
or a grid), \`type.gaussian\` (\`"covariance"\` or \`"naive"\` updates
for squared error) and \`relax\` (report the relaxed fit: the
unpenalized refit on the selected support).

## References

Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. Journal of
Statistical Software 33(1). Tibshirani, R. et al. (2012). Strong rules
for discarding predictors in lasso-type problems. JRSS B 74, 245-266.
Breheny, P. and Huang, J. (2011). Coordinate descent algorithms for
nonconvex penalized regression. Annals of Applied Statistics 5, 232-253.
Breheny, P. and Huang, J. (2015). Group descent algorithms for nonconvex
penalized linear and logistic regression models with grouped predictors.
Statistics and Computing 25, 173-187. Simon, N., Friedman, J., Hastie,
T. and Tibshirani, R. (2013). A sparse-group lasso. JCGS 22, 231-245.
Zou, H. (2006). The adaptive lasso and its oracle properties. JASA 101,
1418-1429.

## Examples

``` r
set.seed(1)
d <- data.frame(matrix(rnorm(200 * 10), 200))
d$y <- d$X1 - 0.5 * d$X2 + rnorm(200)
fit <- reg(y ~ ., d, penalty = lasso(), tune = reg_tune(nrep = 10, certify = FALSE))
coef(fit)
#>  (Intercept)           X1           X2           X3           X4           X5 
#> -0.052126434  0.956462424 -0.240327781  0.000000000  0.000000000  0.003247493 
#>           X6           X7           X8           X9          X10 
#>  0.000000000 -0.008571526  0.000000000  0.000000000  0.000000000 
```
