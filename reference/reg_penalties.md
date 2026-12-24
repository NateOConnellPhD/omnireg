# Penalties for penalized regression

Penalty specifications for the `penalty` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(and for
[`reg_penalized()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalized.md)).
The fit minimizes the (weighted) average negative log-likelihood of the
model plus the penalty, along a path of penalty levels \\\lambda\\, by
coordinate descent on standardized predictors (Friedman, Hastie and
Tibshirani 2010), with strong-rule screening (Tibshirani et al. 2012).
The penalty level is chosen as set by `tune` in
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(see
[`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md)).

## Usage

``` r
lava(lambda2 = NULL, nlambda2 = 10, sigma = NULL, stop_after = 10, ...)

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

- lambda2:

  lava: the ridge penalty of the dense part, a value or a grid (default:
  `nlambda2` values, see Details)

- nlambda2:

  lava: number of values in the default grid of `lambda2`

- sigma:

  lava with `tune = "sure"`: the error SD (default: estimated, see
  [`reg_tune()`](https://nateoconnellphd.github.io/omnireg/reference/reg_tune.md))

- stop_after:

  lava cross-validation: at each `lambda2` the fold paths stop once the
  minimum of the curve lies this many grid points behind (`Inf` runs the
  whole grid)

- ...:

  shared penalty arguments listed above

- alpha:

  elastic-net mixing parameter (1 lasso, 0 ridge)

- gamma:

  concavity parameter of MCP (default 3) or SCAD (default 3.7)

- groups:

  group of each column of the design matrix (excluding the intercept): a
  vector, or `NULL` for one group per formula term

- penalty:

  for `group_lasso()`: `"lasso"`, `"mcp"` or `"scad"` of the group norm

- multiplier:

  optional penalty multiplier of each group (default square root of its
  size)

- mix:

  share of the lasso part in the sparse group lasso

- weights:

  adaptive lasso: the penalty factors' base estimates (one per column)

- init:

  adaptive lasso: initial estimate when `weights` is not given

- power:

  adaptive lasso: exponent of the weights

## Value

a penalty specification (class `"reg_penalty"`)

## Details

- `lasso()`: \\\lambda \sum_j f_j \|\beta_j\|\\.

- `elastic_net(alpha)`: \\\lambda \sum_j f_j \\\alpha\|\beta_j\| +
  (1-\alpha)\beta_j^2/2\\\\.

- `ridge()`: the elastic net with `alpha = 0`.

- `mcp(gamma)`, `scad(gamma)`: the minimax concave (Zhang 2010) and
  smoothly clipped absolute deviation (Fan and Li 2001) penalties
  (Breheny and Huang 2011), with an optional ridge part (`alpha < 1`).
  The objective is that of ncvreg: for squared error the response is not
  standardized.

- `group_lasso(groups)`: \\\lambda \sum_g m_g \\\theta_g\\\\, with
  \\\theta_g\\ the coefficients of the group's columns orthonormalized
  with respect to the observation weights (Yuan and Lin 2006; Breheny
  and Huang 2015), so a group enters or leaves as a whole; `penalty`
  `"mcp"` or `"scad"` gives the group MCP or SCAD of the group norm. By
  default each term of the formula (a factor's dummy columns, a spline
  basis) is one group and \\m_g\\ is the square root of the group's
  size.

- `sparse_group_lasso(groups, mix)`: \\\lambda\\\tau\sum_j
  f_j\|\beta_j\| + (1-\tau)\sum_g m_g \\\beta_g\\\\\\ with \\\tau\\ =
  `mix` (Simon, Friedman, Hastie and Tibshirani 2013): sparse groups
  that are themselves sparse.

- `adaptive_lasso()`: the lasso with penalty factors
  \\1/\|\tilde\beta_j\|^{power}\\ from an initial estimate (Zou 2006): a
  ridge fit tuned by cross-validation (`init = "ridge"`), or the
  unpenalized fit (`init = "unpenalized"`), or `weights` given directly.

- `lava()`: a dense plus a sparse signal (Chernozhukov, Hansen and Liao
  2017): the coefficients are \\\theta = \beta + \delta\\, minimizing
  \\\\y - \alpha - X(\beta + \delta)\\^2/(2n) + \lambda_2\\\beta\\^2/2 +
  \lambda_1\sum_j f_j\|\delta_j\|\\, a ridge part \\\beta\\ and a lasso
  part \\\delta\\ (squared error). \\\lambda_1\\ is on the scale of
  `lasso()`, so lava tends to `lasso(lambda = lambda1)` as \\\lambda_2\\
  grows, and to ridge as \\\lambda_1\\ grows. \\\lambda_2\\ is the ridge
  penalty of the objective as written, on the response's own scale;
  `ridge()`, like glmnet's `alpha = 0`, fits the response divided by its
  SD \\s_y\\, so its `lambda` equals \\s_y\lambda_2\\. The paper's
  \\(\lambda_1, \lambda_2)\\ are \\(2\lambda_1, \lambda_2)\\ here. The
  dense part is profiled out exactly, which leaves a lasso on
  transformed data with as many rows as the rank of \\X\\ (the paper's
  Theorem 3.1), solved along a path in \\\lambda_1\\ by the
  coordinate-descent engine at each \\\lambda_2\\ of a grid (`nlambda2`
  values of \\n\lambda_2\\ from 10 to \\10^{-4}\\ times the largest
  squared singular value of the standardized design, or `lambda2`). Both
  penalties are chosen by cross-validation over the grid (`tune = "cv"`,
  the default) or by Stein's unbiased risk estimate (`tune = "sure"`)
  with the paper's degrees of freedom (Theorem 3.2).
  `coef(fit, part = "dense")` and `part = "sparse"` give the two parts;
  `which = "relaxed"` (or `relax = TRUE`) gives post-lava, the
  least-squares refit of the sparse part on its support with the dense
  part held (the paper's Section 3.4).
  [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) also take
  `lambda1` and `lambda2`, refitted exactly. Shared arguments used by
  lava: `penalty.factor` (of the sparse part), `standardize`, `thresh`,
  `maxit`, `nlambda`, `lambda.min.ratio`, `lambda` (\\\lambda_1\\: a
  value or a grid) and `relax`.

Arguments shared by all penalties (passed through `...`):
`penalty.factor` (relative penalty of each column, rescaled to sum to
the number of columns as in glmnet; 0 leaves a column unpenalized, `Inf`
excludes it), `exclude`, `lower.limits`, `upper.limits`, `standardize`
(default `TRUE`; coefficients are reported on the original scale),
`thresh` (convergence threshold, default `1e-7`), `maxit`, `dfmax`,
`pmax`, `nlambda` (default 100), `lambda.min.ratio`, `lambda` (a penalty
level, which fixes the fit, or a grid), `type.gaussian` (`"covariance"`
or `"naive"` updates for squared error) and `relax` (report the relaxed
fit: the unpenalized refit on the selected support); for mixed models
also `ranef` and `ranef.factor` (random-effect selection, below).

## Lifecycle

`lava()` is experimental: it is checked against the optimality
conditions of its objective, its lasso and ridge limits and the paper's
degrees of freedom and post-lava identity, but not yet against another
implementation; its defaults (the grid of `lambda2`) may change.

## Mixed models

With random-effects terms in the formula (`(1 + t | g)`, nested and
crossed terms, the covariance structures of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)),
the lasso, ridge, elastic net, adaptive lasso, MCP and SCAD penalize the
fixed effects of a linear mixed model (gaussian) or a generalized linear
mixed model (binomial, poisson); the result has class `"reg_penmm"`. A
linear mixed model minimizes exactly \$\$-\ell(\beta, \theta,
\sigma^2)/n + \lambda P(\beta),\$\$ the marginal likelihood penalized as
in Schelldorfer, Buhlmann and van de Geer (2011). Two exact steps meet:
coordinate descent in the fixed effects at given covariance parameters,
run on the Gram matrix \\X'V^{-1}X\\ assembled block by block over the
connected components of observations and levels (so a sweep costs
nothing in the number of observations), and a Newton iteration in the
covariance parameters on their profile, which is continuously
differentiable with gradient from the envelope theorem: on the pattern
of active coefficients, signs and (MCP, SCAD) pieces the penalty is
quadratic and the fixed effects and residual variance have closed forms.
At the solution the Karush-Kuhn-Tucker conditions hold in the fixed
effects and the covariance parameters are stationary. Generalized linear
mixed models minimize the Laplace deviance of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)'s
fit plus the penalty, by proximal Newton (Lee, Sun and Saunders 2014):
the quadratic model takes the Laplace fixed-effect information and
differences of the exact gradient in the covariance parameters,
coordinate descent solves it with the penalty, and an Armijo search
accepts the step; at `lambda = 0` the fit is
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)'s
Laplace fit, and the solutions meet the Karush-Kuhn-Tucker conditions of
the penalized Laplace likelihood. `pql = TRUE` in
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
uses penalized quasi-likelihood instead (Breslow and Clayton 1993), as
glmmLasso (Groll and Tutz 2014) and rPQL (Hui, Muller and Welsh 2017):
the working linear mixed model, with residual variance 1, is solved
exactly at each update of the working response.

`ranef = TRUE` also selects random effects: the variances of independent
random-effect components (terms `(1 | g)`, `(1 + x || g)` or
`diag(1 + x | g)`) get the penalty \\n\lambda\sum_k r_k\tau_k\\ on
\\\tau_k \ge 0\\ (relative variances for linear mixed models), with
adaptive weights \\r_k = f / \tilde\tau_k^{power}\\ from the unpenalized
fit (`ranef.factor` = \\f\\, default 1). A variance is zero exactly when
its one-sided score at zero is below its penalty, so the selection is a
penalized boundary score test; the deviance is smooth in the variance on
\\\tau \ge 0\\. With selection the penalty is chosen on relaxed fits
(`relax`, default `TRUE` then): every pair of a fixed-effect support and
a random-effect support met along the path is refitted without penalty
and scored by its information criterion, so the shrinkage of the
variances does not drive the choice and the two kinds of effects need
not enter in step; the selected model is reported by its unpenalized fit
(`$supports` lists the candidates). Unstructured terms (`(1 + x | g)`)
are not selected: give them as `||` terms. The penalty level is chosen
by BIC (the default for `tune = "auto"`), `"aic"`, or (linear mixed
models) `"cv"`, which leaves out whole blocks and scores their marginal
likelihood; information criteria use the exact (gaussian) or Laplace
likelihood. The adaptive lasso takes its weights from the unpenalized
mixed-model fit (ridge with a small penalty when there are at least as
many columns as observations). Methods: `print`, `coef` (any `lambda` of
the path), `predict` (`re.form = NA` for the population level; levels
not in the fit get zero random effects), `fitted`, `residuals`,
`logLik`, `ranef`, `VarCorr`, `plot` (the coefficient path).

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
1418-1429. Chernozhukov, V., Hansen, C. and Liao, Y. (2017). A lava
attack on the recovery of sums of dense and sparse signals. Annals of
Statistics 45, 39-76. Schelldorfer, J., Buhlmann, P. and van de Geer, S.
(2011). Estimation for high-dimensional linear mixed-effects models
using l1-penalization. Scandinavian Journal of Statistics 38, 197-214.
Groll, A. and Tutz, G. (2014). Variable selection for generalized linear
mixed models by L1-penalized estimation. Statistics and Computing 24,
137-154. Hui, F. K. C., Muller, S. and Welsh, A. H. (2017). Joint
selection in mixed models using regularized PQL. JASA 112, 1323-1333.
Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
generalized linear mixed models. JASA 88, 9-25.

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

# the fixed effects of a linear mixed model
d$g <- factor(rep(1:20, each = 10)); d$y <- d$y + rnorm(20)[d$g]
fm <- reg(y ~ X1 + X2 + X3 + X4 + X5 + (1 | g), d, penalty = lasso())
fm
#> Penalized linear mixed model (lasso penalty, BIC-selected lambda = 0.07027)
#> 200 observations in 20 independent blocks; random effects by g
#> 
#> Fixed effects (3 of 6 nonzero):
#> (Intercept)          X1          X2 
#>      0.3816      0.9503     -0.2374 
#> 
#> Random effects:
#>  g: SD 0.779
#>   Residual SD: 1.066 
predict(fm, newdata = d[1:3, ])
#>          1          2          3 
#> -0.7689532 -0.3028061 -1.2471502 
```
