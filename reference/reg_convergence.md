# Convergence diagnostics of a fit

Checks that a fit of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) is
at an optimum of its objective (the REML criterion or -2
log-likelihood), from the gradient and Hessian at the solution in the
parameters the optimizer worked with: the variance parameters and
residual SD of linear mixed models (the fixed effects are profiled out),
all parameters of generalized linear and generalized linear mixed
models.

## Usage

``` r
reg_convergence(fit, tol_grad = 0.001, tol_eigen = 1e-08)
```

## Arguments

- fit:

  a model fitted by reg()

- tol_grad:

  largest acceptable gradient in standard-error units (log-likelihood
  scale)

- tol_eigen:

  smallest acceptable eigenvalue of the scaled Hessian

## Value

an object of class "reg_convergence": `status`, `optimizer` (its
message), `evaluations` (objective and gradient), `max_grad_se`,
`min_eigen`, `condition` (ratio of the largest to the smallest
eigenvalue of the scaled Hessian), `boundary` (parameters and covariance
terms on the boundary), and `parameters` (one row per optimizer
parameter: name, estimate, gradient of the log-likelihood, SE, grad_se,
on_bound)

## Details

For each parameter not on a bound, `grad_se` is the absolute derivative
of the log-likelihood times the parameter's standard error, which is
about the change in log-likelihood that a step of one standard error
would bring: values near zero mean the optimizer stopped where the
log-likelihood is flat. Parameters on a bound (a standard deviation at
zero) are listed as boundary estimates and left out of the gradient and
Hessian checks. `min_eigen` is the smallest eigenvalue of the Hessian
scaled to unit diagonal (a correlation-type matrix): positive at a
minimum, near zero where some combination of parameters is barely
determined, negative at a saddle. Random-effect covariance matrices that
are singular (a standard deviation at zero, or a correlation at +/-1)
are listed as boundary estimates (see
[`reg_singular()`](https://nateoconnellphd.github.io/omnireg/reference/reg_singular.md)).

The status is "converged" when the largest `grad_se` is below `tol_grad`
and `min_eigen` above `tol_eigen`, "converged on the boundary" when that
holds and some parameter is on its bound, and otherwise "check the fit"
with the reason. For models fitted in closed form (linear models without
random effects) the status is "closed form"; for model types without
these pieces (Cox, GEE, quantile and others) only the optimizer's own
report is given.

## Examples

``` r
set.seed(1)
d <- data.frame(g = factor(rep(1:20, each = 5)), x = rnorm(100))
d$y <- d$x + rnorm(20, 0, 0.5)[d$g] + rnorm(100)
reg_convergence(reg(y ~ x + (1 + x | g), d))
#> Convergence: converged on the boundary 
#> Optimizer: CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH 
#> Evaluations: 26 objective, 18 gradient
#> Largest gradient x SE (log-likelihood scale): 4.73e-06 (tolerance 0.001)
#> Smallest eigenvalue of the scaled Hessian: 0.509; condition number 2.75
#> On the boundary: theta_x.x; g: x is perfectly correlated with the other terms (correlation at +/-1) 
#>                      parameter estimate  gradient std.error  grad_se on_bound
#>  theta_(Intercept).(Intercept)    0.328 -2.74e-05    0.1730 4.73e-06    FALSE
#>            theta_x.(Intercept)   -0.182 -7.69e-06    0.1740 1.34e-06    FALSE
#>                      theta_x.x    0.000  0.00e+00        NA       NA     TRUE
#>                          sigma    1.020 -1.42e-14    0.0814 1.16e-15    FALSE
```
