# Restricted mean survival time

Kaplan-Meier restricted mean survival time (and restricted mean time
lost) up to `tau` for each group of the right-hand side, with the
Greenwood-type variance (Klein and Moeschberger; as survival's `rmean`
and survRM2), and each group against the first: the difference in RMST
and the ratios of RMST and of RMTL (CIs on the log scale for ratios).
The default `tau` is the smallest of the groups' largest observed times.

## Usage

``` r
reg_rmst(formula, data, tau = NULL, level = 0.95, cluster = NULL)
```

## Arguments

- formula:

  Surv(time, status) ~ group (or ~ 1), or a fitted survival model

- data:

  data frame (with a fitted model: the covariate profiles)

- tau:

  truncation time

- level:

  confidence level

- cluster:

  cluster identifier: a column name or a vector (cluster-robust
  variances)

## Details

Given a fitted survival model instead of a formula,
`reg_rmst(fit, newdata, tau)` gives the model's RMST for each covariate
profile (row of `newdata`): for parametric models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md),
[`flexsurv_rp()`](https://nateoconnellphd.github.io/omnireg/reference/flexsurv_rp.md),
[`pw_exp()`](https://nateoconnellphd.github.io/omnireg/reference/pw_exp.md),
[`psurv()`](https://nateoconnellphd.github.io/omnireg/reference/psurv.md))
the integral of the model's survival curve, by adaptive Gauss-Kronrod
quadrature in log time, with delta-method SEs from the parameters' joint
covariance; for Cox models the integral of the Breslow curve with
influence-function SEs (coefficients and baseline hazard). For RMST
standardized over the sample's covariates, see
[`reg_surv_ate()`](https://nateoconnellphd.github.io/omnireg/reference/reg_surv_ate.md).

With `cluster`, the variances come from the Kaplan-Meier RMST's
influence function, -sum_k (dN_i(t_k) - Y_i(t_k) dLambda(t_k)) A(t_k) /
Y(t_k) with A(t_k) the area under the curve from t_k to tau, summed
within clusters (clustered or recurrent data, cluster-randomized
trials); contrasts take each cluster's rows in both groups together. One
sorted pass per group.
