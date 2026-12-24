# Joint covariance of the fixed effects and smooth coefficients

The Bayesian posterior covariance of the fixed effects and penalized
smooth coefficients (mgcv's Vp), or with `unconditional = TRUE` that
covariance corrected for the uncertainty of the smoothing parameters
(Wood, Pya and Saefken 2016; mgcv's Vc), for REML and ML fits of every
family. Random terms other than smooths count their variance parameters
as smoothing parameters (scalar and diagonal terms through their log
precisions, other structures on their own parameter scale).

## Usage

``` r
reg_vcov_smooth(fit, unconditional = FALSE)
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- unconditional:

  apply the smoothing-parameter correction

## Value

a covariance matrix named by coefficient (fixed effects, then smooth
basis coefficients)
