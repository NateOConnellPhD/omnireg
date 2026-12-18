# QIC for GEE fits

Quasi-likelihood under the independence model criterion (Pan 2001): QIC
= -2 Q / phi + 2 trace(Omega_I V_robust), with Omega_I the
independence-model information at the fitted coefficients; QICu replaces
the trace by the number of coefficients. phi is 1 for binomial and
Poisson models and the estimated scale for the others.

## Usage

``` r
reg_qic(fit, ...)
```

## Arguments

- fit:

  a GEE fit from reg(..., id = )

- ...:

  further GEE fits to compare
