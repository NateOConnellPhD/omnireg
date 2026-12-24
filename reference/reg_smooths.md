# Smooth-term table: effective degrees of freedom and approximate significance

For each smooth, the effective degrees of freedom (edf), the reference
df used by the test (Ref.df), and Wood's (2013) Wald-type test that the
whole smooth (null-space columns included) is zero, as in
[`mgcv::summary.gam`](https://rdrr.io/pkg/mgcv/man/summary.gam.html).
With an estimated scale (Gaussian) the statistic is an F value;
otherwise a chi-square value.

## Usage

``` r
reg_smooths(fit, part = c("cond", "zi", "disp"))
```

## Arguments

- fit:

  a model fitted by reg() with smooth terms

- part:

  "cond" (the model for the mean), "zi" (zero-inflation or hurdle model)
  or "disp" (dispersion model)

## Value

a data frame: term, edf, ref.df, statistic, p.value (attribute
"statistic": "F" or "Chi.sq")
