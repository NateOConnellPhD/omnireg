# Residual covariance structures by visit (mixed models for repeated measures)

For the `correlation` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md):
the residuals of each subject get a covariance over the levels of the
visit factor, as the mmrm package and SAS PROC MIXED's REPEATED
statement. `us()` is unstructured (a variance per visit and a
correlation per pair of visits); `toep()` Toeplitz (a correlation per
lag, common variance), `cs()` compound symmetry, `ar1()` first-order
autoregressive over visit order; the `h` versions give each visit its
own variance. Kenward-Roger df for `us()` treat the covariance elements
as the parameters (SAS; mmrm's "Kenward-Roger-Linear").

## Usage

``` r
us(x)

toep(x)

toeph(x)

cs(x)

csh(x)

ar1(x)

ar1h(x)
```

## Arguments

- x:

  `visit | subject`

## Value

a residual-structure specification

## Examples

``` r
if (FALSE) reg(FEV1 ~ ARMCD * AVISIT, fev_data, correlation = us(AVISIT | USUBJID)) # \dontrun{}
```
