# Residual correlation structures on positions or coordinates

omnireg's own constructors for the `correlation` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(gaussian models), the structures of nlme's `corCAR1()`, `corARMA()`,
`corSymm()` and the spatial `corExp()`, `corGaus()`, `corLin()`,
`corRatio()`, `corSpher()`; nlme's objects are accepted as well. Give
`position | cluster` (or `x + y | cluster` for the spatial ones; leave
out `| cluster` for one cluster). For visit-indexed structures
(unstructured, Toeplitz, compound symmetry, AR(1) over visits, with or
without heterogeneous variances) see
[`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md).

- `car1()`: continuous-time AR(1), correlation phi^\|t - s\| for real
  times (phi in (0, 1)); for integer times it is the AR(1) that respects
  gaps;

- `arma()`: ARMA(p, q) over integer positions (stationary and invertible
  through partial autocorrelations);

- `symm()`: a general correlation between positions with a common
  variance (canonical partial correlations);

- `sp_exp()`, `sp_gau()`, `sp_lin()`, `sp_ratio()`, `sp_sph()`:
  exponential, Gaussian, linear, rational quadratic and spherical
  correlation in the Euclidean distance between coordinates, optionally
  with a nugget.

## Usage

``` r
car1(x)

arma(x, p = 0L, q = 0L)

symm(x)

sp_exp(x, nugget = FALSE)

sp_gau(x, nugget = FALSE)

sp_lin(x, nugget = FALSE)

sp_ratio(x, nugget = FALSE)

sp_sph(x, nugget = FALSE)
```

## Arguments

- x:

  `position | cluster`, or `x + y | cluster` for the spatial structures

- p, q:

  autoregressive and moving-average orders

- nugget:

  add a nugget effect (spatial structures)

## Value

a correlation specification

## Examples

``` r
if (FALSE) { # \dontrun{
reg(y ~ time, d, correlation = car1(time | id))
reg(y ~ x, d, correlation = sp_exp(lon + lat | region, nugget = TRUE))
} # }
```
