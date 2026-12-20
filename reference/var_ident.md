# Residual variance functions

omnireg's own constructors for the `weights` argument of
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
(gaussian models), the variance functions of nlme's `varIdent()`,
`varPower()`, `varExp()`, `varConstPower()`, `varFixed()` and
`varComb()`; nlme's objects are accepted as well. The residual SD is
sigma times

- `var_ident(g)`: a ratio per level of `g` (the first level 1);

- `var_power(v)`: \|v\|^delta;

- `var_exp(v)`: exp(delta v);

- `var_constpower(v)`: c + \|v\|^delta (c \> 0);

- `var_fixed(v)`: sqrt(v) (variance proportional to v, no parameter);

- `var_comb(...)`: the product of several.

## Usage

``` r
var_ident(g)

var_power(v)

var_exp(v)

var_constpower(v)

var_fixed(v)

var_comb(...)
```

## Arguments

- g:

  grouping variable

- v:

  variance covariate

- ...:

  variance functions to multiply

## Value

a variance-function specification

## Examples

``` r
if (FALSE) reg(y ~ x, d, weights = var_comb(var_ident(sex), var_power(dose))) # \dontrun{}
```
