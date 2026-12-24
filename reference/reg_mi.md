# Fit to multiply imputed data and pool

`reg_mi(y ~ x + (1 | g), imp)` fits
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) to
every completed data set of a mice `mids` object (or a list of data
frames) and pools the fixed effects by Rubin's rules: total variance T =
U + (1 + 1/m) B, Barnard-Rubin degrees of freedom with the complete-data
df `dfcom` (residual df for models without random effects, the model's
df rule otherwise), relative increase in variance, and fraction of
missing information. `reg_mi_effects()` pools marginal means and
contrasts of effects() the same way.

## Usage

``` r
reg_mi(formula, data, ..., dfcom = NULL, level = 0.95)

reg_mi_effects(fit, specs, ..., level = 0.95)
```

## Arguments

- formula:

  model formula, passed to reg()

- data:

  a mids object or a list of completed data frames

- ...:

  further arguments to reg() (reg_mi) or effects() (reg_mi_effects)

- dfcom:

  complete-data degrees of freedom (default from the fits)

- level:

  confidence level

- fit:

  a reg_mi result

- specs:

  passed to effects()
