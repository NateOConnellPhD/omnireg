# Tidy a fitted model

One row per coefficient (`effects = "fixed"`), variance parameter
(`"ran_pars"`: sd\_\_, cor\_\_ terms and the residual SD, as
broom.mixed), or random-effect prediction (`"ran_vals"`, with
conditional SDs).

## Usage

``` r
# S3 method for class 'regfit'
tidy(
  x,
  effects = c("fixed", "ran_pars"),
  conf.int = TRUE,
  conf.level = 0.95,
  exponentiate = FALSE,
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  ...
)

tidy.reg_effects(x, ...)

tidy.reg_anova(x, ...)

tidy.reg_mfx(x, ...)

tidy.reg_mi(x, ...)
```

## Arguments

- x:

  a fitted model

- effects:

  any of "fixed", "ran_pars", "ran_vals"

- conf.int, conf.level:

  include confidence intervals and their level

- exponentiate:

  exponentiate fixed effects and their CIs (the SE becomes the
  delta-method SE of the exponentiated estimate, exp(b) SE(b), as
  broom.mixed; broom's glm tidier leaves it on the link scale)

- ddf, vcov, cluster:

  as summary()

- ...:

  unused
