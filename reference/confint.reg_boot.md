# Intervals of a bootstrap

Intervals of a bootstrap

## Usage

``` r
# S3 method for class 'reg_boot'
confint(object, parm, level = object$level, type = object$ci_type, ...)
```

## Arguments

- object:

  a reg_boot object

- parm:

  statistics (names or positions)

- level:

  confidence level

- type:

  interval type; "bca" needs the jackknife, so a bootstrap run with ci =
  "bca"

- ...:

  unused
