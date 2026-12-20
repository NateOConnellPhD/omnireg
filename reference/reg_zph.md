# Test of proportional hazards for a Cox model

The score test of Grambsch and Therneau for adding an interaction of
each covariate with a transform of time, with the full information
matrix of the expanded model (as survival's `cox.zph` from version 3),
one test per model term and a global test.

## Usage

``` r
reg_zph(fit, transform = "km", terms = TRUE)
```

## Arguments

- fit:

  a Cox fit from
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)

- transform:

  "km" (1 minus the Kaplan-Meier estimate just before each time;
  default), "rank", "identity", "log", or a function of time

- terms:

  one test per model term (TRUE) or per coefficient

## Value

a list of class "reg_zph": the table of tests, the transformed event
times and the scaled Schoenfeld residuals
