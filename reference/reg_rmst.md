# Restricted mean survival time

Kaplan-Meier restricted mean survival time (and restricted mean time
lost) up to \`tau\` for each group of the right-hand side, with the
Greenwood-type variance (Klein and Moeschberger; as survival's \`rmean\`
and survRM2), and each group against the first: the difference in RMST
and the ratios of RMST and of RMTL (CIs on the log scale for ratios).
The default \`tau\` is the smallest of the groups' largest observed
times.

## Usage

``` r
reg_rmst(formula, data, tau = NULL, level = 0.95)
```

## Arguments

- formula:

  Surv(time, status) ~ group (or ~ 1)

- data:

  data frame

- tau:

  truncation time

- level:

  confidence level
