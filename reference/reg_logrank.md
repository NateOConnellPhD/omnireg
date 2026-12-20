# Log-rank and Fleming-Harrington tests

Tests whether survival differs between the groups of the right-hand
side: the log-rank test (Mantel 1966; `rho = 0, gamma = 0`), the
Peto-Peto / Prentice test (`rho = 1`), and any Fleming-Harrington G(rho,
gamma) test, whose weight at time t is S(t-)^rho (1 - S(t-))^gamma with
S the pooled Kaplan-Meier estimate. The statistic is the weighted
observed minus expected events per group, referred to a chi-square with
K - 1 degrees of freedom through the hypergeometric covariance (summed
over strata for `strata()` terms). Delayed entry
(`Surv(start, stop, status)`) and case weights are allowed;
`trend = TRUE` tests a trend across ordered groups (scores 1, ..., K, or
the group values when numeric) with one degree of freedom.

## Usage

``` r
reg_logrank(formula, data, rho = 0, gamma = 0, weights = NULL, trend = FALSE)
```

## Arguments

- formula:

  `Surv(time, status) ~ group` (several variables are crossed),
  optionally `+ strata(s)`

- data:

  data frame

- rho, gamma:

  Fleming-Harrington weight exponents

- weights:

  optional case weights

- trend:

  test for trend across ordered groups

## Value

an object of class `reg_logrank`: per group the number at risk at the
start, observed and expected (weighted) events; the chi-square
statistic, df and p-value
