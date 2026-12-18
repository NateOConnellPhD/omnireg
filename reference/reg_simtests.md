# Tests on simulated quantile residuals

Uniformity (Kolmogorov-Smirnov), dispersion (observed variance of y -
prediction against the simulated ones; ratio \> 1 is overdispersion),
zero-inflation (observed against simulated numbers of zeros) and
outliers (binomial test of observations beyond every simulation), as
DHARMa's testUniformity, testDispersion, testZeroInflation and
testOutliers.

## Usage

``` r
reg_simtests(sr)
```

## Arguments

- sr:

  the result of reg_simres()
