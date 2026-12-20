# Mantel-Haenszel and Peto meta-analysis of 2 x 2 tables

`reg(cbind(ai, bi, ci, di) ~ 1, data, family = meta_mh("OR"))` pools 2 x
2 tables (ai, bi: events and non-events in the first group; ci, di in
the second) with the Mantel-Haenszel estimator of the common odds ratio
(variance of Robins, Breslow and Greenland 1986), risk ratio (Greenland
and Robins 1985) or risk difference (Sato, Greenland and Robins 1989),
or with Peto's one-step odds ratio (`"PETO"`). Also: Cochran's Q about
the pooled estimate (per-study estimates with 1/2 added to the cells of
tables with a zero cell), I^2, the Cochran-Mantel-Haenszel test (with
continuity correction when `correct = TRUE`) and Tarone's test of
homogeneous odds ratios. As metafor's `rma.mh()` and `rma.peto()`.

## Usage

``` r
meta_mh(measure = c("OR", "RR", "RD", "PETO"), correct = TRUE, slab = NULL)
```

## Arguments

- measure:

  "OR", "RR", "RD" or "PETO"

- correct:

  continuity correction of the CMH test

- slab:

  study labels: a one-sided formula or column name
