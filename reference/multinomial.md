# Multinomial (baseline-category logit) family

\`reg(y ~ x + (1 \| g), data, family = multinomial())\` for a factor
response with K levels: K - 1 logits against the first level, each with
its own coefficients. A random-effects term gets K - 1 effects per level
(one per logit) with an unstructured covariance by default, so the
category effects of a cluster are correlated. Fits without random
effects are multinomial logistic regression (nnet's multinom). A
two-column or K-column count matrix (cbind) is accepted as the response.

## Usage

``` r
multinomial(ref = NULL)
```

## Arguments

- ref:

  the reference (baseline) category; default the first level
