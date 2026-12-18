# Ordinal regression, cumulative link: P(Y \<= j) = F(alpha_j - eta)

With \`nominal = ~ x\` the thresholds depend on x (partial proportional
odds: alpha_j + x'gamma_j), and with \`scale = ~ z\` the latent scale is
exp(z'zeta): P(Y \<= j) = F((alpha_j + x'gamma_j - eta) / exp(z'zeta)),
as ordinal::clm. Nominal and scale effects are for models without random
effects.

## Usage

``` r
cumulative(link = "logit", nominal = NULL, scale = NULL)
```

## Arguments

- link:

  "logit" (proportional odds), "probit" or "cloglog"

- nominal, scale:

  one-sided formulas of the nominal (threshold) and scale effects
