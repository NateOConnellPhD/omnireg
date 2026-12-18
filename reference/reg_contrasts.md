# Contrasts among estimated marginal means (or slopes)

Contrasts among estimated marginal means (or slopes)

## Usage

``` r
reg_contrasts(
  mtab,
  fit,
  method = "pairwise",
  interaction = FALSE,
  ref = 1,
  adjust = NULL,
  type = c("link", "response"),
  level = NULL
)
```

## Arguments

- mtab:

  an object from reg_means() or reg_slopes()

- fit:

  the model

- method:

  "pairwise", "revpairwise", "trt.vs.ctrl", "consec", "poly", "eff",
  "del.eff", a named list of coefficient vectors, or a matrix; for
  interaction contrasts a vector of methods, one per factor

- interaction:

  logical: contrasts of contrasts across the factors in the specs

- ref:

  reference level for trt.vs.ctrl

- adjust:

  "tukey", "dunnett" (the multivariate t of the contrasts, as "mvt"),
  "mvt", "sidak", "bonferroni", "holm", "hochberg", "hommel", "fdr",
  "BY", "scheffe", "none" (default depends on method)

- type:

  "link" or "response" (ratios / odds ratios for log / logit links)

- level:

  confidence level
