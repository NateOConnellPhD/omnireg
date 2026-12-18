# Influence diagnostics

For models without random effects: leverages (hat values), Cook's
distances and DFBETAS from the weighted design, as stats' influence
measures for lm / glm. With random effects: the model is refitted
without each level of a grouping factor (\`groups\`, default the first)
and Cook's distance and the DFBETAS of the fixed effects are computed
from the refits, as lme4's influence() / car.

## Usage

``` r
reg_influence(fit, groups = NULL)
```

## Arguments

- fit:

  a fitted model

- groups:

  for mixed models, the grouping factor whose levels are deleted one at
  a time

## Value

a list with hat, cooks and dfbetas (per observation or per level)
