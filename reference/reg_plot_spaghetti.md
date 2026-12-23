# Spaghetti plot of longitudinal data

Each cluster's observed trajectory over `time` (thin lines), with the
model's population-level mean curve and confidence band over it (for a
numeric `time` that is in the model), optionally by a factor.

## Usage

``` r
reg_plot_spaghetti(
  fit,
  time,
  group = NULL,
  by = NULL,
  max_clusters = 300,
  level = 0.95
)
```

## Arguments

- fit:

  a fitted model with a grouping factor

- time:

  the time (or other within-cluster) variable

- group:

  the cluster variable (default the first grouping factor of the random
  effects)

- by:

  optional factor for colours and separate mean curves

- max_clusters:

  most trajectories drawn (evenly spaced over the clusters; all when
  fewer)

- level:

  confidence level of the mean curve
