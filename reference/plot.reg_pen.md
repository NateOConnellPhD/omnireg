# Plots of a penalized fit

- `"path"`:

  the coefficient paths against log(lambda), with the selected penalty.

- `"cv"`:

  the cross-validation curve. For O'Connell's procedure:
  single-partition curves (grey), their average (black), the selected
  penalty \\\hat\lambda\\ (dashed) and the corrected penalty
  \\a_K\hat\lambda\\ (solid), and competing minima (circles). For
  cross-validation: the mean curve with one standard error, and the min
  and 1se penalties.

- `"law"`:

  O'Connell's procedure: the law of the selected penalty over reruns,
  \\P(\hat\lambda_R \le \lambda)\\, from the grid law on the search set
  (steps) and the slope law of Theorem 3(b) at the refined penalties
  (points).

- `"stability"`:

  O'Connell's procedure: for each coefficient whose status changes in
  the search, the grid-law probability that two reruns disagree about
  it, against `eta`.

## Usage

``` r
# S3 method for class 'reg_pen'
plot(
  x,
  y,
  type = c("path", "cv", "law", "stability"),
  max_curves = 100,
  zoom = TRUE,
  ...
)

# S3 method for class 'reg_pen'
tidy(x, ...)
```

## Arguments

- x:

  a penalized
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  fit

- y:

  not used

- type:

  "path", "cv", "law" or "stability"

- max_curves:

  largest number of single-partition curves drawn

- zoom:

  restrict `"cv"` to penalties where the averaged curve is within 10% of
  its range of the minimum

- ...:

  not used

## Value

a ggplot object
