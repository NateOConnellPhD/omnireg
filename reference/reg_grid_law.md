# The grid law of a model chosen by O'Connell's procedure

Equation (grid-law) of O'Connell, "The target and stability of
cross-validated lasso". The model reported when search penalty k is
selected is \\\beta\_{(k)} = b_D(a_K\lambda_k)\\. For an average of R
curves the selection probabilities are those of the minimizer of a
Gaussian vector with the partition mean of the stored curves and their
partition covariance divided by R; the reported coefficients then have
mean \\M\tilde\pi\\ and covariance \\M\\\mathrm{diag}(\tilde\pi) -
\tilde\pi\tilde\pi^T\\M^T\\, and a prediction takes its value under
\\\beta\_{(k)}\\ with probability \\\tilde\pi_k\\. Variation over
partitions, with the data held fixed.

## Usage

``` r
reg_grid_law(
  object,
  R = NULL,
  newdata = NULL,
  type = c("link", "response"),
  cov = FALSE,
  nsim = 5000
)
```

## Arguments

- object:

  a
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  fit tuned by O'Connell's procedure

- R:

  number of partitions in the rerun (default the number used), or
  `"single"` for the observed frequencies of the stored partitions taken
  one at a time

- newdata:

  optional data at which to give the mean and standard deviation of
  predictions

- type:

  "link" or "response" for the predictions

- cov:

  return the covariance matrix of the coefficients

- nsim:

  Monte Carlo draws for the selection probabilities

## Value

a list of class `"reg_grid_law"`
