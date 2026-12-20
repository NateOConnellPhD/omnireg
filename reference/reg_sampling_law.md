# Sampling variation of the selection (O'Connell's procedure)

Repetition removes the variation that comes from the folds. What remains
is variation over datasets: with the folds averaged out, the corrected
analysis retains the signals and those null coefficients that survive
thresholding at the target penalty, and both the target and the
surviving set change from one dataset to the next (Section 5.3 of
O'Connell, "The target and stability of cross-validated lasso").
`reg_sampling_law()` estimates that law by simulating the paper's local
experiment with its unknowns replaced by estimates: the score \\W\\ is
drawn from \\N(0, \hat\Omega)\\; for each draw the target is the
minimizer of \\E\\\mathcal C(u; a_K W + K^{-1/2} Z) \mid W\\\\ (Theorem
1), the expectation taken over `ncopy` copies \\Z\\; and the retained
set is the support of the local fit at that target.

## Usage

``` r
reg_sampling_law(object, signals = NULL, nsim = 300, ncopy = 100, seed = 1)
```

## Arguments

- object:

  a
  [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
  fit tuned by O'Connell's procedure (lasso, with an intercept, without
  observation weights; gaussian, binomial or Poisson)

- signals:

  optional names or indices of the coefficients to treat as signals

- nsim:

  number of simulated datasets (scores)

- ncopy:

  number of copies of the score used for each target

- seed:

  seed for the simulation (the session's random number stream is left
  untouched)

## Value

a list of class `"reg_sampling_law"`: `coefficients` (role, retained,
`p.retain`, the probability over datasets that the corrected analysis
retains it, and `sampling.var`), `target` (mean and standard deviation
over datasets of the target penalty, on the scale of \\\hat\lambda\\),
`expected.disagreements` and `signals`

## Details

The Hessian \\\hat H\\ is that of the loss at the reported model, and
\\\hat\Omega = \hat\phi \hat H\\ with \\\hat\phi\\ the residual variance
for squared error and 1 for the likelihoods. Which coefficients are
signals is not identified by the lasso and must be supplied or
estimated: by default the signals are the retained coefficients whose
Wald statistic in the unpenalized refit of the reported model exceeds
\\(\log n)^{1/2}\\. The result is conditional on that classification
and, like the theorem it simulates, a fixed-dimensional approximation.
