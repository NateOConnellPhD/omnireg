\name{omnireg-internal}
\alias{engine_setup}
\alias{engine_dev}
\alias{engine_grad}
\alias{engine_mode}
\alias{engine_set_reml}
\alias{engine_set_y}
\alias{engine_results}
\alias{engine_optimize}
\title{Low-level engine interface}
\description{
Direct access to the C++ engine: \code{engine_setup()} builds the engine from integer level codes and
per-term model matrices; \code{engine_dev()} and \code{engine_grad()} return the (RE)ML or Laplace deviance and
its analytic gradient; \code{engine_optimize()} runs L-BFGS-B in C++; \code{engine_results()} returns the
estimates at the last evaluation.
These are for developers and benchmarking.
}
\usage{
engine_setup(X, y, codes, Xt, nlev, family, reml, mode, trials = NULL,
  offset = NULL, link = 0L, pweights = NULL, nx = 0L, Xz = NULL, Xd = NULL,
  nsp = 0L, hurdle = FALSE, pred = NULL, penalized = NULL, init = TRUE,
  ycon = NULL, entry = NULL)
engine_dev(ptr, par)
engine_grad(ptr, par)
engine_mode(ptr)
engine_set_reml(ptr, reml)
engine_set_y(ptr, y)
engine_results(ptr)
engine_optimize(ptr, par0, lower, factr, pgtol, maxit, lmm_m)
}
\arguments{
\item{X}{fixed-effects model matrix}
\item{y}{response}
\item{codes}{list of 0-based integer level codes, one per random-effects term}
\item{Xt}{list of per-term model matrices}
\item{nlev}{number of levels per term}
\item{family}{0 gaussian, 1 binomial, 2 poisson, 3 negative binomial, 4 Gamma, 5 beta, 6 ordinal}
\item{reml}{logical}
\item{mode}{0 auto, 1 sparse, 2 block}
\item{trials, offset, pweights}{binomial trials, offset, prior weights}
\item{link}{link code for binomial and ordinal models: 0 logit, 1 probit, 2 cloglog}
\item{nx}{number of extra family parameters}
\item{Xz, Xd}{zero-inflation and log-dispersion design matrices}
\item{ycon}{per-observation censoring codes for the survival families (0 exact, 1 right, 2 left, 3 interval)}
\item{entry}{per-observation left-truncation times for the survival families (AFT), or NULL}
\item{ptr}{engine handle}
\item{par, par0}{parameter vector: theta (LMM), or theta, beta and extra parameters (GLMM)}
\item{lower}{lower bounds}
\item{factr, pgtol, maxit, lmm_m}{L-BFGS-B settings}
}
\keyword{internal}
