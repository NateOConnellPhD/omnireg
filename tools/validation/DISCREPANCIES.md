# Known differences from reference packages

Every difference between omnireg and a reference package that exceeds the tolerance of its comparison, with its
cause and how the cause was established. A new difference found by `tools/validation`, the weekly validation run
(`.github/workflows/validation.yaml`) or a user report is added here once its cause is known; until then it is an
open issue.

Where two packages report different optima of the same likelihood, the comparison is settled by evaluating each
package's likelihood at both sets of estimates (`tools/validation/harness.R`) and by checking omnireg's projected
gradient (in standard-error units) and Hessian at its solution.

| Comparison | Difference | Cause | How it was established |
|---|---|---|---|
| binomial and Poisson GLMMs vs `lme4::glmer` | omnireg's log-likelihood is equal or higher, by up to 0.24 | glmer stops early at its default tolerances | both packages' Laplace deviances agree to 1e-9 at the same parameters once glmer's inner tolerance is tightened; at its default (1e-7) glmer's deviance at a point sits up to 1e-3 above the converged value, which an exact per-group Laplace calculation confirms |
| GLMM fixed-effect covariance vs `lme4::glmer` | about 1% | lme4's covariance comes from an approximate Hessian | omnireg agrees with glmmTMB's exact Hessian to 1e-7 |
| continuation-ratio model vs glmer on the expanded data | omnireg's log-likelihood higher by 1e-4 | glmer stops early | the same deviance at the same parameters to 1e-9 |
| multinomial with a random intercept vs glmer (two categories) | 3e-5, omnireg higher | glmer stops early | the same deviance at the same parameters to 1e-9 |
| `homcs()` vs glmmTMB | glmmTMB stops at the correlation boundary rho = -1/3 on the test data | glmmTMB's parametrization reaches the boundary | omnireg equals lme4's `(1 \| s) + (1 \| s:f)` to 1e-9 |
| Cox with a random slope vs coxme | omnireg's integrated likelihood is higher | coxme stops early | an independent Laplace evaluation of the integrated partial likelihood reproduces both packages at their own estimates to 1e-10 |
| Cox with an estimated gamma frailty variance vs `coxph(frailty())` | omnireg's integrated likelihood is equal or higher | coxph's outer iterations stop earlier | with the variance fixed, coefficients agree to 1e-8 and SEs to 1e-12 |
| Fine-Gray vs `cmprsk::crr` | coefficients 3e-4, SEs 0.6% | crr's convergence criterion and tie handling | omnireg equals `coxph` on survival's `finegray` data to 1e-14 |
| `varConstPower`, `corRatio`, `corLin`, `corSpher` with a nugget vs `nlme::gls` | omnireg finds a higher optimum (for `corSpher`, on macOS arm64 only) | nlme stops at a lower point | the likelihoods agree to 1e-8 at the same parameters |
| nonlinear mixed models vs `nlme::nlme` | log-likelihood 6e-10 to 5e-7, fixed effects 3e-6 | nlme's default tolerances | agreement with nlme run at tight tolerances |
| ordinal mixed models vs `ordinal::clmm` (Laplace) | 3e-6 | clmm's convergence tolerance | 1e-10 by adaptive quadrature and without random effects |
| nested smooths vs mgcv | REML criterion within 0.01 or better; 2e-6 at the same smoothing parameters in one model with a near-zero `te()` penalty | mgcv's side constraints and its optimizer near a zero penalty | at the same smoothing parameters the criteria agree to 1e-10 in the other test model |
| corrected covariance of ML GAMs vs `mgcv::vcov(unconditional = TRUE)` | 2% | mgcv takes the fixed effects at the joint mode; omnireg maximizes the Laplace likelihood over them, as glmer | the same model written as scalar random-effect terms agrees to 1e-5 |
| hurdle-model Pearson residuals vs glmmTMB | different values | glmmTMB uses a different variance for hurdle models | omnireg's fitted values, variance and E[y \| y > 0] equal brute-force sums over the distribution to 1e-10 |
| Dunnett adjustment vs `emmeans(adjust = "mvt")` | p values within 2e-3 | Monte Carlo error of the multivariate t integral in emmeans (mvtnorm) | the differences are within emmeans's stated Monte Carlo error; where the contrasts' correlation has a low-rank structure omnireg computes the integral by quadrature, with no Monte Carlo error |
| BCa bootstrap intervals vs `boot::boot.ci()` | 4e-5 on the same replicates (percentile, basic and normal agree to 1e-8) | boot interpolates the BCa order statistics on the normal scale; omnireg uses the type-6 quantile at the adjusted level | both are the BCa interval of Efron (1987) to within the replicate spacing |
| survey-weighted mixed models vs WeMix | SEs differ in the 4th digit | WeMix's numerical differentiation | omnireg's sandwich equals the one built from the closed-form pseudo-likelihood by numerical differentiation to 8 digits |
| cross-validation curves vs `cv.glmnet` (Cox, binomial) | within 0.2% | cv.glmnet's convergence threshold and fold-wise path | omnireg equals refitting each fold to 1e-9 |
| GLM DFBETAS vs `stats::dfbetas()` before R 4.6 | different values for GLMs | R before 4.6 scaled the one-step change with deviance residuals and a leave-one-out dispersion for every family; omnireg uses the definition stats adopted in 4.6 (working residuals; the model's dispersion where it is fixed) | equal to `dfbetas()` under R 4.6 to 1e-5, and to the one-step formula computed from `glm`'s own pieces under every R version (`tests/testthat/test-diagnostics.R`) |
| binomial and Poisson GLMMs vs `glmer` at its default `tolPwrss` | the Laplace deviances at the same parameters differ by up to 1e-5 | glmer's inner (PIRLS) iterations stop at a loose tolerance when it evaluates its own objective | at `tolPwrss = 1e-12`, which `tools/validation/harness.R` uses to evaluate glmer's objective, the two deviances agree to 1e-9 |

## Properties of the estimators, not differences

These are shared by every implementation of the method and are reported here because simulation studies show them.

* Laplace estimates of random-effect variances in binary GLMMs with few observations per cluster are biased toward
  zero. With 4 binary observations per subject and random intercept and slope SDs of 1 and 0.5, the Laplace fits of
  omnireg and glmer agree (log-likelihoods within 0.02) and give SDs of 0.68 and 0.10; adaptive quadrature
  (`nAGQ = 9`) gives 0.985 and 0.491, and 12 observations per subject reduce the Laplace bias (0.90 and 0.44). Power
  simulations for such designs inherit the bias of the analysis they simulate.
* Wald intervals for treatment effects in cluster-randomized trials with 10 clusters cover below 95% unless the df
  are small-sample ones (Satterthwaite or Kenward-Roger); `tools/benchmarks/bench_simulation.R` reports the coverage
  of each package's default intervals.

## Randomized sweep against lme4

`tools/validation/random_sweep.R` fits random mixed models with omnireg and lme4 and evaluates each package's
objective at both packages' estimates. In the run of 2026-12-24 (1,000 draws, seed 20261224; `RESULTS.md`) no draw
failed: 448 agree, 471 agree at a boundary, 14 reach the same or a better optimum than lme4 with a flag from
`reg_convergence()`, 18 have separated data, 37 are lme4 errors that omnireg fits, 7 are models that lme4 stops as
not identifiable and omnireg fits with a warning, 3 could not be cross-evaluated, 1 fails in both packages, and 1 is
the open issue below.

* **Fixed by the sweep.** Its first run (development version of 2026-12-24, before these fixes) found 51 of 1,000
  models where lme4 reached a better optimum, by up to 82 deviance units: random slopes on covariates far from zero or
  on very large or small scales in unstructured terms, where the optimizer stopped early, and fits with a standard
  deviation at zero, where the gradient of the deviance in that Cholesky diagonal is zero by symmetry and the optimizer
  stopped at a saddle. omnireg now re-optimizes the first kind with the slope covariates centered and scaled and
  restarts the second away from the boundary (NEWS, development version).
* **Separated binomial data.** Some random binomial designs separate (a covariate or a group predicts the outcome
  exactly). The likelihood then has no finite maximum, both packages climb toward it and stop at different points, and
  neither point is an estimate. omnireg warns about separation and `reg_convergence()` reports the Hessian as not
  positive definite; these draws are counted apart from the failures.
* **lme4 stops, omnireg fits.** Where lme4 fails with a numerical error (PIRLS step-halving, "Downdated VtV is not
  positive definite", pwrssUpdate) omnireg's fit is reported with its `reg_convergence()` status. Gaussian models in
  which a random-effect term has as many coefficients as there are observations are not identifiable; lme4 stops with
  an error and omnireg fits with a warning.
* **Open: ill-conditioned fixed effects in a tiny gaussian model.** Draw 289 of the first 1,000 (seed 20261224) is a
  gaussian model with crossed grouping factors, n = 10 and a fixed-effects matrix with condition number 1e5. omnireg's
  REML criterion at its own estimates is 13.74403 by its engine and 13.74411 by a dense calculation at the same
  parameters (lme4: 13.7441), so the engine's log-determinant term loses about 1e-5 there. The fix is to center the
  fixed-effect columns inside the engine before the REML determinant is formed; until then such a model can report a
  criterion off by about 1e-5.
