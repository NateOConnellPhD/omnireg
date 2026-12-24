# Validation report

omnireg is checked in three ways. The tests in `tests/testthat`, run by
`R CMD check` on Linux, macOS and Windows at every push, compare results
with reference packages, exact results and finite differences. The
scripts in `tools/validation` go further, on reference data sets and
simulations, and settle disagreements between packages by evaluating
each package’s likelihood at both sets of estimates. Those scripts and
the benchmarks in `tools/benchmarks` run every week on GitHub Actions
(`.github/workflows/validation.yaml`); each run’s job summary lists
every script’s checks passed and failed, the simulation results with
known truth, and the timings. A difference from a reference whose cause
is known is recorded in the discrepancy log below.

## Latest results

Run 2026-12-24 on Ubuntu 24.04.5 LTS with R 4.5.3, omnireg 1.0.0.9000,
lme4 2.0.6, glmmTMB 1.1.14, nlme 3.1.170. Each row is a script of
`tools/validation`; “failed of checks” counts the comparisons outside
their tolerance. Known differences, and why they arise, are in the
discrepancy log below. The weekly GitHub Actions run repeats these
scripts; its job summary has the latest numbers.

| script                                | failed of checks | minutes |
|---------------------------------------|------------------|---------|
| `ref_datasets.R`                      | 0 of 10          |         |
| `invariance.R`                        | 0 of 23          |         |
| `boundary.R`                          | 0 of 10          |         |
| `glm_numerics.R`                      | 0 of 20          |         |
| `covstruct_nlme.R`                    | 0 of 24          |         |
| `design.R`                            | 0 of 25          |         |
| `inference.R`                         | 0 of 66          |         |
| `predict_simulate.R`                  | 0 of 20          |         |
| `optimizer.R`                         | 0 of 13          |         |
| `output_consistency.R`                | 0 of 29          |         |
| `survey_mixed.R`                      | 0 of 9           |         |
| `random_sweep.R` (1000 random models) | 0 of 1000        | 5.0     |

#### Randomized sweep

    Randomized sweep: 1000 draws (seed 20261224), omnireg 1.0.0.9000 vs lme4 2.0.6, 298 s

                                                   agree                                     agree (boundary)                                           both error                        cross-evaluation not possible 
                                                     448                                                  471                                                    1                                                    3 
                     known open issue (DISCREPANCIES.md)                             lme4 error, omnireg fits          not identifiable: lme4 stops, omnireg warns same or better optimum, flagged by reg_convergence() 
                                                       1                                                   37                                                    7                                                   14 
       separated data (no finite optimum; omnireg warns) 
                                                      18 

    Known open issues:
     draw                                                 problem                              result
      289 289: gaussian, y ~ x + f + (1 | g) + (1 | h), G=5, n=10 known open issue (DISCREPANCIES.md)
                                                                                                                                                                                                                                                                         detail
     objectives differ at omnireg's estimates by -7.06e-05; omnireg: check the fit: the Hessian is not positive definite (a saddle point, or a direction in which the likelihood keeps rising, as with separated data); dev diff (lme4 objective) -0.00033; beta diff 0.0068 SE

    Flagged by reg_convergence() (same or better optimum than lme4):
     draw                                                           problem                                               result
       22               22: gaussian, y ~ x + (1 | g) + (1 | h), G=10, n=14 same or better optimum, flagged by reg_convergence()
       42                     42: binomial, y ~ x + (1 + x | g), G=20, n=60 same or better optimum, flagged by reg_convergence()
      110               110: gaussian, y ~ x + f + (1 + x | g), G=20, n=400 same or better optimum, flagged by reg_convergence()
      188                     188: binomial, y ~ x + f + (1 | g), G=5, n=10 same or better optimum, flagged by reg_convergence()
      228     228: gaussian, y ~ x + f + x:f + (1 | g) + (1 | h), G=6, n=12 same or better optimum, flagged by reg_convergence()
      382                          382: poisson, y ~ x + (1 | g), G=5, n=15 same or better optimum, flagged by reg_convergence()
      413                    413: poisson, y ~ x + f + (1 | g), G=40, n=381 same or better optimum, flagged by reg_convergence()
      491           491: gaussian, y ~ x + f + x:f + (1 + x | g), G=6, n=24 same or better optimum, flagged by reg_convergence()
      495                 495: binomial, y ~ x + f + z + (1 | g), G=9, n=36 same or better optimum, flagged by reg_convergence()
      533                 533: binomial, y ~ x + f + z + (1 | g), G=6, n=10 same or better optimum, flagged by reg_convergence()
      715           715: binomial, y ~ x + f + (1 | g) + (1 | h), G=6, n=12 same or better optimum, flagged by reg_convergence()
      905                         905: poisson, y ~ x + (1 | g), G=15, n=52 same or better optimum, flagged by reg_convergence()
      906 906: gaussian, y ~ x + z + x:z + (1 + x | g) + (1 | h), G=6, n=18 same or better optimum, flagged by reg_convergence()
      961                  961: poisson, y ~ x + f + z + (1 | g), G=5, n=25 same or better optimum, flagged by reg_convergence()
                                                                                                                                                                                       detail
                                                             omnireg: check the fit: the gradient is 0.0016 standard errors from flat; dev diff (lme4 objective) -4.1e-09; beta diff 5e-06 SE
                                                           omnireg: check the fit: the gradient is 0.0029 standard errors from flat; dev diff (lme4 objective) -6.4e-08; beta diff 6.3e-05 SE
                                                                   omnireg: check the fit: the gradient is 0.001 standard errors from flat; dev diff (lme4 objective) -3.1; beta diff 0.12 SE
      omnireg: check the fit: the Hessian is singular or nearly so (some combination of parameters is barely determined by the data); dev diff (lme4 objective) 6.7e-10; beta diff 1.1e-06 SE
                                                           omnireg: check the fit: the gradient is 0.0044 standard errors from flat; dev diff (lme4 objective) -6.5e-05; beta diff 3.9e-05 SE
                                                            omnireg: check the fit: the gradient is 0.0037 standard errors from flat; dev diff (lme4 objective) 1.2e-11; beta diff 6.8e-07 SE
                                                            omnireg: check the fit: the gradient is 0.0015 standard errors from flat; dev diff (lme4 objective) -4.4e-05; beta diff 0.0074 SE
                                                                omnireg: check the fit: the gradient is 0.018 standard errors from flat; dev diff (lme4 objective) -0.096; beta diff 0.053 SE
     omnireg: check the fit: the Hessian is singular or nearly so (some combination of parameters is barely determined by the data); dev diff (lme4 objective) -1.7e-08; beta diff 0.00034 SE
     omnireg: check the fit: the Hessian is singular or nearly so (some combination of parameters is barely determined by the data); dev diff (lme4 objective) -1.1e-08; beta diff 0.00034 SE
     omnireg: check the fit: the Hessian is singular or nearly so (some combination of parameters is barely determined by the data); dev diff (lme4 objective) -5.6e-09; beta diff 0.00012 SE
                                                            omnireg: check the fit: the gradient is 0.0022 standard errors from flat; dev diff (lme4 objective) 1.7e-11; beta diff 3.3e-06 SE
                                                                  omnireg: check the fit: the gradient is 0.0092 standard errors from flat; dev diff (lme4 objective) -6.7; beta diff 0.21 SE
                                                             omnireg: check the fit: the gradient is 0.016 standard errors from flat; dev diff (lme4 objective) 2.7e-10; beta diff 5.3e-06 SE

#### Simulation with known truth (300 replicates)

                  scenario        metric   value  mc_se
              LMM G=30 m=8         cov_z  0.9467 0.0130
              LMM G=30 m=8      cov_satt  0.9567 0.0118
              LMM G=30 m=8        cov_kr  0.9567 0.0118
              LMM G=30 m=8         rej_z  0.0733 0.0151
              LMM G=30 m=8      rej_satt  0.0567 0.0134
              LMM G=30 m=8        rej_kr  0.0533 0.0130
              LMM G=30 m=8      prof_sd0  0.9197 0.0157
              LMM G=30 m=8      prof_sd1  0.9365 0.0141
              LMM G=30 m=8      prof_rho  0.9128 0.0164
              LMM G=30 m=8    prof_sigma  0.9465 0.0130
              LMM G=30 m=8           sd0 -0.0067 0.0089
              LMM G=30 m=8           sd1 -0.0175 0.0066
              LMM G=30 m=8           rho  0.0407 0.0154
              LMM G=30 m=8         sigma  0.0014 0.0033
              LMM G=10 m=6         cov_z  0.9233 0.0154
              LMM G=10 m=6      cov_satt  0.9400 0.0137
              LMM G=10 m=6        cov_kr  0.9633 0.0109
              LMM G=10 m=6         rej_z  0.1367 0.0199
              LMM G=10 m=6      rej_satt  0.0833 0.0160
              LMM G=10 m=6        rej_kr  0.0600 0.0137
              LMM G=10 m=6      prof_sd0  0.9070 0.0199
              LMM G=10 m=6      prof_sd1  0.9581 0.0137
              LMM G=10 m=6      prof_rho  0.9341 0.0155
              LMM G=10 m=6    prof_sigma  0.9116 0.0194
              LMM G=10 m=6           sd0 -0.0382 0.0183
              LMM G=10 m=6           sd1 -0.0348 0.0126
              LMM G=10 m=6           rho -0.0200 0.0367
              LMM G=10 m=6         sigma -0.0117 0.0062
     LRT, slope variance 0         naive  0.0100 0.0058
     LRT, slope variance 0       mixture  0.0300 0.0099
     LRT, slope variance 0         anova  0.0300 0.0099
             binomial GLMM      cov_wald  0.9100 0.0166
             binomial GLMM         rej_w  0.0700 0.0148
             binomial GLMM cov_prof_beta  0.9100 0.0166
             binomial GLMM   cov_prof_sd  0.9500 0.0126
             binomial GLMM     bias_beta -0.0111 0.0078
             binomial GLMM       bias_sd -0.0449 0.0099
              Poisson GLMM      cov_wald  0.9467 0.0130
              Poisson GLMM         rej_w  0.0633 0.0141
              Poisson GLMM cov_prof_beta  0.9467 0.0130
              Poisson GLMM   cov_prof_sd  0.9333 0.0144
              Poisson GLMM     bias_beta  0.0007 0.0020
              Poisson GLMM       bias_sd -0.0183 0.0042
              ordinal GLMM      cov_wald  0.9433 0.0134
              ordinal GLMM         rej_w  0.0633 0.0141
              ordinal GLMM cov_prof_beta  0.9467 0.0130
              ordinal GLMM   cov_prof_sd  0.9467 0.0130
              ordinal GLMM     bias_beta -0.0005 0.0055
              ordinal GLMM       bias_sd -0.0328 0.0078

## Maturity

Each part of the package is labeled by how it has been validated:

- **stable**: compared with an established package (or an exact result)
  at a tight tolerance in `tests/testthat` and `tools/validation`,
  across the model class; the interface is fixed for 1.x.
- **experimental**: validated by simulation, by internal consistency
  (limits, brute-force likelihoods, finite differences) or against a
  reference for part of the model class; results are checked, but the
  interface and some defaults may change.

| Part | Label |
|----|----|
| Linear, generalized linear and ordinal models; linear and generalized linear mixed models (Laplace, adaptive quadrature), covariance structures, residual correlation and variance structures, MMRM | stable |
| glmmTMB’s families, zero-inflation and dispersion models (with random effects) | stable |
| Smooth terms (GAMs) | stable |
| Inference: Satterthwaite, Kenward-Roger, cluster-robust covariances, profile intervals, Type I-III tests; marginal means, contrasts, multiplicity adjustments, marginal effects, effect sizes, multiple-imputation pooling | stable |
| Diagnostics, influence, prediction performance, tables and tidiers | stable |
| Cox models (strata, frailties, random effects), Fine-Gray, AFT and Tobit, interval-censored Cox, conditional logistic regression, RMST, cumulative incidence, multi-state, Royston-Parmar and relative survival | stable |
| GEE, quantile regression, robust (M, MM) regression, survey designs, nonlinear mixed models, multi-response mixed models, meta-analysis | stable |
| Penalized regression (lasso to group penalties, without random effects) and its tuning | stable |
| IPW, E-values, mediation (natural effects) | stable |
| Bootstrap ([`reg_boot()`](https://nateoconnellphd.github.io/omnireg/reference/reg_boot.md)) | stable (new interface in the development version) |
| Simulation tools: [`reg_design()`](https://nateoconnellphd.github.io/omnireg/reference/reg_design.md), [`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md), [`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md), [`reg_sample_size()`](https://nateoconnellphd.github.io/omnireg/reference/reg_sample_size.md), [`reg_simstudy()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simstudy.md) | experimental (new) |
| Bayesian fits (No-U-Turn sampler) | experimental |
| Joint longitudinal-survival models, joint frailty models, cure models | experimental |
| Linear quantile mixed models, robust mixed models, survey-weighted mixed models | experimental |
| Penalized mixed models | experimental |
| AIPW; interventional mediation effects | experimental |
| Lava ([`lava()`](https://nateoconnellphd.github.io/omnireg/reference/reg_penalties.md)) | experimental (new) |
| emmeans and marginaleffects methods | experimental (new) |

## Comparisons and tolerances

Every item below is checked in `tests/testthat` (all passing under
`R CMD check --as-cran`), except the simulation-based calibration, which
was run separately.

`tools/validation/` (in the repository, not the built package) holds the
full suite. Where omnireg and a reference disagree, each package’s
likelihood is evaluated at both sets of estimates, and the projected
gradient (in SE units) and the Hessian’s eigenvalues confirm that
omnireg’s answer is a maximum. The scripts are run from the package root
with `Rscript tools/validation/<script>.R`:

| Script | What it checks |
|----|----|
| `ref_datasets.R` | sleepstudy, Penicillin, Pastes, Orthodont, cbpp, Contraception, grouseticks, wine and InstEval against lme4, glmmTMB, ordinal and nlme, cross-evaluated; independent Laplace evaluators for cbpp and wine |
| `invariance.R` | row order, relabeled IDs and levels, rescaling, centering, contrasts, unit, zero and frequency weights, nesting, RI = CS, 2-level ordinal = logistic, reversed levels, continuation ratio = expanded binomial, NB(theta -\> Inf) = Poisson |
| `boundary.R` | zero variances, 2 and 3 groups, slopes constant within groups, huge random-effect variances, observation-level effects, unidentifiable terms |
| `glm_numerics.R` | separation, Firth against logistf and brglm2, extreme counts and offsets, small negative binomial theta, beta at 0 and 1, adaptive quadrature against GLMMadaptive |
| `covstruct_nlme.R` | AR(1), ARMA, CAR(1) with irregular times and singletons, unstructured with 10 subjects, varIdent / varPower / varExp / varComb, structures with random effects, spatial with a nugget, REML and ML |
| `design.R` | aliasing, unused and single levels, character and ordered factors, no intercept, offsets, p \> n, infinite and missing values, `na.action`, extreme scales |
| `inference.R` | Satterthwaite and Kenward-Roger t and F tests against lmerTest at the same estimates; emmeans means, contrasts and adjustments; CR0-CR3 against sandwich and the published formulas; parameter counts |
| `predict_simulate.R` | new levels, `re.form`, scales, `se.fit`, intervals, level order, unknown levels, spline bases on new data, moments of simulated responses |
| `optimizer.R` | 15 random starts per model reach the same maximum; identical results on 1 and 2 threads |
| `output_consistency.R` | logLik, AIC, BIC, fixef, VarCorr, ranef, coef, conditional variances and residuals of each type against lm, glm and lme4 |
| `sim_known_truth.R` | coverage, type I error and bias by simulation (Wald, Satterthwaite, Kenward-Roger, profile; chi-bar-square LRT) |
| `random_sweep.R` | 1,000 random mixed models (designs, grouping, covariate scales, slopes, zero variances; gaussian, binomial, Poisson) against lme4, each package’s objective evaluated at both sets of estimates |
| `fingerprint.R` | prints a fixed set of fits on one machine and compares two machines’ outputs |

| What | Reference | Agreement |
|----|----|----|
| lasso, elastic net: gaussian, binomial, Poisson; weights, offsets, penalty factors, limits, sparse x | glmnet | coefficients 1e-7 relative at thresh 1e-16 (1e-12 at 1e-24); same default penalties |
| GLM families (probit, cloglog, Gamma, inverse Gaussian, negative binomial, …) | glmnet (family objects) | optimality conditions 1e-12 (glmnet’s 1e-3 to 1e-5) |
| multinomial (ungrouped, grouped), several gaussian responses | glmnet | 1e-10, 3e-13 relative |
| Cox: Breslow, Efron, strata, counting process, weights, offsets | glmnet | objective 1e-15, coefficients 1e-7 |
| MCP, SCAD (squared error, p \> n, penalty factors) | ncvreg | 1e-10 relative |
| group lasso, group MCP, group SCAD (squared error); group lasso (binomial, Poisson) | grpreg | 1e-9; 1e-8 |
| sparse group lasso | optimality conditions; the lasso at mix = 1 (glmnet) | 1e-9 |
| cross-validation curves, exact right slopes, O’Connell’s procedure | cvlambda (same partitions); strict-threshold fits | curves 1e-12, slopes 1e-10 at strict thresholds; slopes at the default threshold equal the strict ones to 1e-7 (GLMs; the squared-error lasso where its paths are followed); same penalty (1e-10; one mesh step where the averaged curve is flat to 1e-8), status, certification and sampling law |
| status knots of the path (lasso, elastic net; gaussian, binomial with logit/probit/cloglog links, Poisson; weights, offsets, unpenalized terms) | bisection between strict fits; an exact active-set solve of the optimality conditions | same knots; locations within the bisection’s accuracy (1e-8; where p \> n the bisection is off by up to 4e-6 and the followed knots are the ones the exact solve confirms) |
| cross-validation curves (gaussian, binomial, Cox) | refitting each fold; cv.glmnet | 1e-9; Cox and binomial cv.glmnet within 0.2% |
| LMM REML/ML, nested, crossed, slopes, `\|\|` | lme4 | deviance within 1e-5, never worse; at the same parameters (lme4’s deviance function at omnireg’s estimates, and the reverse) 1e-10 |
| prior weights | lme4 | logLik 1e-9 |
| [`diag()`](https://rdrr.io/r/base/diag.html), [`cs()`](https://nateoconnellphd.github.io/omnireg/reference/us.md), [`ar1()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) | lme4, glmmTMB | logLik 1e-8 |
| `homcs()` | lme4 `(1\|s) + (1\|s:f)` | 1e-9 (glmmTMB stops at the ρ = -1/3 boundary on this data) |
| binomial logit, Poisson, offsets | glmer | logLik equal or higher (glmer stops early by up to 0.24); at the same parameters the Laplace deviances agree to 1e-9 with glmer’s inner tolerance tightened (at its default, 1e-7, glmer’s own deviance at a point sits up to 1e-3 above the converged value, which an exact per-group Laplace calculation confirms) |
| probit, cloglog, NB2, Gamma, beta | glmmTMB | logLik 1e-9; dispersion parameters to 4 digits |
| cumulative logit/probit (mixed, AGQ, no RE) | ordinal::clmm / clm | 1e-10 (AGQ, no RE), 3e-6 (Laplace) |
| continuation ratio | glmer on the expanded data | logLik higher by 1e-4; the same deviance at the same parameters 1e-9 |
| AGQ | exact numerical integration | 1e-7 |
| NB and beta GLMs | MASS::glm.nb, betareg | 1e-12 |
| Firth | brglm2 | estimates and SEs 1e-6 |
| s() smooths | gamm4 | REML logLik 3e-11 |
| Poisson GAM with `REML = TRUE` | mgcv `gam(method = "REML")` | REML criterion equal to the printed digits, fitted values 2e-5, prediction SEs (mgcv’s Vp) 2e-6 |
| `te()`, `ti()`, `t2()` (gaussian and Poisson), with and without random effects | mgcv `gam(method = "REML")` | REML criterion equal or better (to 1e-5 where the optimum is interior), and equal at the same smoothing parameters (1e-10); fitted values 1e-6, prediction SEs 1e-4 |
| nested smooths `s(x) + te(x, z)` (side constraints) | mgcv | REML criterion within 0.01 or better; at the same smoothing parameters the criteria agree to 1e-10 in one test model and to 2e-6 (fitted values 1e-5) in one with a near-zero `te()` penalty; edf and tests of the non-nested terms 1e-3 |
| smooth tables: edf, Ref.df, F / chi-square, p | mgcv `summary.gam` | edf and Ref.df 1e-4, statistics 1e-3, p-values 1e-5 (away from smoothing-parameter boundaries) |
| `select = TRUE` | mgcv `select = TRUE` | REML criterion equal or better, and equal at the same smoothing parameters (1e-10); fitted values 1e-4, p-values of interior terms 1e-4 |
| smooth partial effects and SEs on a grid; first derivatives | mgcv `predict(type = "terms")`; finite differences of it | 1e-5 |
| smoothing-parameter-corrected covariance | mgcv `vcov(unconditional = TRUE)` through prediction SEs | gaussian 1e-6, Poisson 2e-4 |
| concurvity (worst, estimate) | mgcv `concurvity` | 1e-6 |
| k-index | mgcv `k.check` | 1e-2 (a permutation statistic) |
| smooths in `ziformula` and `dispformula` (ZIP, NB2, with random effects, REML) | glmmTMB | logLik 1e-6, predictions 1e-4 |
| `discrete = TRUE` | the same model fitted to the rounded covariates | fitted values 1e-7 (gaussian), 1e-5 relative (Poisson); edf 1e-6; ML logLik 1e-8 |
| `discrete = TRUE` with smooths in `ziformula` / `dispformula` | the same model fitted to the rounded covariates | fitted values 1e-4, edf 1e-4 |
| `pql = TRUE` (GLMMs) | [`MASS::glmmPQL`](https://rdrr.io/pkg/MASS/man/glmmPQL.html) with `lmeControl(sigma = 1)` | fixed effects 1e-5, variances 1e-5 |
| `pql = TRUE` (GAMs) | mgcv `bam` (binomial); the Laplace fit (Poisson) | linear predictor 1e-4, edf 1e-3 |
| corrected covariance for ML fits; diagonal and unstructured random terms | mgcv `vcov(unconditional = TRUE)` (Poisson ML); the same model written as scalar terms | 2% (mgcv’s ML takes the fixed effects at the joint mode, omnireg maximizes the Laplace likelihood over them, as glmer); 1e-5 |
| kriging at new spatial positions | glmmTMB with the positions as unobserved levels of the `numFactor` | 1e-7 (gaussian), 1e-6 (Poisson, Matern and Gaussian correlation) |
| deviance residuals | glm (Poisson; Gamma times the square root of the shape); glmmTMB (NB2); the saturated likelihood found by [`optimize()`](https://rdrr.io/r/stats/optimize.html) per observation (NB1, truncated NB2, beta, t, lognormal and 13 more) | 1e-6; 1e-6; 1e-12 |
| CR2 for GLMs (Poisson, binomial with trials, Gamma) | the Pustejovsky–Tipton definition coded directly (per-cluster Cholesky factors and inverse square roots) | 1e-15 at the same fitted values |
| CR2 working-model code on an LMM | the gaussian CR2 | 6e-17 |
| Kenward-Roger with `corCompSymm` residuals | pbkrtest on the equivalent random intercept | df 1e-5, adjusted covariance 1e-6 |
| dense Kenward-Roger (residual structures, `map`) on an ordinary LMM | the engine’s Kenward-Roger | 1e-17 |
| Kenward-Roger and CR1 / CR2 with `map` | the model with the fixed coefficient as an offset / a summed column | 1e-10 |
| AGQ for `(1 + x \| g)` | GLMMadaptive (tight tolerances) | logLik 1e-6; omnireg’s likelihood at GLMMadaptive’s estimates 1e-7 |
| AGQ with random intercepts in the mean and zero parts | one node: the Laplace deviance; 15 nodes: brute-force 2-D quadrature | 1e-13; 1e-7 |
| Firth with random effects | random-effect SD fixed at 0: the Firth GLM, logistf | 5e-11, 7e-7 |
| profile intervals for Poisson REML fits | lme4 `confint(glmer, method = "profile")` | 1e-4 |
| profile intervals and bootstrap with `map` | the offset model | 1e-6 |
| Bayesian: other covariance structures | the same model on the native path | posterior means within Monte Carlo error |
| Bayesian `te(x)` smooth | `s(x, bs = "cr")` (the same model) | posterior predictions 1e-3 |
| Bayesian `map` on a coefficient | the offset model | draw for draw |
| Bayesian log-posterior gradient with random effects in the zero part | finite differences | 1e-7 |
| corAR1, corCAR1, varIdent, corCompSymm (gls), varPower | nlme | 1e-11 |
| zero-inflated Poisson / NB2, `ziformula`, `dispformula` (NB2, Gamma, beta) | glmmTMB | logLik 1e-8; zi and dispersion coefficients 1e-4; SEs 1e-3 |
| profile-likelihood intervals (LMM, GLMM) | lme4 `confint(method = "profile")` | 1e-4 |
| CR2 | `sandwich::vcovHC(type = "HC2")`; dense N x N definition | 1e-13; 1e-14 |
| Bell–McCaffrey df, HTZ test | dense formulas from the Isserlis moments | 1e-8 |
| Satterthwaite df, F, p | lmerTest | df 1e-5 relative (given the same estimates) |
| Kenward-Roger df, adjusted SE, F | pbkrtest / lmerTest | df 5e-6, SE 2e-8 |
| Type III under treatment vs sum coding | itself | F identical to 2e-6 |
| CR0/CR1 | dense matrix formula | 1e-6 |
| marginal means, pairwise (Tukey), simple effects (KR), interaction contrasts, slopes, slope differences, Holm | emmeans | estimates/SE 1e-6, df 3e-4, p 1e-6 |
| Dunnett (exact multivariate t) | emmeans `adjust = "mvt"` | p within the Monte Carlo error of the multivariate t integral (2e-3) |
| ordinal latent means | emmeans on clmm | 1e-4 |
| predictions, conditional SDs | lme4 predict, condVar | 1e-5 |
| gradients, all families and links, sparse and block | finite differences | relative 1e-6 |
| C++ CR2 (low-rank per-cluster algorithm), Bell–McCaffrey df, HTZ | the dense R implementation it replaced | 1e-14 |
| analytic Jacobian of vcov(β) (Satterthwaite) | central differences; lmerTest | 1e-5; df agree with the previous finite-difference version to 1e-7 |
| C++ Kenward-Roger | the R version it replaced; pbkrtest | 1e-13; F 1e-6, df 1e-7 |
| profile intervals (secant search) | the bracketing version it replaced | 3e-7 |
| GEE independence / exchangeable | `gee` package | coefficients, robust and naive SEs, scale, α 1e-13 |
| GEE every working correlation, robust / MD / KC / FG | dense brute-force implementation | 1e-10 |
| GEE gaussian exchangeable | geepack | coefficients 1e-5, robust SEs 1e-4 |
| ordinal GEE (independence, exchangeable, unstructured global odds ratios) | ML fit; independent implementation of the estimating equations and sandwich | 1e-10 / 1e-7 |
| IPW-GEE covariance (plain and stabilized weights) | brute-force stacked M-estimation sandwich | 1e-10 |
| Bayesian log-posterior gradients (collapsed gaussian, sampled β, logistic, ordinal, NB2 + ZI, diag) | finite differences | relative 1e-7 |
| Bayesian LMM and logistic GLMM | simulation-based calibration (LMM 400 replicates, GLMM 600) | rank histograms uniform for every parameter (chi-square p \> 0.18) |
| Bayesian normal linear model with flat priors | exact multivariate-t posterior | means 1e-2, SDs within 5% |
| NB1, NB12, generalized Poisson, beta-binomial, Student t, lognormal, gaussian log link, truncated Poisson / NB1 / genpois, truncated NB2 hurdle, Tweedie, ordered beta, Bell, Gamma hurdle (ziGamma), zero-inflated genpois, NB1 `dispformula` | glmmTMB | logLik 1e-4 (most agree to 1e-6); estimates 1e-3; t df, Tweedie power and ordered-beta cutpoints 1e-3 |
| COM-Poisson, truncated COM-Poisson, skew-normal | the log-likelihood coded directly in R (series and root finding by uniroot) | logLik 1e-8 at the estimates; no better optimum found by optim from there (glmmTMB matches COM-Poisson to 4 decimals but takes 50x to 100x longer, and fails on the skew-normal example) |
| gaussian (inverse, log), Poisson (identity), binomial (log) | glmmTMB fails at its starting values on these examples | gradients checked by finite differences |
| gradients of every new family and link, zero and dispersion parts included | Richardson-extrapolated finite differences | relative 2e-6 |
| hurdle moments (fitted values, Pearson variance, E\[y \| y \> 0\]) | brute-force sums over the distribution | 1e-10 (glmmTMB’s Pearson residuals for hurdle models use a different variance) |
| [`exp()`](https://rdrr.io/r/base/Log.html), `gau()`, `mat()`, `ou()` (gaussian and Poisson), `rr(d = 2)` | glmmTMB | logLik 1e-4, fixed effects 1e-4, rr covariance 1e-3 |
| random effects in `ziformula` and `dispformula` (ZIP, NB2, gaussian, truncated NB2 hurdle) | glmmTMB | logLik 1e-4, estimates 1e-3, zi SD, predictions and zi random effects 1e-4 |
| REML for Poisson, binomial, NB2 and gaussian with a dispersion model | glmmTMB `REML = TRUE` | logLik 1e-5, estimates 1e-5, SEs 1e-5 (including the uncertainty of the variance parameters, as TMB’s sdreport) |
| `map`: fixed and tied fixed effects | the same model with an offset / a summed column | logLik 1e-8, Satterthwaite df identical |
| `map`: tied fixed effects with a fixed NB2 dispersion, fixed random-effects SD | glmmTMB `map` | logLik 1e-5, SEs 1e-4, AIC 1e-6 |
| Cox: coefficients, covariance, log-likelihood, concordance, LR / Wald / score tests (Efron, Breslow) | survival `coxph` | 7e-9; tests and concordance to the printed digits |
| Cox with strata and `cluster()` (robust covariance) | `coxph` | 7e-12 |
| Cox residuals (martingale, deviance, score, Schoenfeld, scaled Schoenfeld, dfbeta, dfbetas) | `residuals.coxph` | 1e-11 to 1e-13 |
| proportional-hazards test | `cox.zph` | 1e-13 |
| Cox survival curves and their SEs | `survfit.coxph` | to machine precision |
| Cox with a random intercept; nested random intercepts | coxme | integrated log-likelihood 5e-7 |
| Cox with a random slope | coxme | omnireg reaches a higher integrated likelihood (coxme stops early); an independent Laplace evaluation of the integrated partial likelihood reproduces both packages at their own estimates (1e-10) |
| Fine-Gray: estimates, robust SEs, curves, Schoenfeld residuals, PH test | `coxph` on survival’s `finegray` data; cmprsk `crr` | 1e-14; coefficients 3e-4, SEs 0.6% (crr’s own convergence and tie handling) |
| Fine-Gray with delayed entry (null model) | survival’s Aalen-Johansen `survfit(Surv(entry, time, status))` | 1e-15 |
| Fine-Gray with random effects | coxme on `finegray` data | 1e-6 (coxme’s tolerance) |
| Fine-Gray with interval censoring | [`ic_cox()`](https://nateoconnellphd.github.io/omnireg/reference/ic_cox.md) (one cause); numerical derivatives of the likelihood; simulation | 7e-9 / 1e-7 / coverage 0.95-0.98 |
| Joint frailty (recurrent + terminal), nested gamma frailty | gamma = 0: gamma-frailty AG + Cox; variance limits: shared gamma frailty; numerical profile derivatives; simulation | 1e-7 / 2e-6 / 1e-5 / coverage 0.93-0.98 |
| Cox with a shared gamma frailty | coxph `frailty(distribution = "gamma")` | fixed variance: coefficients 1e-8, frailties 1e-7, SEs 1e-12 (against coxph’s exact `sparse = FALSE` information); estimated variance: omnireg’s integrated likelihood is equal or higher (coxph’s outer iterations stop earlier) |
| AFT: Weibull, exponential, lognormal, log-logistic; interval censoring | survival `survreg` | 1e-8; 1e-13 |
| Tobit | AER `tobit` | 3e-12 |
| AFT with a random intercept (AGQ, 25 nodes) | brute-force numerical integration | equal log-likelihood |
| MMRM: `us`, `toep`, `toeph`, `cs`, `csh`, `ar1`, `ar1h` | mmrm | REML log-likelihood 1e-6 (never lower); Satterthwaite df 1e-4 relative; `ddf = "KR-observed"` equals mmrm’s Kenward-Roger-Linear |
| `corSymm` (with `varIdent`), `corARMA`, `varComb`, `corExp` / `corGaus` with nugget | nlme `gls` | 1e-9 |
| `varConstPower`, `corRatio`, `corLin`, `corSpher` with nugget | nlme `gls` | omnireg finds a higher optimum (for `corSpher`, on macOS arm64; elsewhere they are equal); the likelihoods agree at the same parameters (1e-8) |
| multinomial logit | nnet `multinom` | log-likelihood to machine precision, SEs 6e-11 |
| multinomial with a random intercept (two categories) | glmer | 3e-5 (omnireg higher); the same deviance at the same parameters 1e-9 |
| adjacent-category logit, parallel and non-parallel | VGAM `vglm(acat)` | 1e-13 |
| cumulative logit with nominal and scale effects | ordinal `clm` | to machine precision |
| quantile regression: coefficients, objective, iid / nid / ker SEs, weights | quantreg `rq` | to machine precision |
| nonlinear mixed models (Orange, Soybean) | nlme `nlme` with tight convergence | log-likelihood 6e-10 and 5e-7, fixed effects 3e-6 (nlme’s default tolerances stop earlier) |
| nonlinear least squares | `nls` | log-likelihood to machine precision |
| Type I and II tests (lm); Type II (glm) | `anova`, car `Anova` | to machine precision; 1e-5 |
| Type I, II and III tests (LMM) | lmerTest | 1e-4 |
| GLMM fixed-effect covariance | glmmTMB (exact Hessian) | 1e-7 (lme4’s `vcov` differs by about 1%, from its approximate Hessian) |
| influence: leverage, Cook’s distance, DFBETAS (lm; glm) | `lm.influence`, `cooks.distance`, `dfbetas` (GLM DFBETAS as defined from R 4.6: one-step, from the working residuals) | 1e-12; 1e-8 |
| cluster-deletion influence (LMM) | lme4 [`influence()`](https://rdrr.io/r/stats/lm.influence.html) | Cook’s distance 1e-6, DFBETAS 2e-5 |
| VIF / GVIF | car `vif` | to machine precision |
| simulation residuals: dispersion and zero-inflation tests | DHARMa on the same simulations | equal |
| prediction performance and bootstrap optimism | rms `val.prob`, `validate` (same seed) | equal |
| WAIC | loo | equal |
| average predictions, comparisons (difference, ratio) and slopes, overall and by group | marginaleffects | estimates 1e-8, SEs 1e-5 (marginaleffects differentiates numerically) |
| delta method | car `deltaMethod` | estimate 1e-11, SE 2e-8 |
| equivalence tests (TOST) | marginaleffects `hypotheses(equivalence =)` | 1e-7 |
| Johnson-Neyman bounds | root of the t statistic by `uniroot` | 1e-7 |
| Rubin’s rules with Barnard-Rubin df (lm; logistic) | mice `pool` | 1e-13; estimates 6e-10, SEs 1e-6 |
| partial η², ε², ω² and the η² CI (lm; LMM) | effectsize | 2e-14 and 1.5e-7; 2e-9 |
| standardized coefficients (refit, basic) | effectsize `standardize_parameters` | 1e-13 |
| Cohen’s d of contrasts | emmeans `eff_size` | 1e-8 |
| simulation power | `power.t.test` | within Monte Carlo error (2,000 simulations) |
| `tidy()`, `glance()`, `augment()` (lm, glm); mixed models | broom; broom.mixed | 1e-10; random-effect values 2e-4 (lme4’s own estimates) |
| partial residuals; added-variable slopes | `residuals(type = "partial")`; the coefficient | 1e-12; 1e-13 |
| ROC AUC and its DeLong SE | pROC | to machine precision |
| fast refits ([`reg_power()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power.md), bootstrap): lm, weighted lm, LMM, Poisson and binomial GLMM, ordinal, MMRM | a full [`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md) fit to the new response | exact; 1e-12; 9e-9; 8e-7; 7e-6; exact |
| random slopes with AR(1) residuals (the 0.7.0 bug) | dense multivariate-normal likelihood | 1e-8 |
| RMST and its SE | survival `print(survfit, rmean =)` | 1e-13 |
| standardized survival / risks and their SEs from a Cox model | riskRegression `ate` | risks 1e-11; SEs 2e-7 without ties, equal to the numerical influence function with tied times (Breslow and Efron) |
| standardized RMST and its SE | exact integral of the standardized curve; bootstrap | equal; within bootstrap error |
| cumulative incidence, its variance, Gray’s test (stratified, `rho`, tied times) | cmprsk `cuminc` | estimates 1e-15, variances 1e-16, test statistics 1e-14 relative |
| conditional logistic regression (exact, Efron, Breslow): coefficients, SEs, log-likelihood, LR / score tests, concordance | survival `clogit` | 1e-11, 1e-12, exact |
| interval-censored Cox | icenReg `ic_sp` | log-likelihood equal or higher (by up to 2e-8), coefficients 3e-7 |
| interval-censored Cox with exact and right-censored times only | survival `coxph` (Breslow ties) | coefficients 1e-10, log-likelihood ratio 1e-10, profile SEs 2e-3 |
| interval-censored Cox with left truncation, strata, weights, exact times; with a random intercept | brute-force maximization of the same likelihood | log-likelihood equal or higher |
| log-rank and Fleming-Harrington tests (stratified) | survival `survdiff` | 1e-10 |
| Cox with exact ties (strata; delayed entry against `clogit` on the risk sets) | survival `coxph(ties = "exact")` | 1e-13 |
| Cox with `tt()` terms | survival `coxph(tt = )` | 1e-9 |
| AFT with left truncation (Weibull, lognormal, log-logistic, exponential) | flexsurv `flexsurvreg` | log-likelihood equal or higher |
| generalized gamma, generalized F, Gompertz | flexsurv `flexsurvreg` | log-likelihood equal or higher (by 3e-7 to 1.6e-3) |
| pseudo-observations (survival at times, restricted mean) | leave-one-out Kaplan-Meier refits | 1e-13 |
| RMST regression | the Kaplan-Meier restricted mean (intercept only); the bootstrap | 1e-12; SEs within bootstrap error |
| additive hazards (Lin-Ying): estimates, robust and model covariances | timereg `aalen` with `const()` | 1e-10 |
| pseudo-observations (cumulative incidence, restricted mean time lost) | leave-one-out Aalen-Johansen refits | 1e-15 |
| Aalen nonparametric additive model: cumulative coefficients, model and robust variances; delayed entry | timereg `aalen` | 1e-14 |
| mean cumulative function and its Lawless-Nadeau variance | timereg `aalen` with `cluster()`; the formula by hand | 3e-15 |
| standardized survival and RMST of parametric models (AFT, Royston-Parmar, piecewise exponential, gengamma, genF, Gompertz) and their gradients | brute-force integration (`integrate`) and numerical differentiation; flexsurv `standsurv` (parameter-only SEs) | 1e-13 (gradients 1e-10); SEs 1e-5 |
| AFT survival curves and profile RMST with SEs | the delta method on survreg’s covariance | 1e-11 |
| clustered RMST SEs | the cluster bootstrap (2,000 resamples) | within resampling error |
| Cox profile RMST | survival `survfit(coxph, newdata)` restricted mean; the bootstrap for its SE | 2e-11; within bootstrap error |
| relative survival (excess hazard) Royston-Parmar and generalized gamma models | flexsurv `flexsurvspline` / `flexsurvreg` with `bhazard` | log-likelihood equal or higher (1e-7) |
| multilevel meta-analysis (nested, crossed, known covariance V; REML and ML) | metafor `rma.mv` | its convergence tolerance (1e-8); log-likelihood equal or higher |
| structured random effects (CS, HCS, UN, ID, DIAG, AR, HAR, CAR, SPEXP, SPGAU, SPLIN, SPRAT, SPSPH, GEN; known R) | metafor `rma.mv` | log-likelihood 1e-8 (equal or higher), coefficients 1e-6 |
| trim and fill (L0, R0, Q0; counts, SEs, filled estimates) | metafor `trimfill` | equal counts; estimates 1e-8 |
| Mantel-Haenszel (OR, RR, RD) and Peto pooling, Q, I^2, CMH and Tarone tests | metafor `rma.mh`, `rma.peto` | 1e-14 |
| meta-analysis and meta-regression: tau^2 (REML, ML, DL, HE, SJ, EB, HS, FE), coefficients, SEs, Q, I^2, H^2, Knapp-Hartung, Q-profile CIs, Egger’s test | metafor `rma`, `confint`, `regtest` | 1e-8 |
| cure models (mixture, promotion-time; 3 latency distributions; right, interval and left censoring; left truncation) | direct maximization of the likelihood (`optim`), numerical Hessian | log-likelihood 1e-8; SEs 1e-6 |
| multi-state data, transition hazards and their covariances, Aalen-Johansen probabilities and SEs (Aalen and Greenwood types), expected length of stay | mstate `msprep`, `msfit`, `probtrans`, `ELOS` | equal rows; 1e-16 (with covariates, `beta = "increments"`: 1e-15) |
| Royston-Parmar (hazard, odds, normal scales; k = 0 to 3; delayed entry) | flexsurv `flexsurvspline` | log-likelihood equal or higher in all 12 settings (1e-10 to 2e-5); delayed entry 1e-9 |
| piecewise exponential | `glm` on survival’s `survSplit` data | 2e-8 |
| time-dependent AUC and Brier score (model and null) | riskRegression `Score` (`cens.model = "km"`) | exact |
| M-estimation (Huber, bisquare, Hampel) | MASS `rlm` | 1e-10 |
| MM-estimation, its covariance | robustbase `lmrob` | 1e-6 to 1e-12 (the resampled S start can reach other local optima on data built to break it, e.g. hbk); the covariance at lmrob’s own fit 1e-13 |
| robust binomial (binary and with trials) and Poisson GLMs, log and sqrt links | robustbase `glmrob` (`acc = 1e-12`) | coefficients 1e-16, covariance 1e-13 |
| survey designs: stratified with fpc, cluster, two- and three-stage with fpc and stage-2 strata, every lonely-PSU rule, Poisson, domains; design df | survey `svyglm` | 1e-14 (gaussian); 1e-8 (binomial, svyglm’s convergence); df equal |
| IPW (ATE, ATT, ATC, overlap; continuous and binary outcomes) with M-estimation SEs | WeightIt `glm_weightit` | coefficients 1e-11, SEs 3e-7 |
| AIPW influence-function SEs | Monte Carlo SD of the estimate (300 data sets) | within 1% (with extreme weights, as in `lalonde`, the bootstrap SE is larger, 1,289 vs 925; `reg_aipw(B =)` gives it) |
| E-values (RR, OR, HR, SMD) | VanderWeele and Ding (2017) formulas and published examples | exact |
| mediation, linear models with interaction | VanderWeele’s closed forms; Sobel’s SE without interaction | 1e-15; exact |
| mediation formula, Gaussian / binary / Poisson / negative binomial mediator with a logit outcome | direct numerical integration or summation | 1e-15 |
| mediation estimates and intervals | mediation `mediate` (quasi-Bayesian, 4,000 draws) | estimates within its Monte Carlo error; SEs within 2% for Gaussian mediators (for binary mediators `mediate`’s SDs are larger by its simulated-mediator noise) |
| mediation delta-method SEs | Monte Carlo SD of the estimates (800 data sets) | within 2% |
| quantile mixed model, one random effect: marginal likelihood (down to an AL scale of 0.001) | piecewise adaptive numerical integration | 1e-12 |
| quantile mixed model: maximum likelihood | Nelder-Mead on the brute-force likelihood | parameters 3e-7, equal likelihood |
| quantile mixed model with a random slope: gradient; 9 vs 25 nodes | finite differences; itself | 1e-8; estimates differ by 0.4% of their SE |
| quantile mixed model SEs (cluster sandwich) | Monte Carlo SD (300 data sets); cluster bootstrap | within 5%; within bootstrap error |
| joint model marginal likelihood (random intercept, piecewise-constant baseline) | direct numerical integration with the exact cumulative hazard | 5e-13 |
| joint model on `pbc2` (value; value and slope) | JMbayes2 `jm` posterior means (B-spline baseline) | association 1.232 vs 1.250; 1.011 / 3.23 vs 1.048 / 3.03 |
| multi-response LMM | glmmTMB on the stacked data with an observation-level [`us()`](https://nateoconnellphd.github.io/omnireg/reference/us.md) term; nlme `lme` with `corSymm` and `varIdent` | log-likelihood equal to 7 digits, estimates 1e-5; 1e-6 |
| multinomial Laplace gradient; block-diagonal version | finite differences; the dense version | 1e-7; 1e-14 |
| Bayesian Cox, multinomial, quantile and nonlinear models: log-posterior gradients | finite differences | relative 1e-6 |
| Bayesian Cox and multinomial with flat priors (n = 2,000) | maximum likelihood estimates and SEs | posterior means within 0.05 SE, posterior SDs within 5% |

## Discrepancy log

Every difference between omnireg and a reference package that exceeds
the tolerance of its comparison, with its cause and how the cause was
established. A new difference found by `tools/validation`, the weekly
validation run (`.github/workflows/validation.yaml`) or a user report is
added here once its cause is known; until then it is an open issue.

Where two packages report different optima of the same likelihood, the
comparison is settled by evaluating each package’s likelihood at both
sets of estimates (`tools/validation/harness.R`) and by checking
omnireg’s projected gradient (in standard-error units) and Hessian at
its solution.

| Comparison | Difference | Cause | How it was established |
|----|----|----|----|
| binomial and Poisson GLMMs vs [`lme4::glmer`](https://rdrr.io/pkg/lme4/man/glmer.html) | omnireg’s log-likelihood is equal or higher, by up to 0.24 | glmer stops early at its default tolerances | both packages’ Laplace deviances agree to 1e-9 at the same parameters once glmer’s inner tolerance is tightened; at its default (1e-7) glmer’s deviance at a point sits up to 1e-3 above the converged value, which an exact per-group Laplace calculation confirms |
| GLMM fixed-effect covariance vs [`lme4::glmer`](https://rdrr.io/pkg/lme4/man/glmer.html) | about 1% | lme4’s covariance comes from an approximate Hessian | omnireg agrees with glmmTMB’s exact Hessian to 1e-7 |
| continuation-ratio model vs glmer on the expanded data | omnireg’s log-likelihood higher by 1e-4 | glmer stops early | the same deviance at the same parameters to 1e-9 |
| multinomial with a random intercept vs glmer (two categories) | 3e-5, omnireg higher | glmer stops early | the same deviance at the same parameters to 1e-9 |
| `homcs()` vs glmmTMB | glmmTMB stops at the correlation boundary rho = -1/3 on the test data | glmmTMB’s parametrization reaches the boundary | omnireg equals lme4’s `(1 \| s) + (1 \| s:f)` to 1e-9 |
| Cox with a random slope vs coxme | omnireg’s integrated likelihood is higher | coxme stops early | an independent Laplace evaluation of the integrated partial likelihood reproduces both packages at their own estimates to 1e-10 |
| Cox with an estimated gamma frailty variance vs `coxph(frailty())` | omnireg’s integrated likelihood is equal or higher | coxph’s outer iterations stop earlier | with the variance fixed, coefficients agree to 1e-8 and SEs to 1e-12 |
| Fine-Gray vs [`cmprsk::crr`](https://rdrr.io/pkg/cmprsk/man/crr.html) | coefficients 3e-4, SEs 0.6% | crr’s convergence criterion and tie handling | omnireg equals `coxph` on survival’s `finegray` data to 1e-14 |
| `varConstPower`, `corRatio`, `corLin`, `corSpher` with a nugget vs [`nlme::gls`](https://rdrr.io/pkg/nlme/man/gls.html) | omnireg finds a higher optimum (for `corSpher`, on macOS arm64 only) | nlme stops at a lower point | the likelihoods agree to 1e-8 at the same parameters |
| nonlinear mixed models vs [`nlme::nlme`](https://rdrr.io/pkg/nlme/man/nlme.html) | log-likelihood 6e-10 to 5e-7, fixed effects 3e-6 | nlme’s default tolerances | agreement with nlme run at tight tolerances |
| ordinal mixed models vs [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) (Laplace) | 3e-6 | clmm’s convergence tolerance | 1e-10 by adaptive quadrature and without random effects |
| nested smooths vs mgcv | REML criterion within 0.01 or better; 2e-6 at the same smoothing parameters in one model with a near-zero `te()` penalty | mgcv’s side constraints and its optimizer near a zero penalty | at the same smoothing parameters the criteria agree to 1e-10 in the other test model |
| corrected covariance of ML GAMs vs `mgcv::vcov(unconditional = TRUE)` | 2% | mgcv takes the fixed effects at the joint mode; omnireg maximizes the Laplace likelihood over them, as glmer | the same model written as scalar random-effect terms agrees to 1e-5 |
| hurdle-model Pearson residuals vs glmmTMB | different values | glmmTMB uses a different variance for hurdle models | omnireg’s fitted values, variance and E\[y \| y \> 0\] equal brute-force sums over the distribution to 1e-10 |
| Dunnett adjustment vs `emmeans(adjust = "mvt")` | p values within 2e-3 | Monte Carlo error of the multivariate t integral in emmeans (mvtnorm) | the differences are within emmeans’s stated Monte Carlo error; where the contrasts’ correlation has a low-rank structure omnireg computes the integral by quadrature, with no Monte Carlo error |
| BCa bootstrap intervals vs [`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html) | 4e-5 on the same replicates (percentile, basic and normal agree to 1e-8) | boot interpolates the BCa order statistics on the normal scale; omnireg uses the type-6 quantile at the adjusted level | both are the BCa interval of Efron (1987) to within the replicate spacing |
| survey-weighted mixed models vs WeMix | SEs differ in the 4th digit | WeMix’s numerical differentiation | omnireg’s sandwich equals the one built from the closed-form pseudo-likelihood by numerical differentiation to 8 digits |
| cross-validation curves vs `cv.glmnet` (Cox, binomial) | within 0.2% | cv.glmnet’s convergence threshold and fold-wise path | omnireg equals refitting each fold to 1e-9 |
| GLM DFBETAS vs [`stats::dfbetas()`](https://rdrr.io/r/stats/influence.measures.html) before R 4.6 | different values for GLMs | R before 4.6 scaled the one-step change with deviance residuals and a leave-one-out dispersion for every family; omnireg uses the definition stats adopted in 4.6 (working residuals; the model’s dispersion where it is fixed) | equal to [`dfbetas()`](https://rdrr.io/r/stats/influence.measures.html) under R 4.6 to 1e-5, and to the one-step formula computed from `glm`’s own pieces under every R version (`tests/testthat/test-diagnostics.R`) |
| binomial and Poisson GLMMs vs `glmer` at its default `tolPwrss` | the Laplace deviances at the same parameters differ by up to 1e-5 | glmer’s inner (PIRLS) iterations stop at a loose tolerance when it evaluates its own objective | at `tolPwrss = 1e-12`, which `tools/validation/harness.R` uses to evaluate glmer’s objective, the two deviances agree to 1e-9 |

#### Properties of the estimators, not differences

These are shared by every implementation of the method and are reported
here because simulation studies show them.

- Laplace estimates of random-effect variances in binary GLMMs with few
  observations per cluster are biased toward zero. With 4 binary
  observations per subject and random intercept and slope SDs of 1 and
  0.5, the Laplace fits of omnireg and glmer agree (log-likelihoods
  within 0.02) and give SDs of 0.68 and 0.10; adaptive quadrature
  (`nAGQ = 9`) gives 0.985 and 0.491, and 12 observations per subject
  reduce the Laplace bias (0.90 and 0.44). Power simulations for such
  designs inherit the bias of the analysis they simulate.
- Wald intervals for treatment effects in cluster-randomized trials with
  10 clusters cover below 95% unless the df are small-sample ones
  (Satterthwaite or Kenward-Roger);
  `tools/benchmarks/bench_simulation.R` reports the coverage of each
  package’s default intervals.

#### Randomized sweep against lme4

`tools/validation/random_sweep.R` fits random mixed models with omnireg
and lme4 and evaluates each package’s objective at both packages’
estimates. In the run of 2026-12-24 (1,000 draws, seed 20261224;
`RESULTS.md`) no draw failed: 448 agree, 471 agree at a boundary, 14
reach the same or a better optimum than lme4 with a flag from
[`reg_convergence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_convergence.md),
18 have separated data, 37 are lme4 errors that omnireg fits, 7 are
models that lme4 stops as not identifiable and omnireg fits with a
warning, 3 could not be cross-evaluated, 1 fails in both packages, and 1
is the open issue below.

- **Fixed by the sweep.** Its first run (development version of
  2026-12-24, before these fixes) found 51 of 1,000 models where lme4
  reached a better optimum, by up to 82 deviance units: random slopes on
  covariates far from zero or on very large or small scales in
  unstructured terms, where the optimizer stopped early, and fits with a
  standard deviation at zero, where the gradient of the deviance in that
  Cholesky diagonal is zero by symmetry and the optimizer stopped at a
  saddle. omnireg now re-optimizes the first kind with the slope
  covariates centered and scaled and restarts the second away from the
  boundary (NEWS, development version).
- **Separated binomial data.** Some random binomial designs separate (a
  covariate or a group predicts the outcome exactly). The likelihood
  then has no finite maximum, both packages climb toward it and stop at
  different points, and neither point is an estimate. omnireg warns
  about separation and
  [`reg_convergence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_convergence.md)
  reports the Hessian as not positive definite; these draws are counted
  apart from the failures.
- **lme4 stops, omnireg fits.** Where lme4 fails with a numerical error
  (PIRLS step-halving, “Downdated VtV is not positive definite”,
  pwrssUpdate) omnireg’s fit is reported with its
  [`reg_convergence()`](https://nateoconnellphd.github.io/omnireg/reference/reg_convergence.md)
  status. Gaussian models in which a random-effect term has as many
  coefficients as there are observations are not identifiable; lme4
  stops with an error and omnireg fits with a warning.
- **Open: ill-conditioned fixed effects in a tiny gaussian model.** Draw
  289 of the first 1,000 (seed 20261224) is a gaussian model with
  crossed grouping factors, n = 10 and a fixed-effects matrix with
  condition number 1e5. omnireg’s REML criterion at its own estimates is
  13.74403 by its engine and 13.74411 by a dense calculation at the same
  parameters (lme4: 13.7441), so the engine’s log-determinant term loses
  about 1e-5 there. The fix is to center the fixed-effect columns inside
  the engine before the REML determinant is formed; until then such a
  model can report a criterion off by about 1e-5.
