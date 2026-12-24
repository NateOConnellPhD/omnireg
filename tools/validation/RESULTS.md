# Validation results

Run 2026-12-24 on Ubuntu 24.04.5 LTS with R 4.5.3, omnireg 1.0.0.9000, lme4 2.0.6, glmmTMB 1.1.14, nlme 3.1.170. Each row is a script of `tools/validation`;
"failed of checks" counts the comparisons outside their tolerance. Known differences, and why they arise, are in
the discrepancy log below. The weekly GitHub Actions run repeats these scripts; its job summary has the latest numbers.

| script | failed of checks | minutes |
|---|---|---|
| `ref_datasets.R` | 0 of 10  |  |
| `invariance.R` | 0 of 23  |  |
| `boundary.R` | 0 of 10  |  |
| `glm_numerics.R` | 0 of 20  |  |
| `covstruct_nlme.R` | 0 of 24  |  |
| `design.R` | 0 of 25  |  |
| `inference.R` | 0 of 66  |  |
| `predict_simulate.R` | 0 of 20  |  |
| `optimizer.R` | 0 of 13  |  |
| `output_consistency.R` | 0 of 29  |  |
| `survey_mixed.R` | 0 of 9  |  |
| `random_sweep.R` (1000 random models) | 0 of 1000 | 5.0 |

### Randomized sweep

```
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

```

### Simulation with known truth (300 replicates)

```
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
```
