# Survival, causal inference and mediation

``` r

library(omnireg)
lung <- survival::lung
lung <- na.omit(lung[, c("time", "status", "age", "sex", "ph.ecog")])
lung$sex <- factor(lung$sex, labels = c("M", "F"))
```

## Cox models and what follows them

``` r

cx <- reg(Surv(time, status) ~ age + sex + ph.ecog, lung)
summary(cx)
#> Cox proportional hazards model (efron ties) [omnireg]
#> Formula: Surv(time, status) ~ age + sex + ph.ecog
#> n = 227, events = 164 | partial logLik -729.23 | AIC 1464.46
#> 
#> Coefficients (z tests; model-based SE; 95% CI for the hazard ratio)
#>           log HR       SE     HR      z        p  Lower  Upper
#> age      0.01107 0.009267 1.0110  1.194 0.232416 0.9929 1.0300
#> sexF    -0.55260 0.167700 0.5754 -3.294 0.000986 0.4142 0.7994
#> ph.ecog  0.46370 0.113600 1.5900  4.083  < 1e-04 1.2730 1.9860
#> 
#> Concordance 0.637 | likelihood ratio 30.50 on 3 df, p = <1e-04 | Wald 29.93, p = <1e-04 | score 30.50, p = <1e-04
reg_zph(cx)
#> Test of proportional hazards (score test, km transform of time)
#>         chisq df     p
#> age     0.188  1 0.665
#> sex     2.305  1 0.129
#> ph.ecog 2.054  1 0.152
#> GLOBAL  4.464  3 0.216
```

Survival and restricted mean survival time standardized over the
covariates (g-computation), with influence-function standard errors that
include the uncertainty of the Cox model:

``` r

reg_surv_ate(cx, treatment = "sex", times = c(180, 365), tau = 500)
#> Adjusted (g-computation) estimates from a Cox model for sex; influence-function SEs, 95% CIs
#> 
#> Survival and risk:
#>  treatment time survival   risk std.error conf.low conf.high
#>          M  180   0.6744 0.3256   0.03680   0.2535    0.3978
#>          M  365   0.3374 0.6626   0.04120   0.5818    0.7433
#>          F  180   0.7950 0.2050   0.02965   0.1469    0.2631
#>          F  365   0.5249 0.4751   0.04695   0.3831    0.5671
#> 
#> Contrasts:
#>  contrast time         measure estimate std.error conf.low conf.high  p.value
#>    F vs M  180 risk difference  -0.1206   0.03561  -0.1904  -0.05084 0.000705
#>    F vs M  365 risk difference  -0.1874   0.05365  -0.2926  -0.08227 0.000477
#>    F vs M  180      risk ratio   0.6295   0.08731   0.4797   0.82610 0.000847
#>    F vs M  365      risk ratio   0.7171   0.07307   0.5873   0.87560 0.001100
#> 
#> Restricted mean survival time up to 500:
#>  treatment  rmst std.error conf.low conf.high
#>          M 285.5     13.92    258.2     312.8
#>          F 350.9     14.77    322.0     379.9
#> 
#> RMST contrasts:
#>  contrast         measure estimate std.error conf.low conf.high  p.value
#>    F vs M RMST difference   65.380  18.73000   28.670   102.100 0.000482
#>    F vs M      RMST ratio    1.229   0.07311    1.094     1.381 0.000528
```

Unadjusted restricted mean survival time, time-dependent accuracy, and
parametric alternatives:

``` r

reg_rmst(Surv(time, status) ~ sex, lung, tau = 500)
#> Restricted mean survival time up to tau = 500 (Kaplan-Meier; 95% CI)
#> 
#>  group  rmst    se conf.low conf.high  rmtl rmtl.conf.low rmtl.conf.high
#>      M 280.3 14.38    252.1     308.5 219.7         191.5          247.9
#>      F 360.9 16.80    328.0     393.8 139.1         106.2          172.0
#> 
#>  contrast         measure estimate conf.low conf.high  p.value
#>    F vs M RMST difference   80.630  37.2900  124.0000 0.000266
#>    F vs M      RMST ratio    1.288   1.1240    1.4750 0.000262
#>    F vs M      RMTL ratio    0.633   0.4836    0.8286 0.000874
reg_td_accuracy(cx, times = c(180, 365))
#> Time-dependent accuracy (IPCW, Kaplan-Meier censoring) 
#>  time    AUC  Brier Brier_null     IPA
#>   180 0.6980 0.1787     0.1994 0.10410
#>   365 0.6474 0.2256     0.2421 0.06812
rp <- reg(Surv(time, status) ~ age + sex, lung, family = flexsurv_rp(k = 2))
summary(rp)
#> Flexible parametric survival model (Royston-Parmar, hazard scale, 2 internal knots) [omnireg]
#> Formula: Surv(time, status) ~ age + sex
#> deviance 2280.35 | logLik -1140.18 | AIC 2292.35 | BIC 2312.90 | n = 227
#> 
#> Fixed effects (z tests; model-based SE; 95% CI)
#>      Estimate       SE      z       p     Lower   Upper
#> age   0.01642 0.009225  1.780 0.07509 -0.001661  0.0345
#> sexF -0.50260 0.167400 -3.002 0.00268 -0.830700 -0.1745
#> 
#> Baseline spline in log time (hazard scale; knots at log t = 1.609, 5.124, 5.826, 6.783)
#>        Estimate     SE      z        p    Lower   Upper
#> gamma0  -7.7020 1.2980 -5.933  < 1e-04 -10.2500 -5.1570
#> gamma1   1.0060 0.2943  3.419 0.000628   0.4295  1.5830
#> gamma2  -0.1073 0.1312 -0.818 0.413571  -0.3645  0.1499
#> gamma3   0.1311 0.1875  0.699 0.484473  -0.2364  0.4985
```

Competing risks: cumulative incidence by group with Gray’s test.

``` r

set.seed(2)
cr <- data.frame(t = rexp(300), cause = sample(0:2, 300, TRUE, prob = c(0.2, 0.5, 0.3)), g = factor(rep(c("a", "b"), 150)))
reg_cif(Surv(t, cause) ~ g, cr)
#> Cumulative incidence (Aalen-Johansen) with Gray's variance
#> 
#> Gray's test (rho = 0):
#>  cause statistic df p.value
#>      1    0.7825  1   0.376
#>      2    0.1719  1   0.678
#> 
#> Estimates at quartiles of follow-up:
#>  group cause t=0.291 t=0.682 t=1.29
#>      a     1  0.1292  0.2692 0.4242
#>      b     1  0.0896  0.2379 0.3619
#>      a     2  0.0951  0.1586 0.2475
#>      b     2  0.0885  0.1655 0.2639
```

## Propensity-score weighting and doubly robust estimates

[`reg_ipw()`](https://nateoconnellphd.github.io/omnireg/reference/reg_ipw.md)
fits the propensity model, forms the weights for the estimand and fits
the weighted outcome model; the standard errors stack both sets of
estimating equations, so they account for the estimated propensity
score.

``` r

set.seed(3); n <- 800
cd <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4))
cd$a <- rbinom(n, 1, plogis(-0.3 + 0.8 * cd$x1 + 0.5 * cd$x2))
cd$y <- 1 + 0.5 * cd$a + 0.7 * cd$x1 - 0.4 * cd$x2 + rnorm(n)
reg_ipw(y ~ a, a ~ x1 + x2, cd, estimand = "ATE")
#> Inverse probability weighting (ATE): propensity model a ~ x1 + x2; M-estimation SEs that include the propensity model
#> Effective sample size: treated 315.7, control 369.0 | largest weight: treated 6.80, control 7.86
#> 
#> Linear model [omnireg]
#> Formula: y ~ a
#> deviance 2596.31 | logLik -1298.16 | AIC 2602.31 | BIC 2616.37 | n = 800
#> 
#> Residual standard deviation (Wald 95% CI on the log scale)
#>     Group Term    Estimate Lower Upper
#>  Residual      SD     1.67  1.59 1.754
#> 
#> Fixed effects (z tests; M-estimation SE including the propensity model; 95% CI)
#>             Estimate      SE      z      p  Lower  Upper
#> (Intercept)   0.8131 0.05910 13.757 <1e-04 0.6972 0.9289
#> a             0.4697 0.07797  6.024 <1e-04 0.3169 0.6226
reg_aipw(y ~ x1 + x2, a ~ x1 + x2, cd)
#> Augmented IPW (doubly robust) estimate of the ATE; influence-function SEs; n = 800
#> 
#>      arm   mean std.error
#>  treated 1.2550   0.06038
#>  control 0.8348   0.05723
#> 
#>     measure estimate std.error conf.low conf.high p.value
#>  difference   0.4201   0.07611    0.271    0.5693  <1e-04
reg_evalue(1.8, 1.3, 2.5, type = "HR")
#> E-value (HR converted to the risk-ratio scale: estimate 1.5, lower 1.2, upper 1.88)
#>   point estimate: 2.367
#>   confidence limit: 1.688
```

## Mediation

Natural direct and indirect effects from a mediator model and an outcome
model, with an exposure-mediator interaction:

``` r

set.seed(5)
dm <- data.frame(t = rbinom(600, 1, 0.5), c = rnorm(600))
dm$m <- 0.5 + 0.8 * dm$t + 0.3 * dm$c + rnorm(600)
dm$y <- rbinom(600, 1, plogis(-1 + 0.4 * dm$t + 0.5 * dm$m + 0.2 * dm$t * dm$m))
fm <- reg(m ~ t + c, dm)
fy <- reg(y ~ t * m + c, dm, family = binomial())
reg_mediate(fm, fy, "t", m_cde = 0)
#> Causal mediation: t -> m -> outcome; t = 1 vs 0
#> Gaussian mediator; outcome mean (logit link); differences; 95% CI (delta method); 600 rows
#> 
#>                                 Effect Estimate      SE     Lower  Upper
#>  Indirect effect (treated) [total NIE]  0.13270 0.02411  0.085480 0.1800
#>   Indirect effect (control) [pure NIE]  0.07948 0.02424  0.031970 0.1270
#>     Direct effect (control) [pure NDE]  0.08510 0.04279  0.001234 0.1690
#>    Direct effect (treated) [total NDE]  0.13830 0.04609  0.048020 0.2287
#>                           Total effect  0.21780 0.03934  0.140700 0.2949
#>                    Proportion mediated  0.60930 0.14330  0.328500 0.8902
#>       Controlled direct effect (m = 0)  0.04550 0.05451 -0.061350 0.1523
#>        p
#>  < 1e-04
#>  0.00104
#>  0.04672
#>  0.00268
#>  < 1e-04
#>         
#>  0.40393
reg_mediate(fm, fy, "t", scale = "odds ratio")
#> Causal mediation: t -> m -> outcome; t = 1 vs 0
#> Gaussian mediator; outcome mean (logit link); odds ratios; 95% CI (delta method); 600 rows
#> 
#>                                 Effect Estimate     SE  Lower  Upper        p
#>  Indirect effect (treated) [total NIE]   1.7110 0.1711 1.4060 2.0810  < 1e-04
#>   Indirect effect (control) [pure NIE]   1.4180 0.1441 1.1620 1.7310 0.000582
#>     Direct effect (control) [pure NDE]   1.4520 0.2703 1.0080 2.0910 0.045123
#>    Direct effect (treated) [total NDE]   1.7510 0.3331 1.2060 2.5430 0.003215
#>                           Total effect   2.4840 0.4211 1.7820 3.4630  < 1e-04
#>                    Proportion mediated   0.6954 0.1184 0.4634 0.9274
```

## Joint longitudinal-survival models

``` r

set.seed(4); N <- 150
b0 <- rnorm(N, 0, 0.8); trt <- rbinom(N, 1, 0.5)
lam <- 0.05 * exp(0.4 * trt + 0.6 * (1 + b0)); gg <- 0.18
Tev <- log(1 - log(runif(N)) * gg / lam) / gg; Cn <- runif(N, 2, 10)
Tm <- pmin(Tev, Cn); st <- as.numeric(Tev <= Cn)
long <- do.call(rbind, lapply(1:N, function(i) { tt <- seq(0, Tm[i], by = 0.5)
  data.frame(id = i, t = tt, y = 1 + 0.3 * tt + b0[i] + rnorm(length(tt), 0, 0.5)) }))
long$id <- factor(long$id)
lf <- reg(y ~ t + (1 | id), long)
reg_joint(lf, Surv(Tm, st) ~ trt, data.frame(id = 1:N, Tm, st, trt), id = "id", time = "t")
#> Joint model of a longitudinal marker and a time to event [omnireg]
#> 150 subjects, 1260 measurements, 94 events | logLik -1357.280 | AIC 2740.56
#> Association: value; baseline hazard: piecewise constant (7 intervals); 15-point adaptive Gauss-Hermite rule per random effect
#> 
#> Longitudinal process:
#>         term estimate std.error conf.low conf.high p.value
#>  (Intercept)   1.0160  0.063840   0.8905    1.1410  <1e-04
#>            t   0.3031  0.008081   0.2872    0.3189  <1e-04
#> Residual SD 0.4948; random-effects SD (Intercept) 0.7288
#> 
#> Event process (log hazard ratios):
#>                 term estimate std.error conf.low conf.high  p.value
#>                  trt   0.5719    0.2104   0.1596    0.9842 0.006558
#>  Association (value)   0.5714    0.1515   0.2745    0.8683 0.000162
```
