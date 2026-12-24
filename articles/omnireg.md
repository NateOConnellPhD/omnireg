# Getting started with omnireg

[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
fits every model in the package. The formula and the family decide the
model; random-effects terms use lme4’s syntax. The fit has the usual
methods ([`summary()`](https://rdrr.io/r/base/summary.html),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html)) and the
package’s own functions for contrasts, effect sizes, diagnostics and
tables.

``` r

library(omnireg)
set.seed(1)
G <- 30
d <- expand.grid(subj = factor(1:G), day = 0:7)
d$trt <- factor(ifelse(as.integer(d$subj) <= G / 2, "control", "active"), levels = c("control", "active"))
u <- rnorm(G, 0, 25); s <- rnorm(G, 0, 6)
d$y <- 250 + 10 * d$day + 5 * d$day * (d$trt == "active") + u[d$subj] + s[d$subj] * d$day + rnorm(nrow(d), 0, 20)
```

## A linear mixed model

``` r

fit <- reg(y ~ day * trt + (day | subj), d)
summary(fit)                     # REML, Satterthwaite df
#> Linear mixed model fit by REML [omnireg]
#> Formula: y ~ day * trt + (day | subj)
#> REML criterion 2220.99 | logLik -1110.50 | AIC 2236.99 | BIC 2264.84 | n = 240 | groups: subj 30
#> 
#> Random effects (Wald 95% CIs on the log-SD / atanh-correlation scale)
#>     Group              Term      Estimate   Lower  Upper
#>      subj       (Intercept)   SD  19.5200 13.2000 28.870
#>      subj               day   SD   4.0570  2.6280  6.263
#>      subj (Intercept) , day Corr   0.4459 -0.3256  0.861
#>  Residual                     SD  21.0100 18.9500 23.300
#> 
#> Fixed effects (Satterthwaite df; model-based SE; 95% CI)
#>               Estimate    SE   df      t       p   Lower   Upper
#> (Intercept)   252.3000 6.137 28.0 41.105 < 1e-04 239.700 264.800
#> day            10.4000 1.341 28.0  7.758 < 1e-04   7.657  13.150
#> trtactive       0.4453 8.679 28.0  0.051 0.95945 -17.330  18.220
#> day:trtactive   5.7120 1.896 28.0  3.012 0.00545   1.827   9.597
#> 
#> R-squared (Nakagawa): marginal 0.442, conditional 0.819; ICC subj 0.675
#> Convergence: converged (largest gradient x SE 3e-06; smallest eigenvalue of the scaled Hessian 0.34)
anova(fit, ddf = "Kenward-Roger")
#> Type III tests of fixed effects (Kenward-Roger df)
#>         NumDF DenDF        F       p
#> day         1 28.00 195.5563 < 1e-04
#> trt         1 28.00   0.0026 0.95945
#> day:trt     1 28.00   9.0721 0.00545
```

Slopes by group and their difference, with the df method of the fit:

``` r

reg_slopes(fit, "day", by = "trt")
#> Estimated slope of day (link scale; Satterthwaite df; 95% CI)
#>      trt estimate std.error   df conf.low conf.high statistic p.value
#>  control    10.40     1.341 28.0    7.657     13.15     7.758  <1e-04
#>   active    16.12     1.341 28.0   13.370     18.86    12.020  <1e-04
```

Marginal means, simple effects and interaction contrasts come from
[`effects()`](https://rdrr.io/r/stats/effects.html):

``` r

e <- effects(fit, ~ trt, at = list(day = c(0, 7)))
e
#> Marginal means (link scale; Satterthwaite df; 95% CI)
#>      trt estimate std.error   df conf.low conf.high statistic p.value
#>  control    288.7     7.682 28.0    272.9     304.4     37.58  <1e-04
#>   active    309.1     7.682 28.0    293.4     324.9     40.24  <1e-04
#> 
#> Contrasts (link scale; p and CI adjusted: none)
#>          contrast estimate std.error   df statistic p.value conf.low conf.high
#>  control - active   -20.44     10.86 28.0    -1.881  0.0704   -42.69     1.815
```

## Generalized and other families

``` r

d$event <- rbinom(nrow(d), 1, plogis(-3 + 0.01 * d$y))
g <- reg(event ~ day + trt + (1 | subj), d, family = binomial())
summary(g)
#> Generalized linear mixed model (binomial, logit link), Laplace approximation [omnireg]
#> Formula: event ~ day + trt + (1 | subj)
#> deviance 318.36 | logLik -159.18 | AIC 326.36 | BIC 340.28 | n = 240 | groups: subj 30
#> 
#> Random effects (Wald 95% CIs on the log-SD / atanh-correlation scale)
#>  Group        Term    Estimate Lower Upper
#>   subj (Intercept) SD        0    NA    NA
#> 
#> Fixed effects (z tests; model-based SE; 95% CI)
#>             Estimate      SE      z       p     Lower   Upper
#> (Intercept)  -0.8651 0.28360 -3.051 0.00228 -1.421000 -0.3094
#> day           0.1872 0.05912  3.167 0.00154  0.071360  0.3031
#> trtactive     0.5258 0.26650  1.973 0.04850  0.003462  1.0480
#> 
#> Note: singular fit (boundary estimate): subj: the SD of (Intercept) is zero 
#> 
#> R-squared (Nakagawa): marginal 0.072, conditional 0.072; ICC subj 0.000
#> Convergence: converged on the boundary (largest gradient x SE 3.3e-06; smallest eigenvalue of the scaled Hessian 0.14)
reg_avg_comparisons(g, variables = "trt", comparison = "ratio")   # g-computation risk ratio
#> Average comparisons (ratio; tests against 1) (response scale; delta-method SE) [omnireg]
#>  term         contrast estimate std.error statistic p.value conf.low conf.high
#>   trt active / control    1.278    0.1598     1.738  0.0822   0.9646     1.591
```

Counts with overdispersion, ordinal outcomes, multinomial outcomes,
quantiles and censored data use the same call with another family:
[`nbinom2()`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md),
[`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md),
[`multinomial()`](https://nateoconnellphd.github.io/omnireg/reference/multinomial.md),
`quantile_family(tau)`, `aft("weibull")`, and a
[`Surv()`](https://nateoconnellphd.github.io/omnireg/reference/Surv.md)
response gives a Cox model.
[`?reg_families`](https://nateoconnellphd.github.io/omnireg/reference/reg_families.md)
lists them.

## Diagnostics and tables

``` r

reg_check(fit)
```

![](omnireg_files/figure-html/unnamed-chunk-6-1.png)

``` r

reg_table(fit, g, format = "markdown")
```

| Predictors | Estimates | 95% CI | p | Odds Ratios | 95% CI | p |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|
| (Intercept) | 252.27 | 239.70 – 264.84 | \<0.001 | 0.42 | 0.24 – 0.73 | 0.002 |
| day | 10.40 | 7.66 – 13.15 | \<0.001 | 1.21 | 1.07 – 1.35 | 0.002 |
| trtactive | 0.45 | -17.33 – 18.22 | 0.959 | 1.69 | 1.00 – 2.85 | 0.049 |
| day:trtactive | 5.71 | 1.83 – 9.60 | 0.005 |  |  |  |
| σ² | 441.48 |  |  |  |  |  |
| τ₀₀ subj | 381.01 |  |  | 0.00 |  |  |
| τ₁₁ subj.day | 16.46 |  |  |  |  |  |
| ρ₀₁ subj | 0.45 |  |  |  |  |  |
| ICC | 0.67 |  |  | 0.00 |  |  |
| N subj | 30 |  |  | 30 |  |  |
| Observations | 240 |  |  | 240 |  |  |
| Marginal R² / Conditional R² | 0.442 / 0.819 |  |  | 0.072 / 0.072 |  |  |
| AIC | 2236.99 |  |  | 326.36 |  |  |

## Speed and threads

The fitting engine is C++. Loops over observations in generalized mixed
models, the joint-model and quantile-mixed-model likelihoods and the
standardized survival influence functions use `options(omnireg.threads)`
threads (default: the physical cores). Results do not depend on the
number of threads. Refits (bootstrap, power simulation, cluster-deletion
influence, multiple Bayesian chains) run in parallel under a `future`
plan, e.g. `future::plan("multisession")`.
