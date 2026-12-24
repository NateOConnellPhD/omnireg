# Bayesian fits

`method = "bayes"` samples the posterior of the model
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
would fit by likelihood, with the No-U-Turn sampler. Chains are short
here to keep the vignette quick; use the defaults (4 chains, 2,000
iterations) in practice.

``` r

library(omnireg)
set.seed(1); G <- 20
d <- data.frame(g = factor(rep(1:G, each = 8)), x = rnorm(G * 8))
d$y <- 1 + 0.5 * d$x + rnorm(G, 0, 0.8)[d$g] + rnorm(G * 8, 0, 0.6)
b <- reg(y ~ x + (1 | g), d, method = "bayes", chains = 2, iter = 1000, seed = 1,
         prior = reg_prior(b = "normal(0, 5)", sd = "half_cauchy(0, 2)"))
#> Warning in fit_bayes(fit0, prior, chains = chains, iter = iter, warmup =
#> warmup, : R-hat above 1.01 for sd(g: (Intercept)); run longer chains
b
#> Bayesian linear mixed model [omnireg]
#> Formula: y ~ x + (1 | g)
#> NUTS: 2 chains x 1000 iterations (500 warmup), 1000 draws | 0.1 s | fixed and random effects integrated out analytically, then drawn exactly
#> Priors: b normal(0, 5) | SDs half_cauchy(0, 2) | sigma uniform | cor lkj(1)
#> 
#> Posterior summary (95% equal-tailed intervals)
#>                      Mean      SD Median  Lower  Upper  Rhat ESS_bulk ESS_tail
#> (Intercept)        1.4090 0.18840 1.4070 1.0340 1.7870 1.000      956      850
#> x                  0.4706 0.05762 0.4722 0.3514 0.5833 1.001      899      940
#> sigma              0.6144 0.03717 0.6114 0.5467 0.6909 1.001      729      484
#> sd(g: (Intercept)) 0.8009 0.15040 0.7786 0.5744 1.1400 1.015      888      602
#> 
#> Divergences 0 | max treedepth hits 0 | E-BFMI 1.15, 1.16
```

``` r

effects(b, ~ x, at = list(x = c(-1, 1)))
#> Estimated slope of x (link scale; asymptotic df; 95% CI)
#>  estimate std.error conf.low conf.high statistic p.value
#>    0.4706   0.05762   0.3577    0.5835     8.168  <1e-04
reg_mcmc_plot(b, "trace")
```

![](bayesian_files/figure-html/unnamed-chunk-2-1.png)

Cox, multinomial and quantile models sample their own likelihoods with
the random effects non-centred;
[`reg_bayes()`](https://nateoconnellphd.github.io/omnireg/reference/reg_bayes.md)
refits a likelihood fit of these types, nonlinear models from
[`reg_nl()`](https://nateoconnellphd.github.io/omnireg/reference/reg_nl.md)
included.

``` r

lung <- na.omit(survival::lung[, c("time", "status", "age", "sex")])
reg(Surv(time, status) ~ age + sex, lung, method = "bayes", chains = 2, iter = 1000, seed = 2)
#> Cox proportional hazards model (efron ties): Bayesian fit by NUTS [omnireg]
#> Formula: Surv(time, status) ~ age + sex
#> NUTS: 2 chains x 1000 iterations (500 warmup), 1000 draws | 0.2 s | random effects sampled (non-centred)
#> Priors: b flat | SDs uniform | cor lkj(1)
#> 
#> Posterior summary (95% equal-tailed intervals)
#>         Mean       SD   Median     Lower    Upper  Rhat ESS_bulk ESS_tail
#> age  0.01713 0.009342  0.01711 -0.001684  0.03602 1.004      730      523
#> sex -0.50980 0.155800 -0.50540 -0.815200 -0.21220 1.006      780      659
#> 
#> Divergences 0 | max treedepth hits 0 | E-BFMI 1.10, 1.24
```

The quantile fits use the asymmetric Laplace working likelihood; their
posterior SDs do not describe the sampling variability of a quantile
estimate, so use the likelihood fit’s sandwich or bootstrap standard
errors for inference on the quantile.
