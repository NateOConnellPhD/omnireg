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
b
#> Bayesian linear mixed model [omnireg]
#> Formula: y ~ x + (1 | g)
#> NUTS: 2 chains x 1000 iterations (500 warmup), 1000 draws | 0.2 s | fixed and random effects integrated out analytically, then drawn exactly
#> Priors: b normal(0, 5) | SDs half_cauchy(0, 2) | sigma uniform | cor lkj(1)
#> 
#> Posterior summary (95% equal-tailed intervals)
#>                      Mean      SD Median  Lower  Upper  Rhat ESS_bulk ESS_tail
#> (Intercept)        1.4110 0.18680 1.4110 1.0390 1.7930 1.000     1095      978
#> x                  0.4674 0.05648 0.4652 0.3637 0.5830 0.999      908      948
#> sigma              0.6162 0.03922 0.6142 0.5477 0.6996 1.001      719      348
#> sd(g: (Intercept)) 0.8104 0.15220 0.7905 0.5672 1.1570 1.002      840      564
#> 
#> Divergences 0 | max treedepth hits 0 | E-BFMI 1.12, 0.99
```

``` r

effects(b, ~ x, at = list(x = c(-1, 1)))
#> Estimated slope of x (link scale; asymptotic df; 95% CI)
#>  estimate std.error conf.low conf.high statistic p.value
#>    0.4674   0.05648   0.3566    0.5781     8.274  <1e-04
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
#> Warning in reg_bayes(f0, if (is.null(prior)) reg_prior() else prior, chains, :
#> R-hat above 1.01 for sex; run longer chains
#> Cox proportional hazards model (efron ties): Bayesian fit by NUTS [omnireg]
#> Formula: Surv(time, status) ~ age + sex
#> NUTS: 2 chains x 1000 iterations (500 warmup), 1000 draws | 0.1 s | random effects sampled (non-centred)
#> Priors: b flat | SDs uniform | cor lkj(1)
#> 
#> Posterior summary (95% equal-tailed intervals)
#>         Mean       SD  Median     Lower    Upper  Rhat ESS_bulk ESS_tail
#> age  0.01691 0.009167  0.0174 -0.001585  0.03416 1.005     1085      740
#> sex -0.51780 0.165600 -0.5134 -0.837000 -0.19540 1.012      966      654
#> 
#> Divergences 0 | max treedepth hits 0 | E-BFMI 1.02, 1.07
```

The quantile fits use the asymmetric Laplace working likelihood; their
posterior SDs do not describe the sampling variability of a quantile
estimate, so use the likelihood fit’s sandwich or bootstrap standard
errors for inference on the quantile.
