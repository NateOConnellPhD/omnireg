# Causal mediation analysis

Natural direct and indirect effects of a treatment through one or
several mediators, from fitted mediator models and a fitted outcome
model, by the mediation formula (Pearl 2001; Imai, Keele and Tingley
2010; VanderWeele 2015): the mean potential outcome \\E\[Y(a, M_1(a_1),
\ldots, M_K(a_K))\]\\ is integrated exactly over the mediators' fitted
distributions given the covariates of each row (Gaussian mediators by
Gauss-Hermite rules, binary and ordinal mediators by their categories,
Poisson and negative binomial mediators by their probabilities), then
averaged over the rows (or set at covariate values with `at`). No Monte
Carlo error enters the estimates. With linear models the estimates are
VanderWeele's closed forms and, with one mediator and no interaction,
the delta-method SE of the indirect effect is Sobel's.

## Usage

``` r
reg_mediate(
  mediator,
  outcome,
  treatment,
  a = NULL,
  a_star = NULL,
  m_cde = NULL,
  at = NULL,
  compare = FALSE,
  scale = c("difference", "ratio", "odds ratio"),
  ci = c("delta", "sims", "boot"),
  sims = 1000,
  B = 1000,
  boot_type = c("percentile", "bca"),
  cluster = NULL,
  level = 0.95,
  weights = NULL,
  nodes = "auto",
  random = c("conditional", "marginal"),
  time = NULL,
  outcome_level = NULL,
  seed = NULL,
  population = TRUE,
  estimand = c("natural", "interventional"),
  confounders = NULL
)
```

## Arguments

- mediator:

  fitted mediator model
  ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)),
  or a list of them in causal order; each response is a plain variable

- outcome:

  fitted outcome model
  ([`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md))
  containing the mediators and the treatment

- treatment:

  name of the treatment variable

- a, a_star:

  treatment and reference values (defaults: 1 and 0, or the second and
  first factor levels); `a` may be a vector (contrasts of several
  treatment values against `a_star`, e.g. for a continuous treatment)

- m_cde:

  mediator values for controlled direct effects: a vector (one mediator)
  or a named list of vectors of equal length (several)

- at:

  named list of covariate values to condition on (default: average over
  the data), or a list of such lists (effects at each setting: moderated
  mediation)

- compare:

  with several `at` settings, also give each effect's difference from
  the first setting

- scale:

  "difference", "ratio" (risk or rate ratio) or "odds ratio" (binary
  outcomes)

- ci:

  "delta", "sims" or "boot"

- sims, B:

  number of parameter draws or bootstrap samples

- boot_type:

  "percentile" or "bca"

- cluster:

  optional cluster variable (name or vector) for the bootstrap: whole
  clusters are resampled

- level:

  confidence level

- weights:

  optional weights for averaging over the rows (e.g. survey weights)

- nodes:

  Gauss-Hermite nodes for Gaussian mediators and integrated random
  effects; "auto" takes the fewest that agree with a rule of twice as
  many to 1e-10

- random:

  "conditional" or "marginal" treatment of random effects (see Models)

- time:

  time at which survival probabilities are compared (Cox and AFT
  outcomes)

- outcome_level:

  ordinal outcomes: the effects concern P(Y \>= outcome_level) (default:
  the highest level)

- seed:

  random seed for `sims` and `boot`

- population:

  include the sampling variability of the covariate distribution the
  effects average over (as the bootstrap does); FALSE gives intervals
  conditional on the observed covariates (as
  [`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html))

- estimand:

  "natural" (default) or "interventional" (see the section)

- confounders:

  for interventional effects: fitted models of mediator-outcome
  confounders affected by treatment (one or a list, in causal order)

## Value

an object of class `"reg_mediate"`: `effects` (table), `estimates`,
`potential` (mean potential outcomes), and the settings.

## Effects

For a contrast of treatment values `a` against `a_star` (mediation
package names in brackets): the indirect effect under treatment (total
NIE, ACME treated), under control (pure NIE, ACME control), the direct
effect under control (pure NDE, ADE control) and under treatment (total
NDE, ADE treated), the total effect, the proportion mediated (total NIE
/ TE; on ratio scales VanderWeele's RR_NDE (RR_NIE - 1) / (RR_TE - 1)),
and controlled direct effects at the mediator values `m_cde`. With
several mediators these are joint effects through all of them, and the
joint indirect effect is split along the causal order given by the list
(VanderWeele and Vansteelandt 2014; Daniel et al. 2015): the part
through mediator j is the change in the outcome when mediator j and
those after it are drawn under `a` instead of `a_star`, those before it
under `a_star`; it includes the paths from mediator j through later
mediators. Mediators that do not depend on one another (parallel
mediators) are drawn independently given treatment and covariates: their
residuals are assumed independent.

## Models

Mediators: Gaussian (identity link), binary (numeric 0/1 or a two-level
factor; any link), Poisson, negative binomial (`nbinom2`) and ordinal
([`cumulative()`](https://nateoconnellphd.github.io/omnireg/reference/cumulative.md))
models; a mediator's model may contain earlier mediators. Outcomes:
Gaussian, binomial, Poisson, negative binomial, Gamma, beta and other
GLM families (identity, logit, probit, cloglog, log or inverse link),
ordinal outcomes (effects on the probability of a category at or above
`outcome_level`), Cox models (effects on the survival probability at
`time`) and AFT models
([`aft()`](https://nateoconnellphd.github.io/omnireg/reference/aft.md):
survival probability at `time`, or mean log time when `time` is missing,
whose differences are log time ratios). Each model must be linear in
each mediator (products of mediators and interactions with treatment and
covariates are fine). Any model may have random effects (LMM, GLMM):
`random = "conditional"` adds each row's predicted random effects,
`random = "marginal"` integrates them over their fitted normal
distribution (the effect for a new cluster).

## Intervals

`ci = "delta"`: delta method in all model parameters (and, with
`population = TRUE`, the sampling of the covariate distribution the
effects average over). `"sims"`: quasi-Bayesian draws of the parameters
(King, Tomz and Wittenberg 2000; as
[`mediation::mediate()`](https://rdrr.io/pkg/mediation/man/mediate.html)).
`"boot"`: nonparametric bootstrap refits of every model, percentile or
BCa (`boot_type`; acceleration from a jackknife: delete one row up to
200 rows or one cluster, else 100 delete-a-group blocks), resampling
whole clusters with `cluster`.

The identification assumptions (no unmeasured treatment-outcome,
mediator-outcome or treatment-mediator confounding, and no
mediator-outcome confounder affected by treatment) cannot be tested;
[`reg_medsens()`](https://nateoconnellphd.github.io/omnireg/reference/reg_medsens.md)
gives the sensitivity analysis of Imai, Keele and Yamamoto (2010).

## Interventional effects

`estimand = "interventional"` gives interventional (randomized-analogue)
effects (VanderWeele, Vansteelandt and Robins 2014; Vansteelandt and
Daniel 2017): the mediators are set to random draws from their
distribution given treatment and covariates, so they stay identified
when a mediator-outcome confounder is affected by treatment. Give each
such confounder's fitted model in `confounders` (its draws follow the
outcome's treatment, independently of the mediators'); the mediator
models must not contain them (they are the mediators' distributions
given treatment and covariates). Effects: the interventional indirect
effect (joint, through all mediators) and direct effect, each in the
treated and control versions, the overall effect (their sum) and the
proportion mediated; with several mediators, the indirect effect through
each mediator (the mediators drawn independently from their marginal
distributions, those before it under `a`, those after it under `a_star`)
and through the mediators' mutual dependence (the joint indirect effect
minus their sum). The mediators may be correlated through a mediator
model that contains earlier mediators; the marginal distributions then
integrate over separate draws of those mediators. Integration is exact,
as for natural effects, and all interval types apply. Without
confounders and with one mediator the interventional effects are the
natural effects.

## Lifecycle

Natural effects are stable (validated against mediation's `mediate()`).
The interventional effects (`estimand = "interventional"`) are
experimental: validated against the natural effects where they coincide
(no exposure-induced confounder) and against closed forms for linear
models with an exposure-induced confounder and two mediators; their
interface may change.

## References

Imai, K., Keele, L. and Tingley, D. (2010). A general approach to causal
mediation analysis. Psychological Methods 15, 309-334. Imai, K., Keele,
L. and Yamamoto, T. (2010). Identification, inference and sensitivity
analysis for causal mediation effects. Statistical Science 25, 51-71.
VanderWeele, T. J. (2015). Explanation in Causal Inference. Oxford
University Press. VanderWeele, T. J. and Vansteelandt, S. (2014).
Mediation analysis with multiple mediators. Epidemiologic Methods 2,
95-115. Daniel, R. M., De Stavola, B. L., Cousens, S. N. and
Vansteelandt, S. (2015). Causal mediation analysis with multiple
mediators. Biometrics 71, 1-14. Tingley, D. et al. (2014). mediation: R
package for causal mediation analysis. JSS 59(5).

## Examples

``` r
set.seed(1); n <- 400
d <- data.frame(x = rnorm(n), t = rbinom(n, 1, 0.5))
d$m <- 0.5 + 0.8 * d$t + 0.4 * d$x + rnorm(n)
d$y <- rbinom(n, 1, plogis(-1 + 0.4 * d$t + 0.6 * d$m + 0.2 * d$x))
fm <- reg(m ~ t + x, d); fy <- reg(y ~ t * m + x, d, family = binomial)
reg_mediate(fm, fy, "t")
#> Causal mediation: t -> m -> outcome; t = 1 vs 0
#> Gaussian mediator; outcome mean (logit link); differences; 95% CI (delta method); 400 rows
#> 
#>                                 Effect Estimate      SE    Lower  Upper
#>  Indirect effect (treated) [total NIE]  0.14490 0.02704  0.09189 0.1979
#>   Indirect effect (control) [pure NIE]  0.08663 0.02601  0.03565 0.1376
#>     Direct effect (control) [pure NDE]  0.02464 0.04831 -0.07005 0.1193
#>    Direct effect (treated) [total NDE]  0.08290 0.05184 -0.01872 0.1845
#>                           Total effect  0.16950 0.04727  0.07687 0.2622
#>                    Proportion mediated  0.85470 0.25190  0.36100 1.3480
#>         p
#>   < 1e-04
#>  0.000867
#>  0.610084
#>  0.109838
#>  0.000336
#>          
reg_mediate(fm, fy, "t", scale = "odds ratio", at = list(list(x = -1), list(x = 1)), compare = TRUE)
#> Causal mediation: t -> m -> outcome; t = 1 vs 0
#> Gaussian mediator; outcome mean (logit link); odds ratios; 95% CI (delta method); 400 rows
#> 
#>             Setting                                            Effect  Estimate
#>              x = -1             Indirect effect (treated) [total NIE]  1.921000
#>              x = -1              Indirect effect (control) [pure NIE]  1.476000
#>              x = -1                Direct effect (control) [pure NDE]  0.988100
#>              x = -1               Direct effect (treated) [total NDE]  1.285000
#>              x = -1                                      Total effect  1.898000
#>              x = -1                               Proportion mediated  1.013000
#>               x = 1             Indirect effect (treated) [total NIE]  1.900000
#>               x = 1              Indirect effect (control) [pure NIE]  1.470000
#>               x = 1                Direct effect (control) [pure NDE]  1.222000
#>               x = 1               Direct effect (treated) [total NDE]  1.580000
#>               x = 1                                      Total effect  2.322000
#>               x = 1                               Proportion mediated  0.832000
#>  x = 1 minus x = -1 Indirect effect (treated) [total NIE]: difference -0.010850
#>  x = 1 minus x = -1  Indirect effect (control) [pure NIE]: difference -0.004638
#>  x = 1 minus x = -1    Direct effect (control) [pure NDE]: difference  0.212600
#>  x = 1 minus x = -1   Direct effect (treated) [total NDE]: difference  0.206400
#>  x = 1 minus x = -1                          Total effect: difference  0.201700
#>  x = 1 minus x = -1                   Proportion mediated: difference -0.181300
#>        SE    Lower    Upper        p
#>  0.248000  1.49100 2.474000  < 1e-04
#>  0.170400  1.17700 1.851000 0.000738
#>  0.251800  0.59960 1.628000 0.962582
#>  0.278700  0.84030 1.966000 0.246969
#>  0.426600  1.22200 2.948000 0.004367
#>  0.285900  0.45290 1.574000         
#>  0.234500  1.49200 2.420000  < 1e-04
#>  0.165300  1.17900 1.832000 0.000620
#>  0.263300  0.80120 1.864000 0.351835
#>  0.391400  0.97230 2.568000 0.064822
#>  0.506600  1.51400 3.561000 0.000113
#>  0.149400  0.53910 1.125000         
#>  0.009440 -0.02935 0.007656 0.250565
#>  0.003486 -0.01147 0.002193 0.183300
#>  0.121800 -0.02616 0.451300 0.080952
#>  0.115400 -0.01979 0.432500 0.073710
#>  0.117800 -0.02916 0.432600 0.086818
#>  0.164100 -0.50300 0.140400 0.269409
```
