# Count, continuous and bounded families beyond those in stats

Constructors for the families that
[`reg()`](https://nateoconnellphd.github.io/omnireg/reference/reg.md)
fits in addition to [`gaussian()`](https://rdrr.io/r/stats/family.html),
[`binomial()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html) and
[`Gamma()`](https://rdrr.io/r/stats/family.html) from stats (which also
take the links listed below). Each has a dispersion parameter modelled
by `dispformula` (log scale) unless noted, and some have a further
family parameter estimated with it. A truncated family combined with
`ziformula` is a hurdle model; so is
[`Gamma()`](https://rdrr.io/r/stats/family.html) or `lognormal()` with
`ziformula` (zeros from the hurdle, positives from the family).

## Usage

``` r
nbinom2(link = "log", theta = NULL)

nbinom1(link = "log")

nbinom12(link = "log")

genpois(link = "log")

compois(link = "log")

bell(link = "log")

truncated_poisson(link = "log")

truncated_nbinom2(link = "log")

truncated_nbinom1(link = "log")

truncated_genpois(link = "log")

truncated_compois(link = "log")

betabinomial(link = "logit")

beta_family(link = "logit")

ordbeta(link = "logit")

t_family(link = "identity")

lognormal(link = "log")

skewnormal(link = "identity")

tweedie(link = "log")
```

## Arguments

- link:

  link function name

- theta:

  `nbinom2()` only: a fixed dispersion k (a positive number); `NULL`
  (default) estimates it

## Details

- `nbinom2()`: negative binomial, Var = mu + mu^2 / k (dispersion k).
  `nbinom2(theta = k)` holds k at the given value instead of estimating
  it (penalized negative binomial fits need it fixed).

- `nbinom1()`: negative binomial, Var = mu (1 + phi).

- `nbinom12()`: Var = mu (1 + phi + mu / psi); psi is the family
  parameter.

- `genpois()`: generalized Poisson (Consul), Var = mu phi; phi \< 1 is
  underdispersion.

- `compois()`: Conway-Maxwell-Poisson in the mean parameterization of
  Huang (2017), nu = 1 / phi.

- `bell()`: Bell distribution, Var = mu (1 + W(mu)); no dispersion
  parameter.

- `truncated_poisson()`, `truncated_nbinom2()`, `truncated_nbinom1()`,
  `truncated_genpois()`, `truncated_compois()`: zero-truncated counts
  (hurdle models with `ziformula`).

- `betabinomial()`: Var = m mu (1 - mu) (phi + m) / (phi + 1), with
  `cbind(successes, failures)`.

- `beta_family()`: responses in (0, 1), Var = mu (1 - mu) / (1 + phi).

- `ordbeta()`: ordered beta (Kubinec 2022) for responses in \[0, 1\]
  with exact 0s and 1s; the two cutpoints are the family parameters.

- `t_family()`: Student t with location mu, scale sigma and degrees of
  freedom (family parameter).

- `lognormal()`: lognormal with mean mu and standard deviation sigma on
  the data scale.

- `skewnormal()`: skew-normal with mean mu, standard deviation sigma and
  shape (family parameter).

- `tweedie()`: Tweedie with Var = phi mu^power, 1 \< power \< 2 (family
  parameter); exact zeros allowed.

Links: counts take "log" (default), "identity" or "sqrt";
`betabinomial()` "logit", "probit" or "cloglog"; `t_family()` and
`skewnormal()` "identity", "log" or "inverse"; `lognormal()` "log",
"identity" or "inverse";
[`gaussian()`](https://rdrr.io/r/stats/family.html) also "log" and
"inverse"; [`Gamma()`](https://rdrr.io/r/stats/family.html) "log",
"inverse" and "identity";
[`poisson()`](https://rdrr.io/r/stats/family.html) "log", "identity" and
"sqrt"; [`binomial()`](https://rdrr.io/r/stats/family.html) "logit",
"probit", "cloglog" and "log".
