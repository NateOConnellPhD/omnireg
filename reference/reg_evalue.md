# E-values for unmeasured confounding

The minimum strength of association, on the risk-ratio scale, that an
unmeasured confounder would need with both the treatment and the outcome
to explain away an estimate (and to move its confidence limit to the
null; VanderWeele and Ding 2017). Odds and hazard ratios are converted
to risk ratios (square-root transformation for a common outcome; as is
when rare), mean differences through the standardized mean difference d
(RR = exp(0.91 d)).

## Usage

``` r
reg_evalue(
  estimate,
  lower = NULL,
  upper = NULL,
  type = c("RR", "OR", "HR", "SMD"),
  rare = FALSE,
  se = NULL,
  true = 1
)
```

## Arguments

- estimate:

  point estimate (ratio, or standardized mean difference for "SMD")

- lower, upper:

  confidence limits (optional)

- type:

  "RR", "OR", "HR" or "SMD"

- rare:

  outcome is rare (\< 15 percent) for OR and HR

- se:

  standard error of d for "SMD"

- true:

  the null value on the RR scale (default 1)
