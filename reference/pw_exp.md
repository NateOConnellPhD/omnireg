# Piecewise exponential survival models

\`reg(Surv(time, status) ~ x + (1 \| g), data, family = pw_exp(cuts))\`
splits follow-up at \`cuts\` and fits the Poisson model for the events
with log exposure time as offset and one log baseline hazard per
interval (proportional hazards with a step-function baseline). Random
effects (shared frailties on the log-normal scale), smooths and every
option of the engine apply. Coefficients \`interval\[a,b)\` are the log
baseline hazards.

## Usage

``` r
pw_exp(cuts)
```

## Arguments

- cuts:

  interior cut points of the time axis
