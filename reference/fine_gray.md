# Fine-Gray competing-risks regression

\`reg(Surv(time, cause) ~ x, data, family = fine_gray("relapse"))\` fits
the proportional subdistribution hazards model of Fine and Gray (1999)
for one cause of failure, where \`cause\` is a factor whose first level
means censored. Subjects who fail from a competing cause stay in the
risk set with inverse-probability-of-censoring weights: the data are
expanded with \`survival::finegray()\` and fitted as a weighted Cox
model, so strata and random effects work as in \`cox()\`. Standard
errors are robust by subject (models without random effects).

## Usage

``` r
fine_gray(cause, ties = c("efron", "breslow"))
```

## Arguments

- cause:

  the failure type of interest (a level of the status factor)

- ties:

  "efron" (default) or "breslow" (cmprsk::crr's estimating equations)
