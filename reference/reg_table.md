# Publication-ready regression tables

One model or several side by side. Each model gets an estimate column
and, as chosen, columns for the confidence (or credible) interval,
standard error, test statistic, df and p value, followed by a section of
random-effect variances, ICC, group sizes, number of observations,
R-squared and AIC (QIC for GEE; working correlation and scale for GEE).
Logit and log links are shown as odds ratios / rate ratios by default
(exponentiate = FALSE for the link scale). Inference settings (ddf,
vcov, cluster) are passed to summary(). The table renders through
kableExtra (in the viewer pane for HTML) and copies into Word or Excel
with its formatting.

## Usage

``` r
reg_table(
  ...,
  ci = TRUE,
  se = FALSE,
  stat = FALSE,
  df = FALSE,
  p = TRUE,
  exponentiate = "auto",
  intercept = TRUE,
  random = TRUE,
  stats = c("icc", "groups", "n", "r2", "aic"),
  ddf = NULL,
  vcov = NULL,
  cluster = NULL,
  level = 0.95,
  digits = 2,
  p_digits = 3,
  labels = NULL,
  model_names = NULL,
  collapse = c("none", "ci", "se"),
  title = NULL,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL
)
```

## Arguments

- ...:

  fitted models (regfit) or one effects table

- ci, se, stat, df, p:

  which columns to show for each model

- exponentiate:

  "auto" (odds / rate ratios for logit and log links), TRUE or FALSE

- intercept:

  show the intercept row

- random:

  show the random-effects (or GEE working correlation) section

- stats:

  fit statistics to show: any of "n", "groups", "icc", "r2", "aic",
  "loglik"

- ddf, vcov, cluster, level:

  inference settings (see summary.regfit)

- digits:

  digits for estimates

- p_digits:

  digits for p values (smaller values print as \<0.001 for 3 digits)

- labels:

  named character vector renaming terms (names = coefficient names)

- model_names:

  column-group titles (default: the response of each model)

- collapse:

  "none", "ci" (estimate and CI in one cell) or "se" (estimate and SE in
  one cell)

- title:

  table caption

- format:

  "html" (default), "latex", "markdown", "docx" (a Word file with native
  tables; needs \`file\`) or "data.frame"

- file:

  path of the Word file for format = "docx" (see also reg_docx() for
  several tables and plots in one file)

## Value

a kableExtra table (or a data frame with format = "data.frame")

## Details

A reg_effects, reg_means or reg_contrasts object (from effects()) is
tabulated the same way, as are ANOVA tables, effect sizes, average
marginal effects, pooled multiple-imputation results, power and
equivalence tests, and univariable screening tables (reg_univariable()).
