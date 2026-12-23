# Descriptive table of characteristics by group ("Table 1")

One row per continuous variable (mean (SD), or median \[Q1, Q3\] for the
variables in `nonnormal`) and one row per level of each categorical
variable (n (%), percentages of the non-missing values), for all rows
and for each group of `by`, with a row of missing counts where a
variable has missing values. With `test = TRUE` each variable gets a p
value for the difference between groups: Welch's t test or Welch's
one-way ANOVA for means, the Wilcoxon rank-sum or Kruskal-Wallis test
for medians, and the chi-square test (Fisher's exact test when an
expected count is below 5) for categorical variables; no test is
suppressed for small groups. `smd = TRUE` adds the standardized mean
difference (the mean of the pairwise ones for more than two groups; Yang
and Dalton's for categorical variables). With `weights` (e.g. inverse
probability weights) the summaries and SMDs are weighted and no tests
are given, the table then showing balance.

## Usage

``` r
reg_table1(
  data,
  by = NULL,
  vars = NULL,
  labels = NULL,
  nonnormal = NULL,
  categorical = NULL,
  weights = NULL,
  overall = TRUE,
  test = TRUE,
  smd = TRUE,
  missing = c("ifany", "always", "no"),
  digits = 1,
  pct_digits = 1,
  p_digits = 3,
  format = c("html", "latex", "markdown", "docx", "data.frame"),
  file = NULL,
  title = NULL
)
```

## Arguments

- data:

  data frame

- by:

  optional grouping variable (name)

- vars:

  variables to describe (default: all other columns)

- labels:

  optional named character vector of display labels

- nonnormal:

  continuous variables summarized by median \[Q1, Q3\] (TRUE for all)

- categorical:

  numeric variables to treat as categorical

- weights:

  optional name of a column of non-negative weights

- overall:

  include the column of all rows

- test:

  p values for differences between groups

- smd:

  standardized mean differences

- missing:

  "ifany" (a missing row where there are missing values), "always" or
  "no"

- digits:

  decimals of means, SDs and quantiles; `pct_digits` of percentages;
  `p_digits` of p values

- pct_digits, p_digits:

  see digits

- format:

  "html", "latex", "markdown", "docx" (with file) or "data.frame"

- file:

  Word file for format = "docx"

- title:

  caption
