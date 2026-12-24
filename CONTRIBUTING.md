# Contributing to omnireg

Bug reports, comparisons with other software, and pull requests are
welcome.

## Reporting a problem

Open an issue with the smallest example that shows it: data (simulated,
or a public data set), the call, what omnireg returned and what you
expected. If another package gives a different answer, include its call
and output and the log-likelihood both packages report;
`tools/validation/harness.R` shows how such differences are settled.
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html) and
`packageVersion("omnireg")` help.

Known differences from reference packages and their causes are listed in
`tools/validation/DISCREPANCIES.md`.

## Pull requests

Read the developer guide (`vignettes/articles/developer-guide.Rmd`, or
the Articles menu of the package site) first. In short:

- methods are implemented from their published descriptions; no code is
  copied from other packages, which serve only as references in the
  tests and validation scripts;
- a new feature comes with tests against a reference or an exact result,
  help pages, an entry in `_pkgdown.yml` (and its copy
  `vignettes/reference-sections.yml`) and a NEWS entry;
- `R CMD check --as-cran` passes and
  [`pkgdown::check_pkgdown()`](https://pkgdown.r-lib.org/reference/check_pkgdown.html)
  reports no problems.

By contributing you agree that your contribution is licensed under the
package’s license (GPL \>= 2).
