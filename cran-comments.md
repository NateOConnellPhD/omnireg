## Submission

First submission of omnireg.

## Test environments

* GitHub Actions (`.github/workflows/R-CMD-check.yaml`): macOS (release), Windows (release), Ubuntu (devel, release,
  oldrel-1)
* Local Linux, R 4.5.3, `R CMD check --as-cran`

## R CMD check results

0 errors | 0 warnings | 2 notes

* New submission.
* Installed size: the compiled C++ engines (libs, about 8 Mb) make up most of the installed size.

## Notes for the reviewers

* Packages in Suggests are reference implementations used only in the tests (results are compared with theirs) and
  optional features (parallel runs with future.apply, formatted tables with kableExtra, Word output with officer);
  every use is behind `requireNamespace()` or `skip_if_not_installed()`.
* The vignettes run with one thread (`options(omnireg.threads = 1)`); otherwise the OpenMP code uses at most two
  threads when `_R_CHECK_LIMIT_CORES_` is set.
