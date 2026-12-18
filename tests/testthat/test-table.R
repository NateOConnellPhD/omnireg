test_that("reg_table builds side-by-side tables for likelihood, GEE and effects inputs", {
  skip_if_not_installed("kableExtra")
  data(sleepstudy, package = "lme4"); data(cbpp, package = "lme4")
  f1 <- reg(Reaction ~ Days + (Days | Subject), sleepstudy)
  f2 <- reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cbpp, family = binomial())
  d <- reg_table(f1, f2, se = TRUE, format = "data.frame")
  expect_equal(attr(d, "n_coef"), 5)                       # union of terms: intercept, Days, period2-4
  expect_true(any(grepl("Odds Ratios", names(d))))          # logit link exponentiated by default
  expect_equal(d[d$Predictors == "Days", 2], formatC(f1$beta[["Days"]], digits = 2, format = "f"))
  d2 <- reg_table(f2, exponentiate = FALSE, collapse = "ci", format = "data.frame")
  expect_true(all(grepl("\\(", d2[seq_len(attr(d2, "n_coef")), 2])))
  k <- reg_table(f1, f2); expect_s3_class(k, "kableExtra")
  e <- effects(f2, ~ period, type = "response")
  expect_true(is.list(reg_table(e, format = "data.frame")))
  expect_error(reg_table(f1, "x"), "fitted models")
})
