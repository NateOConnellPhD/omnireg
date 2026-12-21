test_that("survey designs match survey::svyglm", {
  skip_if_not_installed("survey")
  data(api, package = "survey", envir = environment())
  chk <- function(f, m) { expect_equal(unname(f$beta), unname(coef(m)), tolerance = 1e-9)
    expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(m)))), tolerance = 1e-7) }
  d1 <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  chk(reg(api00 ~ ell + meals + mobility, apistrat, design = svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc)),
      survey::svyglm(api00 ~ ell + meals + mobility, design = d1))
  d2 <- survey::svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
  chk(reg(I(sch.wide == "Yes") ~ ell + meals, apiclus1, family = binomial(), design = svy_design(ids = ~dnum, weights = ~pw, fpc = ~fpc)),
      suppressWarnings(survey::svyglm(I(sch.wide == "Yes") ~ ell + meals, design = d2, family = quasibinomial())))
  d3 <- survey::svydesign(id = ~dnum + snum, fpc = ~fpc1 + fpc2, data = apiclus2)
  chk(reg(api00 ~ ell + meals, apiclus2, design = svy_design(ids = ~dnum + snum, fpc = ~fpc1 + fpc2)), survey::svyglm(api00 ~ ell + meals, design = d3))
  f <- reg(api00 ~ ell + meals, apistrat, design = svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc, subset = stype == "E"))
  m <- survey::svyglm(api00 ~ ell + meals, design = subset(d1, stype == "E")); chk(f, m)
  expect_equal(summary(f)$fixed$df[1], m$df.residual)
  # an offset given as an argument is used (and equals one in the formula), in a domain too
  apistrat$lenr <- log(apistrat$enroll)
  d1 <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
  m <- suppressWarnings(survey::svyglm(api00 ~ ell + meals, design = d1, offset = lenr))
  f <- reg(api00 ~ ell + meals, apistrat, design = svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc), offset = lenr); chk(f, m)
  chk(reg(api00 ~ ell + meals + offset(lenr), apistrat, design = svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc)), m)
  m <- suppressWarnings(survey::svyglm(api00 ~ ell + meals, design = subset(d1, stype == "E"), offset = lenr))
  chk(reg(api00 ~ ell + meals, apistrat, design = svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc, subset = stype == "E"), offset = lenr), m)
  # arguments a survey design cannot use are errors, not silently dropped
  sd <- svy_design(strata = ~stype, weights = ~pw, fpc = ~fpc)
  expect_error(reg(api00 ~ ell, apistrat, design = sd, method = "bayes"), "not available with survey designs")
  expect_error(reg(api00 ~ ell, apistrat, design = sd, weights = pw), "sampling weights from svy_design")
  expect_error(reg(api00 ~ ell, apistrat, design = sd, correlation = nlme::corAR1()), "`correlation` has no effect")
  expect_error(reg(api00 ~ ell, apistrat, design = sd, ziformula = ~ 1), "`ziformula` has no effect")
  expect_error(reg(api00 ~ ell, apistrat, design = sd, nAGQ = 5), "survey designs with random effects only")
  expect_silent(reg(api00 ~ ell, apistrat, design = sd, ziformula = ~ 0, method = "likelihood", control = list(), start = NULL))
})
