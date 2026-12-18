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
})
