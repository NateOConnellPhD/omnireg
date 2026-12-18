test_that("nonlinear mixed models match nlme (tight convergence) and nls", {
  ct <- nlme::nlmeControl(tolerance = 1e-8, pnlsTol = 1e-8, msTol = 1e-10, maxIter = 500, pnlsMaxIter = 100, msMaxIter = 500, returnObject = TRUE)
  O <- as.data.frame(datasets::Orange); O$Tree <- factor(O$Tree, ordered = FALSE)
  f <- reg_nl(circumference ~ SSlogis(age, Asym, xmid, scal), O, fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree,
              start = c(Asym = 192, xmid = 728, scal = 353), control = list(tol = 1e-10, maxit = 500))
  g <- nlme::nlme(circumference ~ SSlogis(age, Asym, xmid, scal), O, fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Tree,
                  start = c(Asym = 192, xmid = 728, scal = 353), control = ct)
  expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-7)
  expect_equal(unname(f$beta), unname(nlme::fixef(g)), tolerance = 1e-5)
  expect_equal(f$sigma, g$sigma, tolerance = 1e-5)
  expect_equal(predict(f, O[1:5, ]), as.numeric(predict(g, O[1:5, ])), tolerance = 1e-5)
  S <- as.data.frame(nlme::Soybean); S$Plot <- factor(S$Plot, ordered = FALSE)
  f3 <- reg_nl(weight ~ SSlogis(Time, Asym, xmid, scal), S, fixed = list(Asym ~ Variety, xmid ~ 1, scal ~ 1), random = Asym + xmid + scal ~ 1 | Plot,
               start = c(Asym.1 = 19, Asym.2 = 1, xmid = 55, scal = 8.4), cov = "diag", control = list(tol = 1e-10, maxit = 500))
  g3 <- suppressWarnings(nlme::nlme(weight ~ SSlogis(Time, Asym, xmid, scal), S, fixed = list(Asym ~ Variety, xmid ~ 1, scal ~ 1),
                                    random = nlme::pdDiag(Asym + xmid + scal ~ 1), groups = ~ Plot, start = c(19, 1, 55, 8.4), control = ct))
  expect_equal(f3$logLik, as.numeric(logLik(g3)), tolerance = 1e-6)
  fn <- reg_nl(circumference ~ SSlogis(age, Asym, xmid, scal), O, fixed = Asym + xmid + scal ~ 1, start = c(Asym = 192, xmid = 728, scal = 353))
  gn <- nls(circumference ~ SSlogis(age, Asym, xmid, scal), O, start = c(Asym = 192, xmid = 728, scal = 353), control = nls.control(tol = 1e-8, maxiter = 200))
  expect_equal(unname(fn$beta), unname(coef(gn)), tolerance = 1e-6)
  expect_equal(fn$logLik, as.numeric(logLik(gn)), tolerance = 1e-9)
  expect_equal(unname(sqrt(diag(fn$vcov))), unname(sqrt(diag(vcov(gn)))), tolerance = 1e-5)
})
