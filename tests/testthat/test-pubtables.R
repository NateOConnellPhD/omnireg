pub_data <- function(n = 400, seed = 7) {
  set.seed(seed)
  d <- data.frame(arm = factor(sample(c("Control", "Drug"), n, TRUE)), age = round(rnorm(n, 62, 10)), sex = factor(sample(c("F", "M"), n, TRUE)),
                  stage = factor(sample(c("I", "II", "III", "IV"), n, TRUE, prob = c(.4, .3, .2, .1))), bmi = rlnorm(n, 3.3, 0.15),
                  smoker = sample(c(TRUE, FALSE), n, TRUE), rare = factor(sample(c("a", "b", "c"), n, TRUE, prob = c(.96, .02, .02))))
  d$bmi[sample(n, 15)] <- NA; d$stage[sample(n, 6)] <- NA
  tt <- rexp(n, 0.05 * exp(0.4 * (d$arm == "Control") + 0.03 * (d$age - 60))); cc <- runif(n, 5, 40)
  d$time <- pmin(tt, cc); d$status <- as.integer(tt <= cc)
  d$resp <- rbinom(n, 1, plogis(-0.3 + 0.6 * (d$arm == "Drug") + 0.4 * (d$sex == "M") * (d$arm == "Drug")))
  d
}

test_that("reg_table1 summaries, tests and SMDs match their definitions", {
  d <- pub_data()
  t1 <- reg_table1(d, by = "arm", vars = c("age", "sex", "stage", "bmi", "smoker", "rare"), nonnormal = "bmi", format = "data.frame")
  row <- function(lab) t1[t1$Characteristic == lab, , drop = FALSE]
  expect_equal(as.numeric(row("age, mean (SD)")$p), round(t.test(d$age[d$arm == "Control"], d$age[d$arm == "Drug"])$p.value, 3))
  expect_equal(as.numeric(row("bmi, median [Q1, Q3]")$p), round(wilcox.test(d$bmi[d$arm == "Control"], d$bmi[d$arm == "Drug"])$p.value, 3))
  expect_equal(as.numeric(row("stage, n (%)")$p), round(chisq.test(table(d$stage, d$arm), correct = FALSE)$p.value, 3))
  expect_equal(as.numeric(row("rare, n (%)")$p), round(fisher.test(table(d$rare, d$arm))$p.value, 3))
  x1 <- d$age[d$arm == "Control"]; x2 <- d$age[d$arm == "Drug"]
  expect_equal(as.numeric(row("age, mean (SD)")$SMD), round(abs(mean(x1) - mean(x2)) / sqrt((var(x1) + var(x2)) / 2), 3))
  p1 <- mean(d$sex[d$arm == "Control"] == "M"); p2 <- mean(d$sex[d$arm == "Drug"] == "M")
  expect_equal(as.numeric(row("sex, n (%)")$SMD), round(abs(p1 - p2) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2), 3))
  expect_equal(row("age, mean (SD)")[[3]], sprintf("%.1f (%.1f)", mean(x1), sd(x1)))
  q <- quantile(d$bmi[d$arm == "Drug"], c(.5, .25, .75), na.rm = TRUE)
  expect_equal(row("bmi, median [Q1, Q3]")[[4]], sprintf("%.1f [%.1f, %.1f]", q[1], q[2], q[3]))
  # counts and percentages of the non-missing values, and the missing row
  ii <- which(t1$Characteristic == "stage, n (%)") + 1
  nII <- sum(d$stage == "I" & d$arm == "Drug", na.rm = TRUE); tot <- sum(!is.na(d$stage) & d$arm == "Drug")
  expect_equal(t1[ii, 4], sprintf("%d (%.1f)", nII, 100 * nII / tot))
  expect_true("Missing" %in% t1$Characteristic)
  # three groups: Welch's ANOVA and Kruskal-Wallis
  t3 <- reg_table1(d, by = "stage", vars = c("age", "bmi"), nonnormal = "bmi", format = "data.frame")
  dd <- d[!is.na(d$stage), ]
  # oneway.test(age ~ stage, dd) in a clean session (formula.tools, which other tests may load, breaks its formula method)
  expect_equal(omnireg:::welch_anova_p(split(dd$age, dd$stage)), 0.552912313183, tolerance = 1e-10)
  expect_equal(as.numeric(t3$p[1]), 0.553)
  expect_equal(as.numeric(t3$p[2]), round(kruskal.test(split(dd$bmi, dd$stage))$p.value, 3))
  # weights: weighted means, no tests
  d$w <- runif(nrow(d), 0.5, 2)
  tw <- reg_table1(d, by = "arm", vars = "age", weights = "w", format = "data.frame")
  expect_false("p" %in% names(tw)); i <- d$arm == "Drug"
  expect_equal(tw[1, 4], sprintf("%.1f (%.1f)", weighted.mean(d$age[i], d$w[i]), sqrt(sum(d$w[i] * (d$age[i] - weighted.mean(d$age[i], d$w[i]))^2) / (sum(d$w[i]) - sum(d$w[i]^2) / sum(d$w[i])))))
  # no grouping
  t0 <- reg_table1(d, vars = c("age", "sex"), format = "data.frame")
  expect_equal(names(t0), c("Characteristic", "Overall (N = 400)"))
  ob <- reg_table1(d, by = "arm", vars = c("age", "sex"))
  expect_s3_class(ob, "reg_pubtab"); expect_true(any(grepl("Welch", attr(ob, "notes"))))
})

test_that("reg_km_table and reg_plot_km match survfit", {
  skip_if_not_installed("survival")
  d <- pub_data()
  kt <- reg_km_table(Surv(time, status) ~ arm, d, times = c(10, 20))
  raw <- attr(kt, "data"); sf <- survival::survfit(survival::Surv(time, status) ~ arm, d)
  tb <- summary(sf)$table
  for (k in 1:2) {
    expect_equal(unname(raw[[k]]$median), unname(tb[k, c("median", "0.95LCL", "0.95UCL")]), tolerance = 1e-10)
    s <- summary(sf[k], times = c(10, 20))
    expect_equal(raw[[k]]$survival$surv, s$surv, tolerance = 1e-10)
    expect_equal(raw[[k]]$survival$lower, s$lower, tolerance = 1e-10)
    expect_equal(raw[[k]]$survival$upper, s$upper, tolerance = 1e-10)
  }
  sfl <- survival::survfit(survival::Surv(time, status) ~ arm, d, conf.type = "log-log")
  kl <- reg_km_table(Surv(time, status) ~ arm, d, times = 15, conf.type = "log-log")
  expect_equal(attr(kl, "data")[[1]]$survival$lower, summary(sfl[1], times = 15)$lower, tolerance = 1e-10)
  g <- reg_plot_km(Surv(time, status) ~ arm, d, breaks = c(0, 10, 20, 30))
  expect_s3_class(g, "ggplot"); b <- ggplot2::ggplot_build(g)
  txt <- do.call(rbind, lapply(b$data, function(l) if ("label" %in% names(l) && is.numeric(l$x)) l[, c("x", "label")]))
  txt <- txt[txt$label != "Number at risk", ]
  nr <- summary(sf, times = c(10, 20, 30))
  expect_equal(sort(as.numeric(txt$label[txt$x %in% c(10, 20, 30)])), sort(nr$n.risk))
  expect_s3_class(reg_plot_km(Surv(time, status) ~ stage, d, fun = "event", risk.table = FALSE), "ggplot")
  expect_s3_class(reg_plot_km(Surv(time, status) ~ 1, d), "ggplot")
})

test_that("reg_subgroups gives the within-subgroup effects and interaction tests of the interaction model", {
  d <- pub_data()
  fit <- reg(resp ~ arm + age, d, family = binomial())
  sg <- reg_subgroups(fit, "arm", c("sex", "stage"))
  r <- attr(sg, "data")
  g2 <- glm(resp ~ arm * sex + age, binomial, d); b <- coef(g2)
  expect_equal(r$estimate[r$subgroup == "sex" & r$level == "F"], unname(exp(b["armDrug"])), tolerance = 1e-5)
  expect_equal(r$estimate[r$subgroup == "sex" & r$level == "M"], unname(exp(b["armDrug"] + b["armDrug:sexM"])), tolerance = 1e-5)
  z <- summary(g2)$coefficients["armDrug:sexM", "z value"]
  expect_equal(r$p.interaction[r$subgroup == "sex" & r$header], 2 * pnorm(-abs(z)), tolerance = 1e-4)
  g1 <- glm(resp ~ arm + age, binomial, d)
  expect_equal(r$estimate[1], unname(exp(coef(g1)["armDrug"])), tolerance = 1e-5)
  expect_equal(r$n[r$subgroup == "stage" & r$level == "IV"], sum(d$stage == "IV", na.rm = TRUE))
  expect_s3_class(plot(sg), "ggplot"); expect_silent(ggplot2::ggplot_build(plot(sg)))
  # Cox model and a 0/1 treatment
  skip_if_not_installed("survival")
  cf <- reg(Surv(time, status) ~ arm + age, d); sc <- attr(reg_subgroups(cf, "arm", "sex"), "data")
  c2 <- survival::coxph(survival::Surv(time, status) ~ arm * sex + age, d); bc <- coef(c2)
  expect_equal(sc$estimate[sc$level == "M"], unname(exp(bc["armDrug"] + bc["armDrug:sexM"])), tolerance = 1e-4)
  expect_equal(sc$events[sc$level == "F"], sum(d$status[d$sex == "F"]))
  d$trt01 <- as.integer(d$arm == "Drug")
  s01 <- attr(reg_subgroups(reg(resp ~ trt01 + age, d, family = binomial()), "trt01", "sex"), "data")
  expect_equal(s01$estimate, r$estimate[seq_len(nrow(s01))], tolerance = 1e-6)
})

test_that("publication tables render and go to Word", {
  d <- pub_data()
  t1 <- reg_table1(d, by = "arm", vars = c("age", "sex"))
  expect_true(is.data.frame(reg_table(t1, format = "data.frame")))
  skip_if_not_installed("kableExtra")
  expect_s3_class(reg_table(t1, format = "html"), "kableExtra")
  expect_true(grepl("tabular", as.character(reg_table(t1, format = "latex"))))
  skip_if_not_installed("officer"); skip_if_not_installed("survival")
  f <- tempfile(fileext = ".docx")
  reg_docx(`Table 1` = t1, Survival = reg_km_table(Surv(time, status) ~ arm, d), file = f)
  expect_true(file.exists(f) && file.size(f) > 5000)
})
