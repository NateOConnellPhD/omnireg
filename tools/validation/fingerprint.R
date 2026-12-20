# Cross-machine fingerprint: fits a fixed set of models and prints their estimates to 15 significant digits, one
# value per line ("model|quantity|value"). Run it on each machine and compare the two outputs:
#   Rscript tools/validation/fingerprint.R > fp_m3.txt          (on one machine)
#   Rscript tools/validation/fingerprint.R > fp_ryzen.txt       (on the other)
#   Rscript tools/validation/fingerprint.R compare fp_m3.txt fp_ryzen.txt
# The comparison reports, per model, the largest difference relative to the size of each quantity. Different BLAS
# libraries and fused multiply-add give differences of order 1e-10; anything above 1e-6 deserves a look.
if (nzchar(Sys.getenv("OMNIREG_LIB"))) .libPaths(c(Sys.getenv("OMNIREG_LIB"), .libPaths()))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 3 && args[1] == "compare") {
  rd <- function(f) { x <- read.table(f, sep = "|", col.names = c("model", "quantity", "value"), stringsAsFactors = FALSE, comment.char = "#"); x$key <- paste(x$model, x$quantity); x }
  a <- rd(args[2]); b <- rd(args[3]); m <- merge(a, b, by = "key", suffixes = c(".a", ".b"))
  m$rel <- abs(m$value.a - m$value.b) / pmax(abs(m$value.a), abs(m$value.b), 1e-8)
  s <- aggregate(rel ~ model.a, m, max); names(s) <- c("model", "max_relative_difference")
  s$verdict <- ifelse(s$max_relative_difference < 1e-6, "agree", "CHECK")
  print(s[order(-s$max_relative_difference), ], row.names = FALSE, digits = 3)
  miss <- setdiff(union(a$key, b$key), m$key); if (length(miss)) cat("\nquantities in only one file:", length(miss), "\n")
  quit(save = "no")
}
suppressMessages({ library(omnireg); library(lme4) })
options(omnireg.threads = 1)
emit <- function(model, f) {
  v <- c(logLik = as.numeric(logLik(f)), stats::setNames(f$beta, paste0("beta:", names(f$beta))))
  if (!is.null(f$opt_par)) v <- c(v, stats::setNames(f$opt_par, paste0("par", seq_along(f$opt_par))))
  if (!is.null(f$sigma) && f$sigma != 1) v <- c(v, sigma = f$sigma)
  cat(sprintf("%s|%s|%.15g\n", model, names(v), v), sep = "")
}
cat(sprintf("# omnireg %s, R %s, %s, BLAS %s\n", utils::packageVersion("omnireg"), getRversion(), R.version$platform, extSoftVersion()[["BLAS"]]))
data(sleepstudy, package = "lme4"); gt <- lme4::grouseticks; cb <- lme4::cbpp
emit("lmm_sleepstudy_REML", reg(Reaction ~ Days + (Days | Subject), sleepstudy))
emit("lmm_sleepstudy_ML", reg(Reaction ~ Days + (Days | Subject), sleepstudy, REML = FALSE))
emit("lmm_penicillin_crossed", reg(diameter ~ 1 + (1 | plate) + (1 | sample), as.data.frame(lme4::Penicillin)))
emit("glmm_cbpp_laplace", reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial()))
emit("glmm_cbpp_agq10", reg(cbind(incidence, size - incidence) ~ period + (1 | herd), cb, family = binomial(), nAGQ = 10))
emit("glmm_grouse_poisson", reg(TICKS ~ YEAR + scale(HEIGHT) + (1 | BROOD) + (1 | LOCATION), gt, family = poisson()))
emit("glmm_grouse_nb", reg(TICKS ~ YEAR + (1 | BROOD), gt, family = nbinom2()))
emit("glmm_grouse_zip", reg(TICKS ~ YEAR + (1 | BROOD), gt, family = poisson(), ziformula = ~ 1))
emit("gls_ar1_orthodont", reg(distance ~ age + Sex, as.data.frame(nlme::Orthodont), correlation = nlme::corAR1(form = ~ 1 | Subject)))
emit("lmm_ar1_orthodont", reg(distance ~ age + Sex + (1 | Subject), as.data.frame(nlme::Orthodont), correlation = nlme::corAR1(form = ~ 1 | Subject)))
if (requireNamespace("ordinal", quietly = TRUE)) { data(wine, package = "ordinal")
  emit("clmm_wine", reg(rating ~ temp + contact + (1 | judge), wine, family = cumulative())) }
emit("glm_firth_sex2", { data(sex2, package = "logistf"); reg(case ~ age + oc + vic + vicl + vis + dia, sex2, family = binomial(), penalty = "firth") })
set.seed(1); G <- 300; n <- 50000; g <- sample(G, n, TRUE); x <- rnorm(n); u <- rnorm(G)
d <- data.frame(x, g = factor(g), y = 1 + x + u[g] + rnorm(n), yb = rbinom(n, 1, plogis(x + u[g])))
emit("lmm_large_50k", reg(y ~ x + (1 + x | g), d))
emit("glmm_large_50k", reg(yb ~ x + (1 | g), d, family = binomial()))
