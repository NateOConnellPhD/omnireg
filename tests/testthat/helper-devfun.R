# Deviance function of a model without fitting it, for gradient checks
devfun <- function(formula, data, family = gaussian(), REML = TRUE, factorization = "auto")
  omnireg:::fit_model(formula, data, family, REML, NULL, NULL, NULL, NULL, "none", 1L, NULL, list(), factorization, NULL,
                      quote(reg()), environment(), devFunOnly = TRUE)
