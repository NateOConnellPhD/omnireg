#' Inverse-probability-weighted GEE for monotone dropout
#'
#' Robins, Rotnitzky and Zhao's (1995) weighted estimating equations for longitudinal data with monotone dropout
#' that is missing at random given the observed history: a logistic model for remaining in the study at each wave,
#' given still in at the previous wave (`dropout`, on the rows at risk of dropping out; it may use lagged outcomes and
#' covariates stored as columns), gives each observed row the weight 1 / P(still observed at that wave), the product
#' of the fitted probabilities up to it; the marginal model is the weighted GEE on the observed rows with an
#' independence working correlation (with a correlated working structure the observed-data estimating equations are
#' not unbiased under MAR dropout). The sandwich covariance accounts for the estimated weights: each cluster's
#' influence is A^-1 (U_i + C I^-1 S_i), with U_i the weighted GEE score, S_i the dropout model's score, I its
#' information and C the derivative of the weighted scores in the dropout model's coefficients (stacked estimating
#' equations); the naive sandwich that treats the weights as known (usually larger) is kept as `vcov(fit, "robust")`.
#' Weights may be truncated at a quantile (`truncate`; truncated weights are treated as fixed), or stabilized by a
#' numerator model (`stabilize`, a formula for the probability of remaining given baseline covariates only, which then
#' belong in the outcome model too); the numerator model's estimation enters the sandwich the same way.
#' @param formula outcome model (the response is NA after dropout)
#' @param data long data: one row per subject and scheduled wave
#' @param id,waves subject and wave variables (names or vectors)
#' @param dropout one-sided formula of the dropout (remaining) model's predictors
#' @param family outcome family
#' @param stabilize optional one-sided formula of a numerator model (stabilized weights)
#' @param truncate optional quantile (e.g. 0.99) at which to truncate the weights
#' @param ... passed to [reg()] for the outcome model
#' @return a GEE fit ([reg()] result) whose default covariance accounts for the estimated weights; `$ipw` holds the
#'   dropout model, the weights and the naive covariance
#' @export
reg_ipw_gee <- function(formula, data, id, waves, dropout, family = gaussian(), stabilize = NULL, truncate = NULL, ...) {
  data <- as.data.frame(data)
  idv <- if (is.character(id) && length(id) == 1) data[[id]] else id
  wv <- if (is.character(waves) && length(waves) == 1) data[[waves]] else waves
  if (length(idv) != nrow(data) || length(wv) != nrow(data)) stop("reg_ipw_gee(): id and waves need one value per row")
  o <- order(as.integer(factor(idv, levels = unique(idv))), wv); data <- data[o, , drop = FALSE]; idv <- idv[o]; wv <- wv[o]
  yv <- eval(formula[[2]], data, environment(formula)); obs <- if (is.matrix(yv)) stats::complete.cases(yv) else !is.na(yv)
  wnum <- as.integer(factor(wv, levels = sort(unique(wv))))
  # monotone pattern: once missing, missing after
  mono <- tapply(obs, idv, function(r) all(diff(r) <= 0)); if (!all(mono)) stop("reg_ipw_gee(): the dropout pattern must be monotone (intermittent missing outcomes found)")
  first <- !duplicated(idv); prev_obs <- c(NA, obs[-length(obs)]); prev_obs[first] <- NA
  atrisk <- !first & !is.na(prev_obs) & prev_obs
  dd <- data[atrisk, , drop = FALSE]; dd$.remain <- as.numeric(obs[atrisk])
  dfo <- stats::update(stats::as.formula(paste(".remain", paste(deparse(dropout[[length(dropout)]]), collapse = ""), sep = " ~ ")), . ~ .)
  environment(dfo) <- environment(dropout)
  miss_d <- !stats::complete.cases(dd[intersect(all.vars(dropout), names(dd))])
  if (any(miss_d)) stop(sprintf("reg_ipw_gee(): %d row(s) at risk of dropout have missing values in the dropout model's predictors", sum(miss_d)))
  fd <- reg(dfo, dd, family = stats::binomial())
  pr <- as.numeric(fd$fitted)
  # cumulative probabilities of being observed, by subject
  pi_row <- rep(1, nrow(data)); pi_row[atrisk] <- pr
  cum <- stats::ave(pi_row, idv, FUN = cumprod)
  num <- rep(1, nrow(data)); fs <- NULL
  if (!is.null(stabilize)) { sfo <- stats::update(stats::as.formula(paste(".remain", paste(deparse(stabilize[[length(stabilize)]]), collapse = ""), sep = " ~ ")), . ~ .)
    environment(sfo) <- environment(stabilize)
    if (any(!stats::complete.cases(dd[intersect(all.vars(stabilize), names(dd))]))) stop("reg_ipw_gee(): missing values in the stabilizing model's predictors")
    fs <- reg(sfo, dd, family = stats::binomial())
    pn <- rep(1, nrow(data)); pn[atrisk] <- as.numeric(fs$fitted); num <- stats::ave(pn, idv, FUN = cumprod) }
  wt <- num / cum
  if (!is.null(truncate)) { cap <- stats::quantile(wt[obs], truncate); wt <- pmin(wt, cap) }
  ocov <- stats::complete.cases(data[intersect(all.vars(formula[-2]), names(data))])
  if (any(obs & !ocov)) stop(sprintf("reg_ipw_gee(): %d observed outcome row(s) have missing covariates", sum(obs & !ocov)))
  dob <- data[obs, , drop = FALSE]; dob$.ipw <- wt[obs]; idob <- idv[obs]; wob <- wv[obs]
  dots <- list(...); if (!is.null(dots$corstr) && dots$corstr != "independence") stop("reg_ipw_gee(): use the independence working correlation (see the help)")
  fit <- withCallingHandlers(do.call(reg, c(list(formula = formula, data = dob, family = family, id = idob, waves = wob, corstr = "independence", weights = dob$.ipw), dots)),
    warning = function(w) if (grepl("non-integer", conditionMessage(w))) invokeRestart("muffleWarning")) # IPW weights are not counts
  # stacked-equation sandwich: the weights' estimation through the dropout model
  fam <- fit$family; X <- fit$X; eta <- fit$eta; mu <- if (is.null(fit$trials)) fit$fitted else fit$fitted / fit$trials
  y <- if (is.null(fit$trials)) fit$y else fit$y / fit$trials; tri <- if (is.null(fit$trials)) 1 else fit$trials
  dme <- fam$mu.eta(eta); vv <- fam$variance(mu); ww <- dob$.ipw * tri
  r_un <- dme * (y - mu) / vv                                    # unweighted score factor
  U <- rowsum(X * (ww * r_un), idob, reorder = FALSE)            # cluster scores (phi cancels)
  A <- crossprod(X, X * (ww * dme^2 / vv))
  # each logistic model's pull on the weighted scores: d w_it / d alpha = -w_it sum_{s <= t} (1 - pi_is) z_is for the
  # denominator, +w_it sum_{s <= t} (1 - pi^num_is) v_is for a stabilizing numerator; truncated weights do not move
  ids <- unique(idv); capped <- if (is.null(truncate)) rep(FALSE, sum(obs)) else wt[obs] >= cap
  Uf <- matrix(0, length(ids), ncol(X)); Uf[match(rownames(U), ids), ] <- U
  pull <- function(m, sgn) { Zm <- m$X; pm <- as.numeric(m$fitted)
    Zfull <- matrix(0, nrow(data), ncol(Zm)); Zfull[atrisk, ] <- Zm * (1 - pm)
    cumZ <- matrix(apply(Zfull, 2, function(z) stats::ave(z, idv, FUN = cumsum)), ncol = ncol(Zm))
    dW <- sgn * (wt * tri)[obs] * cumZ[obs, , drop = FALSE]; dW[capped, ] <- 0
    C <- crossprod(X * r_un, dW)
    S <- rowsum(Zm * (m$y - pm), idv[atrisk], reorder = FALSE)
    Sf <- matrix(0, length(ids), ncol(Zm)); Sf[match(rownames(S), ids), ] <- S
    Sf %*% solve(crossprod(Zm, Zm * (pm * (1 - pm))), t(C)) }
  Ai <- solve(A); infl <- (Uf + pull(fd, -1) + if (is.null(fs)) 0 else pull(fs, 1)) %*% Ai
  Vipw <- crossprod(infl); dimnames(Vipw) <- dimnames(fit$vcov)
  fit$gee$V$ipw <- Vipw; fit$vcov <- Vipw; fit$gee$vdefault <- "ipw"
  fit$ipw <- list(dropout = fd, weights = wt, naive = fit$gee$V$robust, truncate = truncate, stabilized = !is.null(stabilize))
  fit
}
