# Internal interface to the penalized-regression engine (src/pen*.h): settings and path fits.

pen_family_codes <- function(family) {
  # returns list(code, link, variance, theta, name)
  if (is.character(family)) {
    fam <- match.arg(family, c("gaussian", "binomial", "poisson", "multinomial", "mgaussian", "cox"))
    return(switch(fam,
      gaussian = list(code = 0L, link = 0L, variance = 0L, theta = 1, name = "gaussian"),
      binomial = list(code = 1L, link = 2L, variance = 2L, theta = 1, name = "binomial"),
      poisson = list(code = 2L, link = 1L, variance = 1L, theta = 1, name = "poisson"),
      multinomial = list(code = 4L, link = 2L, variance = 2L, theta = 1, name = "multinomial"),
      mgaussian = list(code = 5L, link = 0L, variance = 0L, theta = 1, name = "mgaussian"),
      cox = list(code = 6L, link = 0L, variance = 0L, theta = 1, name = "cox")))
  }
  if (is.function(family)) family <- family()
  if (!inherits(family, "family") && !is.list(family)) stop("family must be a family object or a name")
  fname <- family$family
  if (identical(fname, "cox")) return(pen_family_codes("cox"))
  if (identical(fname, "multinomial")) return(pen_family_codes("multinomial"))
  links <- c(identity = 0L, log = 1L, logit = 2L, probit = 3L, cloglog = 4L, inverse = 5L, sqrt = 6L, `1/mu^2` = 7L, cauchit = 8L)
  lk <- links[family$link]
  if (is.na(lk)) stop("link '", family$link, "' is not available for penalized fits")
  theta <- 1
  vname <- if (identical(fname, "nbinom2") && !is.null(family$theta)) {
    theta <- family$theta; "nb"
  } else if (grepl("^Negative Binomial", fname)) {
    theta <- as.numeric(sub(".*\\((.*)\\).*", "\\1", fname)); "nb"
  } else switch(sub("^quasi", "", fname), gaussian = "const", binomial = "binom", poisson = "mu", Gamma = "mu2",
                inverse.gaussian = "mu3", NA)
  if (is.na(vname)) stop("family '", fname, "' is not available for penalized fits")
  vv <- c(const = 0L, mu = 1L, binom = 2L, mu2 = 3L, mu3 = 4L, nb = 5L)[[vname]]
  code <- if (vname == "const" && lk == 0L) 0L else if (vname == "binom" && lk == 2L) 1L else if (vname == "mu" && lk == 1L) 2L else 3L
  list(code = code, link = unname(lk), variance = vv, theta = theta,
       name = if (code == 0L) "gaussian" else if (code == 1L) "binomial" else if (code == 2L) "poisson" else fname,
       family = family)
}

# Engine settings. pf: penalty factors (Inf excludes), rescaled to sum to the number of
# predictors that are not excluded.
pen_settings <- function(p, fam, penalty = "lasso", alpha = 1, gamma = NULL, intercept = TRUE, standardize = TRUE,
                         thresh = 1e-7, maxit = 1e5, penalty_factor = NULL, exclude = NULL,
                         lower_limits = -Inf, upper_limits = Inf, dfmax = NULL, pmax = NULL,
                         covariance = NULL, fdev = 1e-5, devmax = 0.999, mnlam = 5L, pmin = 1e-9,
                         early_stop = TRUE, nclass = 1L, grouped = FALSE) {
  pcode <- c(lasso = 0L, enet = 0L, mcp = 1L, scad = 2L)[[penalty]]
  if (is.null(gamma)) gamma <- if (pcode == 2L) 3.7 else 3
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0 || alpha > 1) stop("alpha must be in [0, 1]")
  pf <- if (is.null(penalty_factor)) rep(1, p) else as.numeric(penalty_factor)
  if (length(pf) != p) stop("penalty_factor must have one value per predictor")
  if (anyNA(pf) || any(pf < 0)) stop("penalty_factor must be nonnegative")
  if (is.null(exclude)) exclude <- integer(0)
  exclude <- sort(unique(c(as.integer(exclude), which(pf == Inf))))
  if (length(exclude) && (any(exclude < 1) || any(exclude > p))) stop("exclude is out of range")
  ex <- logical(p); ex[exclude] <- TRUE
  pf[ex] <- 1
  if (max(pf[!ex], 0) <= 0) stop("at least one penalty factor must be positive")
  pf <- pf * p / sum(pf)
  lims <- function(v) { v <- as.numeric(v); if (length(v) == 1) v <- rep(v, p); if (length(v) != p) stop("limits must have length 1 or p"); v }
  lo <- lims(lower_limits); hi <- lims(upper_limits)
  if (any(lo > 0) || any(hi < 0)) stop("lower limits must be nonpositive and upper limits nonnegative")
  if (is.null(dfmax)) dfmax <- p + 1
  if (is.null(pmax)) pmax <- min(dfmax * 2 + 20, p)
  if (is.null(covariance)) covariance <- p < 500
  list(family = fam$code, link = fam$link, variance = fam$variance, theta = fam$theta,
       penalty = pcode, alpha = as.numeric(alpha), gamma = as.numeric(gamma),
       intercept = isTRUE(intercept), standardize = isTRUE(standardize), thresh = as.numeric(thresh),
       maxit = as.numeric(min(maxit, 2^31 - 1)), pf = pf, exclude = ex, lower = lo, upper = hi,
       fdev = if (any(lo == 0 | hi == 0)) 0 else fdev, devmax = devmax, mnlam = as.integer(mnlam),
       dfmax = as.integer(min(dfmax, .Machine$integer.max)), pmax = as.integer(min(pmax, .Machine$integer.max)),
       covariance = isTRUE(covariance), pmin = pmin, early_stop = isTRUE(early_stop),
       nclass = as.integer(nclass), grouped = isTRUE(grouped), cv_stop = 0L)
}

# A path from the engine; lambda NULL gives the default sequence.
pen_run <- function(x, y, w, off, sp, lambda = NULL, nlambda = 100, lambda_min_ratio = NULL, extra = list(),
                    warm = NULL, nresp = 1L) {
  n <- nrow(x); p <- ncol(x)
  if (is.null(lambda)) {
    if (is.null(lambda_min_ratio)) lambda_min_ratio <- if (n < p) 0.01 else 1e-4
    lam <- numeric(0); nl <- as.integer(nlambda)
  } else { lam <- sort(as.numeric(lambda), decreasing = TRUE); nl <- length(lam); lambda_min_ratio <- 1 }
  off <- if (is.null(off)) numeric(0) else as.numeric(off)
  # squared error: an offset moves the response
  if (length(off) && sp$family %in% c(0L, 5L)) { y <- as.numeric(y) - off; off <- numeric(0) }
  if (is.null(warm)) pen_fit_cpp(x, as.numeric(y), nresp, as.numeric(w), off, sp, lam, nl, lambda_min_ratio, extra)
  else pen_fit_cpp(x, as.numeric(y), nresp, as.numeric(w), off, sp, lam, nl, lambda_min_ratio, extra,
                   as.numeric(warm$beta), as.numeric(warm$a0), warm$lambda)
}
