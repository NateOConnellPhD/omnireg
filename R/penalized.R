# Penalized regression: penalty constructors, tuning specification, the formula route through
# reg(), the matrix interface reg_penalized(), and methods.

# ------------------------------------------------------------------------------------------------
# Penalties
# ------------------------------------------------------------------------------------------------

pen_common_args <- c("penalty_factor", "exclude", "lower_limits", "upper_limits", "standardize", "thresh", "maxit",
                     "dfmax", "pmax", "nlambda", "lambda_min_ratio", "lambda", "type_gaussian", "early_stop", "relax", "ranef", "ranef_factor", "pql")

new_penalty <- function(type, alpha = 1, gamma = NULL, ..., groups = NULL, multiplier = NULL, mix = NULL, adaptive = NULL) {
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(names(args) == ""))) stop("arguments must be named")
  bad <- setdiff(names(args), pen_common_args)
  if (length(bad)) stop("unknown penalty arguments: ", paste(bad, collapse = ", "))
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0 || alpha > 1) stop("alpha must be in [0, 1]")
  lam <- args[["lambda"]]
  if (!is.null(lam) && (!is.numeric(lam) || !length(lam) || anyNA(lam) || any(!is.finite(lam)) || any(lam < 0)))
    stop("lambda must be nonnegative and finite")
  structure(c(list(type = type, alpha = alpha, gamma = gamma, groups = groups, multiplier = multiplier, mix = mix,
                   adaptive = adaptive), args), class = "reg_penalty")
}

#' Penalties for penalized regression
#'
#' Penalty specifications for the `penalty` argument of [reg()] (and for [reg_penalized()]). The
#' fit minimizes the (weighted) average negative log-likelihood of the model plus the penalty,
#' along a path of penalty levels \eqn{\lambda}, by coordinate descent on standardized predictors
#' (Friedman, Hastie and Tibshirani 2010), with strong-rule screening (Tibshirani et al. 2012).
#' The penalty level is chosen as set by `tune` in [reg()] (see [reg_tune()]).
#'
#' * `lasso()`: \eqn{\lambda \sum_j f_j |\beta_j|}.
#' * `elastic_net(alpha)`: \eqn{\lambda \sum_j f_j \{\alpha|\beta_j| + (1-\alpha)\beta_j^2/2\}}.
#' * `ridge()`: the elastic net with `alpha = 0`.
#' * `mcp(gamma)`, `scad(gamma)`: the minimax concave (Zhang 2010) and smoothly clipped absolute
#'   deviation (Fan and Li 2001) penalties (Breheny and Huang 2011), with an optional ridge part
#'   (`alpha < 1`). The objective is that of ncvreg: for squared error the response is not
#'   standardized.
#' * `group_lasso(groups)`: \eqn{\lambda \sum_g m_g \|\theta_g\|}, with \eqn{\theta_g} the
#'   coefficients of the group's columns orthonormalized with respect to the observation weights
#'   (Yuan and Lin 2006; Breheny and Huang 2015), so a group enters or leaves as a whole; `penalty`
#'   `"mcp"` or `"scad"` gives the group MCP or SCAD of the group norm. By default each term of the
#'   formula (a factor's dummy columns, a spline basis) is one group and \eqn{m_g} is the square
#'   root of the group's size.
#' * `sparse_group_lasso(groups, mix)`: \eqn{\lambda\{\tau\sum_j f_j|\beta_j| + (1-\tau)\sum_g m_g
#'   \|\beta_g\|\}} with \eqn{\tau} = `mix` (Simon, Friedman, Hastie and Tibshirani 2013): sparse
#'   groups that are themselves sparse.
#' * `adaptive_lasso()`: the lasso with penalty factors \eqn{1/|\tilde\beta_j|^{power}} from an
#'   initial estimate (Zou 2006): a ridge fit tuned by cross-validation (`init = "ridge"`), or the
#'   unpenalized fit (`init = "unpenalized"`), or `weights` given directly.
#' * `lava()`: a dense plus a sparse signal (Chernozhukov, Hansen and Liao 2017): the coefficients are
#'   \eqn{\theta = \beta + \delta}, minimizing \eqn{\|y - \alpha - X(\beta + \delta)\|^2/(2n) +
#'   \lambda_2\|\beta\|^2/2 + \lambda_1\sum_j f_j|\delta_j|}, a ridge part \eqn{\beta} and a lasso part
#'   \eqn{\delta} (squared error). \eqn{\lambda_1} is on the scale of `lasso()`, so lava tends to `lasso(lambda =
#'   lambda1)` as \eqn{\lambda_2} grows, and to ridge as \eqn{\lambda_1} grows. \eqn{\lambda_2} is the ridge penalty
#'   of the objective as written, on the response's own scale; `ridge()`, like glmnet's `alpha = 0`, fits the response
#'   divided by its SD \eqn{s_y}, so its `lambda` equals \eqn{s_y\lambda_2}. The paper's \eqn{(\lambda_1, \lambda_2)}
#'   are \eqn{(2\lambda_1, \lambda_2)} here. The dense part is profiled out exactly, which
#'   leaves a lasso on transformed data with as many rows as the rank of \eqn{X} (the paper's Theorem 3.1), solved
#'   along a path in \eqn{\lambda_1} by the coordinate-descent engine at each \eqn{\lambda_2} of a grid
#'   (`nlambda2` values of \eqn{n\lambda_2} from 10 to \eqn{10^{-4}} times the largest squared singular value of the
#'   standardized design, or `lambda2`). Both penalties are chosen by cross-validation over the grid (`tune =
#'   "cv"`, the default) or by Stein's unbiased risk estimate (`tune = "sure"`) with the paper's degrees of freedom
#'   (Theorem 3.2). `coef(fit, part = "dense")` and `part = "sparse"` give the two parts; `which = "relaxed"` (or
#'   `relax = TRUE`) gives post-lava, the least-squares refit of the sparse part on its support with the dense part
#'   held (the paper's Section 3.4). `coef()` and `predict()` also take `lambda1` and `lambda2`, refitted exactly.
#'   Shared arguments used by lava: `penalty_factor` (of the sparse part), `standardize`, `thresh`, `maxit`,
#'   `nlambda`, `lambda_min_ratio`, `lambda` (\eqn{\lambda_1}: a value or a grid) and `relax`.
#'
#' Arguments shared by all penalties (passed through `...`): `penalty_factor` (relative penalty of
#' each column, rescaled to sum to the number of columns as in glmnet; 0 leaves a column
#' unpenalized, `Inf` excludes it), `exclude`, `lower_limits`, `upper_limits`, `standardize`
#' (default `TRUE`; coefficients are reported on the original scale), `thresh` (convergence
#' threshold, default `1e-7`), `maxit`, `dfmax`, `pmax`, `nlambda` (default 100),
#' `lambda_min_ratio`, `lambda` (a penalty level, which fixes the fit, or a grid),
#' `type_gaussian` (`"covariance"` or `"naive"` updates for squared error) and `relax` (report the
#' relaxed fit: the unpenalized refit on the selected support); for mixed models also `ranef` and
#' `ranef_factor` (random-effect selection, below).
#'
#' @section Mixed models:
#' With random-effects terms in the formula (`(1 + t | g)`, nested and crossed terms, the covariance
#' structures of [reg()]), the lasso, ridge, elastic net, adaptive lasso, MCP and SCAD penalize the
#' fixed effects of a linear mixed model (gaussian) or a generalized linear mixed model (binomial,
#' poisson); the result has class `"reg_penmm"`. A linear mixed model minimizes exactly
#' \deqn{-\ell(\beta, \theta, \sigma^2)/n + \lambda P(\beta),}
#' the marginal likelihood penalized as in Schelldorfer, Buhlmann and van de Geer (2011). Two exact
#' steps meet: coordinate descent in the fixed effects at given covariance parameters, run on the
#' Gram matrix \eqn{X'V^{-1}X} assembled block by block over the connected components of
#' observations and levels (so a sweep costs nothing in the number of observations), and a Newton
#' iteration in the covariance parameters on their profile, which is continuously differentiable
#' with gradient from the envelope theorem: on the pattern of active coefficients, signs and (MCP,
#' SCAD) pieces the penalty is quadratic and the fixed effects and residual variance have closed
#' forms. At the solution the Karush-Kuhn-Tucker conditions hold in the fixed effects and the
#' covariance parameters are stationary. Generalized linear mixed models minimize the Laplace
#' deviance of [reg()]'s fit plus the penalty, by proximal Newton (Lee, Sun and Saunders 2014): the
#' quadratic model takes the Laplace fixed-effect information and differences of the exact gradient
#' in the covariance parameters, coordinate descent solves it with the penalty, and an Armijo search
#' accepts the step; at `lambda = 0` the fit is [reg()]'s Laplace fit, and the solutions meet the
#' Karush-Kuhn-Tucker conditions of the penalized Laplace likelihood. `pql = TRUE` in [reg()] uses
#' penalized quasi-likelihood instead (Breslow and Clayton 1993), as glmmLasso (Groll and Tutz 2014)
#' and rPQL (Hui, Muller and Welsh 2017): the working linear mixed model, with residual variance 1,
#' is solved exactly at each update of the working response.
#'
#' `ranef = TRUE` also selects random effects: the variances of independent random-effect components
#' (terms `(1 | g)`, `(1 + x || g)` or `diag(1 + x | g)`) get the penalty
#' \eqn{n\lambda\sum_k r_k\tau_k} on \eqn{\tau_k \ge 0} (relative variances for linear mixed models),
#' with adaptive weights \eqn{r_k = f / \tilde\tau_k^{power}} from the unpenalized fit (`ranef_factor`
#' = \eqn{f}, default 1). A variance is zero exactly when its one-sided score at zero is below its
#' penalty, so the selection is a penalized boundary score test; the deviance is smooth in the variance
#' on \eqn{\tau \ge 0}. With selection the penalty is chosen on relaxed fits (`relax`, default `TRUE`
#' then): every pair of a fixed-effect support and a random-effect support met along the path is
#' refitted without penalty and scored by its information criterion, so the shrinkage of the
#' variances does not drive the choice and the two kinds of effects need not enter in step; the
#' selected model is reported by its unpenalized fit (`$supports` lists the candidates). Unstructured
#' terms (`(1 + x | g)`) are not selected: give them as `||` terms. The penalty level is chosen by BIC (the default
#' for `tune = "auto"`), `"aic"`, or (linear mixed models) `"cv"`, which leaves out whole blocks and
#' scores their marginal likelihood; information criteria use the exact (gaussian) or Laplace
#' likelihood. The adaptive lasso takes its weights from the unpenalized mixed-model fit (ridge with
#' a small penalty when there are at least as many columns as observations). Methods: `print`,
#' `coef` (any `lambda` of the path), `predict` (`re.form = NA` for the population level; levels
#' not in the fit get zero random effects), `fitted`, `residuals`, `logLik`, `ranef`, `VarCorr`,
#' `plot` (the coefficient path).
#'
#' @param alpha elastic-net mixing parameter (1 lasso, 0 ridge)
#' @param gamma concavity parameter of MCP (default 3) or SCAD (default 3.7)
#' @param groups group of each column of the design matrix (excluding the intercept): a vector, or
#'   `NULL` for one group per formula term
#' @param penalty for `group_lasso()`: `"lasso"`, `"mcp"` or `"scad"` of the group norm
#' @param multiplier optional penalty multiplier of each group (default square root of its size)
#' @param mix share of the lasso part in the sparse group lasso
#' @param weights adaptive lasso: the penalty factors' base estimates (one per column)
#' @param init adaptive lasso: initial estimate when `weights` is not given
#' @param power adaptive lasso: exponent of the weights
#' @param ... shared penalty arguments listed above
#' @return a penalty specification (class `"reg_penalty"`)
#' @references Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths for
#'   generalized linear models via coordinate descent. Journal of Statistical Software 33(1).
#'   Tibshirani, R. et al. (2012). Strong rules for discarding predictors in lasso-type problems.
#'   JRSS B 74, 245-266. Breheny, P. and Huang, J. (2011). Coordinate descent algorithms for
#'   nonconvex penalized regression. Annals of Applied Statistics 5, 232-253. Breheny, P. and
#'   Huang, J. (2015). Group descent algorithms for nonconvex penalized linear and logistic
#'   regression models with grouped predictors. Statistics and Computing 25, 173-187. Simon, N.,
#'   Friedman, J., Hastie, T. and Tibshirani, R. (2013). A sparse-group lasso. JCGS 22, 231-245.
#'   Zou, H. (2006). The adaptive lasso and its oracle properties. JASA 101, 1418-1429.
#'   Chernozhukov, V., Hansen, C. and Liao, Y. (2017). A lava attack on the recovery of sums of dense and sparse
#'   signals. Annals of Statistics 45, 39-76.
#'   Schelldorfer, J., Buhlmann, P. and van de Geer, S. (2011). Estimation for high-dimensional
#'   linear mixed-effects models using l1-penalization. Scandinavian Journal of Statistics 38,
#'   197-214. Groll, A. and Tutz, G. (2014). Variable selection for generalized linear mixed models
#'   by L1-penalized estimation. Statistics and Computing 24, 137-154. Hui, F. K. C., Muller, S. and
#'   Welsh, A. H. (2017). Joint selection in mixed models using regularized PQL. JASA 112,
#'   1323-1333. Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in generalized
#'   linear mixed models. JASA 88, 9-25.
#' @examples
#' set.seed(1)
#' d <- data.frame(matrix(rnorm(200 * 10), 200))
#' d$y <- d$X1 - 0.5 * d$X2 + rnorm(200)
#' fit <- reg(y ~ ., d, penalty = lasso(), tune = reg_tune(nrep = 10, certify = FALSE))
#' coef(fit)
#'
#' # the fixed effects of a linear mixed model
#' d$g <- factor(rep(1:20, each = 10)); d$y <- d$y + rnorm(20)[d$g]
#' fm <- reg(y ~ X1 + X2 + X3 + X4 + X5 + (1 | g), d, penalty = lasso())
#' fm
#' predict(fm, newdata = d[1:3, ])
#' @name reg_penalties
NULL

#' @rdname reg_penalties
#' @export
lasso <- function(...) new_penalty("enet", alpha = 1, ...)

#' @rdname reg_penalties
#' @export
elastic_net <- function(alpha = 0.5, ...) new_penalty("enet", alpha = alpha, ...)

#' @rdname reg_penalties
#' @export
ridge <- function(...) new_penalty("enet", alpha = 0, ...)

#' @rdname reg_penalties
#' @export
mcp <- function(gamma = 3, alpha = 1, ...) {
  if (!(gamma > 1)) stop("gamma must be greater than 1 for MCP")
  new_penalty("mcp", alpha = alpha, gamma = gamma, ...)
}

#' @rdname reg_penalties
#' @export
scad <- function(gamma = 3.7, alpha = 1, ...) {
  if (!(gamma > 2)) stop("gamma must be greater than 2 for SCAD")
  new_penalty("scad", alpha = alpha, gamma = gamma, ...)
}

#' @rdname reg_penalties
#' @export
group_lasso <- function(groups = NULL, penalty = c("lasso", "mcp", "scad"), gamma = NULL, alpha = 1, multiplier = NULL, ...) {
  penalty <- match.arg(penalty)
  if (is.null(gamma)) gamma <- if (penalty == "scad") 4 else 3
  new_penalty(paste0("group_", penalty), alpha = alpha, gamma = gamma, groups = groups, multiplier = multiplier, ...)
}

#' @rdname reg_penalties
#' @export
sparse_group_lasso <- function(groups = NULL, mix = 0.5, multiplier = NULL, ...) {
  if (!is.numeric(mix) || length(mix) != 1 || mix < 0 || mix > 1) stop("mix must be in [0, 1]")
  new_penalty("sgl", alpha = 1, groups = groups, multiplier = multiplier, mix = mix, ...)
}

#' @rdname reg_penalties
#' @export
adaptive_lasso <- function(weights = NULL, init = c("ridge", "unpenalized"), power = 1, alpha = 1, ...) {
  new_penalty("enet", alpha = alpha, adaptive = list(weights = weights, init = match.arg(init), power = power), ...)
}

#' @export
print.reg_penalty <- function(x, ...) {
  nm <- switch(x$type, enet = if (!is.null(x$adaptive)) "adaptive lasso" else if (x$alpha == 1) "lasso" else if (x$alpha == 0) "ridge"
               else paste0("elastic net (alpha = ", format(x$alpha), ")"),
               mcp = paste0("MCP (gamma = ", format(x$gamma), ")"), scad = paste0("SCAD (gamma = ", format(x$gamma), ")"),
               group_lasso = "group lasso", group_mcp = paste0("group MCP (gamma = ", format(x$gamma), ")"),
               group_scad = paste0("group SCAD (gamma = ", format(x$gamma), ")"),
               sgl = paste0("sparse group lasso (mix = ", format(x$mix), ")"), lava = "lava (dense + sparse)")
  cat("Penalty:", nm, "\n")
  invisible(x)
}

pen_label <- function(pen) sub("^Penalty: ", "", utils::capture.output(print.reg_penalty(pen))[1])

# ------------------------------------------------------------------------------------------------
# Tuning
# ------------------------------------------------------------------------------------------------

#' How the penalty level is chosen
#'
#' `method = "oconnell"` carries out the procedure of O'Connell ("The target and stability of
#' cross-validated lasso"): the cross-validation curves of many random K-fold partitions are
#' averaged before minimizing, the model is refitted at the selected penalty multiplied by
#' \eqn{a_K = \{(K-1)/K\}^{1/2}}, which corrects for training sets smaller than the full sample,
#' and the number of partitions is chosen by a sequential rule that certifies, coefficient by
#' coefficient, that an independent analysis of the same data would report the same status (with
#' probability of disagreement at most `eta`). The penalty is searched on the grid refined around
#' the minimum of the averaged curve; status boundaries and the exact right slopes of the curves
#' there give each coefficient's flip probability, an upper confidence bound for it and its
#' certification; the grid law gives the law of the reported model over reruns. It covers the
#' lasso and elastic net (alpha > 0) with a smooth loss used for fitting and validation: squared
#' error, and the deviance of binomial, Poisson and other GLM families (noncanonical links
#' included), without coefficient limits.
#'
#' `method = "cv"`: ordinary (optionally repeated) K-fold cross-validation, with the penalty that
#' minimizes the averaged curve (`rule = "min"`) or the largest within one standard error of the
#' minimum (`rule = "1se"`). The validation loss is the deviance (squared error for gaussian; the
#' multinomial deviance; the cross-validated partial likelihood of Verweij and van Houwelingen
#' (1993) for Cox models).
#'
#' `method = "auto"` (default) uses `"oconnell"` where it applies and `"cv"` otherwise (ridge,
#' MCP, SCAD, group penalties, adaptive lasso, multinomial, several responses and Cox models).
#' `method = "none"` returns the whole path; coefficients and predictions are then requested at a
#' penalty level.
#'
#' `method = "sure"` (for [lava()] only) minimizes Stein's unbiased estimate of the prediction risk, \eqn{RSS/n +
#' 2\sigma^2 df/n}, over the grid of both penalties, with the degrees of freedom of Chernozhukov, Hansen and Liao
#' (2017, Theorem 3.2). \eqn{\sigma} is `lava(sigma = )` if given, else the least-squares residual SD when the design
#' has full column rank and at least 10 residual degrees of freedom, else the residual SD of the cross-validated
#' lasso with its number of nonzero coefficients as degrees of freedom (Reid, Tibshirani and Friedman 2016). For lava,
#' `"auto"` means `"cv"`; the 1-SE rule takes the largest \eqn{\lambda_1} within one standard error of the minimum
#' at the selected \eqn{\lambda_2}.
#'
#' Partitions are drawn with R's random number generator (set a seed for reproducibility) and fold
#' paths run in `nthreads` threads; results do not depend on the number of threads.
#'
#' @param method "auto", "oconnell", "cv", "none", or "sure" ([lava()]); for penalized mixed models also "bic" (what
#'   "auto" and "oconnell" mean there) and "aic"; mixed-model cross-validation leaves out whole blocks
#'   (default 5 folds)
#' @param nfolds number of folds K (default 2 for O'Connell's procedure, 10 for cross-validation)
#' @param nrep partitions: the pilot of the certification, or the number used (default 20 for
#'   O'Connell's procedure, 1 for cross-validation)
#' @param certify choose the number of partitions by the certification rule (O'Connell)
#' @param eta tolerated probability that two independent analyses disagree about a coefficient, and
#'   that a rerun reports a competing minimum (O'Connell)
#' @param gamma error probability of each certification, spent over the looks (O'Connell)
#' @param budget largest number of partitions; looks at `nrep`, `2 nrep`, `4 nrep`, ... (O'Connell)
#' @param rule "min" or "1se" (cross-validation)
#' @param vars coefficients (names or indices) whose certification stops the repetitions (O'Connell)
#' @param candidates penalties to treat as competing candidates (O'Connell)
#' @param at penalties at which to report the slope law (O'Connell)
#' @param foldid optional n x R matrix (or vector) of fold labels 1..K: fixed partitions
#' @param groups optional grouping of the observations: each group is kept in one fold
#' @param stratify `TRUE` to assign folds within outcome classes, or a vector of strata
#' @param nsim Monte Carlo draws for the grid law (O'Connell)
#' @param nthreads number of threads (default `getOption("omnireg.threads")`, else the physical cores)
#' @param stop_after cross-validation (`"cv"`, and lava's): the fold paths of a partition stop once the minimum of its
#'   curve lies this many grid points behind them, so the small-penalty end of the grid, where the fits are slowest, is
#'   fitted only when it can hold the minimum; if the averaged curve's minimum then falls within this many points of
#'   where the partitions stopped, the whole grid is fitted. `Inf` fits the whole grid. Not used by O'Connell's
#'   procedure, whose certification reads the whole grid.
#' @return a tuning specification (class `"reg_tune"`)
#' @references O'Connell, N. The target and stability of cross-validated lasso. Bonett, D. G.
#'   (2006). Approximate confidence interval for standard deviation of nonnormal distributions.
#'   Computational Statistics and Data Analysis 50, 775-782. Verweij, P. J. M. and van
#'   Houwelingen, H. C. (1993). Cross-validation in survival analysis. Statistics in Medicine 12,
#'   2305-2314. Reid, S., Tibshirani, R. and Friedman, J. (2016). A study of error variance estimation in lasso
#'   regression. Statistica Sinica 26, 35-67.
#' @export
reg_tune <- function(method = c("auto", "oconnell", "cv", "none", "bic", "aic", "sure"), nfolds = NULL, nrep = NULL, certify = TRUE, eta = 0.1,
                     gamma = 0.05, budget = 640, rule = c("min", "1se"), vars = NULL, candidates = NULL, at = NULL,
                     foldid = NULL, groups = NULL, stratify = FALSE, nsim = 5000, nthreads = NULL, stop_after = 10) {
  if (!is.numeric(stop_after) || length(stop_after) != 1 || is.na(stop_after) || stop_after < 1)
    stop("stop_after must be a number of grid points (at least 1, or Inf)")
  structure(list(method = match.arg(method), nfolds = nfolds, nrep = nrep, certify = certify, eta = eta, gamma = gamma,
                 budget = budget, rule = match.arg(rule), vars = vars, candidates = candidates, at = at, foldid = foldid,
                 groups = groups, stratify = stratify, nsim = nsim, nthreads = nthreads, stop_after = stop_after), class = "reg_tune")
}

as_reg_tune <- function(tune) {
  if (is.null(tune)) return(reg_tune())
  if (inherits(tune, "reg_tune")) return(tune)
  if (is.character(tune)) return(reg_tune(method = tune))
  stop("tune must be reg_tune(...) or one of \"auto\", \"oconnell\", \"cv\", \"none\", \"bic\", \"aic\", \"sure\"")
}

# ------------------------------------------------------------------------------------------------
# Response and family
# ------------------------------------------------------------------------------------------------

# family -> engine name ("gaussian", "binomial", "poisson", "glm", "multinomial", "mgaussian", "cox")
pen_family <- function(family, y) {
  if (is.function(family)) family <- family()
  fname <- if (is.character(family)) family else family$family
  if (identical(fname, "cox") || inherits(y, "Surv")) return(list(kind = "cox", ties = if (is.list(family)) family$ties %||% "efron" else "efron"))
  if (identical(fname, "multinomial")) return(list(kind = "multinomial"))
  if (identical(fname, "nbinom2") && (!is.list(family) || is.null(family$theta)))
    stop("negative binomial penalized fits need a fixed dispersion: nbinom2(theta = )")
  if (fname %in% c("gaussian", "mgaussian") && is.matrix(y) && ncol(y) > 1) return(list(kind = "mgaussian"))
  codes <- pen_family_codes(if (is.character(family)) family else family)
  list(kind = c("gaussian", "binomial", "poisson", "glm")[codes$code + 1L], codes = codes,
       family = if (is.character(family)) get(family, mode = "function")() else family)
}

# Response for the engine: y (numeric), weights, classes; binomial: 0/1 or proportions with the
# number of trials folded into the weights (two-column counts).
pen_response <- function(y, fk, w) {
  n <- NROW(y)
  out <- list(classnames = NULL, nresp = 1L, extra = list(), w = w)
  if (fk$kind == "cox") {
    if (!inherits(y, "Surv")) stop("Cox models need a Surv() response")
    tp <- attr(y, "type")
    if (tp == "right") { out$y <- as.numeric(y[, 1]); out$extra <- list(status = as.numeric(y[, 2]), ties = as.integer(fk$ties == "efron")) }
    else if (tp == "counting") { out$y <- as.numeric(y[, 2]); out$extra <- list(start = as.numeric(y[, 1]), status = as.numeric(y[, 3]), ties = as.integer(fk$ties == "efron")) }
    else stop("penalized Cox models: right-censored or counting-process (start, stop] responses")
    return(out)
  }
  if (fk$kind == "multinomial") {
    yf <- droplevels(as.factor(y))
    if (nlevels(yf) < 2) stop("the response needs at least two classes")
    out$y <- as.numeric(yf) - 1; out$classnames <- levels(yf); out$nclass <- nlevels(yf)
    return(out)
  }
  if (fk$kind == "mgaussian") {
    y <- as.matrix(y); storage.mode(y) <- "double"
    out$y <- y; out$nresp <- ncol(y); out$classnames <- colnames(y) %||% paste0("y", seq_len(ncol(y)))
    return(out)
  }
  if (fk$kind == "binomial" || (fk$kind == "glm" && identical(fk$codes$variance, 2L))) {
    if (is.matrix(y) && ncol(y) == 2) {
      tot <- rowSums(y)
      if (any(tot <= 0)) stop("binomial counts: every row needs at least one trial")
      out$y <- y[, 1] / tot; out$w <- w * tot; out$classnames <- c("failure", "success")
      return(out)
    }
    if (is.logical(y)) y <- factor(y, levels = c(FALSE, TRUE))
    if (is.factor(y) || is.character(y)) {
      yf <- droplevels(as.factor(y))
      if (nlevels(yf) != 2) stop("a binary response needs exactly two classes")
      out$y <- as.numeric(yf == levels(yf)[2]); out$classnames <- levels(yf)
      return(out)
    }
    if (any(y < 0 | y > 1)) stop("binomial response: 0/1, proportions with weights, a two-level factor, or two-column counts")
    out$y <- as.numeric(y); out$classnames <- c("0", "1")
    return(out)
  }
  if (!is.numeric(y) || NCOL(y) != 1) stop("the response must be numeric")
  out$y <- as.numeric(y)
  out
}

# ------------------------------------------------------------------------------------------------
# The fit
# ------------------------------------------------------------------------------------------------

# Core of a penalized fit on a design matrix. x: dense matrix or dgCMatrix without the intercept;
# y: response; family: family object or name; w, off: weights and offsets; pen: reg_penalty;
# tune: reg_tune; intercept; term_groups: default groups (formula terms). Returns the fit pieces.
pen_fit_core <- function(x, y, family, pen, tune, w = NULL, off = NULL, intercept = TRUE, term_groups = NULL, strata = NULL) {
  n <- NROW(x); p <- ncol(x)
  if (p < 1) stop("the model has no predictors to penalize")
  vnames <- pen_colnames(x)
  if (is.null(w)) w <- rep(1, n)
  if (length(w) != n || anyNA(w) || any(w < 0) || sum(w) <= 0) stop("weights must be nonnegative and not all zero, one per observation")
  fk <- pen_family(family, y)
  resp <- pen_response(y, fk, w)
  w <- resp$w
  tune <- as_reg_tune(tune)
  grouped <- pen$type %in% c("group_lasso", "group_mcp", "group_scad", "sgl")
  # engine settings
  fam <- switch(fk$kind, cox = pen_family_codes("cox"), multinomial = pen_family_codes("multinomial"),
                mgaussian = pen_family_codes("mgaussian"), fk$codes)
  ptype <- switch(pen$type, enet = "lasso", mcp = "mcp", scad = "scad", group_lasso = "lasso", group_mcp = "mcp",
                  group_scad = "scad", sgl = "lasso")
  pf <- pen$penalty_factor
  if (!is.null(pen$adaptive)) pf <- adaptive_weights(x, y, family, pen, w, off, intercept, pf)
  nclass <- if (fk$kind == "multinomial") resp$nclass else if (fk$kind == "mgaussian") resp$nresp else 1L
  sp <- pen_settings(p, fam, penalty = ptype, alpha = pen$alpha, gamma = pen$gamma, intercept = intercept && fk$kind != "cox",
                     standardize = pen$standardize %||% TRUE, thresh = pen$thresh %||% 1e-7, maxit = pen$maxit %||% 1e5,
                     penalty_factor = pf, exclude = pen$exclude, lower_limits = pen$lower_limits %||% -Inf,
                     upper_limits = pen$upper_limits %||% Inf, dfmax = pen$dfmax, pmax = pen$pmax,
                     covariance = if (is.null(pen$type_gaussian)) NULL else pen$type_gaussian == "covariance",
                     early_stop = pen$early_stop %||% TRUE, nclass = nclass, grouped = isTRUE(pen$grouped_multinomial))
  extra <- resp$extra
  if (!is.null(strata)) extra$strata <- as.integer(factor(strata)) - 1L
  if (grouped) {
    gr <- pen$groups %||% term_groups
    if (is.null(gr)) stop("group penalties need groups (or a formula, whose terms are the default groups)")
    if (length(gr) != p) stop("groups must have one entry per column of the design matrix (", p, ")")
    gf <- factor(gr, levels = unique(gr))
    gid <- as.integer(gf) - 1L
    G <- nlevels(gf)
    mult <- pen$multiplier %||% sqrt(as.numeric(table(gf)[levels(gf)]))
    if (length(mult) != G) stop("multiplier must have one value per group")
    extra$group <- gid; extra$group_mult <- as.numeric(mult)
    if (pen$type == "sgl") extra$sgl_tau <- pen$mix
  }
  if (fk$kind == "multinomial" && pen$type != "enet") stop("multinomial fits: lasso, elastic net or ridge penalties")
  if (fk$kind == "mgaussian" && pen$type != "enet") stop("several responses: lasso, elastic net or ridge penalties (a group penalty across responses)")
  if (fk$kind == "cox" && grouped && pen$type == "sgl") stop("the sparse group lasso is not available for Cox models")
  # offsets
  offv <- NULL
  if (!is.null(off)) {
    offv <- as.matrix(off)
    if (nrow(offv) != n) stop("offset must have one row per observation")
    if (fk$kind %in% c("gaussian")) { resp$y <- resp$y - offv[, 1]; offv <- NULL }
    else if (fk$kind == "mgaussian") { resp$y <- resp$y - offv[, rep(1, resp$nresp)]; offv <- NULL }
    else if (fk$kind == "multinomial" && ncol(offv) != nclass) stop("multinomial offsets: a matrix with one column per class")
  }
  method <- tune$method
  lam_fixed <- pen[["lambda"]]
  oconnell_ok <- pen$type == "enet" && pen$alpha > 0 && is.null(pen$adaptive) && fk$kind %in% c("gaussian", "binomial", "poisson", "glm") &&
    !any(is.finite(sp$lower)) && !any(is.finite(sp$upper))
  if (!is.null(lam_fixed) && length(lam_fixed) == 1) method <- "none"
  if (method == "auto") method <- if (oconnell_ok) "oconnell" else "cv"
  if (method %in% c("bic", "aic")) stop("tune = \"", method, "\" is for penalized mixed models; here use \"cv\" or \"oconnell\"")
  if (method == "sure") stop("tune = \"sure\" is for lava(); here use \"cv\" or \"oconnell\"")
  if (method == "oconnell" && !oconnell_ok)
    stop("O'Connell's procedure covers the lasso and elastic net (alpha > 0) for gaussian, binomial, Poisson and other GLM families ",
         "without coefficient limits; use tune = reg_tune(\"cv\")")
  nth <- pen_threads(tune$nthreads)
  lpnames <- if (fk$kind %in% c("multinomial", "mgaussian")) resp$classnames else NULL
  path_fn <- function(lambda = NULL, warm = NULL)
    pen_path(x, resp$y, w, if (is.null(offv)) NULL else as.numeric(offv), sp, lambda, pen$nlambda %||% 100, pen$lambda_min_ratio,
             extra = extra, warm = warm, nresp = resp$nresp, vnames = vnames, lpnames = lpnames)
  tres <- NULL
  if (method == "oconnell") {
    tres <- pen_oconnell(x, list(y = resp$y, off = if (is.null(offv)) numeric(0) else as.numeric(offv)), w, sp,
                         nfolds = tune$nfolds %||% 2, nrep = tune$nrep %||% 20, certify = tune$certify, eta = tune$eta,
                         gamma = tune$gamma, budget = tune$budget, vars = tune$vars, candidates = tune$candidates, at = tune$at,
                         lambda = if (length(lam_fixed) > 1) lam_fixed else NULL, nlambda = pen$nlambda %||% 100,
                         lambda_min_ratio = pen$lambda_min_ratio, foldid = tune$foldid, groups = tune$groups,
                         stratify = tune$stratify, nthreads = nth, nsim = tune$nsim, vnames = vnames)
    path <- tres$fit
    sel <- tres$refit
    lam <- tres$lambda
  } else if (method == "cv") {
    single <- fk$kind %in% c("gaussian", "binomial", "poisson", "glm") && !grouped
    fitter <- if (single) NULL else pen_cv_fitter(x, resp, w, offv, sp, extra, fk, vnames, lpnames, pen, nth, strata)
    tres <- pen_cvstd(x, list(y = if (single) resp$y else NULL, off = if (is.null(offv)) numeric(0) else as.numeric(offv)), w, sp,
                      nfolds = tune$nfolds %||% 10, nrep = tune$nrep %||% 1, rule = tune$rule,
                      lambda = if (length(lam_fixed) > 1) lam_fixed else NULL, nlambda = pen$nlambda %||% 100,
                      lambda_min_ratio = pen$lambda_min_ratio, foldid = tune$foldid, groups = tune$groups,
                      stratify = if (fk$kind == "cox") FALSE else tune$stratify, nthreads = nth, vnames = vnames, fitter = fitter,
                      ycls = if (fk$kind %in% c("binomial", "multinomial")) resp$y else NULL, stop_after = tune$stop_after %||% 10)
    path <- tres$fit
    sel <- tres$refit
    lam <- tres$lambda
  } else {
    path <- path_fn(if (length(lam_fixed)) lam_fixed else NULL)
    if (length(lam_fixed) == 1) { sel <- path_subset(path, 1); lam <- lam_fixed } else { sel <- NULL; lam <- NULL }
  }
  list(path = path, selected = sel, lambda = lam, tune = tres, method = method, settings = sp, family = fk, resp = resp,
       vnames = vnames, extra = extra, offset = offv, weights = w, nobs = n, x = x, pen = pen, path_fn = path_fn)
}

# adaptive lasso penalty factors
adaptive_weights <- function(x, y, family, pen, w, off, intercept, pf) {
  a <- pen$adaptive
  b <- a$weights
  if (is.null(b)) {
    if (a$init == "ridge") {
      f0 <- pen_fit_core(x, y, family, ridge(standardize = pen$standardize %||% TRUE), reg_tune("cv", nfolds = 10), w, off, intercept)
      b <- f0$selected$beta[, 1]
    } else {
      f0 <- pen_fit_core(x, y, family, ridge(lambda = 0, standardize = FALSE, thresh = 1e-12), reg_tune("none"), w, off, intercept)
      b <- f0$selected$beta[, 1]
    }
    b <- as.numeric(b)
    if (length(b) != ncol(x)) b <- b[seq_len(ncol(x))]
    # on the scale of standardized predictors, so that the weights do not depend on units
    if (isTRUE(pen$standardize %||% TRUE)) {
      sdx <- if (inherits(x, "sparseMatrix")) sqrt(pmax(sp_colmeans(x, 2) - sp_colmeans(x, 1)^2, 0)) else sqrt(colMeans(sweep(x, 2, colMeans(x))^2))
      b <- b * sdx
    }
  }
  if (length(b) != ncol(x)) stop("adaptive lasso weights: one per column")
  out <- 1 / pmax(abs(b), 1e-10)^a$power
  if (!is.null(pf)) out <- out * pf
  out
}

# Cross-validation fold fitter for families and penalties outside the single-response C++ route:
# fold paths by the engine, validation losses in R (multinomial deviance, squared error over
# responses, Verweij-van Houwelingen partial likelihood for Cox, deviance for group penalties).
pen_cv_fitter <- function(x, resp, w, offv, sp, extra, fk, vnames, lpnames, pen, nthreads, strata) {
  n <- nrow(x); p <- ncol(x)
  sub_extra <- function(rows) {
    e <- extra
    for (nm in c("status", "start", "strata")) if (!is.null(e[[nm]])) e[[nm]] <- e[[nm]][rows]
    e
  }
  yrows <- function(rows) if (is.matrix(resp$y)) resp$y[rows, , drop = FALSE] else resp$y[rows]
  orows <- function(rows) if (is.null(offv)) NULL else offv[rows, , drop = FALSE]
  fitp <- function(rows, lambda) pen_path(x[rows, , drop = FALSE], yrows(rows), w[rows], if (is.null(orows(rows))) NULL else as.numeric(orows(rows)),
                                          sp, lambda, extra = sub_extra(rows), nresp = resp$nresp, vnames = vnames, lpnames = lpnames)
  lin <- function(path, rows) {
    # linear predictors of rows at every fit of a path: n_rows x L (x nlp)
    xr <- x[rows, , drop = FALSE]
    if (path$nlp == 1) {
      eta <- csc_mul(xr, path$beta)
      eta <- sweep(eta, 2, path$a0, "+")
      if (!is.null(offv)) eta <- eta + offv[rows, 1]
      return(eta)
    }
    L <- length(path$lambda); K <- path$nlp
    out <- array(0, c(length(rows), L, K))
    for (k in seq_len(K)) {
      bk <- as.matrix(path$beta)[(k - 1) * p + seq_len(p), , drop = FALSE]
      e <- as.matrix(xr %*% bk); e <- sweep(e, 2, path$a0[k, ], "+")
      if (!is.null(offv)) e <- e + offv[rows, min(k, ncol(offv))]
      out[, , k] <- e
    }
    out
  }
  vloss <- function(eta, rows) {
    yv <- yrows(rows); wv <- w[rows]
    switch(fk$kind,
      gaussian = colSums(wv * (yv - eta)^2),
      binomial = colSums(wv * 2 * (pmax(eta, 0) + log1p(exp(-abs(eta))) - yv * eta)),
      poisson = colSums(wv * 2 * (ifelse(yv > 0, yv * log(yv), 0) - yv * eta - yv + exp(pmin(eta, 700)))),
      glm = { F <- fk$family; apply(eta, 2, function(e) sum(wv * F$dev.resids(yv, F$linkinv(e), rep(1, length(yv))))) },
      multinomial = {
        L <- dim(eta)[2]
        vapply(seq_len(L), function(l) {
          E <- eta[, l, ]; m <- apply(E, 1, max); lse <- m + log(rowSums(exp(E - m)))
          sum(wv * 2 * (lse - E[cbind(seq_along(yv), yv + 1)]))
        }, 1)
      },
      mgaussian = { L <- dim(eta)[2]; vapply(seq_len(L), function(l) sum(wv * (yv - eta[, l, ])^2), 1) })
  }
  function(foldid, lambda) {
    full <- if (is.null(lambda)) pen_path(x, resp$y, w, if (is.null(offv)) NULL else as.numeric(offv), sp, NULL, pen$nlambda %||% 100,
                                          pen$lambda_min_ratio, extra = extra, nresp = resp$nresp, vnames = vnames, lpnames = lpnames)
            else pen_path(x, resp$y, w, if (is.null(offv)) NULL else as.numeric(offv), sp, lambda, extra = extra, nresp = resp$nresp,
                          vnames = vnames, lpnames = lpnames)
    grid <- full$lambda
    L <- length(grid); R <- ncol(foldid); K <- max(foldid)
    curves <- matrix(NA_real_, R, L)
    FL <- array(0, c(L, K, R)); FW <- matrix(0, K, R)
    maxit <- 0
    wtot <- sum(w)
    for (r in seq_len(R)) {
      tot <- rep(0, L); okL <- L
      for (k in seq_len(K)) {
        val <- which(foldid[, r] == k); tr <- which(foldid[, r] != k)
        fp <- suppressWarnings(fitp(tr, grid))
        if (fp$err != 0) maxit <- maxit + 1
        Lk <- length(fp$lambda); okL <- min(okL, Lk)
        if (fk$kind == "cox") {
          # Verweij and van Houwelingen: l(beta_-k; all) - l(beta_-k; training)
          eall <- csc_mul(x, fp$beta); etr <- eall[tr, , drop = FALSE]
          if (!is.null(offv)) { eall <- eall + offv[, 1]; etr <- etr + offv[tr, 1] }
          st <- if (is.null(extra$strata)) integer(0) else as.integer(extra$strata)
          la <- pen_cox_loglik_cpp(resp$y, extra$status, extra$start %||% numeric(0), st, w, extra$ties, eall)
          lt <- pen_cox_loglik_cpp(resp$y[tr], extra$status[tr], if (is.null(extra$start)) numeric(0) else extra$start[tr],
                                   if (length(st)) st[tr] else integer(0), w[tr], extra$ties, etr)
          lv <- -2 * (la - lt)
        } else {
          lv <- vloss(lin(fp, val), val)
        }
        FL[seq_len(Lk), k, r] <- lv
        FW[k, r] <- sum(w[val])
        tot[seq_len(Lk)] <- tot[seq_len(Lk)] + lv
      }
      cr <- tot / wtot
      cr[seq_len(L) > okL] <- NA
      curves[r, ] <- cr
    }
    list(curves = curves, grid = grid, full = full, fold.loss = FL, fold.weight = FW, maxit = maxit)
  }
}

# ------------------------------------------------------------------------------------------------
# Formula route (from reg())
# ------------------------------------------------------------------------------------------------

fit_penalized <- function(formula, data, family, pen, tune, weights, offset, contrasts, cl, env) {
  if (identical(pen$type, "lava") && inherits(formula, "formula") && length(find_bars(formula))) stop("lava() is for models without random effects")
  if (inherits(formula, "formula") && length(find_bars(formula))) {
    fam0 <- if (is.character(family)) get(family, mode = "function", envir = parent.frame()) else family
    if (is.function(fam0)) fam0 <- fam0()
    if (!identical(fam0$family, "gaussian") && !isTRUE(pen$pql))
      return(fit_penalized_glmm_laplace(formula, data, fam0, pen, tune, weights, offset, contrasts, cl, env))
    if (isTRUE(pen$ranef) && !identical(fam0$family, "gaussian")) stop("random-effect selection: the Laplace fit (pql = FALSE)")
    return(fit_penalized_mm(formula, data, family, pen, tune, weights, offset, contrasts, cl, env))
  }
  is_cox <- (is.list(family) && identical(family$family, "cox")) || (is.function(family) && identical(family, cox)) || is_surv_lhs(formula)
  strata <- NULL
  f2 <- formula
  if (is_cox) {
    sp_ <- split_specials(formula)
    if (length(sp_$cluster)) stop("cluster() is not used by penalized Cox fits")
    if (length(sp_$strata)) {
      sv <- lapply(sp_$strata, function(e) eval(e[[2]], data, env))
      strata <- interaction(sv, drop = TRUE)
      f2 <- sp_$formula
    }
    if (is.function(family) || !is.list(family) || !identical(family$family, "cox")) family <- cox()
  }
  mf <- stats::model.frame(f2, data, na.action = stats::na.omit, drop.unused.levels = TRUE)
  if (!is.null(strata)) {
    omit <- attr(mf, "na.action")
    if (length(omit)) strata <- strata[-omit]
  }
  tt <- stats::terms(mf)
  y <- stats::model.response(mf)
  intercept <- attr(tt, "intercept") == 1 && !is_cox
  X <- stats::model.matrix(tt, mf, contrasts.arg = contrasts)
  asg <- attr(X, "assign")
  keep <- colnames(X) != "(Intercept)"
  X <- X[, keep, drop = FALSE]; asg <- asg[keep]
  tl <- attr(tt, "term.labels")
  groups <- tl[asg]
  n <- nrow(X)
  omit <- attr(mf, "na.action")
  w <- if (is.null(weights)) NULL else { wv <- as.numeric(weights); if (length(omit)) wv <- wv[-omit]; wv }
  off <- stats::model.offset(mf)
  if (!is.null(offset)) { ov <- as.numeric(offset); if (length(omit)) ov <- ov[-omit]; off <- (off %||% 0) + ov }
  lv <- identical(pen$type, "lava")
  core <- if (lv) lava_core(X, y, family, pen, tune, w = w, off = off, intercept = intercept)
          else pen_fit_core(X, y, family, pen, tune, w = w, off = off, intercept = intercept, term_groups = groups, strata = strata)
  core$x <- NULL
  structure(c(core[setdiff(names(core), "intercept")], list(call = cl, formula = formula, terms = tt, xlevels = stats::.getXlevels(tt, mf), contrasts = attr(X, "contrasts"),
                         term_groups = groups, intercept = intercept, y = y, strata = strata, na.action = omit, design = X)),
            class = if (lv) "reg_lava" else "reg_pen")
}

#' Penalized regression on a design matrix
#'
#' The matrix interface of penalized fits: the same engine, penalties and tuning as
#' `reg(..., penalty = )`, for a predictor matrix (dense or a sparse `dgCMatrix`, fitted without
#' densifying) and a response.
#'
#' @param x predictor matrix without an intercept column (numeric matrix, data frame of numeric
#'   columns, or sparse matrix)
#' @param y response: numeric; binary (factor, logical, 0/1) or two-column counts for binomial;
#'   counts for Poisson; a factor for multinomial; a numeric matrix for several gaussian responses;
#'   a `Surv` object for Cox models
#' @param family family object or name ("gaussian", "binomial", "poisson", "multinomial", "cox",
#'   or a glm family such as `Gamma("log")`)
#' @param penalty a penalty from [reg_penalties]
#' @param tune a tuning specification from [reg_tune()]
#' @param weights observation weights
#' @param offset offset of the linear predictor
#' @param intercept fit an unpenalized intercept
#' @param strata Cox models: stratum of each observation
#' @return an object of class `"reg_pen"`
#' @export
reg_penalized <- function(x, y, family = "gaussian", penalty = lasso(), tune = reg_tune(), weights = NULL, offset = NULL,
                          intercept = TRUE, strata = NULL) {
  cl <- match.call()
  if (!missing(family) && !is.null(oc <- own_ctor(substitute(family), parent.frame()))) family <- oc[[1]]
  if (!missing(penalty) && !is.null(oc <- own_ctor(substitute(penalty), parent.frame()))) penalty <- oc[[1]]
  if (!inherits(penalty, "reg_penalty")) stop("penalty must be lasso(), elastic_net(), ridge(), mcp(), scad(), group_lasso(), lava(), ...")
  x <- pen_prepare_x(x)
  if (anyNA(y)) stop("the response has missing values")
  lv <- identical(penalty$type, "lava")
  core <- if (lv) lava_core(x, y, family, penalty, tune, w = weights, off = offset, intercept = intercept)
          else pen_fit_core(x, y, family, penalty, tune, w = weights, off = offset, intercept = intercept && !inherits(y, "Surv"), strata = strata)
  core$x <- NULL
  structure(c(core[setdiff(names(core), "intercept")], list(call = cl, formula = NULL, terms = NULL, intercept = intercept, y = y, strata = strata, design = x)),
            class = if (lv) "reg_lava" else "reg_pen")
}

pen_prepare_x <- function(x) {
  if (is.data.frame(x)) {
    num <- vapply(x, function(v) is.numeric(v) || is.logical(v), logical(1))
    if (!all(num)) stop("x has non-numeric columns; expand factors first (or use reg() with a formula)")
    x <- as.matrix(x) * 1
  }
  if (inherits(x, "sparseMatrix")) {
    if (!inherits(x, "dgCMatrix")) x <- methods::as(methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix"), "dMatrix")
    if (anyNA(x@x)) stop("x has missing values")
    return(x)
  }
  if (!is.matrix(x)) x <- as.matrix(x)
  if (is.logical(x) || is.integer(x)) storage.mode(x) <- "double"
  if (anyNA(x)) stop("x has missing values")
  x
}

# ------------------------------------------------------------------------------------------------
# Methods
# ------------------------------------------------------------------------------------------------

# coefficients of a path at penalty s (interpolated), as a named vector or a matrix (several
# linear predictors: one column each)
pen_coef_at <- function(object, s) {
  path <- object$path
  if (is.null(s)) {
    if (is.null(object$selected)) stop("no penalty was selected (tune = \"none\"): give lambda")
    nb <- interp_coef(object$selected, NULL)[, 1]
  } else nb <- interp_coef(path, s)[, 1]
  pen_shape(nb, object)
}

pen_shape <- function(nb, object) {
  path <- object$path
  if (path$nlp == 1) {
    names(nb) <- c("(Intercept)", object$vnames)
    if (object$family$kind == "cox" || !object$intercept) nb <- nb[-1]
    return(nb)
  }
  K <- path$nlp; p <- path$p
  m <- matrix(0, p + 1, K, dimnames = list(c("(Intercept)", object$vnames), rownames(path$a0)))
  m[1, ] <- nb[seq_len(K)]
  for (k in seq_len(K)) m[-1, k] <- nb[K + (k - 1) * p + seq_len(p)]
  m
}

#' @export
coef.reg_pen <- function(object, lambda = NULL, which = c("reported", "selected", "relaxed"), ...) {
  which <- match.arg(which)
  if (!is.null(lambda)) return(pen_coef_at(object, lambda))
  if (which == "selected") {
    if (!identical(object$method, "oconnell")) stop("which = \"selected\" is for O'Connell's procedure (the fit at lambda-hat without the correction)")
    return(pen_shape(interp_coef(object$tune$selected, NULL)[, 1], object))
  }
  if (which == "relaxed" || isTRUE(object$pen$relax)) return(pen_relaxed(object))
  pen_coef_at(object, NULL)
}

# the unpenalized refit on the support of the reported model
pen_relaxed <- function(object) {
  if (!is.null(object$relaxed)) return(object$relaxed)
  b <- pen_coef_at(object, NULL)
  stop_if_multi <- object$path$nlp > 1
  if (stop_if_multi) stop("relaxed fits are for one linear predictor")
  nz <- which(b[object$vnames] != 0)
  x <- object$design
  sp <- object$settings
  ex <- rep(TRUE, ncol(x)); ex[nz] <- FALSE
  sp2 <- sp; sp2$exclude <- ex; sp2$thresh <- 1e-12; sp2$maxit <- 1e7; sp2$pf <- rep(1, ncol(x))
  sp2$lower <- rep(-Inf, ncol(x)); sp2$upper <- rep(Inf, ncol(x))
  r <- pen_path(x, object$resp$y, object$weights, if (is.null(object$offset)) NULL else as.numeric(object$offset), sp2, 0,
                extra = object$extra, vnames = object$vnames)
  pen_shape(interp_coef(r, NULL)[, 1], object)
}

pen_newx <- function(object, newdata) {
  if (is.null(newdata)) return(object$design)
  if (is.null(object$terms)) return(pen_prepare_x(newdata))
  tt <- stats::delete.response(object$terms)
  mf <- stats::model.frame(tt, newdata, na.action = stats::na.pass, xlev = object$xlevels)
  X <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}

#' @export
predict.reg_pen <- function(object, newdata = NULL, type = c("link", "response", "class"), lambda = NULL,
                            which = c("reported", "selected", "relaxed"), newoffset = NULL, ...) {
  type <- match.arg(type); which <- match.arg(which)
  b <- coef.reg_pen(object, lambda = lambda, which = which)
  X <- pen_newx(object, newdata)
  off <- if (is.null(newdata)) object$offset else newoffset
  kind <- object$family$kind
  if (is.matrix(b)) {
    eta <- sweep(as.matrix(X %*% b[-1, , drop = FALSE]), 2, b[1, ], "+")
    if (!is.null(off)) eta <- eta + as.numeric(off)
    if (kind == "mgaussian" || type == "link") return(eta)
    pr <- exp(eta - apply(eta, 1, max)); pr <- pr / rowSums(pr)
    if (type == "response") return(pr)
    return(factor(object$resp$classnames[max.col(pr, ties.method = "first")], levels = object$resp$classnames))
  }
  bb <- b[object$vnames]
  eta <- drop(as.matrix(X %*% bb)) + (if ("(Intercept)" %in% names(b)) b[["(Intercept)"]] else 0)
  if (!is.null(off)) eta <- eta + as.numeric(off)
  if (type == "link") return(eta)
  mu <- switch(kind, gaussian = eta, binomial = stats::plogis(eta), poisson = exp(eta), cox = exp(eta),
               glm = object$family$family$linkinv(eta))
  if (type == "response") return(mu)
  if (kind != "binomial") stop("type = \"class\" is for binary and multinomial fits")
  factor(ifelse(mu > 0.5, object$resp$classnames[2], object$resp$classnames[1]), levels = object$resp$classnames)
}

#' @export
fitted.reg_pen <- function(object, ...) predict.reg_pen(object, type = "response")

#' @export
nobs.reg_pen <- function(object, ...) object$nobs

#' @export
print.reg_pen <- function(x, digits = 4, ...) {
  kind <- x$family$kind
  fam <- switch(kind, glm = paste0(x$family$family$family, "(", x$family$family$link, ")"), kind)
  cat("Penalized regression:", pen_label(x$pen), "\n")
  cat("Family:", fam, " Observations:", x$nobs, " Columns:", length(x$vnames), "\n")
  if (!is.null(x$formula)) cat("Formula:", deparse(x$formula, width.cutoff = 500L), "\n")
  tn <- x$tune
  if (identical(x$method, "oconnell")) {
    ce <- tn$certification
    cat(sprintf("Penalty chosen by O'Connell's procedure: %d-fold, %d partitions%s\n", tn$nfolds, tn$nrep,
                if (ce$certify) paste0(" (certified at eta = ", format(ce$eta), ")") else ""))
    cat(sprintf("  lambda-hat %s; reported model at a_K lambda-hat = %s (a_K = %s)\n", format(signif(tn$lambda.hat, digits)),
                format(signif(tn$lambda, digits)), format(signif(tn$a, 3))))
    d <- tn$diagnostics
    cat(sprintf("  over reruns with %d partitions: sd of the selected penalty %s; expected disagreements %s\n", tn$nrep,
                format(signif(d$sd.lambda, 3)), format(signif(d$expected.disagreements, 3))))
    v <- d$variables
    nb <- sum(v$status %in% c("certified", "unresolved"))
    if (nb) {
      un <- v$variable[v$status == "unresolved"]
      cat(sprintf("  certified %d of %d coefficients whose status changes in the search%s\n", sum(v$status == "certified"), nb,
                  if (length(un)) paste0("; unresolved: ", paste(utils::head(un, 8), collapse = ", "), if (length(un) > 8) ", ...") else ""))
    }
    cp <- d$competition
    if (cp$candidates > 0) cat(sprintf("  competing minima: %d%s\n", cp$candidates, if (cp$settled) " (settled)" else " (not settled; see summary)"))
  } else if (identical(x$method, "cv")) {
    cat(sprintf("Penalty chosen by %d-fold cross-validation%s (rule \"%s\"): lambda %s (min %s, 1se %s)\n", tn$nfolds,
                if (tn$nrep > 1) paste0(", ", tn$nrep, " partitions") else "", tn$rule, format(signif(tn$lambda, digits)),
                format(signif(tn$lambda.min, digits)), format(signif(tn$lambda.1se, digits))))
  } else if (!is.null(x$lambda)) {
    cat("Penalty fixed at lambda =", format(signif(x$lambda, digits)), "\n")
  } else {
    cat("Path of", length(x$path$lambda), "penalties (no penalty selected; give lambda to coef() or predict())\n")
    return(invisible(x))
  }
  b <- coef(x)
  if (is.matrix(b)) {
    nzr <- rowSums(b[-1, , drop = FALSE] != 0) > 0
    cat("Nonzero predictors:", sum(nzr), "of", length(nzr), "\n")
    print(signif(b[c(TRUE, nzr), , drop = FALSE], digits))
  } else {
    nz <- b != 0
    cat("Nonzero coefficients:", sum(nz[x$vnames]), "of", length(x$vnames), "\n")
    print(signif(b[nz], digits))
  }
  invisible(x)
}

#' @export
summary.reg_pen <- function(object, ...) {
  b <- coef(object)
  out <- list(fit = object, coefficients = b)
  if (identical(object$method, "oconnell")) {
    d <- object$tune$diagnostics
    v <- d$variables
    v <- v[v$retained | v$status != "fixed", , drop = FALSE]
    key <- v$p.disagree
    v <- v[order(-ifelse(is.na(key), 2, key), -ifelse(is.na(v$p.flip), 2, v$p.flip), -abs(v$coef)), , drop = FALSE]
    rownames(v) <- NULL
    out$variables <- v
    out$boundaries <- d$boundaries
    out$competition <- d$competition
    out$law <- d$law[d$law$prob > 0 | d$law$prob.single > 0, , drop = FALSE]
    out$at <- d$at
    out$minima <- d$minima
    out$looks <- object$tune$certification$looks
  } else if (identical(object$method, "cv")) {
    tn <- object$tune
    out$cv <- data.frame(lambda = tn$lambda.grid, cvm = tn$cvm, cvsd = tn$cvsd, nonzero = tn$fit$df[seq_along(tn$lambda.grid)])
  }
  structure(out, class = "summary.reg_pen")
}

#' @export
print.summary.reg_pen <- function(x, digits = 3, ...) {
  print(x$fit, digits = digits + 1)
  fmt <- function(v) {
    pc <- grepl("^p\\.", names(v))
    num <- vapply(v, is.numeric, logical(1)) & !pc
    v[num] <- lapply(v[num], signif, digits)
    v[pc] <- lapply(v[pc], function(z) ifelse(is.na(z), NA, ifelse(z < 1e-4, "<1e-4", formatC(z, digits = digits, format = "g"))))
    v
  }
  if (!is.null(x$variables)) {
    cat("\nCoefficients of the reported model and their stability over reruns\n")
    v <- x$variables
    if (!any(v$competing)) v$competing <- NULL
    print(fmt(v), row.names = FALSE)
    bd <- x$boundaries
    if (nrow(bd)) {
      show <- if (nrow(bd) <= 30) bd else bd[bd$variable %in% v$variable[v$status == "unresolved"], , drop = FALSE]
      if (nrow(show)) {
        cat("\nStatus boundaries", if (nrow(show) < nrow(bd)) " of unresolved coefficients", "\n", sep = "")
        print(fmt(show), row.names = FALSE)
      }
    }
    if (!is.null(x$competition$table)) { cat("\nCompeting minima\n"); print(fmt(x$competition$table), row.names = FALSE) }
    if (!is.null(x$at)) { cat("\nSlope law at the requested penalties\n"); print(fmt(x$at), row.names = FALSE) }
    if (nrow(x$looks) > 1) { cat("\nLooks\n"); print(x$looks, row.names = FALSE) }
  }
  invisible(x)
}

#' The grid law of a model chosen by O'Connell's procedure
#'
#' Equation (grid-law) of O'Connell, "The target and stability of cross-validated lasso". The
#' model reported when search penalty k is selected is \eqn{\beta_{(k)} = b_D(a_K\lambda_k)}. For
#' an average of R curves the selection probabilities are those of the minimizer of a Gaussian
#' vector with the partition mean of the stored curves and their partition covariance divided by
#' R; the reported coefficients then have mean \eqn{M\tilde\pi} and covariance
#' \eqn{M\{\mathrm{diag}(\tilde\pi) - \tilde\pi\tilde\pi^T\}M^T}, and a prediction takes its value
#' under \eqn{\beta_{(k)}} with probability \eqn{\tilde\pi_k}. Variation over partitions, with the
#' data held fixed.
#'
#' @param fit a `reg()` fit tuned by O'Connell's procedure
#' @param nrep number of partitions in the rerun (default the number used), or `"single"` for the
#'   observed frequencies of the stored partitions taken one at a time
#' @param newdata optional data at which to give the mean and standard deviation of predictions
#' @param type "link" or "response" for the predictions
#' @param cov return the covariance matrix of the coefficients
#' @param nsim Monte Carlo draws for the selection probabilities
#' @return a list of class `"reg_grid_law"`
#' @export
reg_grid_law <- function(fit, nrep = NULL, newdata = NULL, type = c("link", "response"), cov = FALSE, nsim = 5000) {
  if (!inherits(fit, "reg_pen") || !identical(fit$method, "oconnell")) stop("fit must be a reg() fit tuned by O'Connell's procedure")
  type <- match.arg(type)
  tn <- fit$tune
  R <- nrep %||% tn$nrep
  se <- tn$search
  grid <- se$lambda
  single <- identical(R, "single")
  okS <- rep(TRUE, length(grid))
  prob <- if (single) single_probs(se$curves, okS) else grid_probs(se$curves, okS, R, nsim)
  Bm <- interp_coef(se$path, NULL)
  rownames(Bm) <- c("(Intercept)", fit$vnames)
  mo <- law_moments(Bm, prob)
  pinc <- pmin(1, pmax(0, drop((Bm != 0) %*% prob)))
  pen <- !fit$settings$exclude & fit$settings$pf > 0
  out <- list(nrep = R, law = data.frame(lambda = grid, corrected = tn$a * grid, prob = prob),
              coefficients = data.frame(coefficient = rownames(Bm), mean = mo$mean, sd = mo$sd, p.include = pinc, row.names = NULL),
              expected.disagreements = sum((2 * pinc * (1 - pinc))[-1][pen]))
  if (cov) { V <- Bm %*% (prob * t(Bm)) - tcrossprod(mo$mean); dimnames(V) <- list(rownames(Bm), rownames(Bm)); out$cov <- V }
  if (!is.null(newdata)) {
    use <- which(prob > 0)
    X <- pen_newx(fit, newdata)
    eta <- as.matrix(X %*% Bm[-1, use, drop = FALSE]); eta <- sweep(eta, 2, Bm[1, use], "+")
    if (type == "response") eta <- switch(fit$family$kind, gaussian = eta, binomial = stats::plogis(eta), poisson = exp(eta),
                                          glm = fit$family$family$linkinv(eta))
    mp <- law_moments(eta, prob[use])
    out$predictions <- data.frame(mean = mp$mean, sd = mp$sd)
  }
  structure(out, class = "reg_grid_law")
}

#' @export
print.reg_grid_law <- function(x, digits = 3, ...) {
  cat("Grid law of the reported model, ", if (identical(x$nrep, "single")) "single partitions (observed selections)" else paste0(x$nrep, " partitions"), "\n", sep = "")
  law <- x$law
  cdf <- cumsum(law$prob[order(law$lambda)])
  lo <- sort(law$lambda)[min(which(cdf >= 0.025))]; hi <- sort(law$lambda)[min(which(cdf >= 0.975))]
  cat(sprintf("Selected penalty: central 95%% between %s and %s over %d search penalties with positive probability\n",
              format(signif(lo, digits)), format(signif(hi, digits)), sum(law$prob > 0)))
  top <- law[order(-law$prob), , drop = FALSE][seq_len(min(10, sum(law$prob > 0))), , drop = FALSE]
  top <- top[order(-top$lambda), , drop = FALSE]
  top[] <- lapply(top, signif, digits)
  cat("Most probable selections\n")
  print(top, row.names = FALSE)
  cf <- x$coefficients[x$coefficients$sd > 0, , drop = FALSE]
  cat("\nCoefficients that vary over reruns (", nrow(cf), " of ", nrow(x$coefficients), ")\n", sep = "")
  if (nrow(cf)) { num <- vapply(cf, is.numeric, logical(1)); cf[num] <- lapply(cf[num], signif, digits); print(cf, row.names = FALSE) }
  cat("\nExpected number of coefficients on which two reruns disagree:", format(signif(x$expected.disagreements, digits)), "\n")
  invisible(x)
}

#' Plots of a penalized fit
#'
#' \describe{
#'   \item{`"path"`}{the coefficient paths against log(lambda), with the selected penalty.}
#'   \item{`"cv"`}{the cross-validation curve. For O'Connell's procedure: single-partition curves
#'     (grey), their average (black), the selected penalty \eqn{\hat\lambda} (dashed) and the
#'     corrected penalty \eqn{a_K\hat\lambda} (solid), and competing minima (circles). For
#'     cross-validation: the mean curve with one standard error, and the min and 1se penalties.}
#'   \item{`"law"`}{O'Connell's procedure: the law of the selected penalty over reruns,
#'     \eqn{P(\hat\lambda_R \le \lambda)}, from the grid law on the search set (steps) and the slope
#'     law of Theorem 3(b) at the refined penalties (points).}
#'   \item{`"stability"`}{O'Connell's procedure: for each coefficient whose status changes in the
#'     search, the grid-law probability that two reruns disagree about it, against `eta`.}
#' }
#' @param x a penalized `reg()` fit
#' @param y not used
#' @param type "path", "cv", "law" or "stability"
#' @param max_curves largest number of single-partition curves drawn
#' @param zoom restrict `"cv"` to penalties where the averaged curve is within 10% of its range of
#'   the minimum
#' @param ... not used
#' @return a ggplot object
#' @export
plot.reg_pen <- function(x, y, type = c("path", "cv", "law", "stability"), max_curves = 100, zoom = TRUE, ...) {
  type <- match.arg(type)
  tn <- x$tune
  oc <- identical(x$method, "oconnell")
  if (type == "path") {
    p <- x$path
    B <- as.matrix(p$beta)
    L <- ncol(B)
    df <- data.frame(loglam = rep(log(p$lambda), each = nrow(B)), coef = as.vector(B), term = rep(rownames(B), L))
    keep <- tapply(df$coef, df$term, function(v) any(v != 0))
    df <- df[df$term %in% names(keep)[keep], , drop = FALSE]
    g <- ggplot2::ggplot(df, ggplot2::aes(.data$loglam, .data$coef, group = .data$term, colour = .data$term)) +
      ggplot2::geom_line() + ggplot2::geom_hline(yintercept = 0, colour = "grey70") +
      ggplot2::labs(x = "log(lambda)", y = "Coefficient", colour = NULL) + reg_theme()
    if (!is.null(x$lambda)) g <- g + ggplot2::geom_vline(xintercept = log(x$lambda), linetype = 1)
    if (oc) g <- g + ggplot2::geom_vline(xintercept = log(tn$lambda.hat), linetype = 2)
    if (length(unique(df$term)) > 12) g <- g + ggplot2::theme(legend.position = "none")
    return(g)
  }
  if (is.null(tn)) stop("the penalty was not chosen by O'Connell's procedure or cross-validation")
  if (type == "cv") {
    ll <- log(tn$lambda.grid)
    ylab <- switch(x$family$kind, gaussian = "Mean squared error", mgaussian = "Mean squared error", cox = "Partial-likelihood deviance", "Deviance")
    if (oc) {
      keep <- seq_len(min(nrow(tn$curves), max_curves))
      cm <- tn$cvm
      near <- if (zoom) which(is.finite(cm) & cm <= min(cm, na.rm = TRUE) + 0.1 * diff(range(cm, na.rm = TRUE))) else which(is.finite(cm))
      cur <- data.frame(loglam = rep(ll, each = length(keep)), value = as.vector(tn$curves[keep, , drop = FALSE]), part = rep(keep, length(ll)))
      avg <- data.frame(loglam = ll, value = cm)
      g <- ggplot2::ggplot() +
        ggplot2::geom_line(data = cur, ggplot2::aes(.data$loglam, .data$value, group = .data$part), colour = "grey50", alpha = 0.35) +
        ggplot2::geom_line(data = avg, ggplot2::aes(.data$loglam, .data$value), linewidth = 0.9) +
        ggplot2::geom_vline(xintercept = log(tn$lambda.hat), linetype = 2) + ggplot2::geom_vline(xintercept = log(tn$lambda)) +
        ggplot2::coord_cartesian(xlim = range(ll[near]), ylim = range(tn$curves[keep, near], na.rm = TRUE)) +
        ggplot2::labs(x = "log(lambda)", y = ylab, subtitle = sprintf("%d partitions (grey), their average (black); selected (dashed), corrected x %s (solid)",
                                                                       tn$nrep, format(signif(tn$a, 3)))) + reg_theme()
      ct <- tn$diagnostics$competition$table
      if (!is.null(ct)) {
        cl <- ct$lambda[ct$role == "candidate"]
        g <- g + ggplot2::geom_point(data = data.frame(loglam = log(cl), value = cm[match(cl, tn$lambda.grid)]),
                                     ggplot2::aes(.data$loglam, .data$value), shape = 1, size = 4, colour = "darkorange", stroke = 1.2)
      }
      return(g)
    }
    df <- data.frame(loglam = ll, cvm = tn$cvm, lo = tn$cvlo, hi = tn$cvup)
    return(ggplot2::ggplot(df, ggplot2::aes(.data$loglam, .data$cvm)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = "grey60", width = 0) +
      ggplot2::geom_point(colour = "firebrick", size = 1.2) +
      ggplot2::geom_vline(xintercept = log(c(tn$lambda.min, tn$lambda.1se)), linetype = c(1, 2)) +
      ggplot2::labs(x = "log(lambda)", y = ylab, subtitle = sprintf("%d-fold cross-validation: min (solid), 1se (dashed)", tn$nfolds)) + reg_theme())
  }
  if (!oc) stop("type = \"", type, "\" is for fits tuned by O'Connell's procedure")
  d <- tn$diagnostics
  if (type == "law") {
    law <- d$law
    o <- order(law$lambda)
    cdf <- cumsum(law$prob[o])
    has <- which(cdf > 1e-4 & cdf < 1 - 1e-4)
    rng <- if (length(has)) range(c(has, max(1, min(has) - 2), min(length(o), max(has) + 2))) else c(1, length(o))
    sel <- rng[1]:rng[2]
    st <- data.frame(loglam = log(law$lambda[o][sel]), cdf = cdf[sel])
    g <- ggplot2::ggplot(st, ggplot2::aes(.data$loglam, .data$cdf)) + ggplot2::geom_step() +
      ggplot2::geom_vline(xintercept = log(tn$lambda.hat), linetype = 2) + ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(x = "log(lambda)", y = sprintf("P(selected penalty <= lambda), %d partitions", tn$nrep),
                    subtitle = "grid law on the search set (steps), slope law (points)") + reg_theme()
    if (!is.null(d$slope.law)) g <- g + ggplot2::geom_point(data = data.frame(loglam = log(d$slope.law$lambda), cdf = d$slope.law$prob),
                                                         size = 0.8, colour = "grey40")
    return(g)
  }
  v <- d$variables
  v <- v[v$status %in% c("certified", "unresolved", "not assessed") & !is.na(v$p.disagree), , drop = FALSE]
  if (!nrow(v)) stop("no coefficient's status changes in the search")
  v <- utils::tail(v[order(v$p.disagree), , drop = FALSE], 40)
  v$variable <- factor(v$variable, levels = v$variable)
  ggplot2::ggplot(v, ggplot2::aes(.data$p.disagree, .data$variable, colour = .data$status)) + ggplot2::geom_point(size = 2) +
    ggplot2::geom_vline(xintercept = tn$certification$eta, linetype = 2) +
    ggplot2::scale_colour_manual(values = c(certified = "grey30", unresolved = "firebrick", `not assessed` = "grey55")) +
    ggplot2::labs(x = sprintf("P(two reruns with %d partitions disagree)", tn$nrep), y = NULL, colour = NULL) + reg_theme()
}

#' @rdname plot.reg_pen
#' @method tidy reg_pen
#' @export
tidy.reg_pen <- function(x, ...) {
  b <- coef(x)
  if (is.matrix(b)) {
    out <- data.frame(term = rep(rownames(b), ncol(b)), class = rep(colnames(b), each = nrow(b)), estimate = as.vector(b))
    return(out[out$estimate != 0 | out$term == "(Intercept)", , drop = FALSE])
  }
  out <- data.frame(term = names(b), estimate = unname(b))
  if (identical(x$method, "oconnell")) {
    v <- x$tune$diagnostics$variables
    i <- match(out$term, v$variable)
    out$status <- v$status[i]; out$p.include <- v$p.include[i]; out$p.flip <- v$p.flip[i]; out$sd.reruns <- v$sd[i]
  }
  rownames(out) <- NULL
  out
}

glance.reg_pen <- function(x, ...) {
  b <- coef(x)
  data.frame(nobs = x$nobs, lambda = x$lambda %||% NA_real_, nonzero = if (is.matrix(b)) sum(rowSums(b[-1, , drop = FALSE] != 0) > 0) else sum(b[x$vnames] != 0),
             method = x$method, partitions = x$tune$nrep %||% NA_integer_, nfolds = x$tune$nfolds %||% NA_integer_)
}

#' Sampling variation of the selection (O'Connell's procedure)
#'
#' Repetition removes the variation that comes from the folds. What remains is variation over
#' datasets: with the folds averaged out, the corrected analysis retains the signals and those null
#' coefficients that survive thresholding at the target penalty, and both the target and the
#' surviving set change from one dataset to the next (Section 5.3 of O'Connell, "The target and
#' stability of cross-validated lasso"). `reg_sampling_law()` estimates that law by simulating the
#' paper's local experiment with its unknowns replaced by estimates: the score \eqn{W} is drawn
#' from \eqn{N(0, \hat\Omega)}; for each draw the target is the minimizer of
#' \eqn{E\{\mathcal C(u; a_K W + K^{-1/2} Z) \mid W\}} (Theorem 1), the expectation taken over
#' `ncopy` copies \eqn{Z}; and the retained set is the support of the local fit at that target.
#'
#' The Hessian \eqn{\hat H} is that of the loss at the reported model, and
#' \eqn{\hat\Omega = \hat\phi \hat H} with \eqn{\hat\phi} the residual variance for squared error
#' and 1 for the likelihoods. Which coefficients are signals is not identified by the lasso and
#' must be supplied or estimated: by default the signals are the retained coefficients whose Wald
#' statistic in the unpenalized refit of the reported model exceeds \eqn{(\log n)^{1/2}}. The
#' result is conditional on that classification and, like the theorem it simulates, a
#' fixed-dimensional approximation.
#'
#' @param fit a `reg()` fit tuned by O'Connell's procedure (lasso, with an intercept, without
#'   observation weights; gaussian, binomial or Poisson)
#' @param signals optional names or indices of the coefficients to treat as signals
#' @param nsim number of simulated datasets (scores)
#' @param ncopy number of copies of the score used for each target
#' @param seed seed for the simulation (the session's random number stream is left untouched)
#' @return a list of class `"reg_sampling_law"`: `coefficients` (role, retained, `p.retain`, the
#'   probability over datasets that the corrected analysis retains it, and `sampling.var`),
#'   `target` (mean and standard deviation over datasets of the target penalty, on the scale of
#'   \eqn{\hat\lambda}), `expected.disagreements` and `signals`
#' @export
reg_sampling_law <- function(fit, signals = NULL, nsim = 300, ncopy = 100, seed = 1) {
  if (!inherits(fit, "reg_pen") || !identical(fit$method, "oconnell")) stop("fit must be a reg() fit tuned by O'Connell's procedure")
  sp <- fit$settings
  if (!isTRUE(sp$intercept)) stop("reg_sampling_law needs a fit with an intercept")
  if (any(fit$weights != fit$weights[1])) stop("reg_sampling_law does not cover observation weights")
  if (!isTRUE(all.equal(sp$alpha, 1))) stop("reg_sampling_law covers the lasso (alpha = 1)")
  fam <- fit$family$kind
  if (!fam %in% c("gaussian", "binomial", "poisson")) stop("reg_sampling_law covers gaussian, binomial and Poisson fits")
  x <- as.matrix(fit$design)
  n <- nrow(x); p <- ncol(x)
  yv <- fit$resp$y
  off <- if (is.null(fit$offset)) numeric(n) else as.numeric(fit$offset)
  b <- coef(fit)
  beta <- as.numeric(b[fit$vnames]); a0 <- b[["(Intercept)"]]
  eta <- a0 + drop(x %*% beta) + off
  mu <- switch(fam, gaussian = eta, binomial = stats::plogis(eta), poisson = exp(eta))
  gw <- switch(fam, gaussian = rep(1, n), binomial = mu * (1 - mu), poisson = mu)
  use <- which(!sp$exclude)
  vp <- sp$pf[use]
  xm <- colMeans(x[, use, drop = FALSE])
  xc <- sweep(x[, use, drop = FALSE], 2, xm)
  xs <- if (isTRUE(sp$standardize)) sqrt(colMeans(xc^2)) else rep(1, length(use))
  if (any(xs == 0)) stop("a predictor is constant")
  Xt <- cbind(1, sweep(xc, 2, xs, "/"))
  H <- crossprod(Xt, gw * Xt) / n
  retained <- beta[use] != 0
  phi <- if (fam == "gaussian") sum((yv - eta)^2) / max(1, n - sum(retained) - 1) else 1
  vn <- fit$vnames[use]
  if (is.null(signals)) {
    A <- which(retained & vp > 0)
    if (length(A) + 1 >= n) stop("too many retained coefficients for the unpenalized refit; give `signals`")
    z <- numeric(0)
    if (length(A)) {
      XA <- cbind(1, x[, use[A], drop = FALSE])
      if (fam == "gaussian") {
        f <- stats::lm.fit(XA, yv)
        se <- sqrt(diag(chol2inv(qr.R(f$qr))) * sum(f$residuals^2) / f$df.residual)
        z <- (f$coefficients / se)[-1]
      } else {
        f <- suppressWarnings(stats::glm.fit(XA, yv, family = if (fam == "binomial") stats::binomial() else stats::poisson(), offset = off))
        se <- sqrt(diag(chol2inv(f$qr$qr[seq_len(f$rank), seq_len(f$rank), drop = FALSE])))
        z <- (f$coefficients / se)[-1]
      }
    }
    sig <- A[is.finite(z) & abs(z) > sqrt(log(n))]
  } else {
    sig <- if (is.character(signals)) match(signals, vn) else match(as.integer(signals), use)
    if (anyNA(sig)) stop("unknown coefficients in signals")
  }
  d <- length(use) + 1L
  role <- rep("null", length(use)); role[vp == 0] <- "unpenalized"; role[sig] <- "signal"
  isnull <- c(FALSE, role == "null")
  zlin <- numeric(d); zlin[1L + sig] <- vp[sig] * sign(beta[use][sig])
  thr <- c(0, vp)
  tn <- fit$tune
  K <- tn$nfolds; a <- tn$a
  ug <- sqrt(n) * a * tn$lambda.grid[tn$searchable]
  Lc <- t(chol(phi * H))
  sim <- pen_with_seed(seed, list(W = Lc %*% matrix(stats::rnorm(d * nsim), d, nsim), Z = Lc %*% matrix(stats::rnorm(d * nsim * ncopy), d, nsim * ncopy)))
  blk <- rep(seq_len(nsim), each = ncopy)
  Tm <- cbind(a * sim$W[, blk, drop = FALSE] + sim$Z / sqrt(K), sim$W)
  M <- ncol(Tm); iw <- nsim * ncopy + seq_len(nsim)
  V <- matrix(0, d, M); G <- Tm
  hd <- diag(H)
  crit <- matrix(0, nsim, length(ug))
  supp <- array(FALSE, c(d, nsim, length(ug)))
  tol <- 1e-7 * sqrt(phi)
  for (k in seq_along(ug)) {
    u <- ug[k]
    for (sweep_i in 1:500) {
      big <- 0
      for (j in seq_len(d)) {
        r <- G[j, ] + hd[j] * V[j, ]
        new <- if (isnull[j]) sign(r) * pmax(abs(r) - u * thr[j], 0) / hd[j] else (r - u * zlin[j]) / hd[j]
        dl <- new - V[j, ]
        nz <- which(dl != 0)
        if (length(nz)) {
          G[, nz] <- G[, nz, drop = FALSE] - tcrossprod(H[, j], dl[nz])
          V[j, ] <- new
          big <- max(big, max(abs(dl[nz])) * sqrt(hd[j]))
        }
      }
      if (big < tol) break
    }
    HV <- Tm - G
    cc <- colSums(V * HV) - 2 * colSums(Tm * V) + 2 * phi * colSums(V[isnull, , drop = FALSE] != 0)
    crit[, k] <- rowsum(cc[seq_len(nsim * ncopy)], blk, reorder = FALSE)[, 1] / ncopy
    supp[, , k] <- V[, iw, drop = FALSE] != 0
  }
  kstar <- apply(crit, 1, which.min)
  kept <- vapply(seq_len(nsim), function(b) supp[, b, kstar[b]], logical(d))[-1, , drop = FALSE]
  pr <- rowMeans(kept)
  pr[role == "signal" | role == "unpenalized"] <- 1
  tab <- data.frame(variable = vn, role = role, retained = retained, p.retain = pr, sampling.var = pr * (1 - pr))
  lam <- ug[kstar] / (sqrt(n) * a)
  structure(list(coefficients = tab, target = c(mean = mean(lam), sd = stats::sd(lam)), at.end = mean(kstar == length(ug)),
                 expected.disagreements = sum(2 * pr * (1 - pr)), signals = vn[sig], nfolds = K, nsim = nsim, ncopy = ncopy, phi = phi),
            class = "reg_sampling_law")
}

#' @export
print.reg_sampling_law <- function(x, digits = 3, ...) {
  f <- function(v) format(signif(v, digits))
  cat("Sampling law of the selection in the local experiment (", x$nfolds, " folds, folds averaged out)\n", sep = "")
  cat("  signals: ", if (length(x$signals)) paste(x$signals, collapse = ", ") else "none", "\n", sep = "")
  cat("  target penalty over datasets: mean ", f(x$target["mean"]), ", standard deviation ", f(x$target["sd"]), "\n", sep = "")
  cat("  expected number of coefficients on which two datasets disagree: ", f(x$expected.disagreements), "\n", sep = "")
  tab <- x$coefficients[x$coefficients$role == "null", , drop = FALSE]
  tab <- tab[order(-tab$p.retain), c("variable", "retained", "p.retain", "sampling.var")]
  tab[3:4] <- lapply(tab[3:4], signif, digits)
  cat("\nNull coefficients\n")
  print(tab, row.names = FALSE)
  invisible(x)
}
