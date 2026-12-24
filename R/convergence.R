# Convergence diagnostics: whether a fit is at an optimum of its objective, from the gradient and Hessian at the
# solution, and which parameters are on the boundary of the parameter space.

#' Convergence diagnostics of a fit
#'
#' Checks that a fit of [reg()] is at an optimum of its objective (the REML criterion or -2 log-likelihood), from the
#' gradient and Hessian at the solution in the parameters the optimizer worked with: the variance parameters and
#' residual SD of linear mixed models (the fixed effects are profiled out), all parameters of generalized linear and
#' generalized linear mixed models.
#'
#' For each parameter not on a bound, `grad_se` is the absolute derivative of the log-likelihood times the parameter's
#' standard error, which is about the change in log-likelihood that a step of one standard error would bring: values
#' near zero mean the optimizer stopped where the log-likelihood is flat. Parameters on a bound (a standard deviation
#' at zero) are listed as boundary estimates and left out of the gradient and Hessian checks. `min_eigen` is the smallest eigenvalue of the Hessian scaled to unit diagonal (a correlation-type matrix):
#' positive at a minimum, near zero where some combination of parameters is barely determined, negative at a saddle.
#' Random-effect covariance matrices that are singular (a standard deviation at zero, or a correlation at +/-1) are
#' listed as boundary estimates (see [reg_singular()]).
#'
#' The status is "converged" when the largest `grad_se` is below `tol_grad` and `min_eigen` above `tol_eigen`,
#' "converged on the boundary" when that holds and some parameter is on its bound, and otherwise "check the fit"
#' with the reason. For models fitted in closed form (linear models without random effects) the status is "closed
#' form"; for model types without these pieces (Cox, GEE, quantile and others) only the optimizer's own report is
#' given.
#' @param fit a model fitted by reg()
#' @param tol_grad largest acceptable gradient in standard-error units (log-likelihood scale)
#' @param tol_eigen smallest acceptable eigenvalue of the scaled Hessian
#' @return an object of class "reg_convergence": `status`, `optimizer` (its message), `evaluations` (objective and
#'   gradient), `max_grad_se`, `min_eigen`, `condition` (ratio of the largest to the smallest eigenvalue of the
#'   scaled Hessian), `boundary` (parameters and covariance terms on the boundary), and `parameters` (one row per
#'   optimizer parameter: name, estimate, gradient of the log-likelihood, SE, grad_se, on_bound)
#' @examples
#' set.seed(1)
#' d <- data.frame(g = factor(rep(1:20, each = 5)), x = rnorm(100))
#' d$y <- d$x + rnorm(20, 0, 0.5)[d$g] + rnorm(100)
#' reg_convergence(reg(y ~ x + (1 + x | g), d))
#' @export
reg_convergence <- function(fit, tol_grad = 1e-3, tol_eigen = 1e-8) conv_check(fit, tol_grad, tol_eigen, cached_only = FALSE)

# cached_only: for linear mixed models, use only the variance-parameter pieces already computed (by summary()'s
# Satterthwaite df), so that printing a summary costs nothing more
conv_check <- function(fit, tol_grad = 1e-3, tol_eigen = 1e-8, cached_only = FALSE) {
  if (!inherits(fit, "regfit")) stop("reg_convergence(): a model fitted by reg()")
  sg <- tryCatch(reg_singular(fit), error = function(e) structure(FALSE, detail = character(0)))
  base <- list(optimizer = fit$message %||% NA_character_, evaluations = c(objective = fit$n_dev %||% NA, gradient = fit$n_grad %||% NA),
               singular = attr(sg, "detail"), tol_grad = tol_grad, tol_eigen = tol_eigen)
  out_of <- function(status, ...) structure(c(list(status = status), base, list(...)), class = "reg_convergence")
  conv_code <- fit$convergence
  if (identical(fit$type, "lm")) return(out_of("closed form", max_grad_se = 0, min_eigen = NA_real_, condition = NA_real_, boundary = character(0), parameters = NULL))
  piece <- NULL
  if (isTRUE(fit$family$code == 0) && fit$type %in% c("lmm", "gls") && !is.null(fit$eng)) {
    vp <- if (!is.null(fit$cache$vp$g)) fit$cache$vp else if (cached_only) NULL else tryCatch(lmm_vp(fit, blocks = FALSE, cache = FALSE), error = function(e) NULL)
    if (!is.null(vp)) {
      # deviance scale: the log-likelihood's gradient is -g / 2 and its covariance 2 H^-1
      on_bd <- !(seq_along(vp$vp) %in% vp$free)
      piece <- list(par = vp$vp, names = vp$names, g = vp$g, H = vp$H, free = vp$free, on_bound = on_bd)
    }
  } else if (!is.null(fit$H) && !is.null(fit$opt_grad) && length(fit$opt_par)) {
    p <- fit$opt_par; np <- length(unlist(fit$psi)); nb <- length(fit$beta); nx <- length(p) - np - nb
    nm <- c(if (np) fit$map$names[seq_len(np)], names(fit$beta), if (nx > 0) (names(fit$extra) %||% paste0("extra", seq_len(nx))))
    if (length(nm) != length(p) || anyNA(nm)) nm <- paste0("par", seq_along(p))
    on_bd <- !(seq_along(p) %in% fit$free)
    piece <- list(par = p, names = nm, g = fit$opt_grad, H = fit$H, free = fit$free, on_bound = on_bd)
  }
  if (is.null(piece)) {
    st <- if (is.null(conv_code) || isTRUE(as.integer(conv_code) == 0L)) "converged (optimizer's report)" else "check the fit: the optimizer reports no convergence"
    return(out_of(st, max_grad_se = NA_real_, min_eigen = NA_real_, condition = NA_real_, boundary = attr(sg, "detail"), parameters = NULL))
  }
  fr <- piece$free
  Hf <- piece$H[fr, fr, drop = FALSE]
  se <- rep(NA_real_, length(piece$par))
  V <- tryCatch(2 * solve(Hf), error = function(e) NULL)
  if (!is.null(V)) se[fr] <- sqrt(pmax(diag(V), 0))
  gl <- -piece$g / 2                                     # gradient of the log-likelihood
  gse <- abs(gl) * se; gse[!(seq_along(gse) %in% fr)] <- NA_real_
  dg <- abs(diag(Hf)); ev <- if (length(fr)) { D <- 1 / sqrt(pmax(dg, .Machine$double.xmin)); eigen(Hf * outer(D, D), symmetric = TRUE, only.values = TRUE)$values } else numeric(0)
  min_ev <- if (length(ev)) min(ev) else NA_real_
  cond <- if (length(ev) && min_ev > 0) max(ev) / min_ev else if (length(ev)) Inf else NA_real_
  mg <- if (any(is.finite(gse))) max(gse, na.rm = TRUE) else if (length(fr)) NA_real_ else 0
  bd <- unique(c(piece$names[piece$on_bound], attr(sg, "detail")))
  ok_g <- is.finite(mg) && mg < tol_grad; ok_e <- !length(ev) || (is.finite(min_ev) && min_ev > tol_eigen)
  status <- if (ok_g && ok_e) { if (length(bd)) "converged on the boundary" else "converged" }
            else if (!ok_e) paste0("check the fit: the Hessian is ", if (is.finite(min_ev) && min_ev < -tol_eigen) "not positive definite (a saddle point, or a direction in which the likelihood keeps rising, as with separated data)"
                                                                     else "singular or nearly so (some combination of parameters is barely determined by the data)")
            else sprintf("check the fit: the gradient is %s standard errors from flat", format(signif(mg, 2)))
  pars <- data.frame(parameter = piece$names, estimate = piece$par, gradient = gl, std.error = se, grad_se = gse, on_bound = piece$on_bound)
  out_of(status, max_grad_se = mg, min_eigen = min_ev, condition = cond, boundary = bd, parameters = pars)
}

#' @export
print.reg_convergence <- function(x, digits = 3, ...) {
  cat("Convergence:", x$status, "\n")
  if (!is.na(x$optimizer)) cat("Optimizer:", x$optimizer, "\n")
  ev <- x$evaluations; if (any(is.finite(ev))) cat(sprintf("Evaluations: %s objective, %s gradient\n", format(ev[["objective"]]), format(ev[["gradient"]])))
  if (is.finite(x$max_grad_se %||% NA)) cat(sprintf("Largest gradient x SE (log-likelihood scale): %s (tolerance %g)\n", format(signif(x$max_grad_se, digits)), x$tol_grad))
  if (is.finite(x$min_eigen %||% NA)) cat(sprintf("Smallest eigenvalue of the scaled Hessian: %s; condition number %s\n", format(signif(x$min_eigen, digits)), format(signif(x$condition, digits))))
  if (length(x$boundary)) cat("On the boundary:", paste(x$boundary, collapse = "; "), "\n")
  if (!is.null(x$parameters)) { y <- x$parameters; for (v in c("estimate", "gradient", "std.error", "grad_se")) y[[v]] <- signif(y[[v]], digits); print(y, row.names = FALSE) }
  invisible(x)
}
