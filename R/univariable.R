# ---------------------------------------------------------------------------------------------
# Univariable screening table: one model per predictor (optionally with fixed adjustment covariates and
# random effects), with an optional multivariable model beside it, as one paper-ready table.
# ---------------------------------------------------------------------------------------------

# coefficient rows of `var` in a fit: label per row (factor levels without the variable prefix)
uv_rows <- function(fit, var, ddf, vcov, cluster, level, exponentiate) {
  tb <- coef_table(fit, ddf, vcov, cluster, level)
  asg <- attr(fit$X, "assign"); if (is.null(asg)) asg <- fit$frame$assign
  tl <- attr(fit$frame$terms, "term.labels"); fac <- attr(fit$frame$terms, "factors")
  tin <- which(vapply(seq_along(tl), function(k) any(fac[, k] > 0 & vapply(rownames(fac), function(r) var %in% all.vars(str2lang(r)), NA)) &&
                                         sum(fac[, k] > 0) == 1, NA))
  cols <- colnames(fit$X)[asg %in% tin]
  i <- match(cols, tb$term)
  el <- est_label(fit, exponentiate)
  est <- tb$estimate[i]; lo <- tb$conf.low[i]; hi <- tb$conf.high[i]
  if (el$ex) { est <- exp(est); lo <- exp(lo); hi <- exp(hi) }
  x <- fit$frame$data[[var]]
  lab <- if (is.factor(x) || is.character(x) || is.logical(x)) sub(paste0("^", gsub("([.()^$*+?|\\\\])", "\\\\\\1", var)), "", cols) else cols
  # overall test of the variable (all its columns), for factors with more than one coefficient
  pj <- NA_real_
  if (length(cols) > 1) { a <- tryCatch(anova(fit, type = "III", ddf = ddf, vcov = vcov, cluster = cluster), error = function(e) NULL)
    if (!is.null(a)) pj <- a$p.value[match(tl[tin][1], a$term)] }
  ref <- if (is.factor(x)) levels(droplevels(x))[1] else if (is.character(x)) sort(unique(x))[1] else if (is.logical(x)) "FALSE" else NA
  list(label = lab, est = est, lo = lo, hi = hi, p = tb$p.value[i], p_joint = pj, ref = ref, est_lab = el$lab, n = fit$nobs)
}

#' Univariable (and multivariable) regression table
#'
#' Fits `outcome ~ predictor` (plus `adjust` covariates and `random` terms) for each predictor in turn and
#' tabulates each predictor's coefficients (factor levels against their reference level, with an overall
#' test for factors with several levels), sample size, estimate (odds / rate / hazard ratios for logit, log
#' and Cox models), CI and p value; with `multivariable = TRUE`, the model with all predictors goes alongside.
#' @param data data frame
#' @param outcome the response as a string (e.g. "y", "cbind(s, f)", "Surv(time, status)")
#' @param predictors character vector of predictors
#' @param adjust optional covariates in every model (not tabulated)
#' @param random optional random-effects terms as a string, e.g. "(1 | site)"
#' @param multivariable add the model with all predictors
#' @param exponentiate "auto", TRUE or FALSE
#' @param ddf,vcov,cluster,level inference settings
#' @param digits,p_digits digits for estimates and p values
#' @param format "html", "latex", "markdown", "docx" (with file) or "data.frame"
#' @param file Word file for format = "docx"
#' @param title caption
#' @param ... passed to reg() (family, weights, ...)
#' @export
reg_univariable <- function(data, outcome, predictors, adjust = NULL, random = NULL, multivariable = FALSE, exponentiate = "auto",
                            ddf = NULL, vcov = NULL, cluster = NULL, level = 0.95, digits = 2, p_digits = 3,
                            format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL, title = NULL, ...) {
  format <- match.arg(format)
  rhs <- function(v) paste(c(v, adjust, random), collapse = " + ")
  fits <- lapply(predictors, function(v) reg(stats::as.formula(paste(outcome, "~", rhs(v)), env = parent.frame(2)), data, ...))
  uv <- Map(function(f, v) uv_rows(f, v, ddf, vcov, cluster, level, exponentiate), fits, predictors)
  mv <- NULL
  if (multivariable) { fm <- reg(stats::as.formula(paste(outcome, "~", rhs(predictors)), env = parent.frame()), data, ...)
    mv <- lapply(predictors, function(v) uv_rows(fm, v, ddf, vcov, cluster, level, exponentiate)) }
  lab <- uv[[1]]$est_lab
  rows <- list()
  for (k in seq_along(predictors)) {
    u <- uv[[k]]; m <- if (!is.null(mv)) mv[[k]]
    isfac <- !is.na(u$ref)
    head <- data.frame(Variable = predictors[k], Level = if (isfac) "" else "", N = format(u$n), est = "", ci = "", p = if (isfac && length(u$label) > 1) fmt_pval(u$p_joint, p_digits) else "",
                       stringsAsFactors = FALSE)
    if (!is.null(m)) { head$aest <- ""; head$aci <- ""; head$ap <- if (isfac && length(m$label) > 1) fmt_pval(m$p_joint, p_digits) else "" }
    body <- data.frame(Variable = "", Level = u$label, N = "", est = fmt_num(u$est, digits), ci = fmt_ci(u$lo, u$hi, digits), p = fmt_pval(u$p, p_digits), stringsAsFactors = FALSE)
    if (!is.null(m)) { j <- match(u$label, m$label); body$aest <- fmt_num(m$est[j], digits); body$aci <- fmt_ci(m$lo[j], m$hi[j], digits); body$ap <- fmt_pval(m$p[j], p_digits) }
    if (isfac) {
      refrow <- body[1, ]; refrow[] <- ""; refrow$Level <- u$ref; refrow$est <- "ref"; if (!is.null(m)) refrow$aest <- "ref"
      rows[[k]] <- rbind(head, refrow, body)
    } else { body$Variable <- predictors[k]; body$Level <- ""; body$N <- format(u$n); rows[[k]] <- body }
  }
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  ci_lab <- sprintf("%g%% CI", 100 * level)
  names(tab)[4:6] <- c(lab, ci_lab, "p"); if (!is.null(mv)) names(tab)[7:9] <- c(paste0(lab, "\u00a0"), paste0(ci_lab, "\u00a0"), "p\u00a0")
  hdr <- c(" " = 3, "Univariable" = 3); if (!is.null(mv)) hdr <- c(hdr, "Multivariable" = 3)
  notes <- c(if (!is.null(adjust)) paste("Each model adjusted for:", paste(adjust, collapse = ", "), "."),
             if (!is.null(random)) paste("Random effects:", random, "."),
             "Factor rows with a p value on the variable line: joint Type III test of all its levels.")
  shown <- tab; names(shown) <- sub("\u00a0$", "", names(shown))
  out <- structure(tab, class = c("reg_uv", "data.frame"), display = shown, header = hdr, notes = notes, fits = fits, title = title,
                   format = format, file = file)
  uv_finish(out, format, file, title)
}

uv_finish <- function(x, format, file, title) {
  if (format == "data.frame") return(x)
  if (format == "docx") { if (is.null(file)) stop("format = \"docx\" needs file ="); return(reg_docx(stats::setNames(list(x), title %||% ""), file = file)) }
  x
}

uv_render <- function(x, format = "html", title = NULL) {
  d <- attr(x, "display")
  if (format == "data.frame" || !requireNamespace("kableExtra", quietly = TRUE)) return(d)
  k <- kableExtra::kbl(d, format = if (format == "markdown") "pipe" else format, align = c("l", "l", rep("c", ncol(d) - 2)), row.names = FALSE,
                       caption = title %||% attr(x, "title"), booktabs = format == "latex")
  if (format == "markdown") return(k)
  k <- kableExtra::kable_styling(k, full_width = FALSE, bootstrap_options = "condensed", position = "left")
  k <- kableExtra::add_header_above(k, attr(x, "header"))
  kableExtra::footnote(k, general = attr(x, "notes"), general_title = "")
}

#' @export
print.reg_uv <- function(x, ...) {
  fmt <- attr(x, "format")
  if (identical(fmt, "html") && interactive()) print(uv_render(x, "html")) else print(attr(x, "display"), row.names = FALSE)
  invisible(x)
}
