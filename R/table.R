# ---------------------------------------------------------------------------------------------
# Paper-ready regression tables: one or several models side by side, with switchable columns
# (estimate, CI, SE, test statistic, df, p) and sections (random effects, fit statistics), rendered
# with kableExtra (HTML in the viewer pane; LaTeX or markdown on request). Tables of marginal means
# and contrasts from effects() use the same formatting.
# ---------------------------------------------------------------------------------------------

fmt_num <- function(x, digits) ifelse(is.na(x), "", formatC(x, digits = digits, format = "f"))
fmt_pval <- function(p, digits) {
  out <- formatC(p, digits = digits, format = "f")
  small <- !is.na(p) & p < 10^(-digits)
  out[small] <- paste0("<", formatC(10^(-digits), digits = digits, format = "f"))
  out[is.na(p)] <- ""
  out
}
fmt_ci <- function(lo, hi, digits, sep = " \u2013 ") ifelse(is.na(lo) | is.na(hi), "", paste0(fmt_num(lo, digits), sep, fmt_num(hi, digits)))

# label of the estimate column and whether it is exponentiated
est_label <- function(fit, exponentiate) {
  fam <- fit$family; link <- fam$link
  auto <- fit$type %in% c("cox", "ic_cox") || !is.null(link) && fam$code != 0 && link %in% c("logit", "log")
  ex <- if (identical(exponentiate, "auto")) auto else isTRUE(exponentiate)
  lab <- if (!ex) "Estimates" else if (identical(fit$type, "ic_cox")) "Hazard Ratios" else if (identical(fit$type, "cox")) { if (identical(fit$family$family, "clogit")) "Odds Ratios" else "Hazard Ratios" } else if (identical(link, "logit")) "Odds Ratios" else if (identical(link, "log")) {
    if (isTRUE(fam$count)) "Incidence Rate Ratios" else if (isTRUE(fam$trials)) "Risk Ratios" else "Ratios" } else "exp(Estimates)"
  if (identical(fit$type, "bayes")) lab <- paste(lab, "(posterior mean)")
  list(lab = lab, ex = ex)
}

# rows of the random-effects / fit-statistics section for one model
model_extra_rows <- function(fit, random, stats, digits) {
  rows <- list()
  add <- function(name, value) rows[[length(rows) + 1]] <<- c(name, value)
  if (identical(fit$type, "gee")) {
    g <- fit$gee
    if (random) {
      if (g$corstr %in% c("exchangeable", "ar1")) add(sprintf("Working correlation (%s) \u03b1", g$corstr), fmt_num(g$alpha, digits + 1))
      else add("Working correlation", g$corstr)
      add("Scale (\u03c6)", fmt_num(g$phi, digits + 1))
      add("Clusters", format(g$clusters))
    }
    if ("n" %in% stats) add("Observations", format(fit$nobs))
    if ("aic" %in% stats) add("QIC", fmt_num(g$qic["QIC"], digits))
    return(rows)
  }
  if (random && length(fit$varcor)) {
    if (fit$family$code == 0) add("\u03c3\u00b2", fmt_num(fit$sigma^2, digits))
    for (g in names(fit$varcor)) {
      S <- fit$varcor[[g]]; cn <- colnames(S)
      for (a in seq_along(cn)) add(if (cn[a] == "(Intercept)") sprintf("\u03c4\u2080\u2080 %s", g) else sprintf("\u03c4\u2081\u2081 %s.%s", g, cn[a]), fmt_num(S[a, a], digits))
      if (length(cn) > 1) { R <- stats::cov2cor(S); pr <- which(lower.tri(R), arr.ind = TRUE)
        for (k in seq_len(nrow(pr))) add(sprintf("\u03c1\u2080\u2081 %s", if (nrow(pr) == 1) g else paste0(g, ".", cn[pr[k, 1]])), fmt_num(R[pr[k, 1], pr[k, 2]], digits)) }
    }
  } else if (random && fit$family$code == 0 && !identical(fit$type, "gee")) add("\u03c3\u00b2", fmt_num(fit$sigma^2, digits))
  r2 <- if (any(c("r2", "icc") %in% stats) && !fit$type %in% c("rlm", "rglm", "rp", "ic_cox", "cox")) tryCatch(reg_r2(fit), error = function(e) NULL) else NULL
  if ("icc" %in% stats && !is.null(r2) && length(r2$ICC)) for (g in names(r2$ICC)) add(if (length(r2$ICC) == 1) "ICC" else paste("ICC", g), fmt_num(r2$ICC[[g]], digits))
  if ("groups" %in% stats && length(fit$ngrps)) for (g in names(fit$ngrps)) add(sprintf("N %s", g), format(fit$ngrps[[g]]))
  if ("n" %in% stats) add("Observations", format(fit$nobs))
  if ("r2" %in% stats && !is.null(r2) && is.finite(r2$R2_marginal)) {
    if (length(fit$varcor)) add("Marginal R\u00b2 / Conditional R\u00b2", paste0(fmt_num(r2$R2_marginal, 3), " / ", fmt_num(r2$R2_conditional, 3)))
    else add("R\u00b2", fmt_num(r2$R2_marginal, 3))
  }
  if ("aic" %in% stats && is.finite(fit$logLik)) add("AIC", fmt_num(-2 * fit$logLik + 2 * fit$npar, digits))
  if ("loglik" %in% stats && is.finite(fit$logLik)) add("log-Likelihood", fmt_num(fit$logLik, digits))
  if (identical(fit$type, "bayes") && "n" %in% stats) add("Posterior draws", format(dim(fit$bayes$draws)[1] * dim(fit$bayes$draws)[2]))
  rows
}

#' Publication-ready regression tables
#'
#' One model or several side by side. Each model gets an estimate column and, as chosen, columns for
#' the confidence (or credible) interval, standard error, test statistic, df and p value, followed by
#' a section of random-effect variances, ICC, group sizes, number of observations, R-squared and AIC
#' (QIC for GEE; working correlation and scale for GEE). Logit and log links are shown as odds ratios
#' / rate ratios by default (exponentiate = FALSE for the link scale). Inference settings (ddf, vcov,
#' cluster) are passed to summary(). The table renders through kableExtra (in the viewer pane for
#' HTML) and copies into Word or Excel with its formatting.
#'
#' A reg_effects, reg_means or reg_contrasts object (from effects()) is tabulated the same way, as are ANOVA
#' tables, effect sizes, average marginal effects, pooled multiple-imputation results, power and equivalence
#' tests, and univariable screening tables (reg_univariable()).
#'
#' @param ... fitted models (regfit) or one effects table
#' @param ci,se,stat,df,p which columns to show for each model
#' @param exponentiate "auto" (odds / rate ratios for logit and log links), TRUE or FALSE
#' @param intercept show the intercept row
#' @param random show the random-effects (or GEE working correlation) section
#' @param stats fit statistics to show: any of "n", "groups", "icc", "r2", "aic", "loglik"
#' @param ddf,vcov,cluster,level inference settings (see summary.regfit)
#' @param digits digits for estimates
#' @param p_digits digits for p values (smaller values print as <0.001 for 3 digits)
#' @param labels named character vector renaming terms (names = coefficient names)
#' @param model_names column-group titles (default: the response of each model)
#' @param collapse "none", "ci" (estimate and CI in one cell) or "se" (estimate and SE in one cell)
#' @param title table caption
#' @param format "html" (default), "latex", "markdown", "docx" (a Word file with native tables; needs `file`) or
#'   "data.frame"
#' @param file path of the Word file for format = "docx" (see also reg_docx() for several tables and plots in one file)
#' @return a kableExtra table (or a data frame with format = "data.frame")
#' @export
reg_table <- function(..., ci = TRUE, se = FALSE, stat = FALSE, df = FALSE, p = TRUE, exponentiate = "auto", intercept = TRUE,
                      random = TRUE, stats = c("icc", "groups", "n", "r2", "aic"), ddf = NULL, vcov = NULL, cluster = NULL,
                      level = 0.95, digits = 2, p_digits = 3, labels = NULL, model_names = NULL,
                      collapse = c("none", "ci", "se"), title = NULL, format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL) {
  collapse <- match.arg(collapse); format <- match.arg(format)
  if (format == "docx" && is.null(file)) stop("format = \"docx\" writes a Word file: give file = the .docx path")
  objs <- list(...)
  if (length(objs) == 1 && inherits(objs[[1]], c("reg_effects", "reg_means", "reg_contrasts"))) {
    if (format == "docx") return(reg_docx(stats::setNames(list(objs[[1]]), title %||% ""), file = file))
    return(effects_table(objs[[1]], digits = digits, p_digits = p_digits, title = title, format = format))
  }
  if (length(objs) == 1 && inherits(objs[[1]], c("reg_anova", "reg_eta2", "reg_mfx", "reg_mi", "reg_power", "reg_equiv", "reg_drop1")))
    return(reg_result_table(objs[[1]], digits = digits, p_digits = p_digits, title = title, format = format, file = file))
  if (length(objs) == 1 && inherits(objs[[1]], "reg_pubtab")) {
    if (format == "docx") return(reg_docx(stats::setNames(list(objs[[1]]), title %||% attr(objs[[1]], "title") %||% ""), file = file))
    return(pubtab_render(objs[[1]], format, title))
  }
  if (length(objs) == 1 && inherits(objs[[1]], "reg_uv")) {
    if (format == "docx") return(reg_docx(stats::setNames(list(objs[[1]]), title %||% ""), file = file))
    return(uv_render(objs[[1]], format, title))
  }
  if (!all(vapply(objs, inherits, NA, "regfit"))) stop("reg_table() takes fitted models from reg(), or one effects() result")
  if (is.null(model_names)) model_names <- vapply(objs, function(f) paste(deparse(f$formula[[2]], width.cutoff = 500L), collapse = ""), "")
  model_names <- make.unique(model_names, sep = " ")
  ci_lab <- function(f) if (identical(f$type, "bayes")) sprintf("%g%% CrI", 100 * level) else sprintf("%g%% CI", 100 * level)
  # per model: coefficient table formatted into cells
  blocks <- lapply(objs, function(f) {
    tab <- coef_table(f, ddf, vcov, cluster, level)
    el <- est_label(f, exponentiate)
    est <- tab$estimate; lo <- tab$conf.low; hi <- tab$conf.high; sev <- tab$std.error
    if (el$ex) { est <- exp(tab$estimate); lo <- exp(tab$conf.low); hi <- exp(tab$conf.high); sev <- est * tab$std.error }
    cells <- list()
    est_cell <- fmt_num(est, digits)
    if (collapse == "ci") est_cell <- paste0(est_cell, ifelse(is.na(lo), "", paste0(" (", fmt_ci(lo, hi, digits), ")")))
    if (collapse == "se") est_cell <- paste0(est_cell, " (", fmt_num(sev, digits), ")")
    cells[[el$lab]] <- est_cell
    if (se && collapse != "se") cells[["SE"]] <- fmt_num(sev, digits)
    if (ci && collapse != "ci") cells[[ci_lab(f)]] <- fmt_ci(lo, hi, digits)
    if (stat && !identical(f$type, "bayes")) cells[[if (all(!is.finite(tab$df))) "z" else "t"]] <- fmt_num(tab$statistic, digits)
    if (df && !identical(f$type, "bayes")) cells[["df"]] <- ifelse(is.finite(tab$df), fmt_num(tab$df, 1), "\u221e")
    if (p) { if (identical(f$type, "bayes")) cells[["pd"]] <- fmt_num(tab$pd, 3) else cells[["p"]] <- fmt_pval(tab$p.value, p_digits) }
    list(terms = tab$term, cells = cells, extra = model_extra_rows(f, random, stats, digits), fit = f, ddf = attr(tab, "ddf"), vcov = attr(tab, "vcov"))
  })
  terms <- unique(unlist(lapply(blocks, `[[`, "terms")))
  if (!intercept) terms <- setdiff(terms, "(Intercept)")
  tl <- terms; if (!is.null(labels)) { hit <- tl %in% names(labels); tl[hit] <- labels[tl[hit]] }
  tl[tl == "(Intercept)"] <- "(Intercept)"
  # assemble the character table
  cols <- list(); hdr <- c(" " = 1)
  for (b in seq_along(blocks)) {
    bl <- blocks[[b]]; idx <- match(terms, bl$terms)
    for (nm in names(bl$cells)) { v <- bl$cells[[nm]][idx]; v[is.na(v)] <- ""; cols[[paste0(nm, "\u00a0", b)]] <- v }
    hdr <- c(hdr, stats::setNames(length(bl$cells), model_names[b]))
  }
  body <- data.frame(Predictors = tl, cols, check.names = FALSE, stringsAsFactors = FALSE)
  # extra section: one row per label, value in the first column of each model's block
  xl <- unique(unlist(lapply(blocks, function(bl) vapply(bl$extra, `[`, "", 1))))
  if (length(xl)) {
    ex <- data.frame(Predictors = xl, matrix("", length(xl), ncol(body) - 1, dimnames = list(NULL, names(body)[-1])), check.names = FALSE, stringsAsFactors = FALSE)
    pos <- 2
    for (b in seq_along(blocks)) {
      bl <- blocks[[b]]
      for (r in bl$extra) ex[match(r[1], xl), pos] <- r[2]
      pos <- pos + length(bl$cells)
    }
    body <- rbind(body, ex)
  }
  attr(body, "n_coef") <- length(terms); attr(body, "header") <- hdr
  # column names without the model index
  shown <- body; names(shown) <- sub("\u00a0[0-9]+$", "", names(shown))
  notes <- unique(unlist(lapply(blocks, function(bl) {
    f <- bl$fit
    if (identical(f$type, "bayes")) return(sprintf("Posterior means with %g%% equal-tailed credible intervals; pd = posterior probability of direction.", 100 * level))
    vlab <- switch(bl$vcov, model = "model-based SEs", robust = "robust (sandwich) SEs", MD = "Mancl-DeRouen SEs", KC = "Kauermann-Carroll SEs",
                   FG = "Fay-Graubard SEs", MBN = "Morel-Bokossa-Neerchal SEs", CR0 = "cluster-robust CR0 SEs", CR1 = "cluster-robust CR1 SEs", CR2 = "cluster-robust CR2 SEs", bl$vcov)
    dlab <- switch(bl$ddf, satterthwaite = "Satterthwaite df", `kenward-roger` = "Kenward-Roger df", `kenward-roger-observed` = "Kenward-Roger df (observed information)", `between-within` = "between-within df",
                   residual = "residual df", asymptotic = "z tests", cluster = "t tests on clusters - p df", bl$ddf)
    paste0(vlab, "; ", dlab, ".")
  })))
  sec_lab <- if (any(vapply(blocks, function(bl) identical(bl$fit$type, "gee"), NA))) "Model" else "Random effects and fit"
  attr(body, "notes") <- notes; attr(body, "section_label") <- sec_lab; attr(body, "title") <- title
  if (format == "data.frame") return(body)
  if (format == "docx") return(reg_docx(stats::setNames(list(body), title %||% ""), file = file))
  if (!requireNamespace("kableExtra", quietly = TRUE)) {
    message("kableExtra is not installed: returning the table as a data frame")
    return(body)
  }
  kfmt <- if (format == "markdown") "pipe" else format
  align <- c("l", rep("c", ncol(shown) - 1))
  k <- kableExtra::kbl(shown, format = kfmt, align = align, caption = title, row.names = FALSE, escape = TRUE, booktabs = format == "latex")
  if (format == "markdown") return(k)
  k <- kableExtra::kable_styling(k, full_width = FALSE, bootstrap_options = c("condensed"), latex_options = "hold_position", position = "left")
  if (length(blocks) > 1 || TRUE) k <- kableExtra::add_header_above(k, hdr)
  if (length(xl)) k <- kableExtra::pack_rows(k, sec_lab,
                                             length(terms) + 1, length(terms) + length(xl), bold = FALSE, italic = TRUE)
  k <- kableExtra::footnote(k, general = notes, general_title = "")
  attr(k, "data") <- body
  k
}

# marginal means / contrasts from effects()
effects_table <- function(x, digits = 2, p_digits = 3, title = NULL, format = "html") {
  parts <- if (inherits(x, "reg_effects")) {
    pp <- list()
    if (!is.null(x$means)) pp[["Marginal means"]] <- x$means
    if (!is.null(x$slopes)) pp[["Slopes"]] <- x$slopes
    if (!is.null(x$contrasts)) pp[["Contrasts"]] <- x$contrasts
    if (!is.null(x$simple)) for (nm in names(x$simple)) pp[[paste("Simple effects:", nm)]] <- x$simple[[nm]]
    if (!is.null(x$interaction)) pp[["Interaction contrasts"]] <- x$interaction
    pp
  } else list(Estimates = x)
  fmt_part <- function(t) {
    t <- as.data.frame(t); keep <- setdiff(names(t), c("statistic", "adjust"))
    t <- t[, keep, drop = FALSE]
    for (v in names(t)) if (is.numeric(t[[v]])) {
      t[[v]] <- if (v == "p.value") fmt_pval(t[[v]], p_digits) else if (v == "df") ifelse(is.finite(t[[v]]), fmt_num(t[[v]], 1), "\u221e")
                else if (v == "pd") fmt_num(t[[v]], 3) else fmt_num(t[[v]], digits) }
    if (all(c("conf.low", "conf.high") %in% names(t))) { t$CI <- paste0(t$conf.low, " \u2013 ", t$conf.high); t$conf.low <- NULL; t$conf.high <- NULL }
    if (!is.null(t$df) && all(t$df == "\u221e")) t$df <- NULL
    nm <- names(t); nm[nm == "estimate"] <- "Estimate"; nm[nm == "std.error"] <- "SE"; nm[nm == "p.value"] <- "p"; names(t) <- nm
    t
  }
  tabs <- lapply(parts, fmt_part)
  if (format == "data.frame") return(tabs)
  if (!requireNamespace("kableExtra", quietly = TRUE)) return(tabs)
  # one table per part, stacked with headers (columns can differ between parts)
  out <- lapply(names(tabs), function(nm) {
    k <- kableExtra::kbl(tabs[[nm]], format = if (format == "markdown") "pipe" else format, align = "c", row.names = FALSE,
                         caption = if (is.null(title)) nm else paste0(title, ": ", nm), booktabs = format == "latex")
    if (format == "markdown") k else kableExtra::kable_styling(k, full_width = FALSE, bootstrap_options = "condensed", position = "left")
  })
  if (length(out) == 1) return(out[[1]])
  structure(out, class = "reg_table_list")
}

#' @export
print.reg_table_list <- function(x, ...) {
  if (all(vapply(x, function(k) inherits(k, "kableExtra"), NA)) && interactive()) {
    html <- paste(vapply(x, as.character, ""), collapse = "\n<br>\n")
    print(htmltools::browsable(htmltools::HTML(html)))
  } else for (k in x) print(k)
  invisible(x)
}
