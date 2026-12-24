# ---------------------------------------------------------------------------------------------
# Publication tables and figures that do not start from one fitted model: the descriptive table of
# characteristics by group ("Table 1"), Kaplan-Meier figures with the numbers at risk and their summary
# table, and subgroup analyses of a treatment effect with a forest plot. The tables share one object (a
# character table with column groups, indented rows and notes) rendered by kableExtra, written to Word by
# reg_docx(), or returned as a data frame.
# ---------------------------------------------------------------------------------------------

# "= 0.012" or "< 0.001"
p_eq <- function(p, digits) { f <- fmt_pval(p, digits); ifelse(startsWith(f, "<"), paste("<", substring(f, 2)), paste("=", f)) }

new_pubtab <- function(display, header = NULL, indent = integer(0), notes = NULL, title = NULL, data = NULL, class = NULL,
                       format = "html") {
  rownames(display) <- NULL
  structure(display, class = c(class, "reg_pubtab", "data.frame"), header = header, indent = indent, notes = notes, title = title,
            data = data, format = format)
}

pubtab_plain <- function(x) { d <- x; attributes(d) <- list(names = names(x), row.names = seq_len(nrow(x)), class = "data.frame"); d }

pubtab_render <- function(x, format = attr(x, "format") %||% "html", title = NULL) {
  d <- pubtab_plain(x); ind <- attr(x, "indent"); title <- title %||% attr(x, "title")
  if (format == "data.frame") return(d)
  if (!requireNamespace("kableExtra", quietly = TRUE)) return(d)
  if (format == "markdown") { if (length(ind)) d[ind, 1] <- paste0("&nbsp;&nbsp;&nbsp;", d[ind, 1])
    return(kableExtra::kbl(d, format = "pipe", align = c("l", rep("c", ncol(d) - 1)), caption = title, row.names = FALSE)) }
  k <- kableExtra::kbl(d, format = format, align = c("l", rep("c", ncol(d) - 1)), caption = title, row.names = FALSE, escape = TRUE,
                       booktabs = format == "latex")
  k <- kableExtra::kable_styling(k, full_width = FALSE, bootstrap_options = "condensed", latex_options = "hold_position", position = "left")
  hdr <- attr(x, "header"); if (!is.null(hdr) && length(hdr) > 1) k <- kableExtra::add_header_above(k, hdr)
  if (length(ind)) k <- kableExtra::add_indent(k, ind)
  nt <- attr(x, "notes"); if (length(nt)) k <- kableExtra::footnote(k, general = nt, general_title = "")
  k
}

pubtab_finish <- function(x, format, file, title) {
  if (format == "data.frame") return(pubtab_plain(x))
  if (format == "docx") { if (is.null(file)) stop("format = \"docx\" writes a Word file: give file = the .docx path")
    return(reg_docx(stats::setNames(list(x), title %||% attr(x, "title") %||% ""), file = file)) }
  attr(x, "format") <- format
  x
}

#' @export
print.reg_pubtab <- function(x, ...) {
  fmt <- attr(x, "format") %||% "html"
  if (fmt %in% c("latex", "markdown") && requireNamespace("kableExtra", quietly = TRUE)) { print(pubtab_render(x, fmt)); return(invisible(x)) }
  if (fmt == "html" && interactive() && requireNamespace("kableExtra", quietly = TRUE)) { print(pubtab_render(x, "html")); return(invisible(x)) }
  d <- pubtab_plain(x); ind <- attr(x, "indent"); if (length(ind)) d[ind, 1] <- paste0("   ", d[ind, 1])
  if (!is.null(attr(x, "title"))) cat(attr(x, "title"), "\n\n")
  print(d, row.names = FALSE, right = FALSE)
  if (length(attr(x, "notes"))) cat("\n", paste(attr(x, "notes"), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

# ---- Table 1 --------------------------------------------------------------------------------

wq <- function(x, w, probs) {                     # weighted quantiles: R's type 7 with unit weights
  if (all(w == w[1])) return(stats::quantile(x, probs, names = FALSE, type = 7))
  o <- order(x); x <- x[o]; w <- w[o]; cw <- (cumsum(w) - w / 2) / sum(w)
  stats::approx(cw, x, probs, rule = 2, ties = "ordered")$y
}
wvar <- function(x, w) { sw <- sum(w); m <- sum(w * x) / sw; v1 <- sw - sum(w^2) / sw; if (v1 > 0) sum(w * (x - m)^2) / v1 else NA_real_ }
# standardized mean difference of two groups: continuous (Cohen's d with the average variance) or categorical
# (Yang and Dalton 2012: the Mahalanobis distance of the level proportions, first level dropped)
smd2 <- function(x1, w1, x2, w2, cat) {
  if (!cat) { v <- (wvar(x1, w1) + wvar(x2, w2)) / 2; return(if (is.finite(v) && v > 0) abs(sum(w1 * x1) / sum(w1) - sum(w2 * x2) / sum(w2)) / sqrt(v) else NA_real_) }
  p1 <- vapply(levels(x1), function(l) sum(w1[x1 == l]) / sum(w1), 0); p2 <- vapply(levels(x2), function(l) sum(w2[x2 == l]) / sum(w2), 0)
  if (length(p1) < 2) return(NA_real_)
  d <- (p1 - p2)[-1]; S <- function(p) { q <- p[-1]; diag(q, length(q)) - tcrossprod(q) }
  M <- (S(p1) + S(p2)) / 2; e <- eigen(M, symmetric = TRUE); keep <- e$values > 1e-12 * max(e$values, 1e-300)
  if (!any(keep)) return(if (all(abs(d) < 1e-12)) 0 else NA_real_)
  sqrt(sum((crossprod(e$vectors[, keep, drop = FALSE], d))^2 / e$values[keep]))
}

# Welch's (1951) one-way ANOVA for unequal variances (as stats::oneway.test(var.equal = FALSE), without the formula
# interface, which packages overriding as.character() for formulas break)
welch_anova_p <- function(xs) {
  k <- length(xs); n <- lengths(xs); m <- vapply(xs, mean, 0); v <- vapply(xs, stats::var, 0)
  w <- n / v; sw <- sum(w); mw <- sum(w * m) / sw
  tmp <- sum((1 - w / sw)^2 / (n - 1))
  Fs <- (sum(w * (m - mw)^2) / (k - 1)) / (1 + 2 * (k - 2) * tmp / (k^2 - 1))
  stats::pf(Fs, k - 1, (k^2 - 1) / (3 * tmp), lower.tail = FALSE)
}

#' Descriptive table of characteristics by group ("Table 1")
#'
#' One row per continuous variable (mean (SD), or median \[Q1, Q3\] for the variables in `nonnormal`) and one row per
#' level of each categorical variable (n (%), percentages of the non-missing values), for all rows and for each group
#' of `by`, with a row of missing counts where a variable has missing values. With `test = TRUE` each variable gets
#' a p value for the difference between groups: Welch's t test or Welch's one-way ANOVA for means, the Wilcoxon
#' rank-sum or Kruskal-Wallis test for medians, and the chi-square test (Fisher's exact test when an expected count
#' is below 5) for categorical variables; no test is suppressed for small groups. `smd = TRUE` adds the standardized
#' mean difference (the mean of the pairwise ones for more than two groups; Yang and Dalton's for categorical
#' variables). With `weights` (e.g. inverse probability weights) the summaries and SMDs are weighted and no tests
#' are given, the table then showing balance.
#' @param data data frame
#' @param by optional grouping variable (name)
#' @param vars variables to describe (default: all other columns)
#' @param labels optional named character vector of display labels
#' @param nonnormal continuous variables summarized by median \[Q1, Q3\] (TRUE for all)
#' @param categorical numeric variables to treat as categorical
#' @param weights optional name of a column of non-negative weights
#' @param overall include the column of all rows
#' @param test p values for differences between groups
#' @param smd standardized mean differences
#' @param missing "ifany" (a missing row where there are missing values), "always" or "no"
#' @param digits decimals of means, SDs and quantiles; `pct_digits` of percentages; `p_digits` of p values
#' @param pct_digits,p_digits see digits
#' @param format "html", "latex", "markdown", "docx" (with file) or "data.frame"
#' @param file Word file for format = "docx"
#' @param title caption
#' @export
reg_table1 <- function(data, by = NULL, vars = NULL, labels = NULL, nonnormal = NULL, categorical = NULL, weights = NULL,
                       overall = TRUE, test = TRUE, smd = TRUE, missing = c("ifany", "always", "no"), digits = 1, pct_digits = 1,
                       p_digits = 3, format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL, title = NULL) {
  missing <- match.arg(missing); format <- match.arg(format)
  data <- as.data.frame(data)
  for (v in c(by, weights)) if (!v %in% names(data)) stop("reg_table1(): '", v, "' is not a column of data")
  vars <- vars %||% setdiff(names(data), c(by, weights))
  bad <- setdiff(vars, names(data)); if (length(bad)) stop("reg_table1(): not columns of data: ", paste(bad, collapse = ", "))
  w_all <- if (is.null(weights)) rep(1, nrow(data)) else as.numeric(data[[weights]])
  if (any(!is.finite(w_all) | w_all < 0)) stop("reg_table1(): weights must be finite and non-negative")
  notes <- character(0)
  if (!is.null(by)) {
    b <- data[[by]]; keep <- !is.na(b)
    if (any(!keep)) notes <- c(notes, sprintf("%d rows with missing %s excluded.", sum(!keep), by))
    data <- data[keep, , drop = FALSE]; w_all <- w_all[keep]
    b <- data[[by]]; grp <- if (is.factor(b)) droplevels(b) else factor(b)
  } else grp <- NULL
  if (isTRUE(nonnormal)) nonnormal <- vars
  weighted <- !is.null(weights); if (weighted) test <- FALSE
  G <- if (is.null(grp)) 0 else nlevels(grp)
  cols <- list(); if (overall || G == 0) cols[["Overall"]] <- seq_len(nrow(data))
  if (G) for (l in levels(grp)) cols[[l]] <- which(grp == l)
  fmtn <- function(x) if (weighted && any(abs(x - round(x)) > 1e-8)) formatC(x, digits = 1, format = "f") else formatC(round(x), format = "d", big.mark = ",")
  pct <- function(a, b) formatC(100 * a / b, digits = pct_digits, format = "f")
  num <- function(x) formatC(x, digits = digits, format = "f", big.mark = ",")
  hdr_lab <- vapply(names(cols), function(nm) sprintf("%s (N = %s)", nm, fmtn(sum(w_all[cols[[nm]]]))), "")
  rows <- list(); indent <- integer(0); used <- character(0); nr <- 0
  addrow <- function(lab, vals, p = "", s = "", ind = FALSE) {
    r <- c(lab, vals, if (test && G >= 2) p, if (smd && G >= 2) s); nr <<- nr + 1; rows[[nr]] <<- r; if (ind) indent <<- c(indent, nr) }
  stats_raw <- list()
  for (v in vars) {
    x <- data[[v]]; lab <- if (!is.null(labels) && v %in% names(labels)) labels[[v]] else v
    iscat <- is.factor(x) || is.character(x) || is.logical(x) || v %in% categorical
    miss <- is.na(x); nmiss <- vapply(cols, function(ix) sum(w_all[ix][miss[ix]]), 0)
    pv <- NA_real_; sv <- NA_real_
    if (iscat) {
      xf <- if (is.factor(x)) x else if (is.logical(x)) factor(x, levels = c(FALSE, TRUE)) else factor(x)
      ok <- !miss
      if (G >= 2) {
        if (test) { tb <- table(xf[ok], grp[ok]); tb <- tb[rowSums(tb) > 0, colSums(tb) > 0, drop = FALSE]
          if (nrow(tb) >= 2 && ncol(tb) >= 2) {
            ex <- outer(rowSums(tb), colSums(tb)) / sum(tb)
            if (any(ex < 5)) {
              sim <- function() { seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
                on.exit(if (!is.null(seed)) assign(".Random.seed", seed, globalenv())); set.seed(20261223)
                used <<- union(used, "fisher_sim"); stats::fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value }
              pv <- if (all(dim(tb) == 2) || sum(tb) <= 500) { used <- union(used, "fisher"); tryCatch(stats::fisher.test(tb, workspace = 2e7)$p.value, error = function(e) sim()) } else sim() }
            else { pv <- suppressWarnings(stats::chisq.test(tb, correct = FALSE)$p.value); used <- union(used, "chisq") } } }
        if (smd) { pr <- utils::combn(G, 2); sv <- mean(apply(pr, 2, function(ij) { a <- cols[[levels(grp)[ij[1]]]]; bb <- cols[[levels(grp)[ij[2]]]]
          a <- a[ok[a]]; bb <- bb[ok[bb]]; smd2(xf[a], w_all[a], xf[bb], w_all[bb], TRUE) })) }
      }
      addrow(paste0(lab, ", n (%)"), rep("", length(cols)), fmt_pval(pv, p_digits), if (is.finite(sv)) formatC(sv, digits = 3, format = "f") else "")
      for (l in levels(xf)) {
        vals <- vapply(cols, function(ix) { ix <- ix[!miss[ix]]; tot <- sum(w_all[ix]); a <- sum(w_all[ix][xf[ix] == l])
          if (tot > 0) sprintf("%s (%s)", fmtn(a), pct(a, tot)) else "0 (\u2013)" }, "")
        addrow(l, vals, ind = TRUE)
      }
    } else {
      x <- as.numeric(x); med <- v %in% nonnormal
      vals <- vapply(cols, function(ix) { ix <- ix[!miss[ix]]; if (!length(ix)) return("\u2013"); xx <- x[ix]; ww <- w_all[ix]
        if (med) { q <- wq(xx, ww, c(0.5, 0.25, 0.75)); sprintf("%s [%s, %s]", num(q[1]), num(q[2]), num(q[3])) }
        else sprintf("%s (%s)", num(sum(ww * xx) / sum(ww)), if (length(xx) > 1) num(sqrt(wvar(xx, ww))) else "\u2013") }, "")
      if (G >= 2) {
        ok <- !miss; xs <- split(x[ok], grp[ok]); xs <- xs[lengths(xs) > 0]
        if (test && length(xs) >= 2) {
          pv <- tryCatch(if (med) { if (length(xs) == 2) { used <- union(used, "wilcox"); suppressWarnings(stats::wilcox.test(xs[[1]], xs[[2]])$p.value) } else { used <- union(used, "kruskal"); stats::kruskal.test(xs)$p.value } }
                         else if (length(xs) == 2) { used <- union(used, "welch_t"); stats::t.test(xs[[1]], xs[[2]])$p.value }
                         else { used <- union(used, "welch_anova"); welch_anova_p(xs) },
                         error = function(e) NA_real_) }
        if (smd) { pr <- utils::combn(G, 2); sv <- mean(apply(pr, 2, function(ij) { a <- cols[[levels(grp)[ij[1]]]]; bb <- cols[[levels(grp)[ij[2]]]]
          a <- a[ok[a]]; bb <- bb[ok[bb]]; if (length(a) < 2 || length(bb) < 2) NA_real_ else smd2(x[a], w_all[a], x[bb], w_all[bb], FALSE) })) }
      }
      addrow(paste0(lab, if (med) ", median [Q1, Q3]" else ", mean (SD)"), vals, fmt_pval(pv, p_digits), if (is.finite(sv)) formatC(sv, digits = 3, format = "f") else "")
    }
    if (missing == "always" || (missing == "ifany" && any(nmiss > 0))) {
      tot <- vapply(cols, function(ix) sum(w_all[ix]), 0)
      addrow("Missing", sprintf("%s (%s)", vapply(nmiss, fmtn, ""), pct(nmiss, pmax(tot, 1e-300))), ind = TRUE)
    }
    stats_raw[[v]] <- list(p.value = pv, smd = sv)
  }
  disp <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(disp) <- c("Characteristic", hdr_lab, if (test && G >= 2) "p", if (smd && G >= 2) "SMD")
  tl <- c(welch_t = "Welch's t test", welch_anova = "Welch's one-way ANOVA", wilcox = "Wilcoxon rank-sum test", kruskal = "Kruskal-Wallis test",
          chisq = "chi-square test", fisher = "Fisher's exact test (an expected count below 5)", fisher_sim = "Fisher's exact test by simulation (1e5 tables) for larger tables with an expected count below 5")
  if (length(used)) notes <- c(paste0("p values: ", paste(tl[intersect(names(tl), used)], collapse = "; "), "."), notes)
  if (smd && G > 2) notes <- c(notes, "SMD: mean of the pairwise standardized mean differences.")
  if (weighted) notes <- c(notes, sprintf("Weighted by %s; N, counts, means and SMDs are weighted.", weights))
  ex <- (test && G >= 2) + (smd && G >= 2)
  hdr <- if (G >= 1) c(stats::setNames(1 + (overall && G >= 1), " "), stats::setNames(G, by), if (ex) stats::setNames(ex, "  ")) else NULL
  out <- new_pubtab(disp, header = hdr, indent = indent, notes = notes, title = title, data = stats_raw, class = "reg_table1")
  pubtab_finish(out, format, file, title)
}

# ---- Kaplan-Meier ---------------------------------------------------------------------------

km_groups <- function(formula, data) {
  if (!inherits(formula, "formula") || length(formula) != 3) stop("give a formula Surv(time, status) ~ groups (or ~ 1)")
  data <- as.data.frame(data)
  mf <- stats::model.frame(formula, data, na.action = stats::na.omit)
  yr <- mf[[1]]; if (!inherits(yr, "Surv")) stop("the response must be a Surv() object")
  pp <- surv_parts(yr); rhs <- attr(stats::terms(formula), "term.labels")
  g <- if (length(rhs)) fast_groups(lapply(rhs, function(v) mf[[v]])) else structure(rep(1L, nrow(mf)), levels = "All", class = "factor")
  if (length(rhs) > 1) levels(g) <- gsub("\\.", ", ", levels(g))
  list(start = pp$start, stop = pp$stop, status = pp$status, g = g, rhs = rhs, n = nrow(mf))
}

# KM table of one group with confidence limits ("log": on log S, as survival::survfit; "log-log"; "plain")
km_ci <- function(start, stop, status, level, conf_type) {
  k <- km_fast(start, stop, status); z <- stats::qnorm(1 - (1 - level) / 2); se <- sqrt(k$varH)
  lims <- switch(conf_type,
    log = cbind(pmin(1, k$surv * exp(-z * se)), pmin(1, k$surv * exp(z * se))),
    `log-log` = { ll <- log(-log(k$surv)); sl <- se / abs(log(k$surv)); cbind(exp(-exp(ll + z * sl)), exp(-exp(ll - z * sl))) },
    plain = cbind(pmax(0, k$surv - z * k$surv * se), pmin(1, k$surv + z * k$surv * se)))
  lims[k$surv <= 0, ] <- 0; lims[!is.finite(lims)] <- NA
  k$lower <- lims[, 1]; k$upper <- lims[, 2]; k
}
km_at_risk <- function(start, stop, t) vapply(t, function(tt) sum(stop >= tt & (start < tt | (tt <= 0 & start <= tt))), 0)
# first time a step curve falls to p or below (the midpoint of a flat stretch exactly at p, as survival's quantile())
km_quantile <- function(time, curve, p = 0.5) {
  i <- which(!is.na(curve) & curve <= p + 1e-12)[1]; if (is.na(i)) return(NA_real_)
  if (abs(curve[i] - p) < 1e-12 && i < length(time)) (time[i] + time[i + 1]) / 2 else time[i]
}

#' Kaplan-Meier summary table
#'
#' For each group of `Surv(time, status) ~ groups`: the number of subjects and events, the median survival with its
#' confidence interval (as survival::survfit: the times where the confidence limits of S(t) cross one half), and the
#' survival probability with its confidence interval at `times`; the log-rank test of the groups in a note.
#' @param formula Surv(time, status) ~ groups (or ~ 1)
#' @param data data frame
#' @param times optional times for survival probabilities
#' @param level confidence level
#' @param conf_type "log" (default, as survfit), "log-log" or "plain"
#' @param digits decimals of times; survival probabilities get `pct_digits` decimals as percentages
#' @param pct_digits see digits
#' @param format,file,title as reg_table1()
#' @export
reg_km_table <- function(formula, data, times = NULL, level = 0.95, conf_type = c("log", "log-log", "plain"), digits = 1, pct_digits = 1,
                         format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL, title = NULL) {
  conf_type <- match.arg(conf_type); format <- match.arg(format)
  kg <- km_groups(formula, data); lv <- levels(kg$g)
  ci <- sprintf("%g%% CI", 100 * level)
  num <- function(x) ifelse(is.na(x), "NR", formatC(x, digits = digits, format = "f"))
  raw <- list(); rows <- lapply(lv, function(l) {
    i <- which(kg$g == l); k <- km_ci(kg$start[i], kg$stop[i], kg$status[i], level, conf_type)
    med <- km_quantile(k$time, k$surv); mlo <- km_quantile(k$time, k$lower); mhi <- km_quantile(k$time, k$upper)
    r <- c(Group = l, N = format(length(i)), Events = format(sum(kg$status[i] == 1)), Median = sprintf("%s (%s, %s)", num(med), num(mlo), num(mhi)))
    st <- NULL
    if (length(times)) { st <- data.frame(time = times, surv = km_at(k, times), lower = c(1, k$lower)[findInterval(times, k$time) + 1],
                                          upper = c(1, k$upper)[findInterval(times, k$time) + 1])
      st[times > max(kg$stop[i]), c("surv", "lower", "upper")] <- NA
      r <- c(r, stats::setNames(ifelse(is.na(st$surv), "\u2013", sprintf("%s (%s, %s)", formatC(100 * st$surv, digits = pct_digits, format = "f"),
               formatC(100 * st$lower, digits = pct_digits, format = "f"), formatC(100 * st$upper, digits = pct_digits, format = "f"))),
               paste0("S(", format(times), "), %"))) }
    raw[[l]] <<- list(n = length(i), events = sum(kg$status[i] == 1), median = c(estimate = med, lower = mlo, upper = mhi), survival = st)
    r })
  disp <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(disp)[4] <- sprintf("Median (%s)", ci)
  if (length(times)) names(disp)[-(1:4)] <- sprintf("%s (%s)", names(disp)[-(1:4)], ci)
  names(disp)[1] <- if (length(kg$rhs)) paste(kg$rhs, collapse = ", ") else " "
  notes <- c(sprintf("Kaplan-Meier estimates; %g%% confidence intervals on the %s scale; NR: not reached.", 100 * level, switch(conf_type, log = "log survival", `log-log` = "log(-log survival)", plain = "survival")))
  if (length(lv) >= 2) { lr <- reg_logrank(formula, data); notes <- c(notes, sprintf("Log-rank test: chi-square = %.2f on %d df, p %s.", lr$statistic, lr$df, p_eq(lr$p.value, 3))) }
  out <- new_pubtab(disp, notes = notes, title = title, data = raw, class = "reg_km_table")
  pubtab_finish(out, format, file, title)
}

#' Kaplan-Meier curves with the numbers at risk
#'
#' Kaplan-Meier survival curves (or cumulative incidence, 1 - S) of `Surv(time, status) ~ groups` with pointwise
#' confidence bands, censoring marks, the log-rank p value, and the numbers at risk below the curves at the time axis
#' breaks, all in one ggplot2 object (the table is a second panel sharing the time axis).
#' @param formula Surv(time, status) ~ groups (or ~ 1)
#' @param data data frame
#' @param fun "surv" (survival) or "event" (cumulative incidence 1 - S)
#' @param conf_int draw confidence bands
#' @param level,conf_type confidence level and scale (as reg_km_table())
#' @param risk_table add the numbers at risk
#' @param censor mark censored times
#' @param pval print the log-rank p value
#' @param breaks time axis breaks (also the times of the numbers at risk)
#' @param xlab,ylab axis titles
#' @param palette colours of the groups (default: Okabe-Ito)
#' @export
reg_plot_km <- function(formula, data, fun = c("surv", "event"), conf_int = TRUE, level = 0.95, conf_type = c("log", "log-log", "plain"),
                        risk_table = TRUE, censor = TRUE, pval = TRUE, breaks = NULL, xlab = "Time", ylab = NULL, palette = NULL) {
  fun <- match.arg(fun); conf_type <- match.arg(conf_type)
  kg <- km_groups(formula, data); lv <- levels(kg$g); G <- length(lv)
  tmax <- max(kg$stop); if (is.null(breaks)) { breaks <- pretty(c(0, tmax)); breaks <- breaks[breaks <= tmax * 1.0001] }
  tr <- function(s) if (fun == "surv") s else 1 - s
  curves <- list(); bands <- list(); cens <- list(); risk <- list()
  for (l in lv) {
    i <- which(kg$g == l); k <- km_ci(kg$start[i], kg$stop[i], kg$status[i], level, conf_type); te <- max(kg$stop[i])
    # step coordinates from (0, 1) to the last follow-up time
    tt <- c(0, k$time, te); ss <- c(1, k$surv, utils::tail(c(1, k$surv), 1))
    curves[[l]] <- data.frame(time = tt, y = tr(ss), group = l)
    if (conf_int && nrow(k)) { x2 <- c(0, rep(k$time, each = 2), te); lo <- c(1, k$lower); hi <- c(1, k$upper); nk <- nrow(k)
      idx <- c(1, as.vector(rbind(seq_len(nk), seq_len(nk) + 1)), nk + 1)
      ylo <- tr(lo[idx]); yhi <- tr(hi[idx]); bands[[l]] <- data.frame(time = x2, ymin = pmin(ylo, yhi), ymax = pmax(ylo, yhi), group = l) }
    if (censor) { ci0 <- i[kg$status[i] == 0]; if (length(ci0)) cens[[l]] <- data.frame(time = kg$stop[ci0], y = tr(km_at(k, kg$stop[ci0])), group = l) }
    risk[[l]] <- data.frame(time = breaks, n = km_at_risk(kg$start[i], kg$stop[i], breaks), group = l)
  }
  cd <- do.call(rbind, curves); cd$group <- factor(cd$group, levels = lv); cd$.panel <- "curve"
  pal <- palette %||% c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442")
  pal <- rep(pal, length.out = G)
  lt <- if (length(kg$rhs)) paste(kg$rhs, collapse = ", ") else NULL
  ylab <- ylab %||% if (fun == "surv") "Survival probability" else "Cumulative incidence"
  g <- ggplot2::ggplot(cd, ggplot2::aes(.data$time, .data$y, colour = .data$group)) +
    ggplot2::geom_hline(data = data.frame(y = c(0.25, 0.5, 0.75), .panel = "curve"), ggplot2::aes(yintercept = .data$y), inherit.aes = FALSE, colour = "grey90", linewidth = 0.3)
  if (conf_int && length(bands)) { bd <- do.call(rbind, bands); bd$group <- factor(bd$group, levels = lv); bd$.panel <- "curve"
    g <- g + ggplot2::geom_ribbon(data = bd, ggplot2::aes(x = .data$time, ymin = .data$ymin, ymax = .data$ymax, fill = .data$group), inherit.aes = FALSE, alpha = 0.15, colour = NA) }
  g <- g + ggplot2::geom_step(linewidth = 0.8, direction = "hv")
  if (censor && length(cens)) { ce <- do.call(rbind, cens); ce$group <- factor(ce$group, levels = lv); ce$.panel <- "curve"
    g <- g + ggplot2::geom_point(data = ce, shape = 3, size = 1.8, stroke = 0.6, show.legend = FALSE) }
  sub <- NULL
  if (pval && G >= 2) { lr <- reg_logrank(formula, data); sub <- paste("Log-rank p", p_eq(lr$p.value, 3)) }
  g <- g + ggplot2::scale_colour_manual(values = pal, name = lt) + ggplot2::scale_fill_manual(values = pal, name = lt, guide = "none") +
    ggplot2::labs(x = xlab, y = ylab, subtitle = sub) + reg_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  if (G == 1) g <- g + ggplot2::theme(legend.position = "none")
  if (!risk_table) return(g + ggplot2::scale_x_continuous(breaks = breaks) + ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)))
  u <- 0.085
  rk <- do.call(rbind, risk); rk$row <- match(rk$group, lv); rk$y <- -(rk$row + 0.45) * u; rk$group <- factor(rk$group, levels = lv); rk$.panel <- "risk"
  hd <- data.frame(time = 0, y = -0.3 * u, .panel = "risk")
  lim <- data.frame(time = 0, y = c(-(G + 1) * u, 0, -0.02, 1.02), .panel = c("risk", "risk", "curve", "curve"))
  lab_at <- -(seq_len(G) + 0.45) * u
  g <- g + ggplot2::geom_text(data = rk, ggplot2::aes(.data$time, .data$y, label = .data$n, colour = .data$group), size = 3.2, show.legend = FALSE) +
    ggplot2::geom_text(data = hd, ggplot2::aes(.data$time, .data$y), label = "Number at risk", inherit.aes = FALSE, hjust = 0, size = 3.2, fontface = "bold") +
    ggplot2::geom_blank(data = lim, ggplot2::aes(.data$time, .data$y), inherit.aes = FALSE)
  fg <- list(rows = ggplot2::vars(factor(.data$.panel, levels = c("curve", "risk"))), scales = "free_y", space = "free_y")
  if ("axes" %in% names(formals(ggplot2::facet_grid))) fg$axes <- "all_x"
  g + do.call(ggplot2::facet_grid, fg) +
    ggplot2::scale_x_continuous(breaks = breaks) +
    ggplot2::scale_y_continuous(breaks = function(l) if (l[2] > 0.5) seq(0, 1, 0.25) else lab_at,
                                labels = function(b) ifelse(b >= -1e-9, formatC(b, digits = 2, format = "f"), lv[pmax(1, pmin(G, round(-b / u - 0.45)))]),
                                expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank(), panel.spacing = grid::unit(0.6, "lines"))
}

# ---- subgroup analysis ----------------------------------------------------------------------

#' Treatment effect by subgroup, with interaction tests and a forest plot
#'
#' For each subgroup variable, refits the model with the treatment-by-subgroup interaction (and the subgroup's main
#' effect when the model lacks it), and reports the treatment effect within each subgroup level (odds, rate or hazard
#' ratios for logit, log and Cox models) with its confidence interval, the subgroup sizes (and events for binary and
#' survival outcomes), and the Wald test of the interaction; the effect in the model as given heads the table.
#' `plot()` draws the forest plot.
#' @param fit a fitted model containing the treatment as a main effect
#' @param treatment name of a two-level treatment variable (factor, character, logical or 0/1)
#' @param subgroups names of categorical subgroup variables
#' @param level confidence level
#' @param exponentiate "auto" (ratios for logit, log and Cox models), TRUE or FALSE
#' @param labels optional named vector of display labels of the subgroup variables
#' @param digits,p_digits digits of estimates and p values
#' @param format,file,title as reg_table1()
#' @export
reg_subgroups <- function(fit, treatment, subgroups, level = 0.95, exponentiate = "auto", labels = NULL, digits = 2, p_digits = 3,
                          format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL, title = NULL) {
  format <- match.arg(format)
  if (!inherits(fit, "regfit")) stop("reg_subgroups(): fit must come from reg()")
  d <- fit$frame$data_orig[fit$frame$rows, , drop = FALSE]
  if (!treatment %in% names(d)) stop("reg_subgroups(): '", treatment, "' is not in the model's data")
  tv <- d[[treatment]]; tl <- if (is.factor(tv)) levels(droplevels(tv)) else sort(unique(tv))
  if (length(tl) != 2) stop("reg_subgroups(): the treatment must have two levels (it has ", length(tl), ")")
  el <- est_label(fit, exponentiate); tf <- if (el$ex) exp else identity
  isnum <- is.numeric(tv) && !is.factor(tv)
  # the treatment effect (second level minus first, or the coefficient of a 0/1 treatment) within each level of `by`
  # (NULL: overall), on the link scale
  eff_of <- function(f, by = NULL) {
    spec <- if (is.null(by)) stats::as.formula(paste("~", treatment)) else stats::as.formula(paste("~", treatment, "|", by))
    e <- effects(f, spec, contrast = "revpairwise", adjust = "none", level = level)
    ct <- as.data.frame(if (isnum) e$slopes else e$contrasts)
    if (!all(c("estimate", "conf.low", "conf.high") %in% names(ct))) stop("reg_subgroups(): effects() gave no estimates of the treatment effect")
    ct
  }
  ov <- eff_of(fit)
  n_ev <- function(ix) {
    if (!is.null(fit$cox$surv$status)) return(sum(fit$cox$surv$status[ix] == 1))
    y <- fit$frame$y; if (is.matrix(y) && "status" %in% colnames(y)) return(sum(y[ix, "status"] == 1))
    if (identical(fit$family$family, "binomial") && is.numeric(y) && !is.matrix(y) && all(y %in% c(0, 1))) return(sum(y[ix]))
    NA_integer_ }
  rows <- list(data.frame(subgroup = "Overall", level = "", header = FALSE, n = nrow(d), events = n_ev(seq_len(nrow(d))), estimate = ov$estimate[1],
                          conf.low = ov$conf.low[1], conf.high = ov$conf.high[1], p.value = ov$p.value[1], p.interaction = NA_real_, stringsAsFactors = FALSE))
  tlab <- attr(fit$frame$terms, "term.labels")
  for (s in subgroups) {
    if (!s %in% names(d)) stop("reg_subgroups(): '", s, "' is not in the model's data")
    sv <- d[[s]]; if (!(is.factor(sv) || is.character(sv) || is.logical(sv))) {
      if (length(unique(sv[!is.na(sv)])) > 10) stop("reg_subgroups(): '", s, "' is numeric with many values: categorize it first")
    }
    has_main <- s %in% tlab
    up <- stats::as.formula(paste(". ~ .", if (!has_main) paste("+", s), "+", paste0(treatment, ":", s)))
    f2 <- stats::update(fit, formula = up)
    ct <- eff_of(f2, s)
    a <- anova(f2, type = "III"); it <- a$term[vapply(strsplit(a$term, ":"), function(z) setequal(z, c(treatment, s)), NA)]
    pint <- if (length(it)) a$p.value[match(it[1], a$term)] else NA_real_
    lab <- if (!is.null(labels) && s %in% names(labels)) labels[[s]] else s
    lvl <- as.character(ct[[s]])
    ns <- vapply(lvl, function(l) sum(as.character(d[[s]]) == l, na.rm = TRUE), 0)
    ev <- vapply(lvl, function(l) n_ev(which(as.character(d[[s]]) == l)), 0)
    rows[[length(rows) + 1]] <- data.frame(subgroup = lab, level = "", header = TRUE, n = NA, events = NA, estimate = NA, conf.low = NA, conf.high = NA, p.value = NA,
                                           p.interaction = pint, stringsAsFactors = FALSE)
    rows[[length(rows) + 1]] <- data.frame(subgroup = lab, level = lvl, header = FALSE, n = ns, events = ev, estimate = ct$estimate, conf.low = ct$conf.low,
                                           conf.high = ct$conf.high, p.value = ct$p.value, p.interaction = NA_real_, stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, rows); rownames(res) <- NULL
  res$estimate <- tf(res$estimate); res$conf.low <- tf(res$conf.low); res$conf.high <- tf(res$conf.high)
  ev <- !all(is.na(res$events[!res$header]))
  ci <- sprintf("%g%% CI", 100 * level); elab <- sub("s$", "", el$lab)
  disp <- data.frame(Subgroup = ifelse(res$header, res$subgroup, ifelse(res$level == "", res$subgroup, res$level)),
                     N = ifelse(res$header, "", format(res$n, big.mark = ",")), stringsAsFactors = FALSE, check.names = FALSE)
  if (ev) disp$Events <- ifelse(res$header | is.na(res$events), "", format(res$events, big.mark = ","))
  disp[[sprintf("%s (%s)", elab, ci)]] <- ifelse(res$header, "", sprintf("%s (%s)", fmt_num(res$estimate, digits), fmt_ci(res$conf.low, res$conf.high, digits)))
  disp[["p (interaction)"]] <- ifelse(res$header, fmt_pval(res$p.interaction, p_digits), "")
  notes <- sprintf("Effect of %s = %s vs %s; within-subgroup effects from the model with the %s-by-subgroup interaction; p (interaction): Wald test of the interaction.",
                   treatment, tl[2], tl[1], treatment)
  out <- new_pubtab(disp, indent = which(!res$header & res$level != ""), notes = notes, title = title,
                    data = res, class = "reg_subgroups")
  attr(out, "ratio") <- el$ex; attr(out, "est_lab") <- elab; attr(out, "level") <- level
  pubtab_finish(out, format, file, title)
}

#' @export
plot.reg_subgroups <- function(x, ...) {
  r <- attr(x, "data"); ratio <- isTRUE(attr(x, "ratio")); nr <- nrow(r); r$pos <- rev(seq_len(nr))
  left <- ifelse(r$header, r$subgroup, ifelse(r$level == "", r$subgroup, paste0("    ", r$level)))
  left <- ifelse(!r$header & !is.na(r$n), paste0(left, "  (n = ", format(r$n, big.mark = ","), ")"), left)
  right <- ifelse(r$header, ifelse(is.na(r$p.interaction), "", paste0("p (interaction) ", fmt_pval(r$p.interaction, 3))),
                  sprintf("%s (%s)", fmt_num(r$estimate, 2), fmt_ci(r$conf.low, r$conf.high, 2)))
  pd <- r[!r$header & is.finite(r$estimate), , drop = FALSE]
  pd$kind <- ifelse(pd$subgroup == "Overall" & pd$level == "", "overall", "subgroup")
  sz <- sqrt(pmax(pd$n, 1)); pd$size <- 2 + 3 * (sz - min(sz)) / max(diff(range(sz)), 1e-9)
  g <- ggplot2::ggplot(pd, ggplot2::aes(.data$estimate, .data$pos)) +
    ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$conf.low, xmax = .data$conf.high), width = 0.25, colour = "grey20", orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$kind, size = .data$size), colour = "#1F3A5F", fill = "#1F3A5F") +
    ggplot2::scale_shape_manual(values = c(overall = 23, subgroup = 22), guide = "none") + ggplot2::scale_size_identity() +
    ggplot2::scale_y_continuous(breaks = r$pos, labels = left, sec.axis = ggplot2::dup_axis(labels = right, name = NULL), expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::labs(x = sprintf("%s (%g%% CI)", attr(x, "est_lab"), 100 * attr(x, "level")), y = NULL) + reg_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), axis.text.y.left = ggplot2::element_text(hjust = 0, colour = "black"),
                   axis.text.y.right = ggplot2::element_text(hjust = 0, colour = "black"), axis.ticks.y = ggplot2::element_blank())
  if (ratio) { rg <- range(c(pd$conf.low, pd$conf.high, 1), na.rm = TRUE); b <- 2^(-10:10); b <- b[b >= rg[1] / 1.05 & b <= rg[2] * 1.05]
    g <- g + ggplot2::scale_x_log10(breaks = b, labels = function(v) format(v, drop0trailing = TRUE)) }
  g
}
