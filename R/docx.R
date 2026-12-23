# ---------------------------------------------------------------------------------------------
# Word output through officer: tables are written as native Word tables (OOXML) in the three-rule
# journal style (rules above and below the header and below the last row, no vertical lines), with
# grouped column headers, section rows, a caption and table notes; plots go in as images.
# ---------------------------------------------------------------------------------------------

xml_esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }

docx_cell <- function(text, span = 1, bold = FALSE, italic = FALSE, align = "center", top = FALSE, bottom = FALSE, size = 20, width = NULL) {
  b <- function(side) sprintf('<w:%s w:val="single" w:sz="8" w:space="0" w:color="000000"/>', side)
  borders <- paste0("", if (top) b("top"), if (bottom) b("bottom"))
  sprintf(paste0('<w:tc><w:tcPr>%s%s%s<w:tcMar><w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tcMar></w:tcPr>',
                 '<w:p><w:pPr><w:spacing w:before="20" w:after="20"/><w:jc w:val="%s"/></w:pPr><w:r><w:rPr>%s%s<w:sz w:val="%d"/><w:szCs w:val="%d"/></w:rPr>',
                 '<w:t xml:space="preserve">%s</w:t></w:r></w:p></w:tc>'),
          if (is.null(width)) "" else sprintf('<w:tcW w:w="%d" w:type="dxa"/>', as.integer(width)),
          if (span > 1) sprintf('<w:gridSpan w:val="%d"/>', span) else "", if (nzchar(borders)) paste0("<w:tcBorders>", borders, "</w:tcBorders>") else "",
          align, if (bold) "<w:b/>" else "", if (italic) "<w:i/>" else "", size, size, xml_esc(text))
}

# a data frame (character cells) as a Word table; header_groups: named spans over the columns (as
# kableExtra::add_header_above); sections: list of (label, before_row) inserted as italic full-width rows
docx_table_xml <- function(df, header_groups = NULL, sections = NULL, size = 20, page_width = 9360) {
  df <- as.data.frame(df, stringsAsFactors = FALSE); nc <- ncol(df)
  df[] <- lapply(df, function(v) { v <- as.character(v); v[is.na(v)] <- ""; v })
  # column widths (twips) from the longest cell, header included, about 0.55 em per character; scaled down to the page
  cw <- 0.6 * size * 10
  wd <- vapply(seq_len(nc), function(j) max(700, max(nchar(c(names(df)[j], df[[j]]), type = "width")) * cw + 260), 0)
  if (!is.null(header_groups) && length(header_groups) > 1) {
    ends <- cumsum(header_groups); starts <- ends - header_groups + 1
    for (k in seq_along(header_groups)) { need <- (nchar(names(header_groups)[k], type = "width") + 2) * cw; j <- starts[k]:ends[k]
      if (sum(wd[j]) < need) wd[j] <- wd[j] * need / sum(wd[j]) }
  }
  # too wide for the page: the label column wraps first (down to 1700 twips), then all columns shrink
  if (sum(wd) > page_width) wd[1] <- max(min(wd[1], 1700), page_width - sum(wd[-1]))
  if (sum(wd) > page_width) wd <- wd * page_width / sum(wd)
  wd <- round(wd)
  rows <- character(0)
  if (!is.null(header_groups) && length(header_groups) > 1) {
    cells <- vapply(seq_along(header_groups), function(k) { nm <- names(header_groups)[k]; blank <- !nzchar(trimws(nm))
      docx_cell(if (blank) "" else nm, header_groups[[k]], bold = !blank, top = TRUE, bottom = !blank, size = size, width = sum(wd[starts[k]:ends[k]])) }, "")
    rows <- c(rows, paste0('<w:tr><w:trPr><w:tblHeader/></w:trPr>', paste(cells, collapse = ""), "</w:tr>"))
    top_main <- FALSE
  } else top_main <- TRUE
  hdr <- vapply(seq_len(nc), function(j) docx_cell(names(df)[j], bold = TRUE, align = if (j == 1) "left" else "center", top = top_main, bottom = TRUE, size = size, width = wd[j]), "")
  rows <- c(rows, paste0('<w:tr><w:trPr><w:tblHeader/></w:trPr>', paste(hdr, collapse = ""), "</w:tr>"))
  sec_at <- if (length(sections)) vapply(sections, `[[`, 0, 2) else numeric(0)
  for (i in seq_len(nrow(df))) {
    for (s in which(sec_at == i)) rows <- c(rows, paste0("<w:tr>", docx_cell(sections[[s]][[1]], nc, italic = TRUE, align = "left", size = size, width = sum(wd)), "</w:tr>"))
    last <- i == nrow(df)
    cells <- vapply(seq_len(nc), function(j) docx_cell(df[i, j], align = if (j == 1) "left" else "center", bottom = last, size = size, width = wd[j]), "")
    rows <- c(rows, paste0("<w:tr>", paste(cells, collapse = ""), "</w:tr>"))
  }
  paste0('<w:tbl xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:tblPr>', sprintf('<w:tblW w:w="%d" w:type="dxa"/>', sum(wd)),
         '<w:tblLayout w:type="fixed"/><w:tblLook w:val="0000"/></w:tblPr><w:tblGrid>', paste(sprintf('<w:gridCol w:w="%d"/>', wd), collapse = ""), "</w:tblGrid>",
         paste(rows, collapse = ""), "</w:tbl>")
}

docx_par_xml <- function(text, bold = FALSE, italic = FALSE, size = 20, after = 60) {
  sprintf(paste0('<w:p xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:pPr><w:spacing w:before="0" w:after="%d"/></w:pPr>',
                 '<w:r><w:rPr>%s%s<w:sz w:val="%d"/><w:szCs w:val="%d"/></w:rPr><w:t xml:space="preserve">%s</w:t></w:r></w:p>'),
          after, if (bold) "<w:b/>" else "", if (italic) "<w:i/>" else "", size, size, xml_esc(text))
}

# one table spec: list(data, header_groups, sections, caption, notes)
docx_add_table <- function(doc, spec, size = 20, page_width = 9360) {
  if (!is.null(spec$caption)) doc <- officer::body_add_xml(doc, docx_par_xml(spec$caption, bold = TRUE, size = size + 2, after = 80))
  doc <- officer::body_add_xml(doc, docx_table_xml(spec$data, spec$header_groups, spec$sections, size, page_width))
  for (nt in spec$notes) doc <- officer::body_add_xml(doc, docx_par_xml(nt, italic = FALSE, size = size - 2, after = 0))
  officer::body_add_par(doc, "")
}

# the table spec of any supported object
docx_spec <- function(x, caption = NULL, ...) {
  if (inherits(x, "regfit")) x <- reg_table(x, format = "data.frame", ...)
  if (inherits(x, "reg_pubtab")) { d <- pubtab_plain(x); ind <- attr(x, "indent"); if (length(ind)) d[ind, 1] <- paste0("    ", d[ind, 1])
    return(list(data = d, header_groups = attr(x, "header"), caption = caption %||% attr(x, "title"), notes = attr(x, "notes"))) }
  if (inherits(x, "reg_uv")) return(list(data = attr(x, "display"), header_groups = attr(x, "header"), caption = caption %||% attr(x, "title"), notes = attr(x, "notes")))
  if (is.data.frame(x) && !is.null(attr(x, "header"))) {      # reg_table() data
    n_coef <- attr(x, "n_coef"); hdr <- attr(x, "header")
    d <- x; names(d) <- sub("\u00a0[0-9]+$", "", names(d)); names(d)[1] <- "Predictors"
    sec <- if (nrow(d) > n_coef) list(list(attr(x, "section_label") %||% "Random effects and fit", n_coef + 1)) else NULL
    return(list(data = d, header_groups = hdr, sections = sec, caption = caption %||% attr(x, "title"), notes = attr(x, "notes")))
  }
  if (inherits(x, c("reg_effects", "reg_means", "reg_contrasts"))) {
    tabs <- effects_table(x, format = "data.frame", ...)
    return(lapply(names(tabs), function(nm) list(data = tabs[[nm]], caption = if (is.null(caption)) nm else paste0(caption, ": ", nm))))
  }
  list(data = result_table_data(x, ...), caption = caption %||% result_title(x))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Write tables and plots to a Word document
#'
#' Each argument becomes a native Word table (fitted models through reg_table(); effects() results; ANOVA,
#' effect-size, marginal-effect, pooled-MI, power and univariable tables; data frames) or an image (ggplot
#' objects), in order, in the three-rule journal style, with captions from the argument names. The document
#' is written only to `file`.
#' @param ... objects to write; names become captions
#' @param file path of the .docx file to write
#' @param landscape landscape pages
#' @param font_size table font size in points
#' @param width,height plot size in inches
#' @return the file path, invisibly
#' @export
reg_docx <- function(..., file, landscape = FALSE, font_size = 10, width = 6, height = 4) {
  if (!requireNamespace("officer", quietly = TRUE)) stop("reg_docx() needs the officer package")
  if (missing(file)) stop("give file = the .docx path to write")
  objs <- list(...); nms <- names(objs); if (is.null(nms)) nms <- rep("", length(objs))
  doc <- officer::read_docx()
  if (landscape) doc <- officer::body_set_default_section(doc, officer::prop_section(page_size = officer::page_size(orient = "landscape")))
  for (k in seq_along(objs)) {
    x <- objs[[k]]; cap <- if (nzchar(nms[k])) nms[k] else NULL
    if (inherits(x, "ggplot")) {
      if (!is.null(cap)) doc <- officer::body_add_xml(doc, docx_par_xml(cap, bold = TRUE, size = 2 * font_size + 2))
      doc <- officer::body_add_gg(doc, x, width = width, height = height); next
    }
    sp <- docx_spec(x, cap)
    specs <- if (!is.null(sp$data)) list(sp) else sp
    for (s in specs) doc <- docx_add_table(doc, s, size = 2 * font_size, page_width = if (landscape) 12960 else 9360)
  }
  print(doc, target = file)
  invisible(file)
}

# ---- formatted tables of omnireg result objects -------------------------------------------------

result_title <- function(x) {
  if (inherits(x, "reg_anova")) return(sprintf("Type %s tests of fixed effects", attr(x, "type") %||% "III"))
  if (inherits(x, "reg_eta2")) return("Effect sizes")
  if (inherits(x, "reg_mfx")) return(attr(x, "what"))
  if (inherits(x, "reg_mi")) return(sprintf("Pooled estimates (%d imputations)", x$m))
  if (inherits(x, "reg_power")) return("Simulation power")
  if (inherits(x, "reg_equiv")) return("Equivalence tests (TOST)")
  NULL
}

result_table_data <- function(x, digits = 2, p_digits = 3, ...) {
  d <- if (inherits(x, "reg_mi")) x$pooled[, c("term", "estimate", "std.error", "df", "statistic", "p.value", "conf.low", "conf.high", "fmi")]
       else as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (inherits(x, "reg_equiv")) d$lower_bound <- d$upper_bound <- NULL
  pcols <- grep("^p\\.|^p$|p.value|Pr\\(", names(d), value = TRUE)
  for (v in names(d)) if (is.numeric(d[[v]])) {
    d[[v]] <- if (v %in% pcols) fmt_pval(d[[v]], p_digits)
              else if (v %in% c("df", "DenDF", "NumDF", "Df")) ifelse(is.finite(d[[v]]), fmt_num(d[[v]], if (all(d[[v]] == round(d[[v]]), na.rm = TRUE)) 0 else 1), "\u221e")
              else if (v %in% c("nsim", "failed", "n")) format(d[[v]])
              else fmt_num(d[[v]], if (v %in% c("eta2_partial", "omega2_partial", "epsilon2_partial", "cohens_f2", "power", "fmi", "CI_low", "CI_high")) 3 else digits)
  }
  if (all(c("conf.low", "conf.high") %in% names(d))) { d$CI <- paste0(d$conf.low, " \u2013 ", d$conf.high); d$conf.low <- d$conf.high <- NULL }
  nm <- names(d); map <- c(term = "Term", estimate = "Estimate", std.error = "SE", statistic = "Statistic", p.value = "p", df = "df",
                           eta2_partial = "\u03b7\u00b2 (partial)", omega2_partial = "\u03c9\u00b2 (partial)", epsilon2_partial = "\u03b5\u00b2 (partial)",
                           cohens_f2 = "Cohen's f\u00b2", CI_low = "\u03b7\u00b2 lower", CI_high = "\u03b7\u00b2 upper", fmi = "FMI", contrast = "Contrast",
                           power = "Power", p.equivalence = "p (equivalence)", p.lower = "p (lower)", p.upper = "p (upper)", NumDF = "df1", DenDF = "df2")
  hit <- nm %in% names(map); nm[hit] <- map[nm[hit]]; names(d) <- nm
  d
}

#' @noRd
#' @param x an ANOVA, effect-size, marginal-effects, MI, power or equivalence result
#' @param digits,p_digits digits of estimates and p values
#' @param title caption
#' @param format "html", "latex", "markdown", "docx" (with file) or "data.frame"
reg_result_table <- function(x, digits = 2, p_digits = 3, title = NULL, format = c("html", "latex", "markdown", "docx", "data.frame"), file = NULL) {
  format <- match.arg(format)
  d <- result_table_data(x, digits, p_digits); title <- title %||% result_title(x)
  if (format == "data.frame") return(d)
  if (format == "docx") return(reg_docx(stats::setNames(list(d), title %||% ""), file = file))
  if (!requireNamespace("kableExtra", quietly = TRUE)) return(d)
  k <- kableExtra::kbl(d, format = if (format == "markdown") "pipe" else format, align = c("l", rep("c", ncol(d) - 1)), row.names = FALSE,
                       caption = title, booktabs = format == "latex")
  if (format == "markdown") k else kableExtra::kable_styling(k, full_width = FALSE, bootstrap_options = "condensed", position = "left")
}
