# ---------------------------------------------------------------------------------------------
# Restricted (natural) cubic splines, Harrell's parameterization. Knots are stored and reused in
# predict(), effects() and plot() through makepredictcall(). ns(), bs() and poly() work the same way;
# penalized smooths are s() terms (see reg()).
# ---------------------------------------------------------------------------------------------

#' Restricted cubic spline basis
#'
#' Linear beyond the boundary knots; nk knots at Harrell's default quantiles, or given knots.
#' Columns: x, then nk - 2 nonlinear terms (scaled by the squared knot range).
#' @param x numeric vector
#' @param nk number of knots (3 to 7) when knots are not given
#' @param knots knot locations
#' @export
rcs <- function(x, nk = 5, knots = NULL) {
  nm <- deparse(substitute(x))
  if (is.null(knots)) {
    pr <- switch(as.character(nk), `3` = c(.1, .5, .9), `4` = c(.05, .35, .65, .95), `5` = c(.05, .275, .5, .725, .95),
                 `6` = c(.05, .23, .41, .59, .77, .95), `7` = c(.025, .1833, .3417, .5, .6583, .8167, .975),
                 stop("nk must be 3 to 7 (or give knots)"))
    knots <- unname(stats::quantile(x, pr, na.rm = TRUE))
    if (length(unique(knots)) < length(knots)) stop("rcs(): tied knots; use fewer knots or give them explicitly")
  }
  k <- length(knots); kn <- knots; norm <- (kn[k] - kn[1])^2
  p3 <- function(u) pmax(u, 0)^3
  B <- matrix(x, ncol = 1)
  for (j in seq_len(k - 2)) B <- cbind(B, (p3(x - kn[j]) - p3(x - kn[k - 1]) * (kn[k] - kn[j]) / (kn[k] - kn[k - 1]) +
                                           p3(x - kn[k]) * (kn[k - 1] - kn[j]) / (kn[k] - kn[k - 1])) / norm)
  colnames(B) <- c("", paste0(rep("'", k - 2), seq_len(k - 2)))
  colnames(B) <- c("lin", paste0("nl", seq_len(k - 2)))
  attr(B, "knots") <- knots
  class(B) <- c("rcs", "matrix")
  B
}

#' @export
makepredictcall.rcs <- function(var, call) {
  if (as.character(call)[1L] %in% c("rcs", "omnireg::rcs")) call$knots <- attr(var, "knots")
  call
}
