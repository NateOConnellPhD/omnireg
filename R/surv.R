# ---------------------------------------------------------------------------------------------
# Survival responses. Surv() packages follow-up times and event indicators into an n x 2 or n x 3
# matrix with a "type" attribute, laid out as the survival package lays out its Surv objects (columns
# time/status, start/stop/status or time1/time2/status; multi-state responses carry their states), so
# a response made by either package works in the other. The objects have class c("omni_surv", "Surv"):
# the methods below are omnireg's own and leave survival's methods for "Surv" untouched.
# ---------------------------------------------------------------------------------------------

#' Survival response
#'
#' `Surv(time, event)` (right-censored), `Surv(start, stop, event)` (counting process: delayed entry,
#' time-varying covariates), `Surv(time, event, type = "left")`, `Surv(time, time2, event, type =
#' "interval")` or `Surv(left, right, type = "interval2")` (interval censoring; `NA` marks an open end).
#' The event indicator is logical, 0/1, 1/2 (2 = event) or, for competing risks, a factor whose first
#' level means censored.
#' @param time follow-up time, or the start of the interval for counting-process data
#' @param time2 stop time (counting process) or upper limit (interval censoring)
#' @param event event indicator
#' @param type "right", "left", "interval", "counting", "interval2" or "mstate"; by default from the
#'   arguments given
#' @param origin subtracted from the times
#' @return a matrix of class `c("omni_surv", "Surv")` with a `"type"` attribute
#' @export
Surv <- function(time, time2, event, type = c("right", "left", "interval", "counting", "interval2", "mstate"), origin = 0) {
  if (missing(time)) stop("Surv(): time is missing")
  if (!is.numeric(time)) stop("Surv(): time must be numeric")
  given_type <- !missing(type)
  type <- match.arg(type)
  if (missing(time2)) time2 <- NULL
  if (missing(event)) event <- NULL
  n <- length(time)
  if (!given_type) {
    type <- if (is.null(time2) && is.null(event)) "right"
            else if (is.null(event) || is.null(time2)) "right" else "counting"
  }
  if (type == "mstate") type <- if (!is.null(time2) && !is.null(event)) "counting" else "right"
  if (type %in% c("right", "left") && is.null(event) && !is.null(time2)) { event <- time2; time2 <- NULL }
  status_code <- function(ev) {
    if (is.logical(ev)) return(as.integer(ev))
    if (is.factor(ev)) return(ev)
    ev <- as.numeric(ev); if (all(is.na(ev))) return(as.integer(ev))
    rg <- range(ev, na.rm = TRUE); iv <- as.integer(ev); whole <- isTRUE(all(iv == ev, na.rm = TRUE))
    if (whole && rg[1] >= 0 && rg[2] <= 1) return(iv)
    if (whole && rg[1] >= 1 && rg[2] <= 2) return(iv - 1L)
    stop("Surv(): the event indicator must be logical, 0/1, 1/2 or a factor")
  }
  len_ok <- function(v, nm) if (length(v) != n) stop("Surv(): ", nm, " has a different length from time")
  mk <- function(m, ty, cn, states = NULL) {
    dimnames(m) <- list(NULL, cn)
    attr(m, "type") <- ty
    if (!is.null(states)) attr(m, "states") <- states
    class(m) <- c("omni_surv", "Surv")
    m
  }
  if (type == "interval2") {
    if (is.null(time2)) stop("Surv(): interval2 needs the left and right limits")
    len_ok(time2, "time2")
    lo <- as.numeric(time) - origin; hi <- as.numeric(time2) - origin
    nl <- is.na(lo) | lo == -Inf; nh <- is.na(hi) | hi == Inf          # open left end: left-censored; open right: right-censored
    st <- rep.int(3L, n); st[!nl & !nh & lo == hi] <- 1L; st[nl] <- 2L; st[nh] <- 0L; st[nl & nh] <- NA_integer_
    t1 <- lo; t1[nl] <- hi[nl]; t2 <- rep.int(1, n); i3 <- which(st == 3L); t2[i3] <- hi[i3]
    bad <- i3[hi[i3] < lo[i3]]
    if (length(bad)) { warning("Surv(): left limit above the right limit, NA created"); t2[bad] <- 1; st[bad] <- NA }
    return(mk(cbind(t1, t2, st), "interval", c("time1", "time2", "status")))
  }
  if (type == "interval") {
    if (is.null(event)) stop("Surv(): interval censoring needs time2 and event (codes 0 right, 1 exact, 2 left, 3 interval)")
    len_ok(event, "event")
    st <- as.integer(event); if (any(!st %in% c(0:3, NA))) stop("Surv(): interval event codes are 0, 1, 2, 3")
    t2 <- if (is.null(time2)) rep(1, n) else { len_ok(time2, "time2"); as.numeric(time2) - origin }
    t2[st != 3L] <- 1
    return(mk(cbind(as.numeric(time) - origin, t2, st), "interval", c("time1", "time2", "status")))
  }
  if (type == "counting") {
    if (is.null(time2) || is.null(event)) stop("Surv(): counting-process data need start, stop and event")
    len_ok(time2, "time2"); len_ok(event, "event")
    st <- status_code(event); a <- as.numeric(time) - origin; b <- as.numeric(time2) - origin
    bad <- which(!is.na(a) & !is.na(b) & b <= a)
    if (length(bad)) { warning("Surv(): stop time must exceed start time, NA created"); a[bad] <- NA }
    if (is.factor(st)) {
      states <- levels(st)[-1]; s <- as.integer(st) - 1L
      return(mk(cbind(a, b, s), "mcounting", c("start", "stop", "status"), states))
    }
    return(mk(cbind(a, b, st), "counting", c("start", "stop", "status")))
  }
  if (is.null(event)) event <- rep(1L, n)
  len_ok(event, "event")
  st <- status_code(event); tt <- as.numeric(time) - origin
  if (is.factor(st)) {
    states <- levels(st)[-1]; s <- as.integer(st) - 1L
    return(mk(cbind(tt, s), "mright", c("time", "status"), states))
  }
  mk(cbind(tt, st), if (type == "left") "left" else "right", c("time", "status"))
}

#' @export
`[.omni_surv` <- function(x, i, j, drop = FALSE) {
  at <- attributes(x)
  if (missing(j)) {                       # rows (x[i] and x[i, ] both select observations)
    m <- unclass(x); attr(m, "type") <- NULL; attr(m, "states") <- NULL
    m <- if (missing(i)) m else m[i, , drop = FALSE]
    attr(m, "type") <- at$type; if (!is.null(at$states)) attr(m, "states") <- at$states
    class(m) <- at$class
    return(m)
  }
  if (missing(drop)) drop <- TRUE
  m <- unclass(x); attr(m, "type") <- NULL; attr(m, "states") <- NULL
  m[i, j, drop = drop]
}

#' @export
length.omni_surv <- function(x) nrow(x)
#' @export
is.na.omni_surv <- function(x) { m <- unclass(x); attr(m, "type") <- NULL; rowSums(is.na(m)) > 0 }
#' @export
as.matrix.omni_surv <- function(x, ...) { m <- unclass(x); attr(m, "type") <- NULL; attr(m, "states") <- NULL; m }
#' @export
as.data.frame.omni_surv <- function(x, row.names = NULL, optional = FALSE, ...) {
  nm <- deparse1(substitute(x))
  out <- list(x); if (!optional) names(out) <- nm
  structure(out, row.names = if (is.null(row.names)) .set_row_names(nrow(x)) else row.names, class = "data.frame")
}
#' @export
format.omni_surv <- function(x, ...) {
  m <- unclass(x); ty <- attr(x, "type"); f <- function(v) format(v, ...)
  st <- m[, "status"]
  out <- switch(ty,
    right = , left = paste0(f(m[, "time"]), ifelse(is.na(st), "", ifelse(st == 0, if (ty == "right") "+" else "-", " "))),
    mright = paste0(f(m[, "time"]), ifelse(is.na(st), "", ifelse(st == 0, "+", paste0(":", attr(x, "states")[pmax(st, 1)])))),
    counting = , mcounting = paste0("(", f(m[, "start"]), ",", f(m[, "stop"]),
                                    ifelse(is.na(st), "]", ifelse(st == 0, "+]", if (ty == "counting") "]" else paste0(":", attr(x, "states")[pmax(st, 1)], "]")))),
    interval = ifelse(is.na(st), "NA", ifelse(st == 0, paste0(f(m[, "time1"]), "+"), ifelse(st == 1, f(m[, "time1"]),
                      ifelse(st == 2, paste0(f(m[, "time1"]), "-"), paste0("[", f(m[, "time1"]), ", ", f(m[, "time2"]), "]"))))),
    apply(m, 1, paste, collapse = " "))
  out[is.na(m[, 1])] <- "NA"
  out
}
#' @export
as.character.omni_surv <- function(x, ...) format(x, ...)
#' @export
print.omni_surv <- function(x, quote = FALSE, ...) { print(format(x), quote = quote, ...); invisible(x) }
