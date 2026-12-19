# ---------------------------------------------------------------------------------------------
# Compressed sparse columns for coefficient paths (most coefficients are zero at most penalties): 0-based row
# indices i, column pointers p, values x, dimensions and names. Indexing returns dense matrices or vectors.
# ---------------------------------------------------------------------------------------------
csc_new <- function(i, p, x, dim, dimnames = list(NULL, NULL))
  structure(list(i = as.integer(i), p = as.integer(p), x = as.numeric(x), Dim = as.integer(dim), Dimnames = dimnames), class = "omni_csc")
#' @export
dim.omni_csc <- function(x) x$Dim
#' @export
dimnames.omni_csc <- function(x) x$Dimnames
#' @export
as.matrix.omni_csc <- function(x, ...) {
  M <- matrix(0, x$Dim[1], x$Dim[2], dimnames = x$Dimnames)
  if (length(x$x)) M[cbind(x$i + 1L, rep(seq_len(x$Dim[2]), diff(x$p)))] <- x$x
  M
}
#' @export
`[.omni_csc` <- function(x, i, j, drop = TRUE) {
  if (missing(j)) j <- seq_len(x$Dim[2])
  if (is.character(j)) j <- match(j, x$Dimnames[[2]])
  if (is.logical(j)) j <- which(rep_len(j, x$Dim[2]))
  cols <- lapply(j, function(k) { r <- if (x$p[k + 1] > x$p[k]) (x$p[k] + 1L):x$p[k + 1] else integer(0); list(i = x$i[r], x = x$x[r]) })
  sub <- csc_new(unlist(lapply(cols, `[[`, "i")), c(0L, cumsum(vapply(cols, function(cc) length(cc$i), 0L))), unlist(lapply(cols, `[[`, "x")),
                 c(x$Dim[1], length(j)), list(x$Dimnames[[1]], x$Dimnames[[2]][j]))
  M <- as.matrix.omni_csc(sub)
  if (!missing(i)) M[i, , drop = drop] else if (drop) drop(M) else M
}
#' @export
print.omni_csc <- function(x, ...) { cat(sprintf("%d x %d sparse coefficient matrix (%d nonzero)\n", x$Dim[1], x$Dim[2], sum(x$x != 0))); print(as.matrix(x), ...); invisible(x) }
# nonzero pattern (logical rows x columns)
csc_status <- function(b) {
  if (is.matrix(b)) return(b != 0)
  st <- matrix(FALSE, b$Dim[1], b$Dim[2])
  if (length(b$x)) { nz <- b$x != 0; jj <- rep(seq_len(b$Dim[2]), diff(b$p)); st[cbind(b$i[nz] + 1L, jj[nz])] <- TRUE }
  st
}
# X %*% B for a coefficient path B (only the rows of B that are ever nonzero enter); X dense or a sparse matrix
csc_mul <- function(X, B) {
  if (is.matrix(B)) return(as.matrix(X %*% B))
  rows <- sort(unique(B$i[B$x != 0])) + 1L
  if (!length(rows)) return(matrix(0, nrow(X), B$Dim[2]))
  Bd <- as.matrix.omni_csc(B)[rows, , drop = FALSE]
  as.matrix(X[, rows, drop = FALSE] %*% Bd)
}
# the path at columns k, kept sparse
csc_cols <- function(B, k) {
  if (is.matrix(B)) return(B[, k, drop = FALSE])
  cols <- lapply(k, function(kk) { r <- if (B$p[kk + 1] > B$p[kk]) (B$p[kk] + 1L):B$p[kk + 1] else integer(0); r })
  csc_new(B$i[unlist(cols)], c(0L, cumsum(lengths(cols))), B$x[unlist(cols)], c(B$Dim[1], length(k)), list(B$Dimnames[[1]], B$Dimnames[[2]][k]))
}
# column means of x^pow for a column-compressed sparse predictor matrix (dgCMatrix slots), without its package
sp_colmeans <- function(x, pow = 1) {
  j <- rep(seq_len(ncol(x)), diff(x@p)); s <- numeric(ncol(x))
  if (length(x@x)) { t <- rowsum(x@x^pow, j); s[as.integer(rownames(t))] <- t[, 1] }
  s / nrow(x)
}
