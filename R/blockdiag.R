# ---------------------------------------------------------------------------------------------
# Block-diagonal symmetric matrices (residual covariances by correlation cluster): the row sets of the blocks and
# their dense blocks, or a diagonal. Products, entrywise combinations of matrices on the same blocks, the dense
# matrix and the blockwise Cholesky factor.
# ---------------------------------------------------------------------------------------------
bd_new <- function(rows, B, n) structure(list(rows = rows, B = B, n = n), class = "omni_bd")
bd_diag <- function(d) structure(list(d = d, n = length(d)), class = "omni_bd")
bd_dense <- function(R) {
  if (!is.null(R$d)) return(diag(R$d, R$n))
  M <- matrix(0, R$n, R$n); for (k in seq_along(R$rows)) { r <- R$rows[[k]]; M[r, r] <- R$B[[k]] }; M
}
bd_mul <- function(R, M) {                     # R %*% M for a dense M with n rows
  M <- as.matrix(M)
  if (!is.null(R$d)) return(R$d * M)
  out <- matrix(0, nrow(M), ncol(M))
  for (k in seq_along(R$rows)) { r <- R$rows[[k]]; out[r, ] <- R$B[[k]] %*% M[r, , drop = FALSE] }
  out
}
bd_lin <- function(...) {                      # sum of a_k R_k, given as R1, a1, R2, a2, ... on the same blocks
  a <- list(...); Rs <- a[c(TRUE, FALSE)]; cf <- unlist(a[c(FALSE, TRUE)])
  out <- Rs[[1]]
  if (!is.null(out$d)) { out$d <- Reduce(`+`, Map(function(R, c) c * R$d, Rs, cf)); return(out) }
  out$B <- lapply(seq_along(out$B), function(k) Reduce(`+`, Map(function(R, c) c * R$B[[k]], Rs, cf)))
  out
}
bd_chol_lower <- function(R) {                 # lower-triangular L with R = L L', block by block
  if (!is.null(R$d)) return(bd_diag(sqrt(R$d)))
  R$B <- lapply(R$B, function(S) t(chol((S + t(S)) / 2))); R
}
# block-diagonal dense matrix of a list of matrices
dense_bdiag <- function(ms) {
  if (!length(ms)) return(matrix(0, 0, 0))
  nr <- vapply(ms, nrow, 0L); nc <- vapply(ms, ncol, 0L); M <- matrix(0, sum(nr), sum(nc))
  ro <- c(0L, cumsum(nr)); co <- c(0L, cumsum(nc))
  for (k in seq_along(ms)) M[ro[k] + seq_len(nr[k]), co[k] + seq_len(nc[k])] <- ms[[k]]
  M
}
