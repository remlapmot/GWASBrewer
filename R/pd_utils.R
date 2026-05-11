# Positive-definite utilities ported from the hapsim package
# (Giovanni Montana, GPL >= 2). Kept internal.

checkpd <- function(sigma, tol = 1e-06){
  ev <- eigen(sigma, symmetric = TRUE, only.values = TRUE)$values
  all(ev >= -tol * abs(ev[1]))
}

covtocor <- function(cov.mat){
  So <- sqrt(diag(cov.mat))
  ds <- diag(1/So)
  Mo <- ds %*% cov.mat %*% ds
  Mo <- Mo - 0.5 * (Mo - t(Mo))
  list(mat = Mo, sd = So)
}

cortocov <- function(cor.mat, sd){
  ds <- diag(sd)
  Mo <- ds %*% cor.mat %*% ds
  Mo <- Mo - 0.5 * (Mo - t(Mo))
  Mo - diag(diag(Mo) - sd * sd)
}

sumsqscale <- function(mat){
  s <- sign(mat)
  sq <- mat^2
  ssq <- colSums(sq)
  for (i in seq_len(ncol(mat))) sq[, i] <- sq[, i] / ssq[i]
  s * sqrt(sq)
}

makepd <- function(mat, eig.tol = 1e-06){
  cor.mat <- covtocor(mat)
  mat <- cor.mat$mat
  eig <- eigen(mat, symmetric = TRUE)
  D <- sort(eig$values)
  S <- eig$vectors[, order(sort(D, decreasing = TRUE))]
  D[D < eig.tol] <- eig.tol
  for (i in seq_len(ncol(S))) S[, i] <- S[, i] * D[i]
  B <- t(sumsqscale(t(S)))
  A <- B %*% t(B)
  cortocov(A, cor.mat$sd)
}
