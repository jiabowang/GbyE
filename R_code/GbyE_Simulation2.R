GbyE_Simulation2 <- function(GD, ha2, rg, re, NE, NQTN, effect_sd = 1) {
  if (!requireNamespace("MASS", quietly = TRUE)) install.packages("MASS", repos = "https://cloud.r-project.org")

  if (length(ha2) != NE) stop("ha2 length must equal NE")
  if (!is.matrix(rg) || any(dim(rg) != c(NE, NE))) stop("rg must be a NE x NE matrix")
  if (!is.matrix(re) || any(dim(re) != c(NE, NE))) stop("re must be a NE x NE matrix")

  rg <- (rg + t(rg)) / 2
  re <- (re + t(re)) / 2

  X <- as.matrix(GD[, -1, drop = FALSE])
  taxa <- as.character(GD[, 1])
  n <- nrow(X)
  m <- ncol(X)
  if (NQTN > m) stop("NQTN > number of markers")

  qtn_pos <- sample.int(m, NQTN, replace = FALSE)
  Gq <- X[, qtn_pos, drop = FALSE]

  gv <- MASS::mvrnorm(n = NQTN, mu = rep(0, NE), Sigma = rg) * effect_sd
  U <- Gq %*% gv
  vg <- apply(U, 2, var)

  ve <- vg * (1 / ha2 - 1)
  Sigma_e <- diag(sqrt(ve), nrow = NE, ncol = NE) %*% re %*% diag(sqrt(ve), nrow = NE, ncol = NE)

  Eps <- MASS::mvrnorm(n = n, mu = rep(0, NE), Sigma = Sigma_e)
  Y <- U + Eps

  colnames(Y) <- paste0("trait_", seq_len(NE))
  Y <- cbind(taxa = taxa, as.data.frame(Y, check.names = FALSE))
  list(Y = Y, u = U, qtn_pos = qtn_pos, qtn_effect = gv, residual = Eps, Sigma_e = Sigma_e)
}