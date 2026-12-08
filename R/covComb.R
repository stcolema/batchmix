# The cluster-by-batch covariance Sigma_kb = cov_k with its diagonal scaled
# by the batch scale S_b is a deterministic function of the stored
# `covariance` (P x (P*K) x draws) and `batch_scale` (P x B x draws), so the
# chain no longer stores it (it was P x (P*K*B) per saved draw and dominated
# the result size once P*K*B exceeded N).

# One draw: P x (P * K * B) matrix whose block kb = (k - 1) * B + (b - 1)
# (0-indexed k, b as in the C++ sampler's k * B + b) is Sigma_kb.
.covCombFromDraws <- function(covariance, batch_scale, r, P, K, B) {
  cov_r <- matrix(covariance[, , r], nrow = P)
  S_r <- matrix(batch_scale[, , r], nrow = P)
  out <- matrix(0, P, P * K * B)
  for (k in seq_len(K)) {
    cov_k <- cov_r[, ((k - 1) * P + 1):(k * P), drop = FALSE]
    for (b in seq_len(B)) {
      blk <- cov_k
      diag(blk) <- diag(blk) * S_r[, b]
      cell <- (k - 1) * B + (b - 1)
      out[, (cell * P + 1):(cell * P + P)] <- blk
    }
  }
  out
}

# Convenience wrapper for a fitted/processed output list.
.covCombDraw <- function(mcmc_output, r) {
  .covCombFromDraws(
    mcmc_output$covariance, mcmc_output$batch_scale, r,
    mcmc_output$P, dim(mcmc_output$covariance)[2] / mcmc_output$P, mcmc_output$B
  )
}

# Posterior point estimate (mean or median over draws) of the P x (P*K*B)
# layout above, without ever forming the draws-by-blocks array. Off-diagonal
# entries do not depend on the batch; diagonals are cov_ii * S_ib per draw.
.covCombEstimate <- function(covariance, batch_scale, P, K, B, method = c("median", "mean")) {
  method <- match.arg(method)
  stat <- if (method == "mean") mean else stats::median
  n <- dim(covariance)[3]
  cov4 <- array(covariance, c(P, P * K, n))
  S3 <- array(batch_scale, c(P, B, n))
  out <- matrix(0, P, P * K * B)
  for (k in seq_len(K)) {
    cols <- ((k - 1) * P + 1):(k * P)
    cov_k <- matrix(cov4[, cols, ], nrow = P * P) # (P*P) x n
    base <- if (method == "median") {
      medianOverDraws(array(cov_k, c(P, P, n)))
    } else {
      matrix(rowMeans(cov_k), P, P)
    }
    for (b in seq_len(B)) {
      blk <- base
      for (i in seq_len(P)) {
        blk[i, i] <- stat(cov_k[(i - 1) * P + i, ] * S3[i, b, ])
      }
      cell <- (k - 1) * B + (b - 1)
      out[, (cell * P + 1):(cell * P + P)] <- blk
    }
  }
  out
}
