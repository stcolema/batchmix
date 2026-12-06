# MVN_MIXED fixes the marginal standard deviation and the batch scale of a
# binary (probit) column at 1. Since the samplers were merged, the shared
# MVN/LKJ updates do this by skipping the columns marked in unit_scale_cols
# (src/mvnSampler.h) rather than through MIXED-specific copies, so every
# update that touches sigma or S has to honour the mask: the prior draws, the
# decomposition of a supplied covariance, the sigma move for occupied and for
# empty clusters, and the batch-scale move.

test_that("MVN_MIXED keeps the scale of binary columns at 1 in every update", {
  set.seed(42)
  N <- 60
  P <- 3
  K <- 6
  binary <- c(1, 3)
  X <- matrix(rnorm(N * P, mean = rep(c(0, 2, 1), each = N), sd = 1.5), N, P)
  for (p in binary) X[, p] <- as.numeric(X[, p] > median(X[, p]))
  batch <- rep(1:3, length.out = N)
  column_type <- c(1, 0, 1)
  # Two starting clusters for six components, so some stay empty.
  labels <- sample(1:2, N, replace = TRUE)
  fixed <- rep(0, N)

  # A supplied covariance whose binary-column variances are not 1, so the
  # decomposition has to pin them.
  init_cov <- array(diag(c(2.5, 2.5, 2.5)) + 0.3, c(P, P, K))
  fits <- list(
    prior = batchSemiSupervisedMixtureModel(X, 100, 1, labels, fixed, batch,
      type = "MVN_MIXED", K_max = K, column_type = column_type,
      sample_s_scale = TRUE, verbose = FALSE
    ),
    supplied = batchSemiSupervisedMixtureModel(X, 100, 1, labels, fixed, batch,
      type = "MVN_MIXED", K_max = K, column_type = column_type,
      initial_class_covariance = init_cov, verbose = FALSE
    )
  )

  for (fit in fits) {
    # Six components from two starting clusters leave some empty, so the
    # sigma move's prior-redraw branch runs as well as its Metropolis branch.
    occupied <- apply(fit$samples, 1, function(z) length(unique(z)))
    expect_true(any(occupied < K))

    for (k in seq_len(K)) {
      cols <- (k - 1) * P + seq_len(P)
      variances <- vapply(seq_len(P), function(p) fit$covariance[p, cols[p], ], numeric(dim(fit$covariance)[3]))
      # sigma_{k,p} = 1 exactly; the variance is R_k[p, p], which the LKJ
      # draw gives as 1 up to rounding.
      expect_lt(max(abs(variances[, binary] - 1)), 1e-12)
      expect_true(any(variances[, 2] != 1))
    }
    expect_true(all(fit$batch_scale[binary, , ] == 1))
    expect_true(all(fit$batch_scale[2, , ] > 1))
  }
})
