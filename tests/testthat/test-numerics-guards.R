# Guards and size reductions from the numerics review (20261208).

test_that("rpgDraws() errors on a non-finite tilting parameter instead of hanging", {
  expect_error(rpgDraws(2L, 1L, Inf), "non-finite")
  expect_error(rpgDraws(2L, 1L, NaN), "non-finite")
  expect_length(rpgDraws(3L, 1L, 2), 3)
})

test_that("createSimilarityMat() agrees with the pairwise definition", {
  set.seed(1)
  a <- matrix(sample(0:2, 40 * 12, TRUE), 40, 12)
  ref <- outer(seq_len(12), seq_len(12), Vectorize(function(i, j) mean(a[, i] == a[, j])))
  expect_equal(createSimilarityMat(a), ref, ignore_attr = TRUE)
  expect_equal(createSimilarityMat(matrix(0L, 3, 1)), matrix(1, 1, 1))
})

test_that("medianOverDraws() matches apply(median)", {
  set.seed(2)
  x <- array(rnorm(4 * 5 * 7), c(4, 5, 7))
  expect_equal(medianOverDraws(x), apply(x, c(1, 2), median))
  x2 <- array(rnorm(3 * 2 * 6), c(3, 2, 6))
  expect_equal(medianOverDraws(x2), apply(x2, c(1, 2), median))
})

test_that("cov_comb is rebuilt from covariance and batch_scale, and not stored", {
  set.seed(3)
  N <- 60; P <- 2; B <- 2; K <- 2
  X <- matrix(rnorm(N * P), N, P)
  bv <- sample(1:B, N, TRUE)
  fit <- batchSemiSupervisedMixtureModel(X, 20, 5, sample(0:(K - 1), N, TRUE), rep(0L, N), bv,
    type = "MVN", K_max = K, verbose = FALSE)
  expect_null(fit$cov_comb)
  expect_null(fit$latent_data) # nothing imputed: would duplicate X
  cc <- .covCombDraw(fit, 2)
  expect_equal(dim(cc), c(P, P * K * B))
  S <- fit$batch_scale[, 2, 2]
  cov1 <- fit$covariance[, (P + 1):(2 * P), 2] # class index 1 (0-indexed)
  cell <- 1 * B + 1 # k = 1, b = 1 (0-indexed)
  blk <- cc[, (cell * P + 1):(cell * P + P)]
  expect_equal(diag(blk), diag(cov1) * S, ignore_attr = TRUE)
  expect_equal(blk[1, 2], cov1[1, 2])

  est <- .covCombEstimate(fit$covariance, fit$batch_scale, P, K, B, "median")
  expect_equal(dim(est), c(P, P * K * B))
  expect_true(all(is.finite(est)))
})

test_that("latent_data is kept when entries are imputed", {
  set.seed(4)
  N <- 50; P <- 2; B <- 2
  X <- matrix(rnorm(N * P), N, P)
  X[3, 1] <- NA
  fit <- batchSemiSupervisedMixtureModel(X, 20, 5, sample(0:1, N, TRUE), rep(0L, N),
    sample(1:B, N, TRUE), type = "MVN", K_max = 2, verbose = FALSE)
  expect_equal(dim(fit$latent_data), c(N, P, 4))
})

test_that("collinear or constant columns give a clear error, and MVN_MIXED rejects Inf", {
  set.seed(5)
  N <- 40
  x1 <- rnorm(N)
  bv <- rep(1:2, length.out = N)
  lab <- sample(0:1, N, TRUE)
  fx <- rep(0L, N)
  run <- function(X, type = "MVN", ...) {
    batchSemiSupervisedMixtureModel(X, 5, 1, lab, fx, bv, type = type, K_max = 2, verbose = FALSE, ...)
  }
  expect_error(run(cbind(x1, x1, rnorm(N))), "collinear")
  expect_error(run(cbind(x1, x1 + 1e-8 * rnorm(N))), "collinear")
  expect_error(run(cbind(x1, 1)), "Constant column")
  Xi <- cbind(x1, rnorm(N))
  Xi[2, 2] <- Inf
  expect_error(
    run(Xi, "MVN_MIXED", column_type = c(0L, 0L), censor_code = matrix(0L, N, 2)),
    "infinite"
  )
})

test_that("minVI() caps max.k at the clusters used by the draws", {
  set.seed(6)
  draws <- matrix(sample(1:3, 30 * 80, TRUE), 30, 80)
  psm <- createSimilarityMat(draws)
  est <- minVI(psm, draws, method = "greedy")
  expect_equal(attr(est, "info")$maxNClusters, 3)
})
