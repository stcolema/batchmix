test_that("prior_reference fixes the empirical-Bayes hyperparameters", {
  set.seed(4)
  N <- 120; B <- 2
  batch <- rep(1:B, each = N / B)
  cl <- rbinom(N, 1, 0.5)
  X <- cbind(rnorm(N, 4 * cl), rnorm(N, -3 * cl))
  run <- function(type = "MVN", ...) {
    set.seed(11)
    fitBatchMix(X, n_chains = 1, n_iter = 200, thin = 2, batch_vec = batch,
      type = type, K_max = 2, verbose = FALSE, ...)[[1]]
  }
  own <- list(location = colMeans(X), covariance = stats::cov(X))
  for (type in c("MVN", "MVT")) {
    default <- run(type)
    same <- run(type, prior_reference = own)
    # The data's own summaries reproduce the default fit, up to rounding:
    # R's colMeans()/cov() and Armadillo's differ in the last bits.
    expect_equal(same$samples, default$samples)
    expect_equal(same$means, default$means, tolerance = 1e-8)
    expect_equal(same$prior_reference, own, ignore_attr = TRUE)
    # Another reference changes the prior, and so the fit.
    other <- run(type, prior_reference = list(location = c(10, 10), covariance = diag(c(50, 50))))
    expect_false(identical(other$means, default$means))
  }
  expect_error(run("MVN_LKJ", prior_reference = own), "only available")
  expect_error(run(prior_reference = list(location = 1, covariance = diag(2))), "location")
  expect_error(run(prior_reference = list(location = c(0, 0), covariance = matrix(c(1, 2, 2, 1), 2))),
    "positive-definite")
  expect_error(run(prior_reference = c(0, 0)), "must be NULL or a list")
})

test_that("prior_reference is kept on continuation and refused by predictNewBatch", {
  set.seed(5)
  N <- 100; B <- 2
  batch <- rep(1:B, each = N / B)
  X <- cbind(rnorm(N), rnorm(N))
  ref <- list(location = c(1, -1), covariance = diag(c(2, 3)))
  fit <- fitBatchMix(X, n_chains = 1, n_iter = 100, thin = 2, batch_vec = batch,
    type = "MVN", K_max = 2, verbose = FALSE, prior_reference = ref)[[1]]
  cont <- continueChain(fit, X, fixed = rep(0L, N), batch_vec = batch, n_iter = 40)
  expect_equal(cont$prior_reference, ref, ignore_attr = TRUE)
  expect_error(predictNewBatch(processMCMCChain(fit, burn = 0), X, batch_vec = batch),
    "prior_reference")
})
