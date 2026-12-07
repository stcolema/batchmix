test_that("kappa is user-settable, validated, recorded when non-default and kept on continuation", {
  set.seed(3)
  N <- 120; B <- 2
  batch <- rep(1:B, each = N / B)
  cl <- rbinom(N, 1, 0.5)
  X <- cbind(rnorm(N, 4 * cl), rnorm(N, -3 * cl))
  run <- function(...) fitBatchMix(X, n_chains = 1, n_iter = 600, thin = 3, batch_vec = batch,
    type = "MVN", K_max = 2, verbose = FALSE, ...)
  expect_error(run(kappa = -1), "positive")
  expect_error(run(kappa = c(1, 2)), "positive")
  default <- run()[[1]]
  expect_null(default$kappa)
  tight <- run(kappa = 1e6)[[1]]
  expect_equal(tight$kappa, 1e6)
  # a huge precision multiplier ties every cluster mean to the data mean
  mu_gap <- function(f) {
    mu <- f$means
    mean(abs(mu[, 1, ] - mu[, 2, ]))
  }
  expect_lt(mu_gap(tight), 0.05 * mu_gap(default))
  cont <- continueChain(tight, X, fixed = rep(0L, N), batch_vec = batch, n_iter = 60)
  expect_equal(cont$kappa, 1e6)
})
