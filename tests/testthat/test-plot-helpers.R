test_that("plotLikelihoods() drops burn-in iterations, so they no longer set the y-axis", {
  set.seed(1)
  X <- matrix(rnorm(80), ncol = 2)
  batch <- rep(1:2, 20)
  fit <- fitBatchMix(X,
    n_chains = 2, n_iter = 200, thin = 10, batch_vec = batch, type = "MVN",
    K_max = 2, verbose = FALSE
  )
  all_iterations <- plotLikelihoods(fit)$data
  after_burn <- plotLikelihoods(fit, burn = 100)$data
  expect_equal(nrow(all_iterations), 2 * 20)
  expect_true(all(after_burn$iteration > 100))
  expect_equal(nrow(after_burn), 2 * 10)
})

test_that("collectAcceptanceRates() reports a GP hyperparameter rate only when those were sampled", {
  set.seed(2)
  X <- matrix(rnorm(120), ncol = 2)
  batch <- rep(1:3, 20)
  fit_rates <- function(...) {
    collectAcceptanceRates(runBatchMix(X,
      n_iter = 100, thin = 10, batch_vec = batch, type = "MVN", K_max = 2,
      verbose = FALSE, ...
    ))
  }
  expect_false("gp_hyperparameter" %in% names(fit_rates(batch_weight_prior = "partial_pooling")))
  expect_false("gp_hyperparameter" %in% names(fit_rates(
    batch_weight_prior = "gp", batch_coordinates = 1:3, sample_gp_hyperparameters = FALSE
  )))
  expect_true("gp_hyperparameter" %in% names(fit_rates(
    batch_weight_prior = "gp", batch_coordinates = 1:3, sample_gp_hyperparameters = TRUE
  )))
})
