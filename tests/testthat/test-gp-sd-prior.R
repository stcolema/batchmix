# Penalised-complexity (exponential-on-sd) hyperprior for the GP variance.

test_that("the PC prior is what the hyperparameter update samples (no data)", {
  rate <- 0.5
  for (kt in 1:2) {
    set.seed(600 + kt)
    o <- gpWeightChain(2L, 4L, 80000L, c(0, 0.3, 0.6, 1), kt, tau2 = 1, length_scale = 1,
                       level_sd = 1, eta_pw = 0.5, sample_hyperparameters = TRUE, hyper_pw = 0.8,
                       tau_pc_rate = rate)
    tau <- sqrt(o$gp_tau2[-(1:5000)])
    # thin by 20 to limit autocorrelation in the KS test
    tau <- tau[seq(1, length(tau), by = 20)]
    expect_gt(ks.test(tau, "pexp", rate)$p.value, 0.001)
    expect_lt(abs(mean(tau) - 1 / rate), 0.15)
  }
})

test_that("gp_sd_prior is validated and calibrated", {
  expect_equal(batchmix:::.gpPCRate("inverse_gamma", NULL, "rw1"), 0)
  expect_equal(batchmix:::.gpPCRate("pc", 2, "rw1"), -log(0.05) / 2)
  expect_error(batchmix:::.gpPCRate("pc", -1, "rw1"), "positive")
  expect_warning(batchmix:::.gpPCRate("inverse_gamma", 2, "rw1"), "ignored")
  # defaults match the 95% quantile of tau under the default inverse-gamma priors
  q <- function(rate) sqrt(rate / qgamma(0.05, 2, 1))
  expect_equal(batchmix:::.gpPCDefaultUpper("matern32"), q(4), tolerance = 0.02)
  expect_equal(batchmix:::.gpPCDefaultUpper("rw1"), q(20), tolerance = 0.02)
  expect_equal(batchmix:::.gpPCDefaultUpper("rw2"), q(1500), tolerance = 0.02)
})

test_that("a fit with the PC prior runs, records it, and continues", {
  set.seed(9)
  B <- 4; n <- 30
  batch <- rep(seq_len(B), each = n)
  cl <- rbinom(B * n, 1, 0.3)
  X <- cbind(rnorm(B * n, 3 * cl), rnorm(B * n, -2 * cl))
  fit <- fitBatchMix(X, n_chains = 1, n_iter = 400, thin = 2, batch_vec = batch, type = "MVN",
                     K_max = 2, batch_weight_prior = "gp", batch_coordinates = seq_len(B),
                     sample_gp_hyperparameters = TRUE, gp_sd_prior = "pc", verbose = FALSE)
  expect_identical(fit[[1]]$gp_sd_prior, "pc")
  expect_true(all(is.finite(fit[[1]]$gp_tau2)))
  fit0 <- fitBatchMix(X, n_chains = 1, n_iter = 100, thin = 2, batch_vec = batch, type = "MVN",
                      K_max = 2, batch_weight_prior = "gp", batch_coordinates = seq_len(B),
                      sample_gp_hyperparameters = TRUE, verbose = FALSE)
  expect_null(fit0[[1]]$gp_sd_prior)
})
