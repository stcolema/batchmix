# Regression tests for rankNormalizedRhat()/assessConvergence(), pinning
# the specific behaviour that motivates using the rank-normalized, folded
# diagnostic (Vehtari et al., 2021) over the classical Gelman-Rubin Rhat:
# it must flag both location AND scale disagreement across chains, even
# when the other of the two agrees.

test_that("rankNormalizedRhat: well-mixed chains report Rhat close to 1 and full ESS", {
  set.seed(1)
  good_chains <- matrix(rnorm(3000), ncol = 3)
  out <- rankNormalizedRhat(good_chains)

  expect_lt(abs(out$rhat - 1), 0.02)
  expect_gt(out$ess_bulk, 2000)
  expect_gt(out$ess_tail, 2000)
})

test_that("rankNormalizedRhat: chains with different means are flagged (bulk)", {
  set.seed(2)
  bad_chains <- cbind(rnorm(1000, 0), rnorm(1000, 2), rnorm(1000, -2))
  out <- rankNormalizedRhat(bad_chains)

  expect_gt(out$rhat, 1.1)
  expect_gt(out$rhat_bulk, 1.1)
})

test_that("rankNormalizedRhat: chains with the same mean but different scales are flagged (tail), not by classical bulk Rhat", {
  set.seed(3)
  scale_chains <- cbind(rnorm(1000, 0, 1), rnorm(1000, 0, 5), rnorm(1000, 0, 0.2))
  out <- rankNormalizedRhat(scale_chains)

  # The whole point of folding: bulk agrees (same location) but tail must not.
  expect_lt(out$rhat_bulk, 1.05)
  expect_gt(out$rhat_tail, 1.1)
  expect_equal(out$rhat, max(out$rhat_bulk, out$rhat_tail))
})

test_that("rankNormalizedRhat accepts a list of unequal-length chains", {
  set.seed(4)
  chains <- list(rnorm(500), rnorm(520), rnorm(480))
  out <- rankNormalizedRhat(chains)

  expect_true(is.finite(out$rhat))
  expect_gt(out$rhat, 0)
})

test_that("assessConvergence + getBestChain integrate with fitBatchMix", {
  set.seed(5)
  N <- 60
  P <- 2
  X <- matrix(c(rnorm(N * P / 2, 0, 1), rnorm(N * P / 2, 3, 1)), ncol = P, byrow = TRUE)
  batch_vec <- sample(seq(1, 2), replace = TRUE, size = N)
  labels <- sample(0:1, N, replace = TRUE)

  chains <- fitBatchMix(X, n_chains = 3, n_iter = 200, thin = 20, batch_vec, "MVN",
    initial_labels = labels, fixed = NULL, verbose = FALSE
  )

  convergence <- attr(chains, "convergence")
  expect_false(is.null(convergence))
  expect_true(is.finite(convergence$rhat))
  expect_true(convergence$best_chain %in% seq_len(3))
  expect_identical(attr(chains, "best_chain"), convergence$best_chain)

  best <- getBestChain(chains)
  expect_identical(best$samples, chains[[convergence$best_chain]]$samples)

  # processMCMCChains carries the attributes through; continueChains
  # recomputes them on the extended chains.
  processed <- processMCMCChains(chains, burn = 50)
  expect_identical(attr(processed, "best_chain"), attr(chains, "best_chain"))

  extended <- continueChains(chains, X, rep(0L, N), batch_vec, n_iter = 100)
  expect_false(is.null(attr(extended, "best_chain")))
})

test_that("calcBICM() is Raftery et al.'s BICM over the post-burn-in draws (M8)", {
  ll <- c(-50, -40, -30, -20, -10, -35, -45, -25, -60, -55)
  chain <- list(n_iter = 100, thin = 10, N = 50, observed_likelihood = ll)
  kept <- ll[6:10] # burn = 50 drops the first 5 saved draws (iterations 10..50)
  s2 <- var(kept)
  expected <- 2 * (mean(kept) + s2) - 2 * s2 * log(50)
  bicm <- calcBICM(chain, burn = 50)
  expect_equal(as.numeric(bicm), expected)
  expect_equal(attr(bicm, "l_max"), mean(kept) + s2)
  expect_equal(attr(bicm, "d_eff"), 2 * s2)
  # Default burn-in is half the chain.
  expect_equal(calcBICM(chain), bicm)
  # A chain trimmed by processMCMCChain() has already had its burn-in applied.
  trimmed <- chain
  trimmed$observed_likelihood <- kept
  expect_equal(calcBICM(trimmed), bicm)
  expect_error(calcBICM(list(n_iter = 10, thin = 1, observed_likelihood = 1:10)), "N")

  chains <- list(
    modifyList(chain, list(BIC = ll)),
    modifyList(chain, list(BIC = ll - 5, observed_likelihood = ll - 5))
  )
  conv <- suppressWarnings(assessConvergence(chains, burn = 50, statistic = "BIC"))
  expect_equal(conv$chain_bicm, c(
    as.numeric(calcBICM(chains[[1]], 50)), as.numeric(calcBICM(chains[[2]], 50))
  ))
})

test_that("calcBICM() recovers the number of parameters and the maximum in a regular model", {
  # Normal mean in d dimensions, unit variance, flat prior: the posterior of
  # mu is N(xbar, I/n) and l_max - l(mu) = n |mu - xbar|^2 / 2 is exactly
  # Gamma(d/2, 1), the approximation behind Raftery et al.'s estimators.
  set.seed(7)
  d <- 3
  n <- 200
  x <- matrix(rnorm(n * d, 1), n, d)
  xbar <- colMeans(x)
  loglik <- function(mu) sum(dnorm(x, matrix(mu, n, d, byrow = TRUE), log = TRUE))
  draws <- matrix(rnorm(4000 * d, xbar, 1 / sqrt(n)), ncol = d, byrow = TRUE)
  ll <- apply(draws, 1, loglik)
  bicm <- calcBICM(list(N = n, observed_likelihood = ll), burn = 0)
  expect_equal(attr(bicm, "d_eff"), d, tolerance = 0.1)
  expect_equal(attr(bicm, "l_max"), loglik(xbar), tolerance = 0.1 / abs(loglik(xbar)))
  # The largest sampled log-likelihood sits below the maximum.
  expect_lt(max(ll), loglik(xbar))
})

test_that("rankNormalizedRhat agrees with the posterior package", {
  skip_if_not_installed("posterior")
  set.seed(11)
  ar1 <- function(n, phi) as.numeric(stats::arima.sim(list(ar = phi), n))
  cases <- list(
    white = matrix(rnorm(2000), ncol = 4),
    autocorrelated = cbind(ar1(500, 0.9), ar1(500, 0.9), ar1(500, 0.9)),
    heavy_tailed = matrix(stats::rt(1500, df = 2), ncol = 3),
    not_mixed = cbind(rnorm(300, 0), rnorm(300, 1), rnorm(300, -1)),
    odd_length = matrix(rnorm(3 * 101), ncol = 3),
    odd_short = matrix(rnorm(3 * 11), ncol = 3),
    odd_scales = cbind(rnorm(1001), rnorm(1001, sd = 2), rnorm(1001)),
    discrete = matrix(sample(1:4, 600, replace = TRUE, prob = c(0.5, 0.3, 0.15, 0.05)), ncol = 3)
  )
  for (nm in names(cases)) {
    x <- cases[[nm]]
    ours <- rankNormalizedRhat(x)
    ref <- list(
      rhat = posterior::rhat(x), ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x)
    )
    expect_equal(ours$rhat, ref$rhat, tolerance = 1e-6, info = nm)
    # The bulk and folded (tail) Rhat separately, as posterior computes them
    # internally: max() alone can hide an error in the smaller one (L4, L12).
    expect_equal(ours$rhat_bulk, posterior:::.rhat(posterior:::z_scale(posterior:::.split_chains(x))),
      tolerance = 1e-6, info = nm
    )
    expect_equal(ours$rhat_tail,
      posterior:::.rhat(posterior:::z_scale(posterior:::.split_chains(posterior:::fold_draws(x)))),
      tolerance = 1e-6, info = nm
    )
    # With split chains shorter than 6 draws no autocorrelation can be
    # estimated: we report the number of draws; posterior reports half of it,
    # because its sum over rho_hat_t[1:max_t] with max_t = 0 indexes 1:0.
    if (nm != "odd_short") {
      expect_equal(ours$ess_bulk, ref$ess_bulk, tolerance = 1e-6, info = nm)
      expect_equal(ours$ess_tail, ref$ess_tail, tolerance = 1e-6, info = nm)
    }
  }
})
