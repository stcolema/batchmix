# pointwiseLogLik() for type = "MVN_MIXED": binary and censored entries enter
# as probabilities of the box they define under the latent normal.

test_that("the mixed likelihood is a proper distribution over the observation space", {
  skip_if_not_installed("mvtnorm")
  S <- matrix(c(1.5, 0.4, -0.3, 0.4, 1, 0.5, -0.3, 0.5, 1), 3)
  mu <- c(0.3, -0.2, 0.1)
  flag <- new.env(); flag$n <- 0L
  f <- batchmix:::.batchmixLogDensityMixed

  # two binary columns: the four outcomes have probability 1
  Xb <- as.matrix(expand.grid(c(0, 1), c(0, 1)))
  total <- sum(exp(f(Xb, c(1L, 1L), matrix(0L, 4, 2), mu[2:3], S[2:3, 2:3], flag)))
  expect_equal(total, 1, tolerance = 1e-4)

  # one binary, one continuous: integrate the continuous column over a grid
  g <- seq(-12, 12, length.out = 4001)
  tot <- 0
  for (y in 0:1) {
    Xg <- cbind(g, y)  # continuous in column 1, binary in column 2
    tot <- tot + sum(exp(f(Xg, c(0L, 1L), matrix(0L, length(g), 2), mu[1:2], S[1:2, 1:2], flag))) * diff(g)[1]
  }
  expect_equal(tot, 1, tolerance = 1e-4)

  # a left- and a right-censored entry at the same value split the density of the other column
  Xc <- cbind(c(0.5, 0.5), 0)
  cc <- cbind(c(1L, 2L), 0L)
  total <- sum(exp(f(Xc, c(0L, 0L), cc, mu[1:2], S[1:2, 1:2], flag)))
  expect_equal(total, dnorm(0, mu[2], sqrt(S[2, 2])), tolerance = 1e-6)

  # binary + censored + uncensored continuous in three dimensions: the box probabilities
  # of the sign patterns of two columns at a fixed uncensored value sum to the marginal density
  x1 <- 0.7
  pats <- expand.grid(b = c(0, 1), cen = 1:2)
  Xp <- cbind(x1, 0.2, pats$b)
  cp <- cbind(0L, pats$cen, 0L)
  total <- sum(exp(f(Xp, c(0L, 0L, 1L), cp, mu, S, flag)))
  expect_equal(total, dnorm(x1, mu[1], sqrt(S[1, 1])), tolerance = 1e-5)
})

test_that("with all columns continuous and uncensored it equals the multivariate normal value", {
  skip_if_not_installed("mvtnorm")
  S <- matrix(c(1.5, 0.4, 0.4, 1), 2); mu <- c(0.3, -0.2)
  X <- matrix(rnorm(10), 5, 2)
  flag <- new.env(); flag$n <- 0L
  expect_equal(batchmix:::.batchmixLogDensityMixed(X, c(0L, 0L), matrix(0L, 5, 2), mu, S, flag),
               mvtnorm::dmvnorm(X, mu, S, log = TRUE))
})

test_that("pointwiseLogLik() runs on an MVN_MIXED fit and matches the MVN value when nothing is binary or censored", {
  skip_if_not_installed("mvtnorm")
  N <- 120
  set.seed(1)
  batch <- rep(1:2, length.out = N)
  cl <- rbinom(N, 1, 0.5)
  Z <- cbind(rnorm(N, 3 * cl), rnorm(N, -2 * cl), rnorm(N))
  # binary third column, one left-censored entry, one missing entry
  Zb <- Z; Zb[, 3] <- as.numeric(Z[, 3] > 0)
  cens <- matrix(0L, N, 3); Zb[1, 1] <- -1; cens[1, 1] <- 1L
  Zb[2, 2] <- NA
  mixed <- runBatchMix(Zb, n_iter = 60, thin = 5, batch_vec = batch, type = "MVN_MIXED", K_max = 2,
                       column_type = c(0L, 0L, 1L), censor_code = cens, verbose = FALSE)
  ll <- pointwiseLogLik(mixed, Zb, batch)
  expect_equal(dim(ll)[2], N)
  expect_true(all(is.finite(ll)))

  # all-continuous MIXED fit: identical to the multivariate normal path on the same draws
  cont <- runBatchMix(Z, n_iter = 60, thin = 5, batch_vec = batch, type = "MVN_MIXED", K_max = 2,
                      column_type = c(0L, 0L, 0L), censor_code = matrix(0L, N, 3), verbose = FALSE)
  as_normal <- cont
  as_normal$type <- "MVN_LKJ"
  expect_equal(pointwiseLogLik(cont, Z, batch), pointwiseLogLik(as_normal, Z, batch))
})
