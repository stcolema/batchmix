# Polya-gamma update of the K = 2 GP batch-weight logits.

test_that("rpgDraws matches the Polya-gamma mean and variance", {
  set.seed(11)
  for (z in c(0, 0.5, 2, -3)) {
    x <- batchmix:::rpgDraws(300000L, 1L, z)
    m <- if (z == 0) 1 / 4 else tanh(z / 2) / (2 * z)
    v <- if (z == 0) 1 / 24 else (sinh(z) - z) / (4 * z^3 * cosh(z / 2)^2)
    expect_lt(abs(mean(x) - m), 5 * sqrt(v / 300000))
    expect_lt(abs(var(x) / v - 1), 0.02)
  }
  x <- batchmix:::rpgDraws(60000L, 15L, 1.3)  # PG(h, z) is a sum of h PG(1, z)
  expect_lt(abs(mean(x) - 15 * tanh(0.65) / 2.6), 0.03)
})

test_that("the Polya-gamma update matches the exact two-batch Wiener posterior", {
  xb <- c(0, 1); tau2 <- 20
  counts <- rbind(c(14, 6), c(3, 17))
  labels <- as.integer(unlist(lapply(1:2, function(b) rep(0:1, counts[b, ]))))
  batch <- rep(0L, 40); batch[21:40] <- 1L
  Sig <- 2 * gpKernelMatrix(xb, 1L, tau2, 1, 0, 100, 100)
  g <- seq(-8, 8, length.out = 641)
  G <- expand.grid(d1 = g, d2 = g)
  lp <- counts[1, 1] * G$d1 - 20 * log1p(exp(G$d1)) + counts[2, 1] * G$d2 - 20 * log1p(exp(G$d2)) -
    0.5 * rowSums((as.matrix(G) %*% solve(Sig)) * as.matrix(G))
  w <- exp(lp - max(lp)); w <- w / sum(w)
  m <- c(sum(w * G$d1), sum(w * G$d2))
  s <- sqrt(c(sum(w * G$d1^2), sum(w * G$d2^2)) - m^2)
  set.seed(9)
  o <- gpWeightChainData(labels, batch, 2L, 2L, 100000L, xb, 1L, tau2, 1, 10, 0.5, FALSE,
                         use_pg = TRUE)
  d <- o$eta[, 1, 5001:100000] - o$eta[, 2, 5001:100000]
  expect_lt(max(abs(rowMeans(d) - m)), 0.03)
  expect_lt(max(abs(apply(d, 1, sd) / s - 1)), 0.03)
})

test_that("the Polya-gamma update recovers the Matern prior with its intercept (no data)", {
  x <- c(0, 0.2, 0.5, 1)
  set.seed(12)
  out <- gpWeightChain(2L, 4L, 40000L, x, 0L, tau2 = 1, length_scale = 1, level_sd = 1,
                       eta_pw = 0.5, use_pg = TRUE)
  d <- out$eta[, 1, 2001:40000] - out$eta[, 2, 2001:40000]
  # prior of d: N(beta0 - beta1, 2 Sigma); beta ~ N(0, level_sd^2) sum-to-zero, so d has
  # intercept variance 2 * level_sd^2 on top of 2 * kernel
  expected <- 2 * (gpKernelMatrix(x, 0L, 1, 1, 0, 0, 0) + 1)
  expect_lt(max(abs(cov(t(d)) - expected)), 0.2)
})

test_that("gp_sampler = 'pg' needs two classes and runs end to end", {
  set.seed(5)
  B <- 4; n <- 30
  batch <- rep(seq_len(B), each = n)
  cl <- rbinom(B * n, 1, 0.3 + 0.1 * batch / B)
  X <- cbind(rnorm(B * n, 3 * cl), rnorm(B * n, -2 * cl))
  fit <- fitBatchMix(X, n_chains = 1, n_iter = 300, thin = 3, batch_vec = batch, type = "MVN", K_max = 2,
                     batch_weight_prior = "gp", batch_coordinates = seq_len(B), sample_gp_hyperparameters = TRUE,
                     control = batchmixControl(gp_sampler = "pg"), verbose = FALSE)
  w <- fit[[1]]$w_batch
  expect_true(all(is.finite(w)))
  expect_equal(apply(w, c(1, 3), sum), array(1, dim(w)[c(1, 3)]), tolerance = 1e-8)
  expect_identical(fit[[1]]$gp_sampler, "pg")
  expect_error(fitBatchMix(cbind(X, rnorm(nrow(X))), n_chains = 1, n_iter = 50, thin = 1, batch_vec = batch,
                           type = "MVN", K_max = 3, batch_weight_prior = "gp", batch_coordinates = seq_len(B),
                           control = batchmixControl(gp_sampler = "pg"), verbose = FALSE), "two classes")
})

test_that("the default sampler is Polya-gamma for two classes and ESS for more", {
  set.seed(8)
  B <- 3; n <- 30
  batch <- rep(seq_len(B), each = n)
  X <- cbind(rnorm(B * n), rnorm(B * n))
  run <- function(K) fitBatchMix(X, n_chains = 1, n_iter = 60, thin = 1, batch_vec = batch, type = "MVN",
    K_max = K, batch_weight_prior = "gp", batch_coordinates = seq_len(B), verbose = FALSE)
  expect_identical(run(2)[[1]]$gp_sampler, "pg")
  expect_identical(run(3)[[1]]$gp_sampler, "ess")
})
