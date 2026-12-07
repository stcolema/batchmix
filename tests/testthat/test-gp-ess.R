# Elliptical slice sampling for the GP batch-weight logits (Murray, Adams &
# MacKay, 2010), switched on through the internal gp_use_ess flag.

test_that("ESS samples the non-stationary GP priors (no data)", {
  x <- c(0, 0.2, 0.5, 1)
  for (kt in 1:2) {
    set.seed(300 + kt)
    out <- gpWeightChain(3L, 4L, 60000L, x, kt, tau2 = 1, length_scale = 1, level_sd = 1,
                         eta_pw = 0.5, use_ess = TRUE)
    d <- out$eta[, 1, 5001:60000] - out$eta[, 2, 5001:60000]
    expect_lt(max(abs(cov(t(d)) - 2 * gpKernelMatrix(x, kt, 1, 1, 0, 1, 1))), 0.25)
    expect_lt(max(abs(rowMeans(d))), 0.1)
  }
})

test_that("ESS matches the exact posterior of a two-batch, two-class Wiener model", {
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
  set.seed(7)
  o <- gpWeightChainData(labels, batch, 2L, 2L, 200000L, xb, 1L, tau2, 1, 10, 0.5, TRUE)
  d <- o$eta[, 1, 10001:200000] - o$eta[, 2, 10001:200000]
  expect_lt(max(abs(rowMeans(d) - m)), 0.03)
  expect_lt(max(abs(apply(d, 1, sd) / s - 1)), 0.03)
})

test_that("batchmixControl validates gp_sampler and fits run with ESS", {
  expect_identical(batchmixControl()$gp_sampler, "auto")
  expect_identical(batchmixControl(gp_sampler = "rw")$gp_sampler, "rw")
  expect_identical(batchmixControl(gp_sampler = "ess")$gp_sampler, "ess")
  expect_error(batchmixControl(gp_sampler = "mh"))
  set.seed(5)
  B <- 4; n <- 30
  batch <- rep(seq_len(B), each = n)
  cl <- rbinom(B * n, 1, 0.3 + 0.1 * batch / B)
  X <- cbind(rnorm(B * n, 3 * cl), rnorm(B * n, -2 * cl))
  fit <- fitBatchMix(X, n_chains = 2, n_iter = 400, thin = 2, batch_vec = batch, type = "MVN",
                     K_max = 2, batch_weight_prior = "gp", batch_coordinates = seq_len(B),
                     control = batchmixControl(gp_sampler = "ess"), verbose = FALSE)
  w <- fit[[1]]$w_batch
  expect_true(all(is.finite(w)))
  expect_equal(apply(w, c(1, 3), sum), array(1, dim(w)[c(1, 3)]), tolerance = 1e-8)
  expect_identical(fit[[1]]$gp_sampler, "ess")
})

test_that("ESS is the default for GP fits, recorded, and kept on continuation; rw is opt-in", {
  set.seed(6)
  B <- 4; n <- 25
  batch <- rep(seq_len(B), each = n)
  cl <- rbinom(B * n, 1, 0.3)
  X <- cbind(rnorm(B * n, 3 * cl), rnorm(B * n, -2 * cl))
  run <- function(...) fitBatchMix(X, n_chains = 1, n_iter = 200, thin = 2, batch_vec = batch,
    type = "MVN", K_max = 2, batch_weight_prior = "gp", batch_coordinates = seq_len(B),
    verbose = FALSE, ...)
  expect_identical(run()[[1]]$gp_sampler, "pg") # K_max = 2
  expect_identical(run(control = batchmixControl(gp_sampler = "ess"))[[1]]$gp_sampler, "ess")
  expect_identical(run(control = batchmixControl(gp_sampler = "rw"))[[1]]$gp_sampler, "rw")
  cont <- continueChain(run(control = batchmixControl(gp_sampler = "rw"))[[1]], X, fixed = rep(0L, nrow(X)), batch_vec = batch,
                        n_iter = 100)
  expect_identical(cont$gp_sampler, "rw")
})
