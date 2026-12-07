# Split-level ESS: eta = H theta + w, with theta (diffuse level/slope) and w
# (zero-level process) updated separately. The target must not change.

test_that("split-level ESS samples the non-stationary GP priors (no data)", {
  x <- c(0, 0.2, 0.5, 1)
  for (kt in 1:2) {
    set.seed(400 + kt)
    out <- gpWeightChain(3L, 4L, 60000L, x, kt, tau2 = 1, length_scale = 1, level_sd = 1,
                         eta_pw = 0.5, use_ess = TRUE, ess_split_level = TRUE)
    d <- out$eta[, 1, 5001:60000] - out$eta[, 2, 5001:60000]
    expect_lt(max(abs(cov(t(d)) - 2 * gpKernelMatrix(x, kt, 1, 1, 0, 1, 1))), 0.25)
    expect_lt(max(abs(rowMeans(d))), 0.1)
  }
})

test_that("split-level ESS matches the exact two-batch, two-class Wiener posterior", {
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
  set.seed(8)
  o <- gpWeightChainData(labels, batch, 2L, 2L, 200000L, xb, 1L, tau2, 1, 10, 0.5, TRUE,
                         ess_split_level = TRUE)
  d <- o$eta[, 1, 10001:200000] - o$eta[, 2, 10001:200000]
  expect_lt(max(abs(rowMeans(d) - m)), 0.03)
  expect_lt(max(abs(apply(d, 1, sd) / s - 1)), 0.03)
})
