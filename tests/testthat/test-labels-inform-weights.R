test_that("labels_inform_weights = FALSE changes nothing when no item is labelled", {
  set.seed(6)
  N <- 100; B <- 2
  batch <- rep(1:B, each = N / B)
  cl <- rbinom(N, 1, 0.3)
  X <- cbind(rnorm(N, 4 * cl), rnorm(N, -3 * cl))
  for (prior in c("global", "partial_pooling")) {
    run <- function(...) {
      set.seed(12)
      fitBatchMix(X, n_chains = 1, n_iter = 200, thin = 2, batch_vec = batch,
        type = "MVN", K_max = 2, verbose = FALSE, batch_weight_prior = prior, ...)[[1]]
    }
    default <- run()
    off <- run(labels_inform_weights = FALSE)
    expect_equal(off$samples, default$samples)
    expect_equal(off$weights, default$weights)
    expect_equal(off$observed_likelihood, default$observed_likelihood)
    expect_false(off$labels_inform_weights)
    expect_null(default$labels_inform_weights)
  }
  expect_error(run(labels_inform_weights = NA), "TRUE or FALSE")
  expect_error(run(labels_inform_weights = "no"), "TRUE or FALSE")
})

test_that("labels chosen by class bias the weights only when they count", {
  # Two well-separated classes. In each batch 150 unlabelled items of which
  # 10% are class 2, plus labelled items chosen by class: 120 of class 2 and
  # 15 of class 1. Counting the labels puts w2 near (120 + 15) / 285 = 0.47;
  # excluding them should recover about 0.1.
  set.seed(7)
  B <- 2
  make <- function() {
    n_u <- 150
    cl_u <- rbinom(n_u, 1, 0.1)
    cl_l <- c(rep(1, 120), rep(0, 15))
    cl <- c(cl_u, cl_l)
    list(cl = cl, fixed = c(rep(0, n_u), rep(1, length(cl_l))))
  }
  parts <- lapply(seq_len(B), function(b) make())
  cl <- unlist(lapply(parts, `[[`, "cl"))
  fixed <- unlist(lapply(parts, `[[`, "fixed"))
  batch <- rep(seq_len(B), vapply(parts, function(p) length(p$cl), 1L))
  N <- length(cl)
  X <- cbind(rnorm(N, 6 * cl), rnorm(N, -6 * cl))
  labels <- ifelse(fixed == 1, cl + 1, 1)
  for (prior in c("global", "partial_pooling", "gp")) {
    run <- function(...) {
      set.seed(13)
      fitBatchMix(X, n_chains = 1, n_iter = 1000, thin = 5, batch_vec = batch,
        type = "MVN", K_max = 2, verbose = FALSE, fixed = fixed,
        initial_labels = labels, batch_weight_prior = prior, ...)[[1]]
    }
    keep <- 101:200
    on <- run()
    off <- run(labels_inform_weights = FALSE)
    w2_on <- if (prior == "global") mean(on$weights[keep, 2]) else mean(on$w_batch[, 2, keep])
    w2_off <- if (prior == "global") mean(off$weights[keep, 2]) else mean(off$w_batch[, 2, keep])
    expect_gt(w2_on, 0.35)
    expect_lt(abs(w2_off - 0.1), 0.06)
    # The unlabelled items are allocated the same way either way: the
    # classes barely overlap.
    # samples holds 0-indexed classes.
    unl <- which(fixed == 0)
    expect_equal(colMeans(off$samples[keep, unl]) > 0.5, colMeans(on$samples[keep, unl]) > 0.5)
  }
})

test_that("a batch with no unlabelled items is handled, and the option survives continuation", {
  set.seed(8)
  N <- 90
  batch <- rep(1:3, each = 30)
  cl <- rbinom(N, 1, 0.4)
  X <- cbind(rnorm(N, 5 * cl), rnorm(N, -5 * cl))
  fixed <- as.integer(batch == 3 | runif(N) < 0.2)
  labels <- ifelse(fixed == 1, cl + 1, 1)
  for (prior in c("global", "partial_pooling", "gp")) {
    fit <- fitBatchMix(X, n_chains = 1, n_iter = 100, thin = 2, batch_vec = batch,
      type = "MVT", K_max = 2, verbose = FALSE, fixed = fixed, initial_labels = labels,
      batch_weight_prior = prior, labels_inform_weights = FALSE)[[1]]
    expect_true(all(is.finite(fit$observed_likelihood)))
    expect_true(all(is.finite(fit$weights)))
  }
  cont <- continueChain(fit, X, fixed = fixed, batch_vec = batch, n_iter = 40)
  expect_false(cont$labels_inform_weights)
})
