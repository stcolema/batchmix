# Starting values for the class means and covariances drawn around the
# labelled items' moments (batchmixControl(initialise_from_labels = TRUE),
# the default).

make_two_class <- function(seed = 1, n = 60, P = 2) {
  set.seed(seed)
  labels <- rep(c(0, 1), each = n / 2)
  X <- matrix(rnorm(n * P, sd = 0.5), n, P) + 4 * labels
  fixed <- rep(c(1, 0, 0), length.out = n)
  batch <- rep(1:2, length.out = n)
  list(X = X, labels = labels, fixed = fixed, batch = batch)
}

test_that("labelledClassMoments uses complete labelled rows and shrinks towards the pooled covariance", {
  d <- make_two_class()
  d$X[1, 1] <- NA
  P <- ncol(d$X)
  m <- batchmix:::labelledClassMoments(d$X, d$labels, d$fixed, 2)
  rows <- lapply(0:1, function(k) which(d$fixed == 1 & d$labels == k & stats::complete.cases(d$X)))
  n <- lengths(rows)
  S <- lapply(rows, function(i) stats::cov(d$X[i, ]))
  pooled <- ((n[1] - 1) * S[[1]] + (n[2] - 1) * S[[2]]) / sum(n - 1)
  for (k in 1:2) {
    expect_equal(m$means[, k], colMeans(d$X[rows[[k]], ]))
    expect_equal(m$covariance[, , k], ((n[k] - 1) * S[[k]] + (P + 1) * pooled) / (n[k] - 1 + P + 1))
  }
  expect_equal(m$n, n)
})

test_that("labelledClassMoments handles classes short of labelled rows", {
  d <- make_two_class()
  no_labels <- d$fixed * (d$labels == 0)
  m <- batchmix:::labelledClassMoments(d$X, d$labels, no_labels, 2)
  expect_null(m$means)
  expect_null(m$covariance)

  # One labelled row in class 1: its covariance is the pooled one.
  one <- d$fixed
  one[which(d$fixed == 1 & d$labels == 1)[-1]] <- 0
  m <- batchmix:::labelledClassMoments(d$X, d$labels, one, 2)
  i0 <- which(one == 1 & d$labels == 0)
  expect_equal(m$covariance[, , 2], stats::cov(d$X[i0, ]))

  # One labelled row in each class: means, but no pooled covariance, so the
  # noise on the means is scaled by the column variances.
  single <- rep(0, length(d$fixed))
  single[c(which(d$labels == 0)[1], which(d$labels == 1)[1])] <- 1
  m <- batchmix:::labelledClassMoments(d$X, d$labels, single, 2)
  expect_false(is.null(m$means))
  expect_null(m$covariance)
  expect_equal(diag(m$spread[, , 1]), apply(d$X, 2, stats::var))
})

test_that("jitterStartingValues draws around the centres, with spread shrinking as labels grow", {
  d <- make_two_class(n = 600)
  m <- batchmix:::labelledClassMoments(d$X, d$labels, d$fixed, 2)
  set.seed(1)
  draws <- replicate(2000, batchmix:::jitterStartingValues(m), simplify = FALSE)
  mu <- sapply(draws, function(x) x$means[, 1])
  cv <- sapply(draws, function(x) x$covariance[1, 1, 1])
  # 100 labels in class 1, capped at 50: SD of the noise = sqrt(spread / 50).
  expect_equal(rowMeans(mu), m$means[, 1], tolerance = 0.05)
  expect_equal(apply(mu, 1, stats::sd), sqrt(diag(m$spread[, , 1]) / 50), tolerance = 0.1)
  expect_equal(mean(cv), m$covariance[1, 1, 1], tolerance = 0.05)
  # Different draws on different calls, the same draws for the same seed.
  expect_false(identical(draws[[1]]$means, draws[[2]]$means))
  set.seed(1)
  expect_identical(batchmix:::jitterStartingValues(m), draws[[1]])
})

test_that("batchmixControl validates initialise_from_labels", {
  expect_true(batchmixControl()$initialise_from_labels)
  expect_error(batchmixControl(initialise_from_labels = NA), "initialise_from_labels")
  expect_error(batchmixControl(initialise_from_labels = "yes"), "initialise_from_labels")
})

test_that("fits record whether they started from the labelled items", {
  d <- make_two_class()
  run <- function(fixed, ...) {
    batchSemiSupervisedMixtureModel(d$X, 10, 10, d$labels, fixed, d$batch,
      type = "MVN", K_max = 2, verbose = FALSE, ...
    )
  }
  expect_equal(run(d$fixed)$initialised_from_labels, c(means = TRUE, covariance = TRUE))
  # Absent when nothing was set, so fits match earlier versions field for field.
  expect_null(run(d$fixed, control = batchmixControl(initialise_from_labels = FALSE))$initialised_from_labels)
  expect_null(run(rep(0, nrow(d$X)))$initialised_from_labels)
  # Starting values passed by the user take precedence.
  own <- run(d$fixed, initial_class_means = matrix(c(0, 0, 4, 4), 2, 2))
  expect_equal(own$initialised_from_labels, c(means = FALSE, covariance = TRUE))
  # Chains start apart: two fits from the same seed state differ.
  set.seed(5)
  a <- run(d$fixed)
  b <- run(d$fixed)
  expect_false(identical(a$means, b$means))
})

test_that("one sweep from the labelled moments allocates well-separated items correctly", {
  d <- make_two_class(seed = 2, n = 90)
  unl <- which(d$fixed == 0)
  for (type in c("MVN", "MVT", "MVN_LKJ")) {
    set.seed(3)
    fit <- batchSemiSupervisedMixtureModel(d$X, 1, 1, d$labels, d$fixed, d$batch,
      type = type, K_max = 2, verbose = FALSE
    )
    expect_true(all(fit$initialised_from_labels), label = type)
    # The classes are 8 SDs apart, so the first sweep from starting values
    # at the labelled moments allocates almost every unlabelled item to its
    # own class (over seeds 1-20: at least 98%; with prior-drawn starting
    # values, a median of 50%).
    expect_gte(mean(fit$samples[1, unl] == d$labels[unl]), 0.95, label = type)
  }
})

test_that("starting values from the labels work with one feature", {
  d <- make_two_class(P = 1)
  m <- batchmix:::jitterStartingValues(batchmix:::labelledClassMoments(d$X, d$labels, d$fixed, 2))
  expect_equal(dim(m$means), c(1, 2))
  expect_equal(dim(m$covariance), c(1, 1, 2))
  fit <- batchSemiSupervisedMixtureModel(d$X, 10, 10, d$labels, d$fixed, d$batch,
    type = "MVN", K_max = 2, verbose = FALSE
  )
  expect_true(all(fit$initialised_from_labels))
})
