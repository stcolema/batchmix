# The half-normal shift-SD prior and the translation move: the prior each
# update targets, and the plumbing through fitting, continuing and
# prediction.

sp_bm_se <- function(x, n_batches = 40) {
  batches <- split(x, cut(seq_along(x), n_batches, labels = FALSE))
  stats::sd(vapply(batches, mean, numeric(1))) / sqrt(n_batches)
}

# Indicator checks at exact prior quantiles, as in test-prior-recovery.R.
sp_expect_follows <- function(x, qfun, label, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), z_max = 4.5) {
  x <- as.numeric(x)
  for (p in probs) {
    ind <- as.numeric(x <= qfun(p))
    se <- max(sp_bm_se(ind), sqrt(p * (1 - p) / length(ind)))
    expect_lt(abs(mean(ind) - p) / se, z_max, label = sprintf("%s, P(X <= q%g)", label, p))
  }
}

q_half_normal <- function(scale) function(p) scale * stats::qnorm(0.5 + p / 2)

# With the likelihood switched off the whole sweep must leave the prior
# invariant (Talts et al., 2018, on checking a sampler against its own
# prior). With the likelihood off the collapsed shift update reduces to exact
# prior draws, so these runs check its prior algebra only; the Geweke tests
# in inst/experiments/geweke check it with the likelihood on.
for (cfg in list(c(lkj = 0, hn = 0, tr = 0), c(lkj = 1, hn = 0, tr = 0), c(lkj = 0, hn = 0.5, tr = 1), c(lkj = 1, hn = 0.5, tr = 1))) {
  lkj <- cfg[["lkj"]] == 1
  test_that(sprintf("shift updates recover their prior (%s, shift-SD prior %s, translation %s)",
    if (lkj) "MVN_LKJ" else "MVN", if (cfg[["hn"]] > 0) "half-normal" else "fixed", cfg[["tr"]] == 1), {
    skip_on_cran()
    set.seed(11)
    N <- 12
    P <- 2
    K <- 3
    B <- 4
    X <- matrix(stats::rnorm(N * P), N, P)
    out <- priorOnlyShiftChain(
      X, K, B, rep_len(0:2, N), rep_len(0:3, N), 100000, 10, lkj, 0.3,
      shift_sd_prior_scale = cfg[["hn"]], translate = cfg[["tr"]] == 1
    )
    n <- dim(out$m)[3]

    z_m <- vapply(seq_len(n), function(i) {
      out$m[, , i] / sqrt(out$delta_2 * out$lambda_2[i])
    }, numeric(P * B))
    sp_expect_follows(z_m, stats::qnorm, "standardised shifts")
    if (cfg[["hn"]] > 0) {
      sp_expect_follows(sqrt(out$lambda_2), q_half_normal(cfg[["hn"]]), "shift standard deviation (half-normal)")
    }

    for (k in seq_len(K)) {
      stat <- vapply(seq_len(n), function(i) {
        d <- out$mu[, k, i] - out$xi
        # d' Sigma^-1 d = z' R^-1 z with z = d / sigma: the same number,
        # without inverting a covariance whose scales differ by e^20.
        S <- out$cov[, (k - 1) * P + seq_len(P), i]
        z <- d / sqrt(diag(S))
        out$kappa * drop(t(z) %*% solve(stats::cov2cor(S), z))
      }, numeric(1))
      sp_expect_follows(stat, function(p) stats::qchisq(p, P), sprintf("class %d mean given its prior centre", k))
    }
  })
}

# Three well-separated classes in six batches, with small batch shifts.
sp_sim <- function(seed = 1, n = 60, B = 6, P = 2, K = 3) {
  set.seed(seed)
  class_means <- matrix(stats::rnorm(P * K, 0, 4), P, K)
  batch_shift <- matrix(stats::rnorm(P * B, 0, 0.3), P, B)
  batch_vec <- rep(seq_len(B), each = n)
  labels <- sample(seq_len(K), n * B, replace = TRUE)
  data <- t(class_means[, labels] + batch_shift[, batch_vec]) + matrix(stats::rnorm(n * B * P), n * B, P)
  list(data = data, batch_vec = batch_vec, labels = labels, fixed = stats::rbinom(n * B, 1, 0.3))
}

test_that("simulatePriorPredictive() accepts the half-normal shift-SD prior", {
  sim <- sp_sim()
  out <- simulatePriorPredictive(sim$data, sim$batch_vec, K_max = 3, type = "MVN",
    shift_sd_prior_scale = 0.5, n_datasets = 2
  )
  expect_length(out, 2)
  expect_equal(dim(out[[1]]$X), dim(sim$data))
})

test_that("the half-normal shift-scale prior and the translation move run, continue and predict", {
  sim <- sp_sim(seed = 3)
  ctrl <- batchmixControl(translate_locations = TRUE)
  expect_true(ctrl$translate_locations)
  expect_error(batchmixControl(translate_locations = NA), "translate_locations")
  for (type in c("MVN", "MVN_LKJ", "MVN_MIXED")) {
    fit <- runBatchMix(sim$data, 60, 10, sim$batch_vec, type,
      initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
      shift_sd_prior_scale = 0.5, control = ctrl, verbose = FALSE
    )
    expect_equal(fit$shift_sd_prior_scale, 0.5, label = type)
    expect_true(fit$translate_locations, label = type)
    expect_true(all(is.finite(fit$lambda_2) & fit$lambda_2 > 0), label = type)
    # The shifts are drawn exactly, so their window is not adapted.
    expect_equal(fit$final_m_proposal_window, batchmixControl()$m_proposal_window, label = type)
    more <- continueChain(fit, sim$data, sim$fixed, sim$batch_vec, 20)
    expect_equal(more$shift_sd_prior_scale, 0.5, label = type)
    expect_true(more$translate_locations, label = type)
  }
  pc <- processMCMCChain(fit, 2)
  pr <- predictNewBatch(pc, sim$data, sim$batch_vec)
  expect_true(all(is.finite(pr$shift_draws)))

  expect_error(
    runBatchMix(sim$data, 20, 10, sim$batch_vec, "MVT",
      initial_labels = sim$labels, fixed = sim$fixed, K_max = 3, shift_sd_prior_scale = 0.5, verbose = FALSE
    ),
    "not available for type = 'MVT'"
  )
  expect_error(
    runBatchMix(sim$data, 20, 10, sim$batch_vec, "MVN",
      initial_labels = sim$labels, fixed = sim$fixed, K_max = 3, shift_sd_prior_scale = 0.5, m_scale = 0.1,
      verbose = FALSE
    ),
    "fixed m_scale"
  )
  expect_error(
    runBatchMix(sim$data, 20, 10, sim$batch_vec, "MVN",
      initial_labels = sim$labels, fixed = sim$fixed, K_max = 3, shift_sd_prior_scale = -1, verbose = FALSE
    ),
    "single positive number"
  )
  plain <- runBatchMix(sim$data, 20, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3, verbose = FALSE
  )
  expect_null(plain$shift_sd_prior_scale)
  # The translation move is on by default and recorded; off, nothing is added.
  expect_true(plain$translate_locations)
  off <- runBatchMix(sim$data, 20, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
    control = batchmixControl(translate_locations = FALSE), verbose = FALSE
  )
  expect_null(off$translate_locations)
})

test_that("predictNewBatch(X_new = ) finds a new batch's shift under the half-normal prior", {
  # The fit draws the shifts exactly, so it never adapts m_proposal_window.
  # Prediction used that unadapted window for the new batch and missed the
  # shift here by 3.6 units; it now draws it exactly. The new batch's labels
  # are fixed so that its shift is identified; what error remains (about 0.3)
  # is shrinkage of the artificial +1.5 offset towards the prior centre.
  sim <- sp_sim(seed = 4)
  fit <- runBatchMix(sim$data, 300, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
    shift_sd_prior_scale = 0.5, verbose = FALSE
  )
  pc <- processMCMCChain(fit, 150)
  in_b2 <- sim$batch_vec == 2
  pr <- predictNewBatch(pc, sim$data, sim$batch_vec,
    X_new = sim$data[in_b2, ] + 1.5, fixed_new = rep(1, sum(in_b2)),
    labels_new_init = sim$labels[in_b2], n_pred_iter = 8, pred_burn = 4
  )
  expect_lt(max(abs(pr$shift_est - (pc$shift_est[, 2] + 1.5))), 0.5)
})
