# Batch-level covariates (`batch_info`), the half-normal shift-SD prior and
# the translation move: coding of the inputs, the prior each update targets,
# and the plumbing through fitting, continuing and prediction.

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

sp_batch_info <- data.frame(
  operator = c("a", "a", "b", "b", "c", "c"),
  machine = c("m1", "m2", "m1", "m2", "m1", "m2"),
  buffer_age = c(1, 3, 2, 8, 5, 6)
)

test_that("batch_info is aligned to batches and coded as centred columns", {
  prep <- .prepareBatchInfo(sp_batch_info, rep(1:6, each = 2), 6)
  expect_equal(prep$covariates, c("operator", "machine", "buffer_age"))
  expect_equal(prep$group, c(1, 1, 1, 2, 2, 3))
  expect_equal(unname(colSums(prep$Z)), rep(0, 6))
  expect_equal(stats::sd(prep$Z[, "buffer_age"]), 1)

  # A `batch` column puts the rows in batch order.
  shuffled <- sp_batch_info[c(3, 1, 2, 6, 5, 4), ]
  shuffled$batch <- c(3, 1, 2, 6, 5, 4)
  expect_equal(.prepareBatchInfo(shuffled, rep(1:6, each = 2), 6)$Z, prep$Z)
  # Row names left by subsetting are not keys: rows 2 to 7 of a larger table,
  # in batch order, have names "2" to "7", which overlap the labels 1 to 6.
  bigger <- rbind(sp_batch_info[1, ], sp_batch_info)
  sub <- bigger[2:7, ]
  expect_equal(rownames(sub), as.character(2:7))
  expect_equal(unname(.prepareBatchInfo(sub, rep(1:6, each = 2), 6)$Z), unname(prep$Z))
  # Row names that name the batches in another order are ambiguous.
  reordered <- sp_batch_info[c(2, 1, 3:6), ]
  expect_error(.prepareBatchInfo(reordered, rep(1:6, each = 2), 6), "ambiguous")
  # Names agreeing with the positional order are fine.
  in_order <- sp_batch_info
  rownames(in_order) <- paste0("B", 1:6)
  expect_equal(unname(.prepareBatchInfo(in_order, rep(paste0("B", 1:6), each = 2), 6)$Z), unname(prep$Z))

  constant <- cbind(sp_batch_info, site = "x")
  expect_warning(.prepareBatchInfo(constant, 1:6, 6), "one level")
  missing <- sp_batch_info
  missing$buffer_age[2] <- NA
  expect_error(.prepareBatchInfo(missing, 1:6, 6), "missing values")
  expect_error(.prepareBatchInfo(sp_batch_info[1:5, ], 1:6, 6), "one row per batch")
})

# With the likelihood switched off the whole sweep, new updates included,
# must leave the prior invariant (Talts et al., 2018, on checking a sampler
# against its own prior). Each new parameter is standardised by its prior
# given its parents, so a wrong conditional, Jacobian or kernel centre shows
# as a departure from a standard distribution.
# The second pair adds the half-normal shift-SD prior and the translation
# move, which must also leave the prior invariant. With the likelihood off
# the collapsed shift update reduces to exact prior draws, so these runs
# check its prior algebra only; the Geweke test in inst/experiments/geweke
# checks it with the likelihood on.
for (cfg in list(c(lkj = 0, hn = 0, tr = 0), c(lkj = 1, hn = 0, tr = 0), c(lkj = 0, hn = 0.5, tr = 1), c(lkj = 1, hn = 0.5, tr = 1))) {
  lkj <- cfg[["lkj"]] == 1
  test_that(sprintf("structured priors recover their prior (%s, shift-SD prior %s, translation %s)",
    if (lkj) "MVN_LKJ" else "MVN", if (cfg[["hn"]] > 0) "half-normal" else "inverse gamma", cfg[["tr"]] == 1), {
    skip_on_cran()
    set.seed(11)
    N <- 12
    P <- 2
    K <- 3
    B <- 4
    X <- matrix(stats::rnorm(N * P), N, P)
    bi <- data.frame(op = c("a", "a", "b", "b"), age = c(1, 2, 4, 7))
    prep <- .prepareBatchInfo(bi, 1:4, 4)
    out <- priorOnlyStructuredChain(
      X, K, B, rep_len(0:2, N), rep_len(0:3, N), 100000, 10, lkj,
      unname(prep$Z), as.integer(prep$group - 1), 0.5, 0.3,
      shift_sd_prior_scale = cfg[["hn"]], translate = cfg[["tr"]] == 1
    )
    n <- dim(out$m)[3]
    g <- prep$group

    sp_expect_follows(out$tau[1, ], q_half_normal(0.5), "covariate scale (factor)")
    sp_expect_follows(out$tau[2, ], q_half_normal(0.5), "covariate scale (numeric)")
    z_alpha <- vapply(seq_len(n), function(i) {
      out$coef[, , i] / (sqrt(out$delta_2) * matrix(out$tau[g, i], P, length(g), byrow = TRUE))
    }, numeric(P * length(g)))
    sp_expect_follows(z_alpha, stats::qnorm, "standardised covariate effects")
    z_m <- vapply(seq_len(n), function(i) {
      (out$m[, , i] - out$coef[, , i] %*% t(prep$Z)) / sqrt(out$delta_2 * out$lambda_2[i])
    }, numeric(P * B))
    sp_expect_follows(z_m, stats::qnorm, "shift residual given covariate effects")
    if (cfg[["hn"]] > 0) {
      sp_expect_follows(sqrt(out$lambda_2), q_half_normal(cfg[["hn"]]), "shift standard deviation (half-normal)")
    }

    for (k in seq_len(K)) {
      stat <- vapply(seq_len(n), function(i) {
        d <- out$mu[, k, i] - out$xi
        kap <- out$kappa
        # d' Sigma^-1 d = z' R^-1 z with z = d / sigma: the same number,
        # without inverting a covariance whose scales differ by e^20.
        S <- out$cov[, (k - 1) * P + seq_len(P), i]
        z <- d / sqrt(diag(S))
        kap * drop(t(z) %*% solve(stats::cov2cor(S), z))
      }, numeric(1))
      sp_expect_follows(stat, function(p) stats::qchisq(p, P), sprintf("class %d mean given its prior centre", k))
    }
  })
}

sp_sim <- function(seed = 1, n = 60) {
  set.seed(seed)
  generateStructuredBatchData(
    n_per_batch = n, P = 2, batch_info = sp_batch_info,
    batch_info_effect_sd = c(operator = 1.5, machine = 0.2, buffer_age = 0.5),
    batch_shift_sd = 0.2, K = 3, class_mean_sd = 4, frac_known = 0.3
  )
}

test_that("the simulator returns the documented structure", {
  sim <- sp_sim()
  expect_equal(dim(sim$data), c(360, 2))
  expect_equal(dim(sim$batch_shift), c(2, 6))
  expect_equal(colnames(sim$batch_info_coef), colnames(sim$batch_info_design))
  expect_equal(sim$shift_centre, sim$batch_info_coef %*% t(sim$batch_info_design))
  expect_equal(unname(rowSums(sim$shift_centre)), c(0, 0))
  expect_true(all(sim$labels %in% 1:3))
})

test_that("fits with batch_info run for every type, then continue and predict", {
  sim <- sp_sim()
  for (type in c("MVN", "MVT", "MVN_LKJ", "MVN_MIXED")) {
    fit <- runBatchMix(sim$data, 60, 10, sim$batch_vec, type,
      initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
      batch_info = sp_batch_info, verbose = FALSE
    )
    expect_equal(dim(fit$batch_info_coef), c(2, 6, 6), label = type)
    expect_equal(rownames(fit$batch_info_scale), c("operator", "machine", "buffer_age"))

    cont <- continueChain(fit, sim$data, sim$fixed, sim$batch_vec, 30)
    expect_equal(dim(cont$batch_info_coef)[3], 9)

    pc <- processMCMCChain(fit, 20)
    expect_equal(dim(pc$batch_info_coef)[3], 4)
  }
})

test_that("fixed hyperparameters stay fixed and nothing is added when the options are off", {
  sim <- sp_sim()
  fit <- runBatchMix(sim$data, 40, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
    batch_info = sp_batch_info, batch_info_scale = 0.7, sample_batch_info_scale = FALSE,
    verbose = FALSE
  )
  expect_true(all(fit$batch_info_scale == 0.7))

  plain <- runBatchMix(sim$data, 40, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3, verbose = FALSE
  )
  expect_false(any(grepl("batch_info", names(plain))))
})

test_that("predictNewBatch() centres a new batch's shift on its covariates", {
  sim <- sp_sim(seed = 2)
  fit <- runBatchMix(sim$data, 400, 10, sim$batch_vec, "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 3,
    batch_info = sp_batch_info, verbose = FALSE
  )
  pc <- processMCMCChain(fit, 200)
  expect_error(predictNewBatch(pc, sim$data, sim$batch_vec), "new_batch_info")

  new_seen <- data.frame(operator = "b", machine = "m1", buffer_age = 4)
  pr <- predictNewBatch(pc, sim$data, sim$batch_vec, new_batch_info = new_seen)
  centre <- vapply(seq_len(dim(pc$batch_info_coef)[3]), function(i) {
    z <- .batchInfoDesign(new_seen, pc$batch_info_spec)
    as.numeric(matrix(pc$batch_info_coef[, , i], 2) %*% as.numeric(z))
  }, numeric(2))
  expect_equal(dim(pr$shift_draws), dim(centre))
  # The draws scatter around the per-draw regression centre with the
  # residual spread, so their mean is close to the centre's mean.
  resid_sd <- sqrt(.batchShiftDelta2(sim$data) * mean(pc$lambda_2))
  expect_lt(max(abs(rowMeans(pr$shift_draws) - rowMeans(centre))), 4 * resid_sd / sqrt(ncol(centre)))

  # An unseen operator adds that level's own prior draw.
  expect_message(
    pr_new <- predictNewBatch(pc, sim$data, sim$batch_vec,
      new_batch_info = data.frame(operator = "z", machine = "m1", buffer_age = 4)
    ),
    "unseen level"
  )
  expect_equal(dim(pr_new$shift_draws), dim(pr$shift_draws))

  # With the new batch's data: the shift is inferred around the same centre.
  X_new <- sim$data[sim$batch_vec == 3, ]
  pr_data <- predictNewBatch(pc, sim$data, sim$batch_vec,
    new_batch_info = sp_batch_info[3, ], X_new = X_new, n_draws = 10, n_pred_iter = 300
  )
  # Shifts are identified relative to the class means, so compare with the
  # fitted shift of the same batch rather than the simulated one.
  expect_lt(max(abs(pr_data$shift_est - pc$shift_est[, 3])), 0.3)
})

test_that("simulatePriorPredictive() accepts the new priors", {
  sim <- sp_sim()
  out <- simulatePriorPredictive(sim$data, sim$batch_vec, K_max = 3, type = "MVN_LKJ",
    batch_info = sp_batch_info, n_datasets = 2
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
      batch_info = sp_batch_info, shift_sd_prior_scale = 0.5, control = ctrl, verbose = FALSE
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
  pr <- predictNewBatch(pc, sim$data, sim$batch_vec, new_batch_info = sp_batch_info[2, ])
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
  # shift by several units; it now draws it exactly. The new batch's labels
  # are fixed so that its shift is identified; what error remains is
  # shrinkage of the artificial +1.5 offset towards the prior centre.
  set.seed(4)
  sim <- generateStructuredBatchData(
    n_per_batch = 60, P = 2, batch_info = sp_batch_info,
    batch_info_effect_sd = c(operator = 1.5, machine = 0.2, buffer_age = 0.5),
    batch_shift_sd = 0.2, K = 3, class_mean_sd = 4, frac_known = 0.3
  )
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
