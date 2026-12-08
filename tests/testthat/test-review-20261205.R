# Regression tests for the defects recorded in
# inst/experiments/adversarial_review_20261205_1540.md.

make_two_class_batches <- function(seed, B = 3, P = 2, n_per_batch = 40,
                                   mu_true = rbind(c(0, 0), c(6, 6)), sd = 0.8) {
  set.seed(seed)
  N <- B * n_per_batch
  labels <- sample(0:1, N, replace = TRUE)
  batch_vec <- rep(seq_len(B) - 1L, each = n_per_batch)
  X <- mu_true[labels + 1, , drop = FALSE] + matrix(rnorm(N * P, sd = sd), N, P)
  init_means <- t(mu_true)
  list(X = X, labels = labels, batch_vec = batch_vec, fixed = rep(0L, N),
       mu_true = mu_true, init_means = init_means, P = P, B = B, N = N)
}

# ---- M1: predictNewBatch() passes the scale window on the C++ scale --------

test_that("predictNewBatch() passes the tuned batch-scale window to C++ unchanged (M1)", {
  d <- make_two_class_batches(7101)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 200, thin = 5, d$labels, d$fixed,
    d$batch_vec, "MVN", initial_class_means = d$init_means, verbose = FALSE
  )
  proc <- processMCMCChain(fit, burn = 100)
  X_new <- d$X[1:10, ]

  captured <- NULL
  local_mocked_bindings(predictNewBatchMVN = function(...) {
    captured <<- list(...)
    stop("captured")
  }, .package = "batchmix")

  expect_error(predictNewBatch(proc, d$X, batch_vec = d$batch_vec, X_new = X_new, n_draws = 2), "captured")
  # final_S_proposal_window is reported on the C++ (internal) scale.
  expect_equal(captured$inputs$S_proposal_window, proc$final_S_proposal_window)

  # Without a tuned value, the user-facing window is inverted, as the fitting
  # function does before calling C++.
  proc$final_S_proposal_window <- NULL
  proc$S_proposal_window <- 0.02
  expect_error(predictNewBatch(proc, d$X, batch_vec = d$batch_vec, X_new = X_new, n_draws = 2), "captured")
  expect_equal(captured$inputs$S_proposal_window, 1 / 0.02)
})

test_that("the new batch's scale mixes within each composition draw (M1)", {
  skip_on_cran()
  # Large batches make the tuned (internal) window large; passing its
  # reciprocal froze the new batch's scale in many composition draws.
  d <- make_two_class_batches(7102, n_per_batch = 300)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 1000, thin = 10, d$labels, d$fixed,
    d$batch_vec, "MVN", initial_class_means = d$init_means, verbose = FALSE
  )
  proc <- processMCMCChain(fit, burn = 500)
  set.seed(7103)
  lab_new <- sample(0:1, 300, replace = TRUE)
  X_new <- d$mu_true[lab_new + 1, ] + 1 + matrix(rnorm(600, sd = 1.6), 300, 2)

  n_draws <- 10
  n_saved <- 10
  pred <- predictNewBatch(proc, d$X, batch_vec = d$batch_vec, X_new = X_new,
    n_draws = n_draws, n_pred_iter = 200, pred_burn = 100, pred_thin = 10
  )
  distinct <- vapply(seq_len(n_draws) - 1, function(t) {
    length(unique(pred$scale_new_draws[1, t * n_saved + seq_len(n_saved)]))
  }, numeric(1))
  # Before the fix 8 of 20 draws had a single distinct value.
  expect_true(all(distinct >= 3), info = paste(distinct, collapse = " "))
})

# ---- M2: MVN_MIXED binary columns keep S = 1 in a new batch ------------------

test_that("predictNewBatch() keeps the new batch's scale at 1 on binary columns (M2)", {
  skip_on_cran()
  d <- make_two_class_batches(7201, P = 3, mu_true = rbind(c(0, 0, 0), c(6, 6, 0)))
  # Third column: a binary indicator that depends on the class.
  d$X[, 3] <- as.numeric(runif(d$N) < ifelse(d$labels == 1, 0.85, 0.15))
  column_type <- c(0L, 0L, 1L)
  censor_code <- matrix(0L, d$N, 3)

  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 400, thin = 5, d$labels, d$fixed,
    d$batch_vec, "MVN_MIXED", column_type = column_type, censor_code = censor_code,
    verbose = FALSE
  )
  expect_identical(fit$column_type, column_type)
  expect_identical(fit$censor_code, censor_code)
  proc <- processMCMCChain(fit, burn = 200)
  expect_true(all(proc$batch_scale[3, , ] == 1))

  # No-data case: column_type comes from the fit.
  pred0 <- predictNewBatch(proc, d$X)
  expect_true(all(pred0$scale_draws[3, ] == 1))
  expect_true(all(pred0$scale_draws[1:2, ] > 1))

  # Data case, again without passing column_type/censor_code.
  set.seed(7202)
  lab_new <- sample(0:1, 30, replace = TRUE)
  X_new <- cbind(
    d$mu_true[lab_new + 1, 1:2] + matrix(rnorm(60, sd = 0.8), 30, 2),
    as.numeric(runif(30) < ifelse(lab_new == 1, 0.85, 0.15))
  )
  pred <- predictNewBatch(proc, d$X, batch_vec = d$batch_vec, X_new = X_new,
    n_draws = 5, n_pred_iter = 60, pred_thin = 2
  )
  expect_true(all(pred$scale_new_draws[3, ] == 1))
  expect_equal(unname(pred$scale_est[3]), 1)
})

# ---- Continuation: H1-H3, M4, M5 and the lambda_2 flag ----------------------

test_that("continueChain() keeps the MVN_LKJ covariance moving (H1)", {
  skip_on_cran()
  d <- make_two_class_batches(7301, n_per_batch = 50)
  d$X <- d$X * 10
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 1000, thin = 10, d$labels,
    rep(1L, d$N), d$batch_vec, "MVN_LKJ", initial_class_means = d$init_means * 10,
    eta = 2, verbose = FALSE
  )
  cont <- continueChain(fit, d$X, rep(1L, d$N), d$batch_vec, n_iter = 1000, keep_old_samples = FALSE)
  # Before the fix the warm-started covariance never moved (r and sigma
  # acceptance 0) because R and sigma kept their prior draws.
  expect_gt(length(unique(cont$covariance[1, 1, ])), 20)
  expect_true(all(cont$r_acceptance_rate > 0.05))
  expect_true(all(cont$sigma_acceptance_rate > 0.05))
  expect_equal(cont$eta, 2)
})

test_that("continueChain() continues the same MVN_MIXED model (H2)", {
  skip_on_cran()
  d <- make_two_class_batches(7401, P = 3, mu_true = rbind(c(0, 0, 0), c(6, 6, 0)))
  d$X[, 3] <- as.numeric(runif(d$N) < ifelse(d$labels == 1, 0.85, 0.15))
  column_type <- c(0L, 0L, 1L)
  censor_code <- matrix(0L, d$N, 3)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 300, thin = 5, d$labels, d$fixed,
    d$batch_vec, "MVN_MIXED", column_type = column_type, censor_code = censor_code,
    eta = 3, verbose = FALSE
  )
  cont <- continueChain(fit, d$X, d$fixed, d$batch_vec, n_iter = 300)

  expect_equal(cont$eta, 3)
  expect_identical(cont$column_type, column_type)
  n_saved <- dim(cont$latent_data)[3]
  expect_equal(n_saved, 120)
  # Binary column: probit latent values (not the 0/1 data), scale pinned at 1,
  # in the continued segment as in the original one.
  latent_new <- cont$latent_data[, 3, 61:120]
  expect_false(all(latent_new %in% c(0, 1)))
  expect_true(all(cont$batch_scale[3, , ] == 1))
})

test_that("continueChain() keeps labels and parameters matched when components are empty (H3)", {
  d <- make_two_class_batches(7501)
  # Most labels fixed, so that two components stay occupied.
  fixed <- as.integer(seq_len(d$N) %% 10 != 0)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 200, thin = 10, d$labels, fixed,
    d$batch_vec, "MVN", K_max = 4, initial_class_means = cbind(d$init_means, c(-20, -20), c(20, -20)),
    batch_weight_prior = "global", alpha = 0.1, verbose = FALSE
  )
  last <- nrow(fit$samples)
  empty <- setdiff(0:3, fit$samples[last, ])
  skip_if(length(empty) == 0, "no empty component to move")

  # Move an empty component into slot 0, so no item has label 0: before the
  # fix the labels were then renumbered while the parameters stayed in their
  # slots.
  perm <- c(empty[1], setdiff(0:3, empty[1]))
  new_slot <- match(0:3, perm) - 1L
  fit$samples[last, ] <- new_slot[fit$samples[last, ] + 1]
  fit$means[, , last] <- fit$means[, perm + 1, last]
  cov_last <- fit$covariance[, , last]
  fit$covariance[, , last] <- cov_last[, as.vector(sapply(perm, function(k) k * 2 + 1:2))]
  expect_false(any(fit$samples[last, ] == 0))

  cont <- continueChain(fit, d$X, fixed, d$batch_vec, n_iter = 20, keep_old_samples = FALSE)
  first_new <- cont$samples[1, ]
  expect_gt(mean(first_new == fit$samples[last, ]), 0.95)
})

test_that("continueChain() keeps the batch-scale prior mean and keeps sampling lambda_2 (M4)", {
  d <- make_two_class_batches(7601)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 300, thin = 5, d$labels, d$fixed,
    d$batch_vec, "MVN", initial_class_means = d$init_means, verbose = FALSE
  )
  expect_true(fit$sample_m_scale)
  expect_true(fit$sample_s_scale)
  cont <- continueChain(fit, d$X, d$fixed, d$batch_vec, n_iter = 300, keep_old_samples = FALSE)
  expect_equal(cont$s_scale_prior_mean, fit$s_scale_prior_mean)
  expect_equal(cont$theta, fit$theta)
  expect_true(cont$sample_m_scale)
  expect_gt(length(unique(as.numeric(cont$lambda_2))), 1)
})

test_that("continueChain() works with K_max = 1 and P = 1, and joins every trace (M5)", {
  set.seed(7701)
  X <- matrix(rnorm(60), ncol = 1)
  batch_vec <- rep(0:1, each = 30)
  fit <- batchSemiSupervisedMixtureModel(X, n_iter = 100, thin = 5, rep(0L, 60), rep(0L, 60),
    batch_vec, "MVN", K_max = 1, verbose = FALSE
  )
  cont <- continueChain(fit, X, rep(0L, 60), batch_vec, n_iter = 100)
  n_saved <- 40
  expect_equal(nrow(cont$samples), n_saved)
  expect_equal(dim(cont$means)[3], n_saved)
  expect_equal(dim(cont$eta_logit)[3], n_saved)
  expect_equal(ncol(cont$pp_mu), n_saved)
  expect_equal(length(cont$lambda_2), n_saved)
  expect_equal(cont$n_iter, 200)
})

test_that("continueChain() resumes the tuned covariance window and the weight-prior state (M5)", {
  d <- make_two_class_batches(7801)
  fit <- batchSemiSupervisedMixtureModel(d$X, n_iter = 300, thin = 5, d$labels, d$fixed,
    d$batch_vec, "MVN", initial_class_means = d$init_means, verbose = FALSE
  )
  captured <- NULL
  local_mocked_bindings(sampleSemisupervisedMVN = function(...) {
    captured <<- list(...)
    stop("captured")
  }, .package = "batchmix")
  expect_error(continueChain(fit, d$X, d$fixed, d$batch_vec, n_iter = 10), "captured")
  # Positional argument 8 is the cov window on the C++ scale.
  expect_equal(captured[[8]], fit$final_cov_proposal_window)
  expect_equal(captured$settings$warm_start$eta_logit, fit$eta_logit[, , 60])
  expect_equal(captured$settings$warm_start$pp_mu, fit$pp_mu[, 60])
  expect_false(captured$settings$auto_tune)
})

test_that("plotPredictiveCheck() censors the replicates as the data were censored (M6)", {
  # Data from the replicating model itself, left-censored at -0.5. Dropping
  # the censored cells from the data alone compares a truncated sample with
  # untruncated replicates, and the mean check then fails every time.
  set.seed(3)
  N <- 500
  x <- rnorm(N)
  censor_code <- matrix(as.integer(x < -0.5), N, 1)
  X <- matrix(pmax(x, -0.5), N, 1)
  replicates <- lapply(1:200, function(i) list(X = matrix(rnorm(N), N, 1)))

  vals <- batchmix:::.predictiveCheckValues(X, replicates, 1, censor_code)
  expect_equal(vals$limits, c(-0.5, Inf))
  expect_true(all(vals$replicates[[1]] >= -0.5))
  obs_stat <- mean(vals$observed)
  rep_stats <- vapply(vals$replicates, mean, numeric(1))
  p_value <- mean(rep_stats >= obs_stat)
  expect_gt(p_value, 0.025)
  expect_lt(p_value, 0.975)
  # The old comparison.
  expect_equal(mean(rep_stats >= mean(x[x >= -0.5])), 0)

  p <- plotPredictiveCheck(X, replicates, style = "statistic", column = 1, censor_code = censor_code)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, paste0("= ", signif(p_value, 3), "$"))

  # Bounds that vary within the column: both sides are censored at the
  # largest left bound, which is exact for every censored cell.
  X2 <- X
  X2[censor_code[, 1] == 1, 1] <- -0.5 - c(0, runif(sum(censor_code) - 1))
  vals2 <- batchmix:::.predictiveCheckValues(X2, replicates, 1, censor_code)
  expect_equal(vals2$observed, vals$observed)

  # Missing cells are dropped from both sides.
  X3 <- X
  X3[1:10, 1] <- NA
  vals3 <- batchmix:::.predictiveCheckValues(X3, replicates, 1, censor_code)
  expect_length(vals3$observed, N - 10)
  expect_length(vals3$replicates[[1]], N - 10)
})

test_that("relabelChain() never moves a component that holds a labelled item (M7)", {
  # Item 1 is labelled in component 0. In the first draw the unlabelled
  # items 2-6 sit in component 1 and 7-10 in component 0, the reverse of the
  # reference (last draw), so the overlap favours swapping the components.
  ref <- c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1)
  draw <- c(0, 1, 1, 1, 1, 1, 0, 0, 0, 0)
  chain <- list(samples = rbind(draw, ref), K_max = 2, fixed = c(1, rep(0, 9)))

  out <- relabelChain(chain)
  expect_true(all(out$samples[, 1] == 0))
  expect_equal(out$samples[1, ], draw, ignore_attr = TRUE)
  # Without the anchor the assignment swaps the labelled class.
  expect_equal(unname(relabelChain(chain, fixed = NULL)$samples[1, 1]), 1)

  # Unanchored components are still relabelled.
  ref3 <- c(0, 1, 1, 1, 2, 2, 2)
  draw3 <- c(0, 2, 2, 2, 1, 1, 1)
  out3 <- relabelChain(list(samples = rbind(draw3, ref3), K_max = 3, fixed = c(1, rep(0, 6))))
  expect_equal(out3$samples[1, ], ref3, ignore_attr = TRUE)

  # Fits record which labels were known.
  set.seed(4)
  X <- matrix(rnorm(40), 20, 2)
  fit <- batchSemiSupervisedMixtureModel(
    X, n_iter = 10, thin = 5, initial_labels = rep(0:1, 10), fixed = rep(c(1, 0), 10),
    batch_vec = rep(1:2, each = 10), type = "MVN", K_max = 2, verbose = FALSE
  )
  expect_equal(fit$fixed, rep(c(1L, 0L), 10))
})

test_that("runBatchMix() and simulatePriorPredictive() default to a Dirichlet(1 / K_max) prior", {
  expect_null(formals(runBatchMix)$alpha)
  expect_null(formals(fitBatchMix)$alpha)
  expect_null(formals(simulatePriorPredictive)$alpha)
  set.seed(5)
  X <- matrix(rnorm(60), 30, 2)
  fit <- runBatchMix(X, n_iter = 10, thin = 5, batch_vec = rep(1, 30), type = "MVN",
    K_max = 5, verbose = FALSE)
  expect_equal(fit$alpha, 1 / 5)
})

test_that("the burn-in covers the adaptation period and drops floor(burn / thin) draws (L1, L2)", {
  ll <- c(-50, -40, -30, -20, -10, -35, -45, -25, -60, -55)
  chain <- list(
    n_iter = 100, thin = 10, N = 50, observed_likelihood = ll, BIC = ll,
    complete_likelihood = ll, auto_tune = TRUE, n_burn = 80
  )
  # The adaptation period (80) is longer than half the chain (50).
  expect_equal(batchmix:::.defaultBurn(chain), 80)
  expect_equal(calcBICM(chain), calcBICM(chain, burn = 80))
  expect_equal(batchmix:::.defaultBurn(modifyList(chain, list(auto_tune = FALSE))), 50)
  # An adaptation period as long as the chain is ignored.
  expect_equal(batchmix:::.defaultBurn(modifyList(chain, list(n_burn = 100))), 50)

  # Draw j is saved at iteration j * thin, so a burn-in of 55 iterations
  # drops draws 1-5 (iterations 10-50), the same as processMCMCChain().
  expect_identical(batchmix:::.firstRetainedDraw(55, 10), 6L)
  expect_identical(batchmix:::.firstRetainedDraw(50, 10), 6L)
  expect_identical(batchmix:::.firstRetainedDraw(0, 10), 1L)
  expect_equal(calcBICM(chain, burn = 55), calcBICM(chain, burn = 50))

  # assessConvergence() uses the same default: 200 iterations adapted for
  # 160 keep the last 4 of 20 draws.
  ll20 <- c(ll, ll + 1)
  long <- modifyList(chain, list(
    n_iter = 200, n_burn = 160, observed_likelihood = ll20, BIC = ll20, complete_likelihood = ll20
  ))
  chains <- list(long, modifyList(long, list(BIC = ll20 - 5)))
  conv <- suppressWarnings(assessConvergence(chains, statistic = "BIC"))
  expect_equal(conv$chain_bic, c(mean(ll20[17:20]), mean(ll20[17:20] - 5)))

  set.seed(8)
  d <- make_two_class_batches(8, B = 2, P = 2, n_per_batch = 20)
  fit <- batchSemiSupervisedMixtureModel(
    d$X, n_iter = 55, thin = 10, initial_labels = d$labels, fixed = d$fixed,
    batch_vec = d$batch_vec, type = "MVN", K_max = 2, verbose = FALSE
  )
  processed <- processMCMCChain(fit, burn = 25)
  expect_equal(nrow(processed$samples), nrow(fit$samples) - 2)
  expect_equal(batchmix:::.batchmixRetainedDraws(fit, burn = 25), 3:5)
})

test_that("simulatePosteriorPredictive() stops cleanly when the burn-in leaves nothing (L3)", {
  set.seed(9)
  d <- make_two_class_batches(9, B = 2, P = 2, n_per_batch = 20)
  fit <- batchSemiSupervisedMixtureModel(
    d$X, n_iter = 50, thin = 10, initial_labels = d$labels, fixed = d$fixed,
    batch_vec = d$batch_vec, type = "MVN", K_max = 2, verbose = FALSE
  )
  expect_error(
    simulatePosteriorPredictive(fit, d$batch_vec, n_draws = 2, burn = 60),
    "No retained iterations"
  )
  # With one retained draw that draw (the fifth) is used, not one of 1-5.
  expect_length(simulatePosteriorPredictive(fit, d$batch_vec, n_draws = 3, burn = 40), 1)
})

test_that("predictFromMultipleChains() aligns the chains' labels before pooling (L5)", {
  ref <- c(0, 0, 0, 1, 1, 1, 2, 2)
  swapped <- c(0, 0, 0, 2, 2, 2, 1, 1)
  alloc_ref <- diag(3)[ref + 1, ]
  make_chain <- function(z, alloc, w) {
    list(
      samples = rbind(z, z), allocation_probability = alloc, weights = rbind(w, w),
      N = 8, K_max = 3, n_iter = 20, thin = 10, Semisupervised = TRUE, fixed = c(1, rep(0, 7))
    )
  }
  chains <- list(
    make_chain(ref, alloc_ref, c(0.4, 0.35, 0.25)),
    make_chain(swapped, diag(3)[swapped + 1, ], c(0.4, 0.25, 0.35))
  )
  out <- predictFromMultipleChains(chains, burn = 0, chains_already_processed = TRUE)
  expect_equal(out$allocation_probability, alloc_ref)
  expect_equal(out$pred, ref + 1)
  expect_true(all(out$samples[3:4, ] == rbind(ref, ref)))
  expect_equal(out$weights[3, ], out$weights[1, ])

  unsupervised <- lapply(chains, function(ch) modifyList(ch, list(Semisupervised = FALSE, fixed = rep(0, 8))))
  out_u <- predictFromMultipleChains(unsupervised, burn = 0, chains_already_processed = TRUE)
  expect_null(out_u$allocation_probability)
})

test_that("processMCMCChain() trims latent_data and relabels the weight-prior traces (L6)", {
  set.seed(10)
  d <- make_two_class_batches(10, B = 3, P = 2, n_per_batch = 20)
  # latent_data is only stored when some entry is imputed every sweep.
  d$X[2, 1] <- NA
  fit <- batchSemiSupervisedMixtureModel(
    d$X, n_iter = 40, thin = 10, initial_labels = d$labels, fixed = d$fixed,
    batch_vec = d$batch_vec, type = "MVN", K_max = 3, verbose = FALSE
  )
  processed <- processMCMCChain(fit, burn = 20)
  expect_equal(dim(processed$latent_data)[3], 2)

  # Swap components 2 and 3 in the first of two draws: relabelChain() must
  # move pp_mu, pp_tau2, gp_beta and eta_logit with the labels.
  ch <- list(
    samples = rbind(c(0, 2, 2, 1), c(0, 1, 1, 2)), K_max = 3, B = 2, P = 1,
    weight_prior_type = 1, fixed = c(1, 0, 0, 0),
    pp_mu = cbind(c(1, 3, 2), c(1, 2, 3)), pp_tau2 = cbind(c(1, 3, 2), c(1, 2, 3)),
    gp_beta = cbind(c(1, 3, 2), c(1, 2, 3)),
    eta_logit = array(rep(c(1, 1, 3, 3, 2, 2, 1, 1, 2, 2, 3, 3), 1), c(2, 3, 2))
  )
  out <- relabelChain(ch)
  expect_equal(out$pp_mu[, 1], c(1, 2, 3))
  expect_equal(out$pp_tau2[, 1], c(1, 2, 3))
  expect_equal(out$gp_beta[, 1], c(1, 2, 3))
  expect_equal(out$eta_logit[, , 1], matrix(rep(1:3, each = 2), 2))
})

test_that("an explicit gp_length_scale = 1 is kept (L7)", {
  set.seed(11)
  d <- make_two_class_batches(11, B = 4, P = 2, n_per_batch = 10)
  fit_gp <- function(...) {
    batchSemiSupervisedMixtureModel(
      d$X, n_iter = 10, thin = 5, initial_labels = d$labels, fixed = d$fixed,
      batch_vec = d$batch_vec, type = "MVN", K_max = 2, verbose = FALSE,
      batch_weight_prior = "gp", gp_kernel = "matern32", batch_coordinates = c(0, 1, 2, 10), ...
    )
  }
  expect_equal(unique(as.numeric(fit_gp(gp_length_scale = 1)$gp_length_scale)), 1)
  expect_false(isTRUE(all.equal(unique(as.numeric(fit_gp()$gp_length_scale)), 1)))
  expect_error(fit_gp(gp_length_scale = 0), "positive")
})

test_that("bad starting values and windows are rejected with clear messages (L8, L9, L10)", {
  set.seed(12)
  d <- make_two_class_batches(12, B = 2, P = 2, n_per_batch = 10)
  run <- function(...) {
    batchSemiSupervisedMixtureModel(
      d$X, n_iter = 10, thin = 5, batch_vec = d$batch_vec, type = "MVN", verbose = FALSE, ...
    )
  }
  expect_error(
    run(initial_labels = d$labels, fixed = d$fixed, K_max = 2,
      initial_batch_scale = matrix(c(1, 1.5, 1.5, 1.5), 2, 2)),
    "greater than 1"
  )
  expect_error(
    run(initial_labels = rep(0:2, length.out = 20), fixed = rep(0, 20), K_max = 2),
    "K_max must be at least"
  )
  expect_error(batchmixControl(r_proposal_window = 0), "positive")
  expect_error(batchmixControl(eta_proposal_window = -0.1), "positive")
  expect_error(
    batchmix:::checkProposalWindows(0.1, 0.1, 0.1, 0.1, 0.1, gamma_proposal_window = 0),
    "gamma_proposal_window"
  )
  expect_warning(
    batchmix:::checkProposalWindows(0.1, 0.1, 0.1, 0.1, 0.1, sigma_proposal_window = 2),
    "sigma_proposal_window"
  )
})

test_that("getSampled*() names match their values when B, K or P reaches 10 (structural 7)", {
  # value = 100 * group + feature, so each name can be checked against it.
  make_array <- function(P, G, n) {
    a <- array(0, c(P, G, n))
    for (p in seq_len(P)) for (g in seq_len(G)) a[p, g, ] <- 100 * g + p
    a
  }
  small <- getSampledBatchShift(make_array(2, 3, 4), n_iter = 4)
  expect_equal(unique(small$name), c("M_11", "M_12", "M_21", "M_22", "M_31", "M_32"))
  expect_equal(small$value, 100 * small$Batch + small$Dimension)

  wide <- getSampledClusterMeans(make_array(11, 2, 4), n_iter = 4)
  expect_equal(wide$value, 100 * wide$Cluster + wide$Dimension)
  expect_equal(unique(wide$name)[c(10, 12)], c("Mu_1_10", "Mu_2_1"))

  # Both indices at 10 or more: "S_111" would be batch 1, feature 11 and
  # batch 11, feature 1.
  both <- getSampledBatchScale(make_array(11, 11, 2), n_iter = 2)
  expect_equal(length(unique(both$name)), 121)
  expect_equal(both$value, 100 * both$Batch + both$Dimension)
})
