# Wider golden-master coverage, added before the structural refactor (one
# templated driver and one templated predictor in place of four of each; see
# inst/experiments/adversarial_review_20261205_1540.md, "Structure"). The
# fixtures in test-golden-driver-functions.R cover the default settings only.
# These pin, for every model type, the code paths the per-type drivers and
# predictors handle separately: the GP and global weight priors, sampled GP
# hyperparameters, the interaction term, fixed lambda_2 and rho, missing
# entries, no auto-tuning, a warm-started continuation, and prediction of a
# new batch. Like the original fixtures, they are compared at tolerance 0: a
# refactor that keeps the arithmetic and the order of random draws gives
# bit-identical output. They pin the sampler without the translation move
# and with prior-drawn starting values (batchmixControl(translate_locations =
# FALSE, initialise_from_labels = FALSE)), which is also the check that
# turning both off reproduces fits from before they became the default.

golden_types <- c("MVN", "MVT", "MVN_LKJ", "MVN_MIXED")

golden_data <- function(type, B = 3) {
  if (type == "MVN_MIXED") {
    return(make_mixed_characterization_data(B = B))
  }
  d <- make_characterization_data(B = B)
  set.seed(77)
  d$X[sample(seq_len(d$N), 3), 1] <- NA_real_
  d
}

golden_fit <- function(type, d, seed, control = batchmixControl(translate_locations = FALSE, initialise_from_labels = FALSE), ...) {
  set.seed(seed)
  batchSemiSupervisedMixtureModel(
    d$X, n_iter = 40, thin = 5, d$labels, d$fixed_semi, d$batch_vec, type = type,
    K_max = d$K, verbose = FALSE, column_type = d$column_type, censor_code = d$censor_code,
    control = control, ...
  )
}

golden_new_batch <- function(type, n = 10) {
  set.seed(99)
  X_new <- matrix(rnorm(n * 2, mean = rep(c(0.5, 3.5), each = n)), n, 2)
  if (type == "MVN_MIXED") {
    X_new[, 2] <- as.numeric(X_new[, 2] > 3.5)
  }
  X_new
}

slug <- function(type) tolower(gsub("_", "-", type))

for (type in golden_types) {
  local({
    type <- type

    test_that(paste0(type, ": GP (rw1) weights, sampled hyperparameters, missing entries"), {
      d <- golden_data(type)
      fit <- golden_fit(type, d, 2001,
        batch_weight_prior = "gp", gp_kernel = "rw1", sample_gp_hyperparameters = TRUE
      )
      expect_matches_golden(fit, paste0(slug(type), "-gp-rw1-missing"))
    })

    test_that(paste0(type, ": global weights, interaction, fixed lambda_2 and rho, no auto-tuning"), {
      d <- golden_data(type)
      fit <- golden_fit(type, d, 2002,
        batch_weight_prior = "global", include_interaction = TRUE, m_scale = 0.5,
        sample_s_scale = FALSE, control = batchmixControl(auto_tune = FALSE, translate_locations = FALSE, initialise_from_labels = FALSE)
      )
      expect_matches_golden(fit, paste0(slug(type), "-global-interaction-fixed"))
    })

    test_that(paste0(type, ": continueChain() from a GP fit"), {
      d <- golden_data(type)
      fit <- golden_fit(type, d, 2001,
        batch_weight_prior = "gp", gp_kernel = "rw1", sample_gp_hyperparameters = TRUE
      )
      set.seed(2003)
      continued <- continueChain(fit, d$X, d$fixed_semi, d$batch_vec, n_iter = 20)
      expect_matches_golden(continued, paste0(slug(type), "-continued-gp"))
    })

    test_that(paste0(type, ": predictNewBatch() from partial-pooling and GP fits"), {
      d <- golden_data(type)
      X_new <- golden_new_batch(type)
      fits <- list(
        pp = golden_fit(type, d, 2004),
        gp = golden_fit(type, d, 2001,
          batch_weight_prior = "gp", gp_kernel = "rw1", sample_gp_hyperparameters = TRUE
        )
      )
      for (prior in names(fits)) {
        processed <- processMCMCChain(fits[[prior]], burn = 20)
        set.seed(2005)
        pred <- predictNewBatch(processed, d$X,
          batch_vec = d$batch_vec, X_new = X_new,
          new_batch_coordinate = if (prior == "gp") d$B else NULL,
          n_draws = 3, n_pred_iter = 20
        )
        expect_matches_golden(pred, paste0(slug(type), "-predict-", prior))
      }
    })
  })
}

test_that("MVN: GP weights with the rw2 and matern32 kernels", {
  d <- golden_data("MVN")
  for (kernel in c("rw2", "matern32")) {
    fit <- golden_fit("MVN", d, 2006,
      batch_weight_prior = "gp", gp_kernel = kernel, sample_gp_hyperparameters = TRUE,
      batch_coordinates = c(0, 1, 3)
    )
    expect_matches_golden(fit, paste0("mvn-gp-", kernel))
  }
})
