#' @title Batch semi-supervised/unsupervised mixture model (low-level engine)
#' @description The low-level engine that \code{\link{runBatchMix}} and
#' (through it) \code{\link{fitBatchMix}} build on - despite the name, it
#' handles both the semi-supervised (\code{fixed} has any 1s) and fully
#' unsupervised (\code{fixed} all 0, the default) case identically to those
#' wrappers. Most users should call \code{\link{fitBatchMix}} (fits multiple
#' chains, the recommended entry point) or \code{\link{runBatchMix}} (a
#' single chain, with convenience defaults for \code{K_max}/\code{initial_labels}
#' this function does not provide) instead of this function directly - see
#' \code{?runBatchMix} for the full, canonical description of every argument
#' below (inherited via \code{@@inheritParams}, not repeated here, so there is
#' exactly one place to read about them).
#' @inheritParams runBatchMix
#' @param concentration Initial concentration vector for component weights;
#' alternative to \code{alpha} (only one of the two should be given) for
#' directly specifying an asymmetric concentration per component.
#' @param s_scale_proposal_window \strong{Deprecated}: pass this inside
#' \code{control = batchmixControl(s_scale_proposal_window = ...)} instead; see
#' \code{?batchmixControl}. If both are supplied, \code{control} wins.
#' @return A named list containing the sampled partitions, cluster and batch
#' parameters, model fit measures and some details on the model call.
#' @examples
#'
#' # Data in a matrix format
#' X <- matrix(c(rnorm(100, 0, 1), rnorm(100, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' # Initial labelling
#' labels <- c(
#'   rep(1, 10),
#'   sample(c(1, 2), size = 40, replace = TRUE),
#'   rep(2, 10),
#'   sample(c(1, 2), size = 40, replace = TRUE)
#' )
#'
#' fixed <- c(rep(1, 10), rep(0, 40), rep(1, 10), rep(0, 40))
#'
#' # Batch
#' batch_vec <- sample(seq(1, 5), replace = TRUE, size = 100)
#'
#' # Density choice
#' type <- "MVN"
#'
#' # Sampling parameters
#' n_iter <- 1000
#' thin <- 50
#'
#' # MCMC samples and BIC vector
#' samples <- batchSemiSupervisedMixtureModel(
#'   X,
#'   n_iter,
#'   thin,
#'   labels,
#'   fixed,
#'   batch_vec,
#'   type
#' )
#'
#' # Given an initial value for the parameters
#' initial_class_means <- matrix(c(1, 1, 3, 4), nrow = 2)
#' initial_class_covariance <- array(c(1, 0, 0, 1, 1, 0, 0, 1),
#'   dim = c(2, 2, 2)
#' )
#'
#' # We can use values from a previous chain
#' initial_batch_shift <- samples$batch_shift[, , n_iter / thin]
#' initial_batch_scale <- matrix(
#'   c(1.2, 1.3, 1.7, 1.1, 1.4, 1.3, 1.2, 1.2, 1.1, 2.0),
#'   nrow = 2
#' )
#'
#' samples <- batchSemiSupervisedMixtureModel(X,
#'   n_iter,
#'   thin,
#'   labels,
#'   fixed,
#'   batch_vec,
#'   type,
#'   initial_class_means = initial_class_means,
#'   initial_class_covariance = initial_class_covariance,
#'   initial_batch_shift = initial_batch_shift,
#'   initial_batch_scale = initial_batch_scale
#' )
#'
batchSemiSupervisedMixtureModel <- function(X,
                                            n_iter,
                                            thin,
                                            initial_labels,
                                            fixed,
                                            batch_vec,
                                            type,
                                            # -- problem specification --
                                            K_max = length(unique(initial_labels)),
                                            alpha = NULL,
                                            concentration = NULL,
                                            # -- MCMC control (auto-tuning is on by default - see Description) --
                                            control = batchmixControl(),
                                            auto_tune = TRUE,
                                            n_burn = NULL,
                                            verbose = TRUE,
                                            # -- proposal windows (deprecated - use `control` instead; only
                                            # matter if auto_tune = FALSE) --
                                            mu_proposal_window = 0.5**2,
                                            cov_proposal_window = 0.002,
                                            r_proposal_window = 0.1,
                                            sigma_proposal_window = 0.01,
                                            m_proposal_window = 0.3**2,
                                            S_proposal_window = 0.01,
                                            t_df_proposal_window = 0.015,
                                            gamma_proposal_window = 0.1,
                                            eta_proposal_window = 0.1,
                                            gp_hyperparameter_proposal_window = 0.1,
                                            s_scale_proposal_window = 0.1,
                                            # -- prior hyperparameters --
                                            m_scale = NULL,
                                            rho = 3.0,
                                            theta = 1.0,
                                            sample_s_scale = TRUE,
                                            s_scale_shape = 2.0,
                                            s_scale_rate = 1.0,
                                            eta = 1.0,
                                            a_gamma = 2.0,
                                            b_gamma = 1.0,
                                            # -- initial values (warm starts; default to prior draws) --
                                            initial_class_means = NULL,
                                            initial_class_covariance = NULL,
                                            initial_batch_shift = NULL,
                                            initial_batch_scale = NULL,
                                            initial_class_df = NULL,
                                            # -- optional structural extensions --
                                            include_interaction = FALSE,
                                            batch_weight_prior = NULL,
                                            batch_coordinates = NULL,
                                            gp_tau2 = NULL,
                                            gp_length_scale = NULL,
                                            gp_kernel = "rw1",
                                            sample_gp_hyperparameters = FALSE,
                                            gp_sd_prior = c("inverse_gamma", "pc"),
                                            gp_sd_upper = NULL,
                                            pp_tau2_shape = 2.0,
                                            pp_tau2_rate = 1.0,
                                            pp_mu_prior_sd = 10.0,
                                            kappa = 0.01,
                                            batch_info = NULL,
                                            batch_info_scale = 0.5,
                                            sample_batch_info_scale = TRUE,
                                            class_hierarchy = NULL,
                                            hierarchy_kappa = NULL,
                                            hierarchy_kappa_shape = 1.0,
                                            hierarchy_kappa_rate = 1.0,
                                            hierarchy_node_scale = 1.0,
                                            sample_hierarchy_node_scale = TRUE,
                                            hierarchy_share_scales = FALSE,
                                            shift_sd_prior_scale = NULL,
                                            # -- MVN_MIXED-only --
                                            column_type = NULL,
                                            censor_code = NULL,
                                            ...) {
  # `.warm_start` is internal: continueChain() uses it to pass the state a
  # chain ended in (labels as component indices, weight-prior and
  # interaction state). It is not part of the user-facing interface.
  dots <- list(...)
  warm_start <- dots$.warm_start
  dots$.warm_start <- NULL
  n_iter <- .resolveDeprecatedNIter(
    missing(n_iter), if (missing(n_iter)) NULL else n_iter, dots,
    "batchSemiSupervisedMixtureModel"
  )

  # `control` bundles every sampler-tuning argument below (see
  # ?batchmixControl); the individual arguments are kept as deprecated,
  # soft-working aliases (merged into `control` here) rather than removed
  # outright - see .resolveControlArgs().
  deprecated_control_args <- list()
  if (!missing(auto_tune)) deprecated_control_args$auto_tune <- auto_tune
  if (!missing(n_burn)) deprecated_control_args$n_burn <- n_burn
  if (!missing(mu_proposal_window)) deprecated_control_args$mu_proposal_window <- mu_proposal_window
  if (!missing(cov_proposal_window)) deprecated_control_args$cov_proposal_window <- cov_proposal_window
  if (!missing(r_proposal_window)) deprecated_control_args$r_proposal_window <- r_proposal_window
  if (!missing(sigma_proposal_window)) deprecated_control_args$sigma_proposal_window <- sigma_proposal_window
  if (!missing(m_proposal_window)) deprecated_control_args$m_proposal_window <- m_proposal_window
  if (!missing(S_proposal_window)) deprecated_control_args$S_proposal_window <- S_proposal_window
  if (!missing(t_df_proposal_window)) deprecated_control_args$t_df_proposal_window <- t_df_proposal_window
  if (!missing(gamma_proposal_window)) deprecated_control_args$gamma_proposal_window <- gamma_proposal_window
  if (!missing(eta_proposal_window)) deprecated_control_args$eta_proposal_window <- eta_proposal_window
  if (!missing(gp_hyperparameter_proposal_window)) {
    deprecated_control_args$gp_hyperparameter_proposal_window <- gp_hyperparameter_proposal_window
  }
  if (!missing(s_scale_proposal_window)) {
    deprecated_control_args$s_scale_proposal_window <- s_scale_proposal_window
  }

  control <- .resolveControlArgs(
    missing(control), control, deprecated_control_args, "batchSemiSupervisedMixtureModel"
  )

  auto_tune <- control$auto_tune
  n_burn <- control$n_burn
  mu_proposal_window <- control$mu_proposal_window
  cov_proposal_window <- control$cov_proposal_window
  r_proposal_window <- control$r_proposal_window
  sigma_proposal_window <- control$sigma_proposal_window
  m_proposal_window <- control$m_proposal_window
  S_proposal_window <- control$S_proposal_window
  t_df_proposal_window <- control$t_df_proposal_window
  gamma_proposal_window <- control$gamma_proposal_window
  eta_proposal_window <- control$eta_proposal_window
  gp_hyperparameter_proposal_window <- control$gp_hyperparameter_proposal_window
  s_scale_proposal_window <- control$s_scale_proposal_window

  if (!is.matrix(X)) {
    stop("X is not a matrix. Data should be in matrix format.")
  }

  if (length(batch_vec) != nrow(X)) {
    stop("The number of rows in X and the number of batch labels are not equal.")
  }

  .checkDataMatrix(X, type)

  # Every sampler type now models missing (NaN) entries of X via proper
  # per-sweep Gibbs data augmentation (see mvnSampler::updateLatentData(),
  # mvtSampler::updateLatentData(), mvnSamplerSeparationStrategy::
  # updateLatentData(), and mvnSamplerMixed::updateLatentData(), the
  # original implementation these are generalised from) - missing entries
  # are redrawn from their full conditional every iteration, never imputed
  # once and held fixed, and never overwrite X itself (the untouched
  # NA-containing matrix passed in here); the posterior draws are returned
  # separately as mcmc_output$latent_data. `type = 'MVN_MIXED'` remains the
  # only type additionally supporting censored and binary/probit columns
  # (via `column_type`/`censor_code`) - see
  # vignette("probit_missing_censored", package = "batchmix").

  if (n_iter < thin) {
    warning("Iterations to run less than thinning factor. No samples recorded.")
  }

  # Class order for class_hierarchy: the sorted initial labels, as the
  # re-indexing below assigns them.
  label_levels <- levels(factor(initial_labels))

  if (is.null(warm_start)) {
    # Check that the initial labels starts at 0, if not remedy this.
    if (!any(initial_labels == 0)) {
      initial_labels <- as.numeric(as.factor(initial_labels)) - 1
    }

    if (max(initial_labels) != (length(unique(initial_labels)) - 1)) {
      stop("initial labels are not all contiguous integers.")
    }
    if (max(initial_labels) > K_max - 1) {
      stop(
        "initial_labels has ", max(initial_labels) + 1, " distinct labels but K_max is ",
        K_max, "; K_max must be at least the number of distinct initial labels."
      )
    }
  } else {
    # A continued chain's labels index the components of the parameters
    # passed with them (0 to K_max - 1). Empty components are allowed and
    # must not be renumbered, or labels and parameters would no longer match.
    if (any(initial_labels < 0 | initial_labels > K_max - 1 | initial_labels != round(initial_labels))) {
      stop("warm-start labels must be integers between 0 and K_max - 1.")
    }
  }

  # Batch-level covariates are matched to batches by their original labels,
  # so they are coded before batch_vec is re-indexed below.
  if (!is.null(batch_info)) {
    if (!is.numeric(batch_info_scale) || length(batch_info_scale) != 1L ||
      !is.finite(batch_info_scale) || batch_info_scale <= 0) {
      stop("batch_info_scale must be a single positive number.")
    }
  }
  batch_info_prep <- .prepareBatchInfo(batch_info, batch_vec, length(unique(batch_vec)))

  # Check that the batch labels starts at 0, if not remedy this.
  if (!any(batch_vec == 0)) {
    batch_vec <- as.numeric(as.factor(batch_vec)) - 1
  }

  if (max(batch_vec) != (length(unique(batch_vec)) - 1)) {
    stop("batch labels are not all contiguous integers.")
  }

  # The number of batches present
  B <- length(unique(batch_vec))

  class_hierarchy_used <- .prepareClassHierarchy(
    class_hierarchy, K_max, label_levels, initial_labels, fixed
  )
  if (!is.null(class_hierarchy_used)) {
    positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
    if (!is.null(hierarchy_kappa) && !positive(hierarchy_kappa)) {
      stop("hierarchy_kappa must be NULL (estimated) or a single positive number.")
    }
    if (!positive(hierarchy_kappa_shape) || !positive(hierarchy_kappa_rate) ||
      !positive(hierarchy_node_scale)) {
      stop("hierarchy_kappa_shape, hierarchy_kappa_rate and hierarchy_node_scale must be single positive numbers.")
    }
  }
  hierarchy_share_scales <- isTRUE(hierarchy_share_scales)
  if (hierarchy_share_scales && is.null(class_hierarchy_used)) {
    stop("hierarchy_share_scales = TRUE needs a class_hierarchy.")
  }
  if (hierarchy_share_scales && !type %in% c("MVN_LKJ", "MVN_MIXED")) {
    stop(
      "hierarchy_share_scales = TRUE is available for type = 'MVN_LKJ' and 'MVN_MIXED', ",
      "whose covariance has separate marginal standard deviations to share."
    )
  }

  # The concentration parameter for the prior Dirichlet distribution of the
  # component weights.
  alpha_not_passed <- is.null(alpha)
  concentration_not_passed <- is.null(concentration)
  if ((!alpha_not_passed) && (!concentration_not_passed)) {
    stop("Only one of ``concentration`` or ``alpha`` should be passed.")
  }
  if (concentration_not_passed) {
    if (alpha_not_passed) {
      alpha <- 1.0 / K_max
    }
    concentration <- rep(alpha, K_max)
  }

  # Check the proposal windows are all strictly positive
  checkProposalWindows(
    mu_proposal_window,
    cov_proposal_window,
    m_proposal_window,
    S_proposal_window,
    t_df_proposal_window,
    verbose,
    r_proposal_window = r_proposal_window,
    sigma_proposal_window = sigma_proposal_window,
    gamma_proposal_window = gamma_proposal_window,
    eta_proposal_window = eta_proposal_window,
    gp_hyperparameter_proposal_window = gp_hyperparameter_proposal_window,
    s_scale_proposal_window = s_scale_proposal_window
  )

  # The proposal windows for these objects are narrower for larger quantities,
  # so we use the reciprocal to ensure that the relationship between acceptance
  # rates is the same for all parameters, namely that smaller windows increases
  # the acceptance rate
  actual_cov_proposal_window <- 1.0 / cov_proposal_window
  actual_S_proposal_window <- 1.0 / S_proposal_window
  actual_t_df_proposal_window <- 1.0 / t_df_proposal_window
  actual_sigma_proposal_window <- 1.0 / sigma_proposal_window

  P <- ncol(X)

  # Auto-tuning defaults to adapting over the first half of the run.
  if (is.null(n_burn)) {
    n_burn <- floor(n_iter / 2)
  }

  # Validate and map to the integer code the C++ layer expects: 0 = global,
  # 1 = partial pooling, 2 = gp.
  # NULL (the default) means partial pooling whenever there is more than one
  # batch, and a single shared weight vector when there is only one (a
  # population variance across batches is not estimable from one batch).
  if (is.null(batch_weight_prior)) {
    batch_weight_prior <- if (B > 1) "partial_pooling" else "global"
  } else {
    batch_weight_prior <- match.arg(batch_weight_prior, c("partial_pooling", "global", "gp"))
  }
  weight_prior_type <- switch(batch_weight_prior,
    global = 0L,
    partial_pooling = 1L,
    gp = 2L
  )

  # The 1-D coordinate for each batch, used only if batch_weight_prior is
  # "gp"; defaults to batch collection/label order.
  if (is.null(batch_coordinates)) {
    batch_coordinates <- numeric(0)
  } else if (length(batch_coordinates) != B) {
    stop("batch_coordinates must have one entry per batch (length B).")
  }

  # GP kernel over batch_coordinates. The non-stationary kernels ("rw1",
  # "rw2") start at the earliest coordinate; coordinates are rescaled to
  # [0, 1] so that gp_tau2 and the diffuse level/slope are comparable
  # across datasets (the origin and scale are stored for prediction).
  gp_kernel <- match.arg(gp_kernel, c("rw1", "rw2", "matern32"))
  gp_kernel_type <- .gpKernelCode(gp_kernel)
  if (!is.numeric(kappa) || length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("kappa must be a single positive number.")
  }
  # "auto" is the exact Polya-gamma update for two classes and ESS otherwise
  gp_sampler <- if (identical(control$gp_sampler, "auto")) {
    if (K_max == 2) "pg" else "ess"
  } else {
    control$gp_sampler
  }
  if (identical(gp_sampler, "pg") && identical(batch_weight_prior, "gp") && K_max != 2) {
    stop("gp_sampler = \"pg\" needs exactly two classes (K_max = 2); use \"ess\" otherwise.")
  }
  gp_sd_prior <- match.arg(gp_sd_prior)
  gp_tau_pc_rate <- .gpPCRate(gp_sd_prior, gp_sd_upper, gp_kernel)
  if (is.null(gp_tau2)) {
    # Near the mode of each kernel's default tau2 prior, InvGamma(2, rate)
    # with mode rate / 3 (see sampler.cpp): 4 / 3 for matern32, 20 / 3, 500.
    gp_tau2 <- switch(gp_kernel, matern32 = 1.0, rw1 = 20 / 3, rw2 = 500)
  }
  # A non-positive value tells the sampler that no length scale was given,
  # so that it starts at the mode of the calibrated prior.
  if (is.null(gp_length_scale)) {
    gp_length_scale <- -1.0
  } else if (!is.numeric(gp_length_scale) || length(gp_length_scale) != 1L ||
    !is.finite(gp_length_scale) || gp_length_scale <= 0) {
    stop("gp_length_scale must be NULL or a single positive number.")
  }
  gp_coordinate_origin <- 0
  gp_coordinate_scale <- 1
  batch_coordinates_original <- batch_coordinates
  if (batch_weight_prior == "gp" && gp_kernel_type != 0L) {
    bc <- if (length(batch_coordinates) == 0) seq(0, B - 1) else batch_coordinates
    batch_coordinates_original <- bc
    gp_coordinate_origin <- min(bc)
    gp_coordinate_scale <- if (diff(range(bc)) > 0) diff(range(bc)) else 1
    batch_coordinates <- (bc - gp_coordinate_origin) / gp_coordinate_scale
  }

  # Only meaningful for type = 'MVN_MIXED'.
  if (is.null(column_type)) {
    column_type <- rep(0L, P)
  } else if (length(column_type) != P) {
    stop("column_type must have one entry per column of X (length P).")
  }
  if (is.null(censor_code)) {
    censor_code <- matrix(0L, nrow = nrow(X), ncol = P)
  } else if (!all(dim(censor_code) == c(nrow(X), P))) {
    stop("censor_code must be an N x P matrix matching the dimensions of X.")
  }

  # Check if an initial value is passed for any of the parameters. Prepare the
  # parameters to be passed to C++.
  class_mean_passed <- !is.null(initial_class_means)
  class_covariance_passed <- !is.null(initial_class_covariance)
  batch_shift_passed <- !is.null(initial_batch_shift)
  batch_scale_passed <- !is.null(initial_batch_scale)
  class_df_passed <- !is.null(initial_class_df)

  sample_m_scale <- is.null(m_scale)
  if(sample_m_scale) {
    m_scale <- 0.01
  }
  if (!is.null(shift_sd_prior_scale)) {
    if (!is.numeric(shift_sd_prior_scale) || length(shift_sd_prior_scale) != 1L ||
      !is.finite(shift_sd_prior_scale) || shift_sd_prior_scale <= 0) {
      stop("shift_sd_prior_scale must be NULL or a single positive number.")
    }
    if (!sample_m_scale) {
      stop("shift_sd_prior_scale is a prior for the shift scale, so it cannot be combined with a fixed m_scale.")
    }
    if (type == "MVT") {
      stop(
        "shift_sd_prior_scale is not available for type = 'MVT': its update draws the shifts exactly ",
        "from their Gaussian conditional, which the Student-t likelihood does not have."
      )
    }
  }
  translate_locations <- isTRUE(control$translate_locations)

  initial_parameters <- prepareInitialParameters(
    initial_class_means,
    initial_class_covariance,
    initial_batch_shift,
    initial_batch_scale,
    initial_class_df,
    P,
    K_max,
    B,
    type
  )

  # The batch scale has support (1, Inf); the sampler fails opaquely on a
  # starting value at or below 1. MVN_MIXED binary columns are pinned at 1.
  if (!is.null(initial_batch_scale)) {
    continuous <- !(type == "MVN_MIXED" & column_type == 1)
    bad <- !is.finite(initial_batch_scale[continuous, , drop = FALSE]) |
      initial_batch_scale[continuous, , drop = FALSE] <= 1
    if (any(bad)) {
      stop(
        "initial_batch_scale must be greater than 1: the batch scale has support (1, Inf)",
        if (type == "MVN_MIXED") " (binary columns are fixed at 1 whatever is given)" else "",
        "."
      )
    }
  }

  class_means <- initial_parameters$class_means
  class_cov <- initial_parameters$class_cov
  batch_shift <- initial_parameters$batch_shift
  batch_scale <- initial_parameters$batch_scale
  class_df <- initial_parameters$class_df

  # Settings shared by every sampler type, passed to C++ as one named list
  # (read by name in ChainSettings, src/semisupervisedChain.h).
  extra_args <- list(
    auto_tune = auto_tune,
    n_burn = n_burn,
    include_interaction = include_interaction,
    gamma_proposal_window = gamma_proposal_window,
    a_gamma = a_gamma,
    b_gamma = b_gamma,
    weight_prior_type = weight_prior_type,
    batch_coordinates = batch_coordinates,
    gp_tau2 = gp_tau2,
    gp_length_scale = gp_length_scale,
    gp_kernel_type = gp_kernel_type,
    eta_proposal_window = eta_proposal_window,
    gp_use_ess = identical(gp_sampler, "ess"),
    gp_use_pg = identical(gp_sampler, "pg"),
    gp_tau_pc_rate = gp_tau_pc_rate,
    sample_gp_hyperparameters = sample_gp_hyperparameters,
    gp_hyperparameter_proposal_window = gp_hyperparameter_proposal_window,
    pp_tau2_shape = pp_tau2_shape,
    pp_tau2_rate = pp_tau2_rate,
    pp_mu_prior_sd = pp_mu_prior_sd,
    kappa = kappa,
    sample_s_scale = sample_s_scale,
    a_s = s_scale_shape,
    b_s = s_scale_rate,
    s_scale_proposal_window = s_scale_proposal_window,
    warm_start = if (is.null(warm_start)) list() else warm_start$state %||% list()
  )
  if (!is.null(batch_info_prep)) {
    extra_args$batch_info_Z <- unname(batch_info_prep$Z)
    extra_args$batch_info_group <- as.integer(batch_info_prep$group - 1L)
    extra_args$sample_batch_info_scale <- isTRUE(sample_batch_info_scale)
    extra_args$batch_info_scale <- batch_info_scale
  }
  if (!is.null(shift_sd_prior_scale)) extra_args$shift_sd_prior_scale <- shift_sd_prior_scale
  if (translate_locations) extra_args$translate_locations <- TRUE
  if (!is.null(class_hierarchy_used)) {
    extra_args$class_hierarchy <- unname(class_hierarchy_used)
    extra_args$sample_hierarchy_kappa <- is.null(hierarchy_kappa)
    extra_args$hierarchy_kappa <- hierarchy_kappa %||% (hierarchy_kappa_shape / hierarchy_kappa_rate)
    extra_args$hierarchy_kappa_shape <- hierarchy_kappa_shape
    extra_args$hierarchy_kappa_rate <- hierarchy_kappa_rate
    extra_args$sample_hierarchy_node_scale <- isTRUE(sample_hierarchy_node_scale)
    extra_args$hierarchy_node_scale <- hierarchy_node_scale
    extra_args$hierarchy_share_scales <- hierarchy_share_scales
  }

  # Pull samples from the mixture model
  if (type == "MVN") {
    mcmc_output <- do.call(sampleSemisupervisedMVN, c(list(
      X,
      K_max,
      B,
      initial_labels,
      batch_vec,
      fixed,
      mu_proposal_window,
      actual_cov_proposal_window,
      m_proposal_window,
      actual_S_proposal_window,
      n_iter,
      thin,
      concentration,
      m_scale,
      rho,
      theta,
      class_means,
      class_cov,
      batch_shift,
      batch_scale,
      class_mean_passed,
      class_covariance_passed,
      TRUE, # batch_shift_passed,
      batch_scale_passed,
      sample_m_scale
    ), list(settings = extra_args)))
  }

  if (type == "MVT") {
    mcmc_output <- do.call(sampleSemisupervisedMVT, c(list(
      X,
      K_max,
      B,
      initial_labels,
      batch_vec,
      fixed,
      mu_proposal_window,
      actual_cov_proposal_window,
      m_proposal_window,
      actual_S_proposal_window,
      actual_t_df_proposal_window,
      n_iter,
      thin,
      concentration,
      m_scale,
      rho,
      theta,
      class_means,
      class_cov,
      class_df,
      batch_shift,
      batch_scale,
      class_mean_passed,
      class_covariance_passed,
      class_df_passed,
      TRUE, # batch_shift_passed,
      batch_scale_passed,
      sample_m_scale
    ), list(settings = extra_args)))
  }

  if (type == "MVN_LKJ") {
    mcmc_output <- do.call(sampleSemisupervisedMVNSeparationStrategy, c(list(
      X,
      K_max,
      B,
      initial_labels,
      batch_vec,
      fixed,
      mu_proposal_window,
      r_proposal_window,
      actual_sigma_proposal_window,
      m_proposal_window,
      actual_S_proposal_window,
      n_iter,
      thin,
      concentration,
      m_scale,
      rho,
      theta,
      class_means,
      class_cov,
      batch_shift,
      batch_scale,
      class_mean_passed,
      class_covariance_passed,
      TRUE, # batch_shift_passed,
      batch_scale_passed,
      sample_m_scale,
      eta
    ), list(settings = extra_args)))
  }

  if (type == "MVN_MIXED") {
    mcmc_output <- do.call(sampleSemisupervisedMVNMixed, c(list(
      X,
      K_max,
      B,
      initial_labels,
      batch_vec,
      fixed,
      column_type,
      censor_code,
      mu_proposal_window,
      r_proposal_window,
      actual_sigma_proposal_window,
      m_proposal_window,
      actual_S_proposal_window,
      n_iter,
      thin,
      concentration,
      m_scale,
      rho,
      theta,
      eta,
      sample_m_scale
    ), list(
      initial_mu = class_means,
      initial_cov = class_cov,
      initial_m = batch_shift,
      initial_S = batch_scale,
      mu_initialised = class_mean_passed,
      cov_initialised = class_covariance_passed,
      m_initialised = batch_shift_passed,
      S_initialised = batch_scale_passed,
      settings = extra_args
    )))
  }

  mcmc_output$concentration <- matrix(concentration, nrow = 1)


  if (!type %in% c("MVN", "MVT", "MVN_LKJ", "MVN_MIXED")) {
    stop("Type not recognised. Please use one of 'MVN', 'MVT', 'MVN_LKJ' or 'MVN_MIXED'.")
  }

  # Record details of model run to output
  # MCMC details
  mcmc_output$thin <- thin
  mcmc_output$n_iter <- n_iter
  mcmc_output$burn <- 0

  # Density choice
  mcmc_output$type <- type

  # Dimensions of data
  mcmc_output$P <- P
  mcmc_output$N <- nrow(X)

  # Number of components and batches modelled
  mcmc_output$K_max <- K_max
  mcmc_output$B <- B

  # Record hyperparameter choice. mcmc_output$rho is NOT overwritten here -
  # unlike theta (always fixed), it is the driver's own per-iteration trace
  # (constant across iterations unless sample_s_scale, exactly like
  # mcmc_output$lambda_2 for the shift side's m_scale).
  mcmc_output$alpha <- alpha
  mcmc_output$m_scale <- m_scale
  mcmc_output$theta <- theta
  mcmc_output$sample_s_scale <- sample_s_scale
  mcmc_output$s_scale_shape <- s_scale_shape
  mcmc_output$s_scale_rate <- s_scale_rate
  mcmc_output$s_scale_proposal_window <- s_scale_proposal_window

  # Proposal windows
  mcmc_output$mu_proposal_window <- mu_proposal_window
  mcmc_output$cov_proposal_window <- cov_proposal_window
  mcmc_output$r_proposal_window <- r_proposal_window
  mcmc_output$sigma_proposal_window <- sigma_proposal_window
  mcmc_output$m_proposal_window <- m_proposal_window
  mcmc_output$S_proposal_window <- S_proposal_window
  mcmc_output$t_df_proposal_window <- t_df_proposal_window

  # Auto-tuning / interaction / GP-correlated-weight model choices
  mcmc_output$auto_tune <- auto_tune
  mcmc_output$n_burn <- n_burn
  mcmc_output$include_interaction <- include_interaction
  mcmc_output$gamma_proposal_window <- gamma_proposal_window
  mcmc_output$a_gamma <- a_gamma
  mcmc_output$b_gamma <- b_gamma
  mcmc_output$batch_weight_prior <- batch_weight_prior
  mcmc_output$batch_coordinates <- batch_coordinates_original
  mcmc_output$gp_kernel <- gp_kernel
  mcmc_output$gp_coordinate_origin <- gp_coordinate_origin
  mcmc_output$gp_coordinate_scale <- gp_coordinate_scale
  mcmc_output$eta_proposal_window <- eta_proposal_window
  # Recorded for GP fits so that continueChain() resumes with the same sampler;
  # a GP fit without the field was run before ESS existed, i.e. with the random walk.
  if (identical(batch_weight_prior, "gp")) mcmc_output$gp_sampler <- gp_sampler
  # Likewise only when non-default, so that existing output is unchanged.
  if (gp_tau_pc_rate > 0) {
    mcmc_output$gp_sd_prior <- "pc"
    mcmc_output$gp_sd_upper <- gp_sd_upper %||% .gpPCDefaultUpper(gp_kernel)
  }
  mcmc_output$sample_gp_hyperparameters <- sample_gp_hyperparameters
  mcmc_output$gp_hyperparameter_proposal_window <- gp_hyperparameter_proposal_window
  mcmc_output$pp_tau2_shape <- pp_tau2_shape
  mcmc_output$pp_tau2_rate <- pp_tau2_rate
  mcmc_output$pp_mu_prior_sd <- pp_mu_prior_sd
  if (kappa != 0.01) mcmc_output$kappa <- kappa # recorded only when non-default
  mcmc_output$eta <- eta

  # MVN_MIXED's column types and censoring codes are part of the model, so
  # keep them on the fit: continueChain() and predictNewBatch() need them to
  # resume or extend the same model rather than one that treats every column
  # as continuous and every entry as exact.
  if (type == "MVN_MIXED") {
    mcmc_output$column_type <- as.integer(column_type)
    mcmc_output$censor_code <- censor_code
  }

  # Batch-level covariates: how they were coded (for prediction and for
  # continuing the chain) and readable names on the sampled effects.
  if (!is.null(batch_info_prep)) {
    mcmc_output$batch_info <- batch_info_prep$data
    mcmc_output$batch_info_spec <- batch_info_prep$spec
    mcmc_output$batch_info_design <- batch_info_prep$Z
    mcmc_output$batch_info_group <- batch_info_prep$group
    mcmc_output$batch_info_prior_scale <- batch_info_scale
    mcmc_output$sample_batch_info_scale <- isTRUE(sample_batch_info_scale)
    dimnames(mcmc_output$batch_info_coef) <- list(
      colnames(X), colnames(batch_info_prep$Z), NULL
    )
    rownames(mcmc_output$batch_info_scale) <- batch_info_prep$covariates
  }

  # Class hierarchy: the membership matrix used and its settings, and
  # readable names on the sampled node effects.
  if (!is.null(class_hierarchy_used)) {
    mcmc_output$class_hierarchy <- class_hierarchy_used
    mcmc_output$hierarchy_kappa <- as.numeric(mcmc_output$hierarchy_kappa)
    mcmc_output$hierarchy_node_scale <- as.numeric(mcmc_output$hierarchy_node_scale)
    mcmc_output$sample_hierarchy_kappa <- is.null(hierarchy_kappa)
    mcmc_output$hierarchy_kappa_shape <- hierarchy_kappa_shape
    mcmc_output$hierarchy_kappa_rate <- hierarchy_kappa_rate
    mcmc_output$hierarchy_node_scale_prior <- hierarchy_node_scale
    mcmc_output$sample_hierarchy_node_scale <- isTRUE(sample_hierarchy_node_scale)
    dimnames(mcmc_output$hierarchy_node) <- list(
      colnames(X), colnames(class_hierarchy_used), NULL
    )
    mcmc_output$hierarchy_share_scales <- hierarchy_share_scales
    if (hierarchy_share_scales) {
      mcmc_output$hierarchy_scale_sd <- as.numeric(mcmc_output$hierarchy_scale_sd)
      mcmc_output$hierarchy_scale_node_sd <- as.numeric(mcmc_output$hierarchy_scale_node_sd)
      dimnames(mcmc_output$hierarchy_scale_node) <- list(
        colnames(X), colnames(class_hierarchy_used), NULL
      )
    }
  }

  # Which labels were known: relabelChain() holds their components in place.
  mcmc_output$fixed <- as.integer(fixed)

  # Indicate if the model was semi-supervised or unsupervised
  mcmc_output$Semisupervised <- TRUE

  # Correct this if we were effectively unsupervised
  actually_unsupervised <- all(fixed == 0)
  if (actually_unsupervised) {
    mcmc_output$Semisupervised <- FALSE
  }
  
  # Indicate if lambda^2 was sampled
  mcmc_output$sample_m_scale <- sample_m_scale
  if (!is.null(shift_sd_prior_scale)) mcmc_output$shift_sd_prior_scale <- shift_sd_prior_scale
  if (translate_locations) mcmc_output$translate_locations <- TRUE

  # A thin S3 wrapper (this is still a plain list - every existing `$`
  # access keeps working unchanged) so the console shows a short
  # print.batchmix_fit()/summary.batchmix_fit() report instead of dumping
  # every sampled array - see R/batchmixFitMethods.R.
  class(mcmc_output) <- c("batchmix_fit", class(mcmc_output))

  mcmc_output
}
