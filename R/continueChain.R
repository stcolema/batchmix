#' @title Continue chain
#' @description Continues sampling from a previous position for a given chain.
#' The chain resumes from its last saved draw: labels, class and batch
#' parameters, the batch-weight logits and their hyperparameters, the
#' interaction term, \code{lambda_2} and \code{rho}. The model settings
#' (including \code{eta} and, for \code{"MVN_MIXED"}, \code{column_type} and
#' \code{censor_code}) are taken from the fit. Proposal windows stay at the
#' values the first run tuned them to, and are not adapted further.
#' @param mcmc_output Chain to be continued.
#' @param X Data to cluster as a matrix with the items to cluster held in rows.
#' @param fixed The indicator vector for which labels are observed.
#' @param batch_vec The vector of the batch labels for the data.
#' @param n_iter The number of iterations to run in this continuation (thinning
#' factor is the same as initial chain).
#' @param keep_old_samples Logical indicating if the original samples should be
#' kept or only the new samples returned. Defaults to TRUE.
#' @param ... Accepts only the deprecated \code{R} argument (renamed to
#' \code{n_iter}; still works, with a warning, for this release, when
#' passed positionally in its original slot or when every other argument is
#' also named - naming \code{R} while leaving later arguments positional is
#' not supported, since there is no way to bind two names to the same
#' argument slot). Anything else is an "unused argument" error.
#' @return A named list containing the sampled partitions, cluster and batch
#' parameters, model fit measures and some details on the model call.
#' @export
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
#' type <- "MVT"
#'
#' # Sampling parameters
#' n_iter <- 1000
#' thin <- 50
#'
#' # MCMC samples and BIC vector
#' mcmc_output <- runBatchMix(
#'   X,
#'   n_iter,
#'   thin,
#'   batch_vec,
#'   type,
#'   initial_labels = labels,
#'   fixed = fixed
#' )
#'
#' # Given an initial value for the parameters
#' mcmc_output <- continueChain(
#'   mcmc_output,
#'   X,
#'   fixed,
#'   batch_vec,
#'   n_iter,
#' )
#'
continueChain <- function(mcmc_output,
                          X,
                          fixed,
                          batch_vec,
                          n_iter,
                          keep_old_samples = TRUE,
                          ...) {
  n_iter <- .resolveDeprecatedNIter(
    missing(n_iter), if (missing(n_iter)) NULL else n_iter, list(...), "continueChain"
  )

  n_iter_old <- mcmc_output$n_iter
  thin <- mcmc_output$thin
  last <- floor(n_iter_old / thin)
  if (last < 1) {
    stop("mcmc_output has no saved draws to continue from.")
  }

  B <- mcmc_output$B
  K_max <- mcmc_output$K_max
  P <- mcmc_output$P
  type <- mcmc_output$type

  # The last saved state. matrix() keeps the dimensions when K_max, P or B
  # is 1, where a bare [, , last] slice would drop to a vector.
  initial_class_means <- matrix(mcmc_output$means[, , last], P, K_max)
  initial_class_covariance <- array(mcmc_output$covariance[, , last], c(P, P, K_max))
  initial_batch_shift <- matrix(mcmc_output$batch_shift[, , last], P, B)
  initial_batch_scale <- matrix(mcmc_output$batch_scale[, , last], P, B)
  initial_class_df <- if (type == "MVT") mcmc_output$t_df[last, ] else NULL
  labels <- mcmc_output$samples[last, ]

  # The fit records m_scale = 0.01 even when lambda_2 was sampled
  # (m_scale = NULL), so the stored flag, not m_scale, says which it was.
  sample_m_scale <- isTRUE(mcmc_output$sample_m_scale)
  m_scale <- if (sample_m_scale) NULL else mcmc_output$m_scale

  # State the drivers otherwise initialise from defaults or prior draws.
  last_slice <- function(x, nr, nc) if (is.null(x)) NULL else matrix(x[, , last], nr, nc)
  last_col <- function(x) if (is.null(x)) NULL else as.numeric(x[, last])
  state <- list(
    eta_logit = last_slice(mcmc_output$eta_logit, B, K_max),
    pp_mu = last_col(mcmc_output$pp_mu),
    pp_tau2 = last_col(mcmc_output$pp_tau2),
    gp_beta = last_col(mcmc_output$gp_beta),
    gamma = if (isTRUE(mcmc_output$include_interaction)) last_slice(mcmc_output$gamma, P, K_max * B) else NULL,
    tau2_interaction = if (isTRUE(mcmc_output$include_interaction)) as.numeric(mcmc_output$tau2_interaction) else NULL,
    lambda_2 = if (sample_m_scale) as.numeric(mcmc_output$lambda_2)[last] else NULL,
    batch_info_coef = if (!is.null(mcmc_output$batch_info_coef)) {
      unname(matrix(mcmc_output$batch_info_coef[, , last], nrow = P))
    } else {
      NULL
    },
    hierarchy_node = if (!is.null(mcmc_output$hierarchy_node)) {
      unname(matrix(mcmc_output$hierarchy_node[, , last], nrow = P))
    } else {
      NULL
    },
    hierarchy_kappa = if (!is.null(mcmc_output$hierarchy_node)) as.numeric(mcmc_output$hierarchy_kappa)[last] else NULL,
    hierarchy_node_scale = if (!is.null(mcmc_output$hierarchy_node)) as.numeric(mcmc_output$hierarchy_node_scale)[last] else NULL,
    hierarchy_scale_node = if (!is.null(mcmc_output$hierarchy_scale_node)) {
      unname(matrix(mcmc_output$hierarchy_scale_node[, , last], nrow = P))
    } else {
      NULL
    },
    hierarchy_scale_sd = if (!is.null(mcmc_output$hierarchy_scale_node)) as.numeric(mcmc_output$hierarchy_scale_sd)[last] else NULL,
    hierarchy_scale_node_sd = if (!is.null(mcmc_output$hierarchy_scale_node)) as.numeric(mcmc_output$hierarchy_scale_node_sd)[last] else NULL,
    batch_info_scale = if (!is.null(mcmc_output$batch_info_scale)) {
      as.numeric(as.matrix(mcmc_output$batch_info_scale)[, last])
    } else {
      NULL
    }
  )
  state <- state[!vapply(state, is.null, logical(1))]

  # The batch-scale prior keeps its mean, theta / (rho - 1), fixed while rho
  # moves, so resuming at the last rho needs the matching theta.
  sample_s_scale <- isTRUE(mcmc_output$sample_s_scale)
  rho <- as.numeric(mcmc_output$rho)[last]
  theta <- if (sample_s_scale && !is.null(mcmc_output$s_scale_prior_mean)) {
    mcmc_output$s_scale_prior_mean * (rho - 1)
  } else {
    mcmc_output$theta
  }

  # Resume from the tuned proposal windows and stop adapting. The drivers
  # report cov, S, t_df and sigma windows on their internal (reciprocal)
  # scale, so those are inverted back to the scale batchmixControl() takes.
  tuned <- function(name, inverted = FALSE) {
    final <- mcmc_output[[paste0("final_", name)]]
    if (is.null(final)) return(mcmc_output[[name]])
    if (inverted) 1 / final else final
  }
  windows <- list(
    mu_proposal_window = tuned("mu_proposal_window"),
    cov_proposal_window = tuned("cov_proposal_window", inverted = TRUE),
    r_proposal_window = tuned("r_proposal_window"),
    sigma_proposal_window = tuned("sigma_proposal_window", inverted = TRUE),
    m_proposal_window = tuned("m_proposal_window"),
    S_proposal_window = tuned("S_proposal_window", inverted = TRUE),
    t_df_proposal_window = tuned("t_df_proposal_window", inverted = TRUE),
    gamma_proposal_window = tuned("gamma_proposal_window"),
    eta_proposal_window = tuned("eta_proposal_window"),
    gp_hyperparameter_proposal_window = tuned("gp_hyperparameter_proposal_window"),
    s_scale_proposal_window = tuned("s_scale_proposal_window")
  )
  windows <- windows[!vapply(windows, is.null, logical(1))]
  resumed_control <- do.call(batchmixControl, c(windows, list(auto_tune = FALSE,
    translate_locations = isTRUE(mcmc_output$translate_locations),
    # a fit without the field was run with the random walk (before ESS existed)
    gp_sampler = mcmc_output$gp_sampler %||% "rw")))

  batch_coordinates <- mcmc_output$batch_coordinates
  if (length(batch_coordinates) == 0) batch_coordinates <- NULL

  new_samples <- batchSemiSupervisedMixtureModel(X,
    n_iter,
    thin,
    labels,
    fixed,
    batch_vec,
    type,
    K_max = K_max,
    concentration = mcmc_output$concentration,
    control = resumed_control,
    m_scale = m_scale,
    rho = rho,
    theta = theta,
    sample_s_scale = sample_s_scale,
    s_scale_shape = mcmc_output$s_scale_shape %||% 2.0,
    s_scale_rate = mcmc_output$s_scale_rate %||% 1.0,
    eta = mcmc_output$eta %||% 1.0,
    a_gamma = mcmc_output$a_gamma %||% 2.0,
    b_gamma = mcmc_output$b_gamma %||% 1.0,
    initial_class_means = initial_class_means,
    initial_class_covariance = initial_class_covariance,
    initial_class_df = initial_class_df,
    initial_batch_shift = initial_batch_shift,
    initial_batch_scale = initial_batch_scale,
    include_interaction = isTRUE(mcmc_output$include_interaction),
    batch_weight_prior = mcmc_output$batch_weight_prior %||% "global",
    batch_coordinates = batch_coordinates,
    gp_tau2 = if (!is.null(mcmc_output$gp_tau2)) as.numeric(mcmc_output$gp_tau2)[last] else NULL,
    gp_length_scale = if (!is.null(mcmc_output$gp_length_scale)) as.numeric(mcmc_output$gp_length_scale)[last] else 1.0,
    gp_kernel = mcmc_output$gp_kernel %||% "matern32", # fits from before the kernel option were stationary
    sample_gp_hyperparameters = isTRUE(mcmc_output$sample_gp_hyperparameters),
    gp_sd_prior = mcmc_output$gp_sd_prior %||% "inverse_gamma",
    gp_sd_upper = mcmc_output$gp_sd_upper,
    pp_tau2_shape = mcmc_output$pp_tau2_shape %||% 2.0,
    pp_tau2_rate = mcmc_output$pp_tau2_rate %||% 1.0,
    pp_mu_prior_sd = mcmc_output$pp_mu_prior_sd %||% 10.0,
    kappa = mcmc_output$kappa %||% 0.01,
    column_type = mcmc_output$column_type,
    censor_code = mcmc_output$censor_code,
    batch_info = mcmc_output$batch_info,
    batch_info_scale = mcmc_output$batch_info_prior_scale %||% 0.5,
    sample_batch_info_scale = mcmc_output$sample_batch_info_scale %||% TRUE,
    # Rows are already in component order; the stored row names are the
    # original labels, which the warm-start labels (0 to K_max - 1) are not.
    class_hierarchy = if (is.null(mcmc_output$class_hierarchy)) NULL else {
      `rownames<-`(mcmc_output$class_hierarchy, NULL)
    },
    hierarchy_kappa = if (isFALSE(mcmc_output$sample_hierarchy_kappa)) {
      as.numeric(mcmc_output$hierarchy_kappa)[last]
    } else {
      NULL
    },
    hierarchy_kappa_shape = mcmc_output$hierarchy_kappa_shape %||% 1.0,
    hierarchy_kappa_rate = mcmc_output$hierarchy_kappa_rate %||% 1.0,
    hierarchy_node_scale = mcmc_output$hierarchy_node_scale_prior %||% 1.0,
    sample_hierarchy_node_scale = mcmc_output$sample_hierarchy_node_scale %||% TRUE,
    hierarchy_share_scales = isTRUE(mcmc_output$hierarchy_share_scales),
    shift_sd_prior_scale = mcmc_output$shift_sd_prior_scale,
    verbose = FALSE,
    .warm_start = list(state = state)
  )

  # Record the model as originally specified, not the resumed values passed
  # to restart it.
  new_samples$theta <- mcmc_output$theta
  new_samples$auto_tune <- mcmc_output$auto_tune
  new_samples$n_burn <- mcmc_output$n_burn
  new_samples$alpha <- mcmc_output$alpha

  if (!keep_old_samples) {
    return(new_samples)
  }

  .combineChainSegments(mcmc_output, new_samples, n_iter_old, n_iter)
}

# Joins two consecutive segments of one chain. Every per-draw trace is bound
# along its draw axis; every acceptance rate becomes the iteration-weighted
# mean of the two segments'. Fields not listed (settings, final windows,
# current-value-only state such as tau2_interaction) are the new segment's.
.combineChainSegments <- function(old, new, n_iter_old, n_iter_new) {
  draws_in_rows <- c(
    "samples", "weights", "t_df", "observed_likelihood", "complete_likelihood",
    "BIC", "lambda_2", "rho", "gp_tau2", "gp_length_scale",
    "hierarchy_kappa", "hierarchy_node_scale", "hierarchy_scale_sd", "hierarchy_scale_node_sd"
  )
  draws_in_cols <- c("pp_mu", "pp_tau2", "gp_beta", "batch_info_scale")
  draws_in_slices <- c(
    "means", "covariance", "batch_shift", "batch_scale", "mean_sum",
    "alloc", "batch_corrected_data", "latent_data", "gamma", "w_batch", "eta_logit",
    "batch_info_coef", "hierarchy_node", "hierarchy_scale_node"
  )

  out <- new
  for (name in c(draws_in_rows, draws_in_cols, draws_in_slices)) {
    a <- old[[name]]
    b <- new[[name]]
    if (is.null(a) || is.null(b)) next
    out[[name]] <- if (name %in% draws_in_rows) {
      rbind(as.matrix(a), as.matrix(b))
    } else if (name %in% draws_in_cols) {
      cbind(a, b)
    } else {
      d <- dim(a)
      dn <- dimnames(a)
      array(c(a, b),
        dim = c(d[1], d[2], d[3] + dim(b)[3]),
        dimnames = if (is.null(dn)) NULL else list(dn[[1]], dn[[2]], NULL)
      )
    }
  }

  for (name in grep("_acceptance_rate$", names(new), value = TRUE)) {
    if (is.null(old[[name]])) next
    out[[name]] <- (old[[name]] * n_iter_old + new[[name]] * n_iter_new) / (n_iter_old + n_iter_new)
  }

  # Saved draws are floor(n_iter / thin) per segment, so the combined
  # iteration count is the saved count times thin, not the sum of the two
  # n_iter (e.g. n_iter 107 and 113 with thin 10 save 10 + 11 = 21 draws).
  out$n_iter <- (floor(n_iter_old / old$thin) + floor(n_iter_new / new$thin)) * old$thin
  out
}
