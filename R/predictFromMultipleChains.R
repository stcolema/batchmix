#' @title Predict from multiple MCMC chains
#' @description Applies a burn in to and finds a point estimate by combining
#' multiple chains of ``callMDI``. Pools every chain unconditionally - this
#' is usually preferable once ``runMCMCChains``'s reported Rhat/ESS confirm
#' the chains have converged, since it uses more posterior draws than any
#' one chain alone. If a single representative chain is wanted instead
#' (e.g. to inspect directly or to ``continueChain()``), use
#' ``getBestChain(mcmc_outputs)``, which returns the chain with the best
#' (highest post-burn-in mean) BIC.
#' @param mcmc_outputs Output from ``runMCMCChains``
#' @param burn The number of MCMC samples to drop as part of a burn in.
#' @param point_estimate_method Summary statistic used to define the point
#' estimate. Must be ``'mean'`` or ``'median'``. ``'median'`` is the default.
#' @param chains_already_processed Logical indicating if the chains have already
#' had a burn-in applied.
#' @param nCores Ignored. Retained for backwards compatibility: point
#' estimation used to call ``salso::salso()``, which used it to parallelize
#' its search; it is now done by the local, single-threaded ``minVI()``.
#' @returns A named list of quantities related to prediction/clustering:
#'
#'  * ``allocation_probability``: For a semi-supervised model, the $(N x K)$
#'    matrix of allocation probabilities, averaged over chains after aligning
#'    each chain's component labels to the first chain's. Absent for an
#'    unsupervised model, whose labels are arbitrary.
#'
#'  * ``prob``: $N$ vector of the point estimate of the probability of being
#'    allocated to the class with the highest probability.
#'
#'  * ``pred``: $N$ vector of the predicted class for each sample. If the model
#'    is unsupervised then ``minVI(method = "greedy")`` is applied to the
#'    posterior similarity matrix of the sampled partitions: the point estimate
#'    minimising the Jensen lower bound to the posterior expected Variation of
#'    Information (Wade & Ghahramani, 2018), refined by greedy relocation.
#'    This needs the ``N x N`` similarity matrix in memory.
#'
#'  * ``samples``: List of sampled allocations for each view. Columns
#'    correspond to items being clustered, rows to MCMC samples.
#' @examples
#' \donttest{
#' # Data dimensions
#' N <- 600
#' P <- 4
#' K <- 5
#' B <- 7
#'
#' # Generating model parameters
#' mean_dist <- 2.25
#' batch_dist <- 0.3
#' group_means <- seq(1, K) * mean_dist
#' batch_shift <- rnorm(B, mean = batch_dist, sd = batch_dist)
#' std_dev <- rep(2, K)
#' batch_var <- rep(1.2, B)
#' group_weights <- rep(1 / K, K)
#' batch_weights <- rep(1 / B, B)
#' dfs <- c(4, 7, 15, 60, 120)
#'
#' my_data <- generateBatchData(
#'   N,
#'   P,
#'   group_means,
#'   std_dev,
#'   batch_shift,
#'   batch_var,
#'   group_weights,
#'   batch_weights,
#'   type = "MVT",
#'   group_dfs = dfs
#' )
#'
#'
#' X <- my_data$observed_data
#'
#' true_labels <- my_data$group_IDs
#' fixed <- my_data$fixed
#' batch_vec <- my_data$batch_IDs
#'
#' alpha <- 1
#' initial_labels <- generateInitialLabels(alpha, K, fixed, true_labels)
#'
#' # Sampling parameters
#' n_iter <- 1000
#' thin <- 25
#' burn <- 100
#' n_chains <- 2
#'
#' # Density choice
#' type <- "MVT"
#'
#' # MCMC samples and BIC vector
#' mcmc_outputs <- fitBatchMix(
#'   X,
#'   n_chains,
#'   n_iter,
#'   thin,
#'   batch_vec,
#'   type,
#'   initial_labels = initial_labels,
#'   fixed = fixed
#' )
#' ensemble_mod <- predictFromMultipleChains(mcmc_outputs, burn)
#' }
#' @export
predictFromMultipleChains <- function(mcmc_outputs,
                                      burn,
                                      point_estimate_method = "median",
                                      chains_already_processed = FALSE,
                                      nCores = 1L) {
  if (chains_already_processed) {
    processed_chains <- mcmc_outputs
  } else {
    # Process the chains, making point estimates and applying a burn-in
    processed_chains <- processMCMCChains(mcmc_outputs, burn, point_estimate_method)
  }

  # The number of chains
  n_chains <- length(processed_chains)
  chain_indices <- seq(1, n_chains)

  # This is used to derive some characteristics of the model run
  first_chain <- processed_chains[[1]]

  # Dimensions of the dataset
  N <- first_chain$N
  K <- first_chain$K

  # MCMC call
  n_iter <- first_chain$n_iter
  thin <- first_chain$thin

  # The type of mixture model used
  type <- first_chain$type

  # Is the output semisupervised
  is_semisupervised <- first_chain$Semisupervised

  # What summary statistic is used to define our point estimates
  use_median <- point_estimate_method == "median"
  use_mean <- point_estimate_method == "mean"
  wrong_method <- !(use_median | use_mean)
  if (wrong_method) {
    stop("Wrong point estimate method given. Must be one of 'mean' or 'median'")
  }

  # We burn the floor of burn / thin of these
  eff_burn <- floor(burn / thin)

  # We record only the floor of n_iter / thin samples
  eff_R <- floor(n_iter / thin) - eff_burn

  # The indices dropped as part of the burn in. seq_len(0) is integer(0),
  # unlike seq(1, 0) which is c(1, 0).
  dropped_indices <- seq_len(eff_burn)

  # Setup the output list
  merged_outputs <- list()

  merged_outputs$n_iter <- n_iter
  merged_outputs$thin <- thin
  merged_outputs$burn <- burn
  merged_outputs$n_chains <- n_chains
  merged_outputs$Semisupervised <- is_semisupervised

  merged_outputs$Point_estimate <- point_estimate_method

  merged_outputs$N <- N
  merged_outputs$K <- K

  # Each processed chain is relabelled to its own last draw, so the same
  # component can carry different labels in different chains. Align every
  # chain to the first before pooling anything label-dependent: the
  # permutation maximises the overlap of each chain's draws with the first
  # chain's reference labelling, holding components with labelled items in
  # place (see relabelChain()).
  K_max <- first_chain[["K_max"]]
  ref <- as.vector(processed_chains[[1]]$samples[nrow(processed_chains[[1]]$samples), ]) + 1L
  fixed <- processed_chains[[1]][["fixed"]]
  anchored <- if (is.null(fixed)) integer(0) else sort(unique(ref[fixed == 1]))
  for (ii in chain_indices[-1]) {
    ch <- processed_chains[[ii]]
    z <- ch$samples + 1L
    perm <- .hungarianComponentPermutation(
      as.vector(t(z)), rep(ref, nrow(z)), K_max, anchored
    )
    if (all(perm == seq_len(K_max))) {
      next
    }
    inv_perm <- integer(K_max)
    inv_perm[perm] <- seq_len(K_max)
    ch$samples[] <- perm[z] - 1L
    if (!is.null(ch$allocation_probability)) {
      ch$allocation_probability <- ch$allocation_probability[, inv_perm, drop = FALSE]
    }
    if (!is.null(ch$weights)) {
      ch$weights <- ch$weights[, inv_perm, drop = FALSE]
    }
    processed_chains[[ii]] <- ch
  }

  merged_outputs$weights <- do.call(rbind, lapply(processed_chains, function(x) x$weights))
  merged_outputs$concentration <- do.call(rbind, lapply(processed_chains, function(x) x$concentration))

  merged_outputs$samples <- do.call(rbind, lapply(processed_chains, function(x) x$samples))

  if (is_semisupervised) {
    .alloc_prob <- Reduce(`+`, lapply(processed_chains, function(x) x$allocation_probability)) / n_chains
    merged_outputs$allocation_probability <- .alloc_prob
    merged_outputs$prob <- apply(.alloc_prob, 1, max)
    merged_outputs$pred <- apply(.alloc_prob, 1, which.max)
  } else {
    # Allocation probabilities are not summarised for unsupervised fits: the
    # point estimate comes from the posterior similarity matrix, which does
    # not depend on the labels.
    merged_outputs$allocation_probability <- NULL
    .psm <- createSimilarityMat(merged_outputs$samples)
    merged_outputs$pred <- as.vector(minVI(.psm, merged_outputs$samples, method = "greedy"))
  }
  merged_outputs
}
