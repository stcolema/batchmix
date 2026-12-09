#!/usr/bin/Rscript
#' @title Generate batch data with structured batch effects and related classes
#' @description Simulates data from the generative model behind the
#' \code{batch_info} and \code{class_hierarchy} options of
#' \code{\link{runBatchMix}}, for checking that they recover what they claim
#' to and for comparing fits with and without them.
#'
#' Batch shifts are a regression on batch-level covariates plus a residual,
#' \deqn{m_{p,b} = \sum_j Z_{bj} \alpha_{pj} + e_{p,b},\quad
#' \alpha_{pj} \sim N(0, s_{g(j)}^2),\quad e_{p,b} \sim N(0, s_e^2),}
#' with \eqn{Z} coded exactly as the sampler codes \code{batch_info} (centred
#' level indicators for factors, centred and standardised numeric
#' covariates), so the returned \code{batch_info_coef} is directly comparable
#' with the fitted one. Class means follow the hierarchy,
#' \deqn{\mu_k = \sum_j A_{kj} \nu_j + \delta_k,\quad \nu_j \sim N(0, s_\nu^2 I),}
#' with \eqn{\delta_k \sim N(0, s_c^2 I)} for a class under at least one node
#' and \eqn{N(0, s_0^2 I)} for a class directly under the root. Items are
#' drawn as \eqn{x \sim N(\mu_k + m_b, \mathrm{diag}(\sigma_{kp}^2 S_{pb}))}.
#' @param n_per_batch Number of items in each batch: one number, or one per
#' batch.
#' @param P Number of features.
#' @param batch_info A data.frame with one row per batch, as passed to
#' \code{runBatchMix()}. \code{NULL} for no covariates (shifts are then the
#' residual alone).
#' @param batch_info_effect_sd The standard deviation \eqn{s_g} of each
#' covariate's effects, in data units: one number for all covariates, or a
#' vector named by covariate.
#' @param batch_shift_sd The residual standard deviation \eqn{s_e} of the
#' shifts.
#' @param batch_scale The batch scales \eqn{S_{pb}} (each at least 1): one
#' number, or a \eqn{P \times B} matrix.
#' @param K Number of classes; taken from \code{class_hierarchy} if given.
#' @param class_hierarchy Optional \eqn{K \times J} 0/1 matrix, entry
#' \eqn{(k, j)} 1 if class \eqn{k} descends from internal node \eqn{j}
#' (ancestors included, so nested nodes are allowed).
#' @param node_sd,class_sd,root_class_sd The standard deviations
#' \eqn{s_\nu}, \eqn{s_c} and \eqn{s_0} above.
#' @param within_sd The within-class standard deviations \eqn{\sigma_{kp}}:
#' one number, or a \eqn{P \times K} matrix.
#' @param class_weights Class proportions: a \eqn{K}-vector shared by every
#' batch, or a \eqn{K \times B} matrix (columns normalised), which allows a
#' class to be rare or absent in some batches.
#' @param frac_known Proportion of items whose label is observed.
#' @return A list: \code{data} (\eqn{N \times P}), \code{corrected_data}
#' (the same items without batch effects), \code{batch_vec}, \code{labels},
#' \code{fixed}, \code{class_means} (\eqn{P \times K}), \code{node_effects}
#' (\eqn{P \times J}), \code{batch_shift} and \code{batch_scale}
#' (\eqn{P \times B}), \code{shift_centre} (\eqn{P \times B}, the covariate
#' part of the shifts), \code{batch_info_coef} (\eqn{P \times} design
#' columns), \code{batch_info_design}, and the inputs \code{batch_info} and
#' \code{class_hierarchy}.
#' @examples
#' batch_info <- data.frame(
#'   operator = c("a", "a", "b", "b", "c", "c"),
#'   buffer_age = c(1, 3, 2, 8, 5, 6)
#' )
#' A <- cbind(lymphoid = c(1, 1, 0))
#' sim <- generateStructuredBatchData(
#'   n_per_batch = 50, P = 3, batch_info = batch_info,
#'   batch_info_effect_sd = c(operator = 1, buffer_age = 0.5),
#'   class_hierarchy = A
#' )
#' dim(sim$data)
#' @export
generateStructuredBatchData <- function(n_per_batch,
                                        P,
                                        batch_info = NULL,
                                        batch_info_effect_sd = 1,
                                        batch_shift_sd = 0.25,
                                        batch_scale = 1,
                                        K = NULL,
                                        class_hierarchy = NULL,
                                        node_sd = 3,
                                        class_sd = 1,
                                        root_class_sd = 3,
                                        within_sd = 1,
                                        class_weights = NULL,
                                        frac_known = 0.2) {
  if (!is.null(class_hierarchy)) {
    class_hierarchy <- as.matrix(class_hierarchy)
    if (!all(class_hierarchy %in% c(0, 1))) {
      stop("class_hierarchy must be a 0/1 matrix.")
    }
    K <- nrow(class_hierarchy)
  }
  if (is.null(K)) {
    stop("Give K or class_hierarchy.")
  }

  B <- if (!is.null(batch_info)) nrow(batch_info) else length(n_per_batch)
  if (B < 1) {
    stop("There must be at least one batch.")
  }
  n_per_batch <- rep_len(n_per_batch, B)
  N <- sum(n_per_batch)
  batch_vec <- rep(seq_len(B), times = n_per_batch)

  # Batch shifts: covariate regression plus residual.
  shift_centre <- matrix(0, P, B)
  coef <- NULL
  Z <- NULL
  if (!is.null(batch_info)) {
    prep <- .prepareBatchInfo(batch_info, seq_len(B), B)
    Z <- prep$Z
    group <- prep$group
    covariates <- prep$covariates
    effect_sd <- if (length(batch_info_effect_sd) == 1 && is.null(names(batch_info_effect_sd))) {
      stats::setNames(rep(batch_info_effect_sd, length(covariates)), covariates)
    } else {
      batch_info_effect_sd
    }
    if (!all(covariates %in% names(effect_sd))) {
      stop("batch_info_effect_sd needs one value per covariate, named by covariate.")
    }
    sd_col <- effect_sd[covariates[group]]
    coef <- matrix(stats::rnorm(P * ncol(Z), 0, rep(sd_col, each = P)), P, ncol(Z))
    dimnames(coef) <- list(NULL, colnames(Z))
    shift_centre <- coef %*% t(Z)
  }
  batch_shift <- shift_centre + matrix(stats::rnorm(P * B, 0, batch_shift_sd), P, B)

  batch_scale <- if (length(batch_scale) == 1) matrix(batch_scale, P, B) else as.matrix(batch_scale)
  if (any(dim(batch_scale) != c(P, B)) || any(batch_scale < 1)) {
    stop("batch_scale must be one number or a P x B matrix, every entry at least 1.")
  }

  # Class means: node effects plus class deviations.
  node_effects <- NULL
  has_parent <- rep(FALSE, K)
  class_means <- matrix(0, P, K)
  if (!is.null(class_hierarchy)) {
    J <- ncol(class_hierarchy)
    node_effects <- matrix(stats::rnorm(P * J, 0, node_sd), P, J)
    colnames(node_effects) <- colnames(class_hierarchy)
    class_means <- node_effects %*% t(class_hierarchy)
    has_parent <- rowSums(class_hierarchy) > 0
  }
  dev_sd <- ifelse(has_parent, class_sd, root_class_sd)
  class_means <- class_means + matrix(stats::rnorm(P * K, 0, rep(dev_sd, each = P)), P, K)

  within_sd <- if (length(within_sd) == 1) matrix(within_sd, P, K) else as.matrix(within_sd)

  if (is.null(class_weights)) {
    class_weights <- rep(1 / K, K)
  }
  class_weights <- matrix(class_weights, nrow = K, ncol = B)
  class_weights <- sweep(class_weights, 2, colSums(class_weights), "/")

  labels <- integer(N)
  for (b in seq_len(B)) {
    idx <- which(batch_vec == b)
    labels[idx] <- sample(seq_len(K), length(idx), replace = TRUE, prob = class_weights[, b])
  }

  noise <- matrix(stats::rnorm(N * P), N, P)
  corrected <- t(class_means[, labels, drop = FALSE]) + noise * t(within_sd[, labels, drop = FALSE])
  observed <- t(class_means[, labels, drop = FALSE] + batch_shift[, batch_vec, drop = FALSE]) +
    noise * t(within_sd[, labels, drop = FALSE] * sqrt(batch_scale[, batch_vec, drop = FALSE]))

  fixed <- stats::rbinom(N, 1, frac_known)

  list(
    data = observed,
    corrected_data = corrected,
    batch_vec = batch_vec,
    labels = labels,
    fixed = fixed,
    class_means = class_means,
    node_effects = node_effects,
    batch_shift = batch_shift,
    batch_scale = batch_scale,
    shift_centre = shift_centre,
    batch_info_coef = coef,
    batch_info_design = Z,
    batch_info = batch_info,
    class_hierarchy = class_hierarchy
  )
}
