#!/usr/bin/Rscript
#' @title Get sampled batch shift
#' @description Given an array of sampled batch mean shifts from the
#' ``mixtureModel`` function, acquire a tidy version ready for ``ggplot2`` use.
#' @param sampled_batch_shift A 3D array of sampled batch mean shifts.
#' @param B The number of batches present. Defaults to the number of columns in
#' the batch mean matrix from the first sample.
#' @param P The dimension of the batch mean shifts. Defaults to the number of
#' rows in the batch mean matrix from the first sample.
#' @param n_iter The number of iterations run. Defaults to the number of slices in
#' the sampled batch mean array.
#' @param thin The thinning factor of the sampler. Defaults to 1.
#' @return A data.frame of three columns; the parameter, the sampled value and the iteration.
#' @export
#' @examples
#'
#' # Data in matrix format
#' X <- matrix(c(rnorm(100, 0, 1), rnorm(100, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' # Observed batches represented by integers
#' batch_vec <- sample(seq(1, 5), size = 100, replace = TRUE)
#'
#' # MCMC iterations (this is too low for real use)
#' n_iter <- 100
#' thin <- 5
#'
#' # MCMC samples
#' samples <- runBatchMix(X, n_iter, thin, batch_vec, "MVN")
#'
#' batch_shift_df <- getSampledBatchShift(samples$batch_shift,
#'   n_iter = n_iter,
#'   thin = thin
#' )
#'
#' @importFrom tidyr pivot_longer contains
getSampledBatchShift <- function(sampled_batch_shift,
                                 B = dim(sampled_batch_shift)[2],
                                 P = dim(sampled_batch_shift)[1],
                                 n_iter = dim(sampled_batch_shift)[3],
                                 thin = 1) {
  .sampledArrayLong(sampled_batch_shift, B, P, n_iter, thin, "M_", "Batch")
}
