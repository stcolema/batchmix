# Internal: the long data.frame behind getSampledBatchShift(),
# getSampledBatchScale() and getSampledClusterMeans(). `sampled` is a
# P x G x n_saved array (G batches or clusters). Each saved draw is flattened
# column-major, so feature p of group g is column (g - 1) * P + p; the names
# are built in that order. They are `prefix` followed by g and p
# ("M_12" is batch 1, feature 2); when either index reaches 10 the two are
# separated by "_" ("M_1_12"), since "M_112" could be either.
.sampledArrayLong <- function(sampled, G, P, n_iter, thin, prefix, group_column) {
  if (floor(n_iter / thin) != dim(sampled)[3]) {
    stop("The ratio of n_iter to thin does not match the number of samples present.")
  }

  sample_df <- data.frame(t(apply(sampled, 3L, rbind)))

  col_inds <- seq_len(P)
  group_inds <- seq_len(G)
  sep <- if (max(G, P) >= 10) "_" else ""
  colnames(sample_df) <- paste0(
    prefix,
    rep(group_inds, each = P), sep, rep(col_inds, times = G)
  )

  sample_df$Iteration <- seq(1, n_iter / thin) * thin

  long_df <- tidyr::pivot_longer(sample_df, tidyr::starts_with(prefix))
  long_df$Dimension <- rep(col_inds, nrow(long_df) / P)
  long_df[[group_column]] <- rep(group_inds, nrow(long_df) / (G * P), each = P)
  long_df
}
