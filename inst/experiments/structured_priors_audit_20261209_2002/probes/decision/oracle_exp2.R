suppressPackageStartupMessages(library(batchmix))
stopifnot(exists("generateStructuredBatchData"))
A_true <- cbind(L = c(1, 1, 1, 0, 0), M = c(0, 0, 0, 1, 1))
res <- t(sapply(1:40, function(r) {
  set.seed(9300 + r)
  sim <- generateStructuredBatchData(n_per_batch = rep(150, 6), P = 3, class_hierarchy = A_true, node_sd = 3, class_sd = 1,
    class_weights = c(0.35, 0.25, 0.02, 0.2, 0.18), frac_known = 0.2)
  rare <- which(sim$labels == 3)
  w <- c(0.35, 0.25, 0.02, 0.2, 0.18)
  # oracle posterior with true means, shifts, unit within-class sd
  X <- sim$data
  lp <- sapply(1:5, function(k) log(w[k]) + rowSums(dnorm(X - t(sim$class_means[, k] + sim$batch_shift[, sim$batch_vec]), log = TRUE)))
  pred <- max.col(lp)
  unl <- rare[sim$fixed[rare] == 0]
  d3 <- sqrt(colSums((sim$class_means[, c(1,2,4,5)] - sim$class_means[, 3])^2))
  c(n3 = length(rare), n3_lab = sum(sim$fixed[rare]), oracle_recall = if (length(unl)) mean(pred[unl] == 3) else NA,
    nearest_dist = min(d3), oracle_overall_acc = mean(pred == sim$labels))
}))
print(summary(res))
cat("mean oracle recall", mean(res[, "oracle_recall"], na.rm = TRUE), "\n")
cat("mean n3", mean(res[,"n3"]), " mean labelled", mean(res[,"n3_lab"]), " datasets with 0 labelled", sum(res[,"n3_lab"]==0), "\n")
