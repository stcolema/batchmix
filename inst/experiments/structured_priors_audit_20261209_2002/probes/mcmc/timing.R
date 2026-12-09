suppressPackageStartupMessages(library(batchmix))
set.seed(1)
Ps <- as.integer(strsplit(commandArgs(TRUE)[1], ",")[[1]]); n_iter <- 100L
B <- 8; K <- 4
bi <- data.frame(lot = factor(rep(c("a","b","c","d"), 2)), op = factor(rep(c("x","y"), each = 4)), age = c(1,3,2,8,5,6,4,7))
A <- cbind(n1 = c(1, 1, 0, 0), n2 = c(0, 0, 1, 1), n3 = c(1, 1, 1, 0))
res <- NULL
for (P in Ps) {
  sim <- generateStructuredBatchData(n_per_batch = 60, P = P, batch_info = bi,
    batch_info_effect_sd = c(lot = 1, op = 0.5, age = 0.3), batch_shift_sd = 0.3, K = K, root_class_sd = 3, frac_known = 0.3)
  arms <- list(
    plain = list(),
    translate = list(control = batchmixControl(translate_locations = TRUE)),
    info_ig = list(batch_info = bi),
    info_hn = list(batch_info = bi, shift_sd_prior_scale = 0.5),
    hier = list(class_hierarchy = A),
    all = list(batch_info = bi, shift_sd_prior_scale = 0.5, class_hierarchy = A, control = batchmixControl(translate_locations = TRUE)))
  for (a in names(arms)) {
    args <- c(list(sim$data, n_iter, 10, sim$batch_vec, "MVN", initial_labels = sim$labels, fixed = sim$fixed, K_max = K, verbose = FALSE), arms[[a]])
    t <- system.time(do.call(runBatchMix, args))[["elapsed"]]
    res <- rbind(res, data.frame(P = P, arm = a, ms_per_sweep = 1000 * t / n_iter))
    cat(P, a, round(1000 * t / n_iter, 2), "\n")
  }
}
print(reshape(res, idvar = "P", timevar = "arm", direction = "wide"), digits = 3)
