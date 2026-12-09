# Does the translation move still mix the non-identified common level when a
# class hierarchy (tight kappa_h) is used? The move shifts mu_k and m_b but
# not the node effects nu, so a tight hierarchy prior may freeze it.
suppressPackageStartupMessages({library(batchmix); library(coda)})
A <- cbind(L = c(1, 1, 1, 0, 0), M = c(0, 0, 0, 1, 1))
res <- list()
for (r in 1:5) for (arm in c("flat", "hier")) {
  set.seed(4400 + r)
  sim <- generateStructuredBatchData(n_per_batch = rep(150, 6), P = 3, class_hierarchy = A, node_sd = 3, class_sd = 1,
    class_weights = c(.3, .25, .1, .2, .15), frac_known = 0.2)
  set.seed(4400 + r + 1e5)
  fit <- runBatchMix(sim$data, n_iter = 5000, thin = 5, batch_vec = sim$batch_vec, type = "MVN",
    initial_labels = sim$labels, fixed = sim$fixed, K_max = 5, class_hierarchy = if (arm == "hier") A else NULL,
    shift_sd_prior_scale = 0.5, control = batchmixControl(translate_locations = TRUE), verbose = FALSE)
  pc <- processMCMCChain(fit, 1000)
  level <- apply(pc$batch_shift[1, , ], 2, mean)
  mu11 <- pc$means[1, 1, ]
  loc11 <- pc$means[1, 1, ] + pc$batch_shift[1, 1, ]
  kap <- if (arm == "hier") median(pc$hierarchy_kappa) else NA
  res[[length(res) + 1]] <- data.frame(rep = r, arm = arm, n = length(level),
    ess_level = effectiveSize(level), ess_mu11 = effectiveSize(mu11), ess_loc11 = effectiveSize(loc11),
    ess_lambda = effectiveSize(pc$lambda_2), kappa_h = kap)
}
d <- do.call(rbind, res); print(d, digits = 3)
print(aggregate(cbind(ess_level, ess_mu11, ess_loc11, ess_lambda) ~ arm, d, median))
write.csv(d, "probe_hier_ess_results.csv", row.names = FALSE)
cat("DONE\n")
