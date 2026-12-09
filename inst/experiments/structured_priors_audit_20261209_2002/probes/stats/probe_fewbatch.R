# Few batches: train on 3 batches, predict the 4th (no covariates).
# Prior on the shift scale: IG(3,1) (default) or half-normal with scale
# 0.1, 0.5, 2; all with the translation move. Residual shift sd 0.2 or 1.
suppressPackageStartupMessages(library(batchmix))
args <- commandArgs(TRUE); n_rep <- as.integer(args[1]); out <- args[2]
P <- 3; K <- 3
one <- function(hn, sd_shift, seed) {
  set.seed(seed)
  sim <- generateStructuredBatchData(n_per_batch = rep(150, 4), P = P, batch_shift_sd = sd_shift, K = K,
    root_class_sd = 3, frac_known = 0.2)
  tr <- sim$batch_vec <= 3
  set.seed(seed + 1e5)
  fit <- runBatchMix(sim$data[tr, ], n_iter = 3000, thin = 10, batch_vec = sim$batch_vec[tr], type = "MVN",
    initial_labels = sim$labels[tr], fixed = sim$fixed[tr], K_max = K,
    shift_sd_prior_scale = if (hn > 0) hn else NULL,
    control = batchmixControl(translate_locations = TRUE), verbose = FALSE)
  pc <- processMCMCChain(fit, 1000)
  pr <- predictNewBatch(pc, sim$data[tr, ], sim$batch_vec[tr])
  err <- cover <- width <- NULL
  for (k in 1:K) {
    d <- pc$means[, k, ] + pr$shift_draws
    truth <- sim$class_means[, k] + sim$batch_shift[, 4]
    q <- apply(d, 1, quantile, c(.05, .5, .95))
    err <- c(err, q[2, ] - truth); cover <- c(cover, truth >= q[1, ] & truth <= q[3, ]); width <- c(width, q[3, ] - q[1, ])
  }
  delta_2 <- mean(diag(cov(sim$data[tr, ])))
  c(rmse = sqrt(mean(err^2)), coverage = mean(cover), width = mean(width),
    shift_sd = median(sqrt(delta_2 * pc$lambda_2)), delta = sqrt(delta_2))
}
res <- list()
for (s in c(0.2, 1)) for (hn in c(0, 0.1, 0.5, 2)) for (r in seq_len(n_rep)) {
  v <- try(one(hn, s, 6600 + r), silent = TRUE)
  if (inherits(v, "try-error")) { cat("FAIL", hn, s, r, v, "\n"); next }
  res[[length(res) + 1]] <- data.frame(sd_shift = s, prior = ifelse(hn == 0, "IG(3,1)", paste0("HN", hn)), rep = r, t(v))
}
d <- do.call(rbind, res); write.csv(d, out, row.names = FALSE)
print(aggregate(cbind(rmse, coverage, width, shift_sd, delta) ~ prior + sd_shift, d, mean), digits = 3)
cat("DONE\n")
