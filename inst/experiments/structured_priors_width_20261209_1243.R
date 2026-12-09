# Does the translation move and/or a half-normal prior on the shift standard
# deviation fix the over-wide predictions for a new batch seen in
# structured_priors_20261209_0658 (experiment 1)?
#
# Same design as that experiment: eight batches of 100 items, P = 3, K = 3;
# fit on batches 1-7, predict batch 8 from its covariates alone. Truth either
# has covariate effects (operator sd 1.5, buffer_age sd 0.5, residual sd 0.2)
# or none (residual sd 1). Scored on the predicted location of each class in
# batch 8 (mu_k + m_new): RMSE of the posterior median, coverage and width of
# the central 90% interval, and the posterior median of the shift standard
# deviation against the sample standard deviation of the true residual shifts.
#
# Arms (all with and without batch_info): the default sampler and prior; the
# translation move alone; the translation move with the half-normal prior at
# scale 0.5. The scale 0.5 was fixed before this was run (it matches
# batch_info_scale); 0.25 and 1 are a sensitivity check, not a search.
#
# This is a rerun of structured_priors_width_20261209_1211.R after one fit of
# that run (hn1, with batch_info and signal) failed: under the half-normal
# prior the covariate effects locked to the shifts and lambda_2 fell below
# 1e-16. The covariate effects are now drawn with the shifts integrated out
# (see sampleShiftsCollapsed() in src/mvnSampler.cpp). Design, seeds and
# arms are unchanged.
suppressPackageStartupMessages({library(batchmix); library(parallel)})
n_iter <- 3000L; thin <- 10L; burn <- 1000L; n_rep <- 40L

arms <- list(
  default = list(tr = FALSE, hn = NULL),
  translate = list(tr = TRUE, hn = NULL),
  hn0.5 = list(tr = TRUE, hn = 0.5),
  hn0.25 = list(tr = TRUE, hn = 0.25),
  hn1 = list(tr = TRUE, hn = 1)
)

one <- function(job) {
  set.seed(job$seed)
  bi <- data.frame(
    operator = factor(c("a", "a", "b", "b", "c", "c", "a", "b")),
    machine = factor(c("m1", "m2", "m1", "m2", "m1", "m2", "m2", "m1")),
    buffer_age = c(1, 3, 2, 8, 5, 6, 4, 7)
  )
  eff <- if (job$signal) c(operator = 1.5, machine = 0, buffer_age = 0.5) else c(operator = 0, machine = 0, buffer_age = 0)
  resid_sd <- if (job$signal) 0.2 else 1
  sim <- generateStructuredBatchData(
    n_per_batch = 100, P = 3, batch_info = bi, batch_info_effect_sd = eff,
    batch_shift_sd = resid_sd, K = 3, root_class_sd = 3, frac_known = 0.2
  )
  tr <- sim$batch_vec <= 7
  arm <- arms[[job$arm]]
  set.seed(job$seed + 1e5)
  fit <- runBatchMix(sim$data[tr, ],
    n_iter = n_iter, thin = thin, batch_vec = sim$batch_vec[tr], type = "MVN",
    initial_labels = sim$labels[tr], fixed = sim$fixed[tr], K_max = 3,
    batch_info = if (job$use_info) bi[1:7, ] else NULL,
    shift_sd_prior_scale = arm$hn, control = batchmixControl(translate_locations = arm$tr),
    verbose = FALSE
  )
  pc <- processMCMCChain(fit, burn)
  pr <- predictNewBatch(pc, sim$data[tr, ], sim$batch_vec[tr],
    new_batch_info = if (job$use_info) bi[8, , drop = FALSE] else NULL
  )
  err <- cover <- width <- NULL
  for (k in 1:3) {
    d <- pc$means[, k, ] + pr$shift_draws
    truth <- sim$class_means[, k] + sim$batch_shift[, 8]
    q <- apply(d, 1, stats::quantile, c(0.05, 0.5, 0.95))
    err <- c(err, q[2, ] - truth)
    cover <- c(cover, truth >= q[1, ] & truth <= q[3, ])
    width <- c(width, q[3, ] - q[1, ])
  }
  delta_2 <- mean(diag(stats::cov(sim$data[tr, ])))
  true_resid <- sim$batch_shift[, 1:7] - sim$shift_centre[, 1:7]
  c(
    rmse = sqrt(mean(err^2)), coverage = mean(cover), width = mean(width),
    shift_sd = stats::median(sqrt(delta_2 * pc$lambda_2)),
    true_resid_sd = sqrt(mean(true_resid^2))
  )
}

g <- expand.grid(rep = seq_len(n_rep), arm = names(arms), use_info = c(TRUE, FALSE), signal = c(TRUE, FALSE),
  stringsAsFactors = FALSE)
jobs <- lapply(seq_len(nrow(g)), function(i) c(as.list(g[i, ]), seed = 9100 + g$rep[i]))
res <- mclapply(jobs, function(j) try(one(j)), mc.cores = 4)
ok <- !vapply(res, inherits, TRUE, "try-error")
if (any(!ok)) print(res[!ok][1])
cat("failed fits:", sum(!ok), "\n")
d <- do.call(rbind, lapply(which(ok), function(i) {
  j <- jobs[[i]]; j$seed <- NULL; data.frame(j, t(res[[i]]))
}))
d$arm <- factor(d$arm, names(arms))
print(aggregate(cbind(rmse, coverage, width, shift_sd, true_resid_sd) ~ arm + use_info + signal, d, mean), digits = 3)

# Paired differences against the default arm (same data in every arm).
base <- d[d$arm == "default", c("rep", "use_info", "signal", "rmse", "width")]
m <- merge(d[d$arm != "default", ], base, by = c("rep", "use_info", "signal"), suffixes = c("", ".default"))
m$d_rmse <- m$rmse - m$rmse.default
m$d_width <- m$width - m$width.default
cat("\nPaired differences against the default arm: mean (sd) over datasets\n")
print(aggregate(cbind(d_rmse, d_width) ~ arm + use_info + signal, m,
  function(x) sprintf("%.3f (%.3f)", mean(x), stats::sd(x))))
write.csv(d, "structured_priors_width_20261209_1243_results.csv", row.names = FALSE)
cat("DONE\n")
