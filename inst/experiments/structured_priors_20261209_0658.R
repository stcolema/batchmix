# Do batch covariates and a class hierarchy improve the fit where they are
# meant to, and what do they cost where they carry no information?
# Data from generateStructuredBatchData(), MVN fits, 40 datasets per cell.
#
# Experiment 1 (batch_info, held-out batch). Eight batches of 100 items,
# P = 3, K = 3 classes; batch covariates operator (3 levels), machine (2) and
# buffer_age (numeric). Truth either has covariate effects (operator sd 1.5,
# buffer_age sd 0.5, residual sd 0.2) or none (residual sd 1, roughly the same
# total shift variance). Fit on batches 1-7 with and without batch_info, then
# predict batch 8 from its covariates alone (no X_new). Score: the predicted
# location of each class in batch 8, mu_k + m_new, which is identified (the
# shift alone is not): RMSE of its posterior median against the truth,
# coverage of the central 90% interval, and the mean interval width.
#
# Experiment 2 (class_hierarchy, rare class). Six batches of 150 items, P = 3,
# K = 5 classes in two lineages, {1, 2, 3} and {4, 5}; class 3 has weight 0.02
# (about 18 items). Fits: no hierarchy, the true one, and a wrong one (class 3
# placed in the other lineage). Score: RMSE of the posterior median location
# of class 3 in each batch, mu_3 + m_b, against the truth; and recall of
# class 3 among its unlabelled items (posterior allocation, mode).
suppressPackageStartupMessages({library(batchmix); library(parallel)})
n_iter <- 3000L; thin <- 10L; burn <- 1000L; n_rep <- 40L

loc_draws <- function(pc, k, shift_draws) pc$means[, k, ] + shift_draws # P x draws

exp1 <- function(job) {
  set.seed(job$seed)
  bi <- data.frame(
    operator = factor(c("a", "a", "b", "b", "c", "c", "a", "b")),
    machine = factor(c("m1", "m2", "m1", "m2", "m1", "m2", "m2", "m1")),
    buffer_age = c(1, 3, 2, 8, 5, 6, 4, 7)
  )
  eff <- if (job$signal) c(operator = 1.5, machine = 0, buffer_age = 0.5) else c(operator = 0, machine = 0, buffer_age = 0)
  sim <- generateStructuredBatchData(
    n_per_batch = 100, P = 3, batch_info = bi, batch_info_effect_sd = eff,
    batch_shift_sd = if (job$signal) 0.2 else 1, K = 3, root_class_sd = 3, frac_known = 0.2
  )
  tr <- sim$batch_vec <= 7
  fit <- runBatchMix(sim$data[tr, ],
    n_iter = n_iter, thin = thin, batch_vec = sim$batch_vec[tr], type = "MVN",
    initial_labels = sim$labels[tr], fixed = sim$fixed[tr], K_max = 3,
    batch_info = if (job$use_info) bi[1:7, ] else NULL, verbose = FALSE
  )
  pc <- processMCMCChain(fit, burn)
  pr <- predictNewBatch(pc, sim$data[tr, ], sim$batch_vec[tr],
    new_batch_info = if (job$use_info) bi[8, , drop = FALSE] else NULL
  )
  err <- cover <- width <- NULL
  for (k in 1:3) {
    d <- loc_draws(pc, k, pr$shift_draws)
    truth <- sim$class_means[, k] + sim$batch_shift[, 8]
    q <- apply(d, 1, stats::quantile, c(0.05, 0.5, 0.95))
    err <- c(err, q[2, ] - truth)
    cover <- c(cover, truth >= q[1, ] & truth <= q[3, ])
    width <- c(width, q[3, ] - q[1, ])
  }
  c(rmse = sqrt(mean(err^2)), coverage = mean(cover), width = mean(width))
}

exp2 <- function(job) {
  set.seed(job$seed)
  A_true <- cbind(L = c(1, 1, 1, 0, 0), M = c(0, 0, 0, 1, 1))
  sim <- generateStructuredBatchData(
    n_per_batch = rep(150, 6), P = 3, class_hierarchy = A_true, node_sd = 3, class_sd = 1,
    class_weights = c(0.35, 0.25, 0.02, 0.2, 0.18), frac_known = 0.2
  )
  # The hierarchy needs every class under a node to have labelled items.
  rare <- which(sim$labels == 3)
  if (length(rare) < 2) return(c(rmse = NA, recall = NA))
  if (!any(sim$fixed[rare] == 1)) sim$fixed[rare[1]] <- 1
  A_fit <- switch(job$arm,
    none = NULL,
    true = A_true,
    wrong = cbind(L = c(1, 1, 0, 0, 0), M = c(0, 0, 1, 1, 1))
  )
  init <- sim$labels
  init[sim$fixed == 0] <- sample(1:5, sum(sim$fixed == 0), TRUE)
  fit <- runBatchMix(sim$data,
    n_iter = n_iter, thin = thin, batch_vec = sim$batch_vec, type = "MVN",
    initial_labels = init, fixed = sim$fixed, K_max = 5,
    class_hierarchy = A_fit, verbose = FALSE
  )
  pc <- processMCMCChain(fit, burn)
  err <- unlist(lapply(seq_len(ncol(sim$batch_shift)), function(b) {
    d <- loc_draws(pc, 3, pc$batch_shift[, b, ])
    apply(d, 1, stats::median) - (sim$class_means[, 3] + sim$batch_shift[, b])
  }))
  unl <- rare[sim$fixed[rare] == 0]
  c(rmse = sqrt(mean(err^2)), recall = if (length(unl)) mean(pc$pred[unl] == 3) else NA)
}

g1 <- expand.grid(rep = seq_len(n_rep), use_info = c(TRUE, FALSE), signal = c(TRUE, FALSE))
jobs1 <- lapply(seq_len(nrow(g1)), function(i)
  list(signal = g1$signal[i], use_info = g1$use_info[i], rep = g1$rep[i], seed = 9100 + g1$rep[i]))
jobs2 <- do.call(c, lapply(c("none", "true", "wrong"), function(a)
  lapply(seq_len(n_rep), function(r) list(arm = a, rep = r, seed = 9300 + r))))

run <- function(jobs, f) {
  res <- mclapply(jobs, function(j) try(f(j)), mc.cores = 4)
  ok <- !vapply(res, inherits, TRUE, "try-error")
  if (any(!ok)) print(res[!ok][1])
  cat("failed fits:", sum(!ok), "\n")
  do.call(rbind, lapply(which(ok), function(i) {
    j <- jobs[[i]]; j$seed <- NULL; data.frame(j, t(res[[i]]))
  }))
}

# The same seeds in both arms of a cell, so the comparisons are paired.
d1 <- run(jobs1, exp1)
print(aggregate(cbind(rmse, coverage, width) ~ signal + use_info, d1, mean), digits = 3)
w1 <- reshape(d1[, c("signal", "use_info", "rep", "rmse")], idvar = c("signal", "rep"), timevar = "use_info", direction = "wide")
cat("Paired RMSE difference (with - without batch_info), mean and sd over datasets:\n")
print(aggregate(I(rmse.TRUE - rmse.FALSE) ~ signal, w1, function(x) c(mean = mean(x), sd = sd(x))), digits = 3)
write.csv(d1, "structured_priors_20261209_0658_exp1.csv", row.names = FALSE)

d2 <- run(jobs2, exp2)
print(aggregate(cbind(rmse, recall) ~ arm, d2, mean, na.action = na.pass), digits = 3)
w2 <- reshape(d2[, c("arm", "rep", "rmse")], idvar = "rep", timevar = "arm", direction = "wide")
cat("Paired RMSE difference against no hierarchy, mean and sd over datasets:\n")
print(c(true = mean(w2$rmse.true - w2$rmse.none, na.rm = TRUE), sd = sd(w2$rmse.true - w2$rmse.none, na.rm = TRUE),
        wrong = mean(w2$rmse.wrong - w2$rmse.none, na.rm = TRUE), sd = sd(w2$rmse.wrong - w2$rmse.none, na.rm = TRUE)), digits = 3)
write.csv(d2, "structured_priors_20261209_0658_exp2.csv", row.names = FALSE)
cat("DONE\n")
