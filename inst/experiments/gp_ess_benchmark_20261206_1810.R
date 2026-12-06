# Benchmark: elliptical slice sampling (ESS) vs the prior-preconditioned block
# random walk (RW) for the GP batch-weight logits, labels held fixed.
#
# Target: the conditional posterior of the K x B logits given the cluster
# counts. Efficiency: bulk ESS (posterior::ess_bulk) of the level-free logit
# difference d_b = eta_{b,1} - eta_{b,2}, minimum over batches, per second and
# per sweep. RW is given its best window from a grid (generous to RW).
# Correctness: ESS and RW means/sds of d must agree within Monte Carlo error.
suppressPackageStartupMessages({library(batchmix); library(posterior)})

kern <- c(matern = 0L, rw1 = 1L, rw2 = 2L)
K <- 3L
n_iter <- 20000L; burn <- 2000L
windows <- c(0.05, 0.1, 0.2, 0.4, 0.8, 1.5)

sim_labels <- function(B, n_per, seed) {
  set.seed(seed)
  x <- seq(0, 1, length.out = B)
  eta <- cbind(0, sin(2 * pi * x), -x)           # smooth true logits
  w <- exp(eta) / rowSums(exp(eta))
  batch <- rep(seq_len(B) - 1L, each = n_per)
  lab <- unlist(lapply(seq_len(B), function(b) sample(0:(K - 1), n_per, TRUE, w[b, ])))
  list(x = x, labels = as.integer(lab), batch = as.integer(batch))
}

run <- function(d, kt, use_ess, pw, seed) {
  set.seed(seed)
  B <- length(d$x)
  tm <- system.time(out <- batchmix:::gpWeightChainData(d$labels, d$batch, K, B, n_iter,
    d$x, kt, tau2 = if (kt == 0L) 4 else if (kt == 1L) 20 else 1500, length_scale = 0.3,
    level_sd = 10, eta_pw = pw, use_ess = use_ess))[["elapsed"]]
  dd <- out$eta[, 1, (burn + 1):n_iter] - out$eta[, 2, (burn + 1):n_iter]
  ess <- apply(dd, 1, function(z) ess_bulk(z))
  list(sec = tm, ess_min = min(ess), mean = rowMeans(dd), sd = apply(dd, 1, sd),
       rate = if (use_ess) NA else out$eta_count[1] / n_iter)
}

res <- list()
for (kn in names(kern)) for (B in c(6L, 15L, 30L)) for (n_per in c(20L, 500L)) {
  d <- sim_labels(B, n_per, seed = 1)
  kt <- kern[[kn]]
  ess <- run(d, kt, TRUE, 0, 11)
  rw <- lapply(windows, function(w) run(d, kt, FALSE, w, 12))
  eff <- vapply(rw, function(r) r$ess_min / r$sec, 0)
  best <- which.max(eff)
  r <- rw[[best]]
  res[[length(res) + 1]] <- data.frame(
    kernel = kn, B = B, n_per_batch = n_per,
    ess_per_sec = ess$ess_min / ess$sec, rw_per_sec = eff[best],
    ess_per_sweep = ess$ess_min / (n_iter - burn), rw_per_sweep = r$ess_min / (n_iter - burn),
    rw_window = windows[best], rw_accept = r$rate,
    ratio_per_sec = (ess$ess_min / ess$sec) / eff[best],
    max_abs_mean_diff = max(abs(ess$mean - r$mean)),
    max_sd_ratio_dev = max(abs(ess$sd / r$sd - 1)))
  print(tail(res, 1)[[1]], digits = 3, row.names = FALSE)
}
res <- do.call(rbind, res)
write.csv(res, "gp_ess_benchmark_20261206_1810_results.csv", row.names = FALSE)
