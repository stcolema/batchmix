# Benchmark v3 (clean rebuild; v2 may have used stale objects after the merge): elliptical slice sampling (ESS) vs the prior-preconditioned
# block random walk (RW) for the GP batch-weight logits, labels held fixed,
# run on the merged (refactored) sampler. Three independent seeds, one per
# worker. Metric: bulk ESS (posterior::ess_bulk) of d_b = eta_{b,1} - eta_{b,2},
# minimum over batches, per second and per sweep. RW takes its best window from
# a grid on each seed (slightly favourable to RW). Cells where either sampler
# has min bulk ESS < 100 are flagged: their ratios are not trustworthy.
suppressPackageStartupMessages({library(batchmix); library(posterior); library(parallel)})
kern <- c(matern = 0L, rw1 = 1L, rw2 = 2L)
K <- 3L; n_iter <- 20000L; burn <- 2000L
windows <- c(0.05, 0.1, 0.2, 0.4, 0.8, 1.5)
tau2_for <- c(4, 20, 1500)

sim_labels <- function(B, n_per, seed) {
  set.seed(seed)
  x <- seq(0, 1, length.out = B)
  eta <- cbind(0, sin(2 * pi * x), -x)
  w <- exp(eta) / rowSums(exp(eta))
  list(x = x, batch = as.integer(rep(seq_len(B) - 1L, each = n_per)),
       labels = as.integer(unlist(lapply(seq_len(B), function(b) sample(0:(K - 1), n_per, TRUE, w[b, ])))))
}
run <- function(d, kt, use_ess, pw, seed) {
  set.seed(seed); B <- length(d$x)
  tm <- system.time(out <- batchmix:::gpWeightChainData(d$labels, d$batch, K, B, n_iter, d$x, kt,
    tau2_for[kt + 1], 0.3, 10, pw, use_ess))[["elapsed"]]
  dd <- out$eta[, 1, (burn + 1):n_iter] - out$eta[, 2, (burn + 1):n_iter]
  list(sec = tm, ess = min(apply(dd, 1, ess_bulk)))
}
one_seed <- function(s) {
  res <- list()
  for (kn in names(kern)) for (B in c(6L, 15L, 30L)) for (n_per in c(20L, 500L)) {
    d <- sim_labels(B, n_per, seed = 1)       # same data every seed; seeds vary the chains
    kt <- kern[[kn]]
    e <- run(d, kt, TRUE, 0, 100 + s)
    rw <- lapply(windows, function(w) run(d, kt, FALSE, w, 200 + s))
    eff <- vapply(rw, function(r) r$ess / r$sec, 0); bi <- which.max(eff)
    res[[length(res) + 1]] <- data.frame(seed = s, kernel = kn, B = B, n_per_batch = n_per,
      ess_ess = e$ess, ess_sec = e$ess / e$sec, rw_ess = rw[[bi]]$ess, rw_sec = eff[bi],
      rw_window = windows[bi], ratio = (e$ess / e$sec) / eff[bi])
  }
  do.call(rbind, res)
}
res <- do.call(rbind, mclapply(1:3, one_seed, mc.cores = 3))
write.csv(res, "gp_ess_benchmark_v3_20261206_2231_results.csv", row.names = FALSE)
cat("DONE\n")
