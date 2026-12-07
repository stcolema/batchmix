# v6: the same datasets as v5 (same seeds) with ESS (K = 2) instead of the
# Polya-gamma update, for the Matern and rw2 cells at 100 items per batch where
# v5 gave small p-values, to see whether they come from the sampler or the design.
# v5: SBC of the Polya-gamma update of the K = 2 logits (all three kernels,
# default Inverse-Gamma hyperpriors). Based on v3:
# v3: SBC of the split-level ESS (kernels rw1 and rw2 only, ESS with the
# level/slope updated separately from the rest of the process). Based on v2:
# v2 of the SBC script: longer chains, heavier thinning, and (for the random
# walk) a window tuned per replicate from a pilot run to an acceptance rate
# nearest 0.234, as fitBatchMix() does. Run on the cells that v1 flagged.
# Simulation-based calibration (Talts et al., 2018; Cook, Gelman & Rubin, 2006)
# of the GP batch-weight block: hyperparameter updates, logit updates (random
# walk or ESS), the common-shift Gibbs step and the intercept Gibbs step, with
# the cluster labels (counts) simulated from the weights, so the target is the
# model's own posterior. Quantities ranked: tau2, the length scale (Matern
# only) and the identified logit differences d_b = eta_b1 - eta_b2.
suppressPackageStartupMessages({library(batchmix); library(parallel)})
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 250L
K <- 2L; B <- 8L; n_iter <- 21000L; burn <- 1000L; thin <- 200L
set.seed(11); x <- sort(runif(B)); x <- (x - min(x)) / diff(range(x))  # irregular, on [0, 1]
rinvgamma <- function(n, a, b) 1 / rgamma(n, shape = a, rate = b)

sbc_one <- function(rep_id, kt, use_ess, n_per, level_sd = 10) {
  set.seed(1000 * kt + 100 * use_ess + rep_id + 7 * n_per)
  pri <- batchmix:::gpWeightChainData(rep(0:(K - 1), length.out = B * n_per)[1:(B * n_per)],
    rep(0:(B - 1), each = n_per), K, B, 1L, x, kt, 1, 0.3, level_sd, 0.2, FALSE, TRUE, 0.3)
  tau2 <- rinvgamma(1, pri$gp_tau2_prior_shape, pri$gp_tau2_prior_rate)
  ell <- if (kt == 0L) rinvgamma(1, pri$gp_length_scale_prior_shape, pri$gp_length_scale_prior_rate) else 1
  jit <- if (kt == 0L) max(1e-6, tau2 * 1e-4) else 1e-6
  S <- batchmix:::gpKernelMatrix(x, kt, tau2, ell, jit, level_sd^2, level_sd^2)
  Lc <- t(chol(S))
  beta <- if (kt == 0L) { b <- rnorm(K, 0, level_sd); b - mean(b) } else rep(0, K)
  eta <- sapply(seq_len(K), function(k) beta[k] + Lc %*% rnorm(B))
  w <- exp(eta) / rowSums(exp(eta))
  labels <- unlist(lapply(seq_len(B), function(b) sample(0:(K - 1), n_per, TRUE, w[b, ])))
  batch <- rep(0:(B - 1), each = n_per)
  pw <- 0.2
  if (!use_ess) {
    acc <- sapply(c(0.05, 0.1, 0.2, 0.4, 0.8, 1.5), function(w) batchmix:::gpWeightChainData(as.integer(labels),
      as.integer(batch), K, B, 800L, x, kt, 1, 0.3, level_sd, w, FALSE, FALSE)$eta_count[1] / 800)
    pw <- c(0.05, 0.1, 0.2, 0.4, 0.8, 1.5)[which.min(abs(acc - 0.234))]
  }
  o <- batchmix:::gpWeightChainData(as.integer(labels), as.integer(batch), K, B, n_iter, x, kt,
    1, 0.3, level_sd, pw, TRUE, TRUE, if (kt == 0L) 0.3 else 0.5, TRUE, 0, FALSE)
  keep <- seq(burn + thin, n_iter, by = thin)
  d_true <- eta[, 1] - eta[, 2]
  d_draw <- o$eta[, 1, keep] - o$eta[, 2, keep]
  rk <- c(tau2 = sum(o$gp_tau2[keep] < tau2),
          length = if (kt == 0L) sum(o$gp_length_scale[keep] < ell) else NA,
          setNames(rowSums(d_draw < d_true), paste0("d", seq_len(B))))
  c(rk, acc = o$gp_hyperparameter_count / n_iter, nd = length(keep))
}

res <- list()
for (kt in c(0L, 2L)) for (ess in TRUE) for (n_per in 100L) {
  r <- do.call(rbind, mclapply(seq_len(reps), sbc_one, kt = kt, use_ess = ess, n_per = n_per, mc.cores = 4))
  nd <- r[1, "nd"]
  bins <- function(v) { v <- v[!is.na(v)]; if (!length(v)) return(NA_real_)
    tab <- tabulate(floor(v * 10 / (nd + 1)) + 1, 10); chisq.test(tab)$p.value }
  q <- colnames(r)[!(colnames(r) %in% c("acc", "nd"))]
  pv <- sapply(q, function(n) bins(r[, n]))
  res[[length(res) + 1]] <- data.frame(kernel = c("matern", "rw1", "rw2")[kt + 1],
    sampler = "ess_k2", n_per = n_per, reps = reps,
    p_tau2 = pv["tau2"], p_length = pv["length"], p_d_min = min(pv[grepl("^d", names(pv))]),
    p_d_median = median(pv[grepl("^d", names(pv))]), hyper_accept = mean(r[, "acc"]))
  print(tail(res, 1)[[1]], row.names = FALSE, digits = 3)
  saveRDS(r, sprintf("gp_sbc6_essk2_ranks_%s_%s_%d.rds", c("matern", "rw1", "rw2")[kt + 1], if (ess) "ess" else "rw", n_per))
}
out <- do.call(rbind, res); rownames(out) <- NULL
write.csv(out, "gp_sbc6_essk2_20261207_0930_results.csv", row.names = FALSE); cat("DONE\n")
