# Polya-gamma update (K = 2) against ESS (with the level/slope split) for the GP
# batch-weight logits. Epidemic truth, B = 12, ~80 items per batch, labels known,
# hyperparameters sampled; median over 12 datasets of the minimum bulk ESS of the
# per-batch proportions (6000 retained draws) and ESS per second.
# Based on gp_split_level_mixing_20261207_0300.R.
suppressPackageStartupMessages({library(batchmix); library(posterior); library(parallel)})
B <- 12L; n_iter <- 8000L; burn <- 2000L
prevalence <- function(t) ifelse(t < 6, 0.05, ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
  ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6, ifelse(t < 18, 0.15,
  ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)))))
kern <- c(matern32 = 0L, rw1 = 1L, rw2 = 2L)
init <- list(matern32 = list(tau2 = 1, ell = -1, pw = 0.3), rw1 = list(tau2 = 20 / 3, ell = 1, pw = 0.5),
             rw2 = list(tau2 = 500, ell = 1, pw = 0.5))
one <- function(r) {
  set.seed(900 + r)
  tt <- sort(round(runif(B, 0, 24), 1)); nb <- pmax(5L, rpois(B, 80)); y <- rbinom(B, nb, prevalence(tt))
  lab <- unlist(lapply(seq_len(B), function(b) c(rep(1L, y[b]), rep(0L, nb[b] - y[b])))); bat <- rep(0:(B - 1), nb)
  res <- list(); keep <- (burn + 1):n_iter
  for (kn in names(kern)) {
    kt <- kern[[kn]]; ini <- init[[kn]]; xc <- if (kt == 0L) tt else (tt - min(tt)) / diff(range(tt))
    for (sam in c("ess", "pg")) {
      tm <- system.time(o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt,
        ini$tau2, ini$ell, 10, 0.2, sam == "ess", TRUE, ini$pw, TRUE, 0, sam == "pg"))[["elapsed"]]
      pr <- plogis(o$eta[, 2, keep] - o$eta[, 1, keep]); e <- min(apply(pr, 1, ess_bulk))
      res[[paste(kn, sam)]] <- c(ess = e, ess_per_s = e / tm, ess_tau2 = ess_bulk(o$gp_tau2[keep]), secs = tm)
    }
  }
  res
}
rs <- mclapply(1:12, one, mc.cores = 4)
nm <- names(rs[[1]])
out <- do.call(rbind, lapply(nm, function(n) { m <- do.call(rbind, lapply(rs, `[[`, n)); data.frame(config = n, t(apply(m, 2, median))) }))
print(out, digits = 3, row.names = FALSE)
write.csv(out, "gp_pg_mixing_20261207_0800_results.csv", row.names = FALSE); cat("DONE\n")
