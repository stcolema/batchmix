# Does taking the diffuse level/slope out of the ellipse help? Same epidemic
# set-up as gp_mixing_diagnosis_20261207_0116.R (B = 12, labels known), rw1 and
# rw2, ESS with and without the split, hyperparameters sampled or fixed.
# Reports median min bulk ESS of the per-batch proportions and ESS per second.
suppressPackageStartupMessages({library(batchmix); library(posterior); library(parallel)})
B <- 12L; n_iter <- 8000L; burn <- 2000L
prevalence <- function(t) ifelse(t < 6, 0.05, ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
  ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6, ifelse(t < 18, 0.15,
  ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)))))
kern <- c(rw1 = 1L, rw2 = 2L)
init <- list(rw1 = list(tau2 = 20 / 3, pw = 0.5), rw2 = list(tau2 = 500, pw = 0.5))
run <- function(lab, bat, xc, kt, tau2, hyper, split, pw) {
  tm <- system.time(o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt,
    tau2, 1, 10, 0.2, TRUE, hyper, pw, split))[["elapsed"]]
  keep <- (burn + 1):n_iter
  pr <- plogis(o$eta[, 2, keep] - o$eta[, 1, keep])
  list(o = o, ess = min(apply(pr, 1, ess_bulk)), t = tm, ess_tau2 = ess_bulk(o$gp_tau2[keep]))
}
one <- function(r) {
  set.seed(900 + r)
  tt <- sort(round(runif(B, 0, 24), 1)); nb <- pmax(5L, rpois(B, 80)); y <- rbinom(B, nb, prevalence(tt))
  lab <- unlist(lapply(seq_len(B), function(b) c(rep(1L, y[b]), rep(0L, nb[b] - y[b])))); bat <- rep(0:(B - 1), nb)
  xc <- (tt - min(tt)) / diff(range(tt)); res <- list(); keep <- (burn + 1):n_iter
  for (kn in names(kern)) {
    kt <- kern[[kn]]; ini <- init[[kn]]
    for (sp in c(FALSE, TRUE)) {
      h <- run(lab, bat, xc, kt, ini$tau2, TRUE, sp, ini$pw)
      f <- run(lab, bat, xc, kt, median(h$o$gp_tau2[keep]), FALSE, sp, ini$pw)
      res[[paste(kn, sp)]] <- c(ess_hyper = h$ess, ess_fixed = f$ess, ess_tau2 = h$ess_tau2,
                                ess_per_s_hyper = h$ess / h$t, ess_per_s_fixed = f$ess / f$t)
    }
  }
  res
}
rs <- mclapply(1:12, one, mc.cores = 4)
nm <- names(rs[[1]])
out <- do.call(rbind, lapply(nm, function(n) { m <- do.call(rbind, lapply(rs, `[[`, n))
  data.frame(config = n, t(apply(m, 2, median))) }))
print(out, digits = 3, row.names = FALSE)
write.csv(out, "gp_split_level_mixing_20261207_0300_results.csv", row.names = FALSE); cat("DONE\n")
