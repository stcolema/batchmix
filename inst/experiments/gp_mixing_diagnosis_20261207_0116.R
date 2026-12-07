# Where does the GP chain mix slowly? Epidemic truth, B = 12, ~80 items per
# batch, labels known. Min bulk ESS of the per-batch proportions with the GP
# hyperparameters sampled vs held fixed at (about) their posterior median, and
# the ESS of the hyperparameter traces themselves. 8000 sweeps, 6000 retained.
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
  res <- list()
  for (kn in names(kern)) {
    kt <- kern[[kn]]; ini <- init[[kn]]; xc <- if (kt == 0L) tt else (tt - min(tt)) / diff(range(tt))
    keep <- (burn + 1):n_iter
    o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt, ini$tau2, ini$ell, 10, 0.2, TRUE, TRUE, ini$pw)
    pr <- plogis(o$eta[, 2, keep] - o$eta[, 1, keep])
    e_h <- ess_bulk(o$gp_tau2[keep]); e_l <- if (kt == 0L) ess_bulk(o$gp_length_scale[keep]) else NA
    o2 <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt, median(o$gp_tau2[keep]),
      if (kt == 0L) median(o$gp_length_scale[keep]) else 1, 10, 0.2, TRUE, FALSE, ini$pw)
    pr2 <- plogis(o2$eta[, 2, keep] - o2$eta[, 1, keep])
    res[[kn]] <- c(ess_prop_hyper_sampled = min(apply(pr, 1, ess_bulk)), ess_prop_hyper_fixed = min(apply(pr2, 1, ess_bulk)),
                   ess_tau2 = e_h, ess_length = e_l)
  }
  res
}
rs <- mclapply(1:12, one, mc.cores = 4)
out <- do.call(rbind, lapply(names(kern), function(kn) { m <- do.call(rbind, lapply(rs, `[[`, kn))
  data.frame(kernel = kn, t(apply(m, 2, median, na.rm = TRUE))) }))
print(out, digits = 3, row.names = FALSE)
write.csv(out, "gp_mixing_diagnosis_20261207_0116_results.csv", row.names = FALSE); cat("DONE\n")
