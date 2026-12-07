# Does the diffuse level/slope inside the Wiener-type covariances (variance
# level_sd^2 each) cause the slow ESS mixing? Epidemic truth, B = 12, ~80 items
# per batch, labels known, hyperparameters fixed (isolates the logit update).
# Min bulk ESS of the per-batch proportions over 6000 retained sweeps.
suppressPackageStartupMessages({library(batchmix); library(posterior); library(parallel)})
B <- 12L; n_iter <- 8000L; burn <- 2000L
prevalence <- function(t) ifelse(t < 6, 0.05, ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
  ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6, ifelse(t < 18, 0.15,
  ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)))))
one <- function(r) {
  set.seed(900 + r)
  tt <- sort(round(runif(B, 0, 24), 1)); nb <- pmax(5L, rpois(B, 80)); y <- rbinom(B, nb, prevalence(tt))
  lab <- unlist(lapply(seq_len(B), function(b) c(rep(1L, y[b]), rep(0L, nb[b] - y[b])))); bat <- rep(0:(B - 1), nb)
  xc <- (tt - min(tt)) / diff(range(tt)); keep <- (burn + 1):n_iter
  sapply(c(0.3, 1, 3, 10, 30), function(ls) {
    res <- sapply(c(1L, 2L), function(kt) {
      o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt,
        if (kt == 1L) 8 else 600, 1, ls, 0.2, TRUE, FALSE)
      min(apply(plogis(o$eta[, 2, keep] - o$eta[, 1, keep]), 1, ess_bulk)) })
    res })
}
rs <- mclapply(1:12, one, mc.cores = 4)
arr <- simplify2array(rs)   # 2 x 5 x reps
out <- data.frame(level_sd = c(0.3, 1, 3, 10, 30), rw1_ess = apply(arr[1, , ], 1, median), rw2_ess = apply(arr[2, , ], 1, median))
print(out, digits = 3, row.names = FALSE)
write.csv(out, "gp_level_sd_diagnosis_20261207_0116_results.csv", row.names = FALSE); cat("DONE\n")
