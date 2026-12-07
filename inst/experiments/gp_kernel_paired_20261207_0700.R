# Paired kernel comparison (matern32, rw1, rw2) under the default priors and
# ESS, with per-replicate RMSE saved so differences get standard errors (the
# earlier recovery study reported means only). Interpolation only: all batches
# are inside the observed span; extrapolation is not tested.
# Based on gp_pc_prior_recovery_20261207_0430.R. Same design (B = 12, labels
# known, epidemic / smooth / null truths, 20 or 80 items per batch), same data
# for both priors, ESS with the level/slope split, hyperparameters sampled.
# Per replicate and prior: RMSE of the posterior-mean proportion, coverage and
# width of 90% central intervals. 100 replicates per cell.
suppressPackageStartupMessages({library(batchmix); library(parallel)})
args <- commandArgs(TRUE); reps <- if (length(args)) as.integer(args[1]) else 100L
B <- 12L; n_iter <- 8000L; burn <- 2000L; thin <- 5L
prevalence <- function(t) ifelse(t < 6, 0.05, ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
  ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6, ifelse(t < 18, 0.15,
  ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)))))
truth_fun <- list(epidemic = prevalence, smooth = function(t) plogis(1.2 * sin(2 * pi * t / 20) - 0.5),
                  null = function(t) rep(0.3, length(t)))
kern <- c(matern32 = 0L, rw1 = 1L, rw2 = 2L)
init <- list(matern32 = list(tau2 = 1, ell = -1, pw = 0.3, U = 3.4), rw1 = list(tau2 = 20 / 3, ell = 1, pw = 0.5, U = 7.5),
             rw2 = list(tau2 = 500, ell = 1, pw = 0.5, U = 65))
one <- function(r, scen, n_mean) {
  set.seed(5000 + 17 * r + 1000 * match(scen, names(truth_fun)) + n_mean)   # same data as gp_recovery_20261207_0105.R
  tt <- sort(round(runif(B, 0, 24), 1)); p <- truth_fun[[scen]](tt)
  nb <- rpois(B, n_mean); nb[nb < 5] <- 5L
  y <- rbinom(B, nb, p)
  lab <- unlist(lapply(seq_len(B), function(b) c(rep(1L, y[b]), rep(0L, nb[b] - y[b]))))
  bat <- rep(0:(B - 1), nb)
  out <- list()
  for (kn in names(kern)) for (pr in "inverse_gamma") {
    kt <- kern[[kn]]; ini <- init[[kn]]
    xc <- if (kt == 0L) tt else (tt - min(tt)) / diff(range(tt))
    rate <- if (pr == "pc") -log(0.05) / ini$U else 0
    o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt,
      ini$tau2, ini$ell, 10, 0.2, TRUE, TRUE, ini$pw, TRUE, rate)
    keep <- seq(burn + thin, n_iter, by = thin)
    d <- plogis(o$eta[, 2, keep] - o$eta[, 1, keep])
    m <- rowMeans(d); lo <- apply(d, 1, quantile, 0.05); hi <- apply(d, 1, quantile, 0.95)
    out[[paste(kn, pr)]] <- c(rmse = sqrt(mean((m - p)^2)), cover = mean(lo <= p & p <= hi),
                              width = mean(hi - lo), tau_med = median(sqrt(o$gp_tau2[keep])))
  }
  out
}
rows <- list()
for (scen in names(truth_fun)) for (nm in c(20L, 80L)) {
  rs <- mclapply(seq_len(reps), one, scen = scen, n_mean = nm, mc.cores = 4)
  rs <- rs[!vapply(rs, inherits, TRUE, "try-error")]
  for (r in seq_along(rs)) for (cf in names(rs[[r]])) {
    v <- rs[[r]][[cf]]; parts <- strsplit(cf, " ")[[1]]
    rows[[length(rows) + 1]] <- data.frame(scenario = scen, n_per_batch = nm, rep = r, kernel = parts[1],
      rmse = v[["rmse"]], cover = v[["cover"]], width = v[["width"]])
  }
  d <- do.call(rbind, rows); d <- d[d$scenario == scen & d$n_per_batch == nm, ]
  w <- reshape(d[, c("rep", "kernel", "rmse")], idvar = "rep", timevar = "kernel", direction = "wide")
  for (k in c("rw1", "rw2")) { dd <- w[[paste0("rmse.", k)]] - w$rmse.matern32
    cat(sprintf("%s n=%d  RMSE(%s) - RMSE(matern32): %.4f (SE %.4f)\n", scen, nm, k, mean(dd), sd(dd) / sqrt(length(dd)))) }
}
write.csv(do.call(rbind, rows), "gp_kernel_paired_20261207_0700_results.csv", row.names = FALSE); cat("DONE\n")
