# Recovery, calibration and hyperprior sensitivity of the GP batch-weight prior
# with the class labels known (so only the weight prior is being judged; label
# uncertainty is excluded and would make everything below look better than a
# real fit). B = 12 batches at irregular times on [0, 24]. Truths: "epidemic"
# (the batch_weight_priors vignette's piecewise-linear prevalence, with
# kinks), "smooth" (a logistic-sine curve) and "null" (constant 0.3: no batch
# effect). Estimators: GP (matern32, rw1, rw2; hyperparameters sampled; ESS
# for the logits), complete pooling and no pooling (both Beta(1, 1), exact).
# Per replicate and estimator: RMSE of the posterior-mean proportion, coverage
# and width of 90% central intervals. Power-scaling (Kallioinen et al., 2024):
# importance reweighting of the draws by prior^(alpha - 1), separately for the
# variance prior and the length-scale prior, alpha in {0.5, 2}; the reported
# sensitivity is the largest absolute shift in a batch's posterior mean.
suppressPackageStartupMessages({library(batchmix); library(parallel); library(posterior)})
args <- commandArgs(TRUE); reps <- if (length(args)) as.integer(args[1]) else 100L
B <- 12L; n_iter <- 8000L; burn <- 2000L; thin <- 5L
prevalence <- function(t) ifelse(t < 6, 0.05, ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
  ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6, ifelse(t < 18, 0.15,
  ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)))))
truth_fun <- list(epidemic = prevalence, smooth = function(t) plogis(1.2 * sin(2 * pi * t / 20) - 0.5),
                  null = function(t) rep(0.3, length(t)))
kern <- c(matern32 = 0L, rw1 = 1L, rw2 = 2L)
init <- list(matern32 = list(tau2 = 1, ell = -1, pw = 0.3), rw1 = list(tau2 = 20 / 3, ell = 1, pw = 0.5),
             rw2 = list(tau2 = 500, ell = 1, pw = 0.5))
dinvgamma <- function(x, a, b) a * log(b) - lgamma(a) - (a + 1) * log(x) - b / x

one <- function(r, scen, n_mean) {
  set.seed(5000 + 17 * r + 1000 * match(scen, names(truth_fun)) + n_mean)
  tt <- sort(round(runif(B, 0, 24), 1)); p <- truth_fun[[scen]](tt)
  nb <- rpois(B, n_mean); nb[nb < 5] <- 5L
  y <- rbinom(B, nb, p)
  lab <- unlist(lapply(seq_len(B), function(b) c(rep(1L, y[b]), rep(0L, nb[b] - y[b]))))
  bat <- rep(0:(B - 1), nb)
  summarise <- function(draws) {  # draws: S x B proportions
    m <- colMeans(draws); lo <- apply(draws, 2, quantile, 0.05); hi <- apply(draws, 2, quantile, 0.95)
    c(rmse = sqrt(mean((m - p)^2)), cover = mean(lo <= p & p <= hi), width = mean(hi - lo))
  }
  out <- list()
  # exact conjugate baselines (Beta(1, 1))
  S <- 4000
  pool <- rbeta(S, 1 + sum(y), 1 + sum(nb - y))
  out$complete_pooling <- summarise(matrix(pool, S, B))
  out$no_pooling <- summarise(sapply(seq_len(B), function(b) rbeta(S, 1 + y[b], 1 + nb[b] - y[b])))
  sens <- list(); extra <- list()
  for (kn in names(kern)) {
    kt <- kern[[kn]]; ini <- init[[kn]]
    xc <- if (kt == 0L) tt else (tt - min(tt)) / diff(range(tt))
    o <- batchmix:::gpWeightChainData(as.integer(lab), as.integer(bat), 2L, B, n_iter, xc, kt,
      ini$tau2, ini$ell, 10, 0.2, TRUE, TRUE, ini$pw)
    keep <- seq(burn + thin, n_iter, by = thin)
    pr <- plogis(o$eta[, 2, keep] - o$eta[, 1, keep])   # B x S
    out[[kn]] <- summarise(t(pr))
    ess_min <- min(apply(pr, 1, ess_bulk))
    # power-scaling: tau2 prior and (Matern) length-scale prior
    ps <- function(lw) { w <- exp(lw - max(lw)); w <- w / sum(w)
      c(shift = max(abs(pr %*% w - rowMeans(pr))), kish = 1 / sum(w^2)) }
    lp_t <- dinvgamma(o$gp_tau2[keep], o$gp_tau2_prior_shape, o$gp_tau2_prior_rate)
    s_t2 <- ps(1 * lp_t); s_t05 <- ps(-0.5 * lp_t)
    if (kt == 0L) { lp_l <- dinvgamma(o$gp_length_scale[keep], o$gp_length_scale_prior_shape, o$gp_length_scale_prior_rate)
      s_l2 <- ps(1 * lp_l); s_l05 <- ps(-0.5 * lp_l) } else s_l2 <- s_l05 <- c(shift = NA, kish = NA)
    sens[[kn]] <- c(tau2_x2 = s_t2[["shift"]], tau2_x0.5 = s_t05[["shift"]], len_x2 = s_l2[["shift"]],
                    len_x0.5 = s_l05[["shift"]], kish_min = min(s_t2[["kish"]], s_t05[["kish"]]))
    extra[[kn]] <- c(ess_min = ess_min, hyper_acc = o$gp_hyperparameter_count / n_iter,
      tau2_med = median(o$gp_tau2[keep]), tau2_prior_med = o$gp_tau2_prior_rate / (o$gp_tau2_prior_shape - 0.3),
      ell_med = median(o$gp_length_scale[keep]))
  }
  list(perf = out, sens = sens, extra = extra)
}

rows <- list(); srows <- list()
for (scen in names(truth_fun)) for (nm in c(20L, 80L)) {
  rs <- mclapply(seq_len(reps), one, scen = scen, n_mean = nm, mc.cores = 4)
  rs <- rs[!vapply(rs, inherits, TRUE, "try-error")]
  est <- names(rs[[1]]$perf)
  for (e in est) {
    m <- do.call(rbind, lapply(rs, function(z) z$perf[[e]]))
    rows[[length(rows) + 1]] <- data.frame(scenario = scen, n_per_batch = nm, estimator = e, reps = nrow(m),
      rmse = mean(m[, "rmse"]), coverage90 = mean(m[, "cover"]), width90 = mean(m[, "width"]))
  }
  for (kn in names(kern)) {
    s <- do.call(rbind, lapply(rs, function(z) z$sens[[kn]])); x <- do.call(rbind, lapply(rs, function(z) z$extra[[kn]]))
    srows[[length(srows) + 1]] <- data.frame(scenario = scen, n_per_batch = nm, kernel = kn,
      med_shift_tau2_x2 = median(s[, 1]), med_shift_tau2_x0.5 = median(s[, 2]),
      med_shift_len_x2 = median(s[, 3], na.rm = TRUE), med_shift_len_x0.5 = median(s[, 4], na.rm = TRUE),
      med_min_kish = median(s[, 5]), med_ess_min = median(x[, "ess_min"]), hyper_acc = mean(x[, "hyper_acc"]),
      tau2_post_med = median(x[, "tau2_med"]), ell_post_med = median(x[, "ell_med"]))
  }
  print(do.call(rbind, rows)[(length(rows) - length(est) + 1):length(rows), ], row.names = FALSE, digits = 3)
}
write.csv(do.call(rbind, rows), "gp_recovery_20261207_0105_performance.csv", row.names = FALSE)
write.csv(do.call(rbind, srows), "gp_recovery_20261207_0105_sensitivity.csv", row.names = FALSE)
cat("DONE\n")
