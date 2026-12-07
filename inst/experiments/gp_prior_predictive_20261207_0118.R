# Prior predictive of the batch weights under the Matern GP prior with the
# package's default intercept sd (pp_mu_prior_sd = 10) and alternatives. For
# each draw: beta_k ~ N(0, sd^2) (sum-to-zero), eta_{b,k} = beta_k + GP draw
# (tau2 ~ InvGamma(2, 4), unit-range coordinates, length scale 0.4), weights =
# softmax. Reported: the prior probability that a batch's smallest weight is
# below 1e-3, that its largest exceeds 0.99, and the median largest weight.
set.seed(1)
B <- 8; x <- seq(0, 1, length.out = B)
Sd <- function(tau2, l = 0.4) { d <- abs(outer(x, x, "-")); tau2 * (1 + sqrt(3) * d / l) * exp(-sqrt(3) * d / l) + 1e-6 * tau2 * diag(B) }
res <- NULL
for (K in c(2, 3, 5)) for (sdb in c(1, 2.5, 10)) {
  m <- replicate(4000, {
    tau2 <- 1 / rgamma(1, 2, 4); L <- t(chol(Sd(tau2)))
    beta <- rnorm(K, 0, sdb); beta <- beta - mean(beta)
    eta <- sapply(1:K, function(k) beta[k] + L %*% rnorm(B)); w <- exp(eta - apply(eta, 1, max)); w <- w / rowSums(w)
    c(min = mean(apply(w, 1, min) < 1e-3), max = mean(apply(w, 1, max) > 0.99), maxw = median(apply(w, 1, max)))
  })
  res <- rbind(res, data.frame(K = K, intercept_sd = sdb, p_min_weight_lt_1e3 = mean(m["min", ]),
    p_max_weight_gt_0.99 = mean(m["max", ]), median_max_weight = median(m["maxw", ])))
}
print(res, digits = 3, row.names = FALSE); write.csv(res, "gp_prior_predictive_20261207_0118_results.csv", row.names = FALSE)
