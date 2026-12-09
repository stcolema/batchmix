suppressPackageStartupMessages(library(batchmix))
set.seed(3)
N <- 300; P <- 2; B <- 5; sc <- 20
lab <- rep(1:3, length.out = N)
bv <- rep(1:B, each = N/B)
shift <- matrix(rnorm(P*B, 0, 1), P, B)
X <- (matrix(rnorm(N*P), N, P) + cbind(3*lab, -2*lab) + t(shift[, bv])) * sc
fixed <- rbinom(N, 1, 0.5)
Xnew <- (matrix(rnorm(200*P), 200, P) + cbind(3*rep(1:3, length.out=200), -2*rep(1:3, length.out=200)) + matrix(c(1.5, -1.5), 200, P, byrow=TRUE)) * sc
for (hn in list(NULL, 0.5)) {
  set.seed(4)
  f <- runBatchMix(X, 2000, 10, bv, "MVN", initial_labels = lab, fixed = fixed, K_max = 3, shift_sd_prior_scale = hn, verbose = FALSE)
  cat("hn", if (is.null(hn)) "IG" else hn, " final m window", f$final_m_proposal_window, "\n")
  pc <- processMCMCChain(f, 1000)
  set.seed(5)
  pr <- predictNewBatch(pc, X, bv, X_new = Xnew, n_draws = 20, n_pred_iter = 200)
  cat("  shift_est", round(pr$shift_est, 2), " sd over draws", round(apply(pr$shift_new, 1, sd), 2), "\n")
  cat("  per-draw spread of final shift:", round(apply(matrix(pr$shift_new[1, ], ncol = 20), 2, sd)[1:5], 3), "\n")
  cat("  names:", paste(names(pr), collapse=","), "\n")
}
