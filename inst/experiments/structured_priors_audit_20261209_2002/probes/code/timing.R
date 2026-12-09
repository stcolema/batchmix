suppressPackageStartupMessages(library(batchmix))
set.seed(1)
tm <- function(P, hn, hier = FALSE, n_iter = 3) {
  B <- 8; N <- 400
  X <- matrix(rnorm(N*P), N, P); lab <- rep(1:4, length.out = N); X[,1] <- X[,1] + 3*lab
  bv <- rep(1:B, each = N/B); fixed <- rep(c(1,1,1,1,0,0,0,0), length.out=N)
  bi <- data.frame(op = letters[c(1,1,2,2,3,3,4,4)], lot = LETTERS[c(1:4,1:4)], age = rnorm(8))
  A <- if (hier) cbind(n1 = c(1,1,0,0), n2 = c(0,0,1,1), n3=c(1,1,1,0)) else NULL
  t0 <- proc.time()[3]
  f <- runBatchMix(X, n_iter, 1, bv, "MVN", initial_labels = lab, fixed = fixed, K_max = 4,
     batch_info = bi, class_hierarchy = A, shift_sd_prior_scale = hn, verbose = FALSE)
  (proc.time()[3] - t0) / n_iter
}
for (P in as.numeric(commandArgs(TRUE))) {
  cat("P", P, "J", 9, " IG s/iter", round(tm(P, NULL), 4), " HN s/iter", round(tm(P, 0.5), 4), " IG+hier(J=3)", round(tm(P, NULL, TRUE), 4), "\n")
}
