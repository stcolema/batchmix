args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(batchmix, lib.loc = args[1]))
set.seed(1)
N <- 120; P <- 3
X <- matrix(rnorm(N*P), N, P); lab <- rep(1:3, length.out=N); X[,1] <- X[,1] + 3*lab
bv <- rep(1:4, each = N/4)
fixed <- rbinom(N,1,0.3)
res <- list()
for (type in c("MVN","MVT","MVN_LKJ")) {
  for (inter in c(FALSE, TRUE)) {
    set.seed(2)
    f <- runBatchMix(X, 200, 10, bv, type, initial_labels = lab, fixed = fixed, K_max = 3,
                     include_interaction = inter, verbose = FALSE)
    res[[paste(type, inter)]] <- f[c("samples","means","batch_shift","lambda_2","covariance","batch_scale")]
    set.seed(3)
    cc <- continueChain(f, X, fixed, bv, 50)
    res[[paste(type, inter, "cont")]] <- cc[c("samples","means","batch_shift")]
  }
}
Xm <- X; Xm[sample(length(Xm), 20)] <- NA
set.seed(4)
f <- runBatchMix(Xm, 200, 10, bv, "MVN_MIXED", initial_labels = lab, fixed = fixed, K_max = 3, verbose = FALSE)
res$mixed <- f[c("samples","means","batch_shift","lambda_2")]
set.seed(5)
f <- runBatchMix(X, 200, 10, bv, "MVN", initial_labels = lab, fixed = fixed, K_max = 3, m_scale = 0.1, verbose = FALSE)
res$fixedm <- f[c("samples","means","batch_shift")]
pc <- processMCMCChain(f, 100)
set.seed(6)
pr <- predictNewBatch(pc, X, bv, X_new = X[1:20,] + 0.5, n_draws = 5, n_pred_iter = 50)
res$pred <- pr[c("shift_draws")]; res$pred2 <- pr
set.seed(7)
res$ppc <- simulatePriorPredictive(X, bv, K_max = 3, type = "MVN_LKJ", n_datasets = 2)
set.seed(8)
res$ppc2 <- simulatePriorPredictive(X, bv, K_max = 3, type = "MVN", n_datasets = 2)
saveRDS(res, args[2])
