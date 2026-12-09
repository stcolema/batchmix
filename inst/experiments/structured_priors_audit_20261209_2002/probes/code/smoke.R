suppressPackageStartupMessages(library(batchmix))
set.seed(1)
N <- 240; P <- 3; B <- 6
lab <- rep(1:3, length.out = N)
X <- matrix(rnorm(N*P), N, P); X[,1] <- X[,1] + 3*lab
bv <- rep(paste0("B", c(3,1,2,6,5,4)), each = N/B)
X <- X + matrix(rnorm(B*P, 0, 0.5), B, P)[as.integer(factor(bv)), ]
fixed <- rbinom(N, 1, 0.4)
bi <- data.frame(batch = paste0("B", 1:6), op = c("a","a","b","b","c","c"), age = c(1,3,2,8,5,6))
A <- cbind(n1 = c(1,1,0))
try1 <- function(expr, lbl) { r <- try(expr, silent = TRUE); cat(lbl, if (inherits(r, "try-error")) paste("ERROR:", r) else "ok", "\n"); invisible(r) }
for (type in c("MVN","MVT","MVN_LKJ")) for (inter in c(FALSE, TRUE)) {
  hn <- if (type == "MVT") NULL else 0.5
  f <- try1(runBatchMix(X, 100, 5, bv, type, initial_labels = lab, fixed = fixed, K_max = 3,
     batch_info = bi, class_hierarchy = A, shift_sd_prior_scale = hn, include_interaction = inter,
     control = batchmixControl(translate_locations = TRUE), verbose = FALSE), paste(type, inter))
  if (!inherits(f, "try-error")) {
    cc <- try1(continueChain(f, X, fixed, bv, 20), paste(type, inter, "continue"))
    pc <- processMCMCChain(f, 50)
    pr <- try1(predictNewBatch(pc, X, bv, X_new = X[1:30, ] + 1, new_batch_info = data.frame(op = "d", age = 4), n_draws = 3, n_pred_iter = 20), paste(type, inter, "predict new level"))
  }
}
# Mixed with binary column and missing values
Xm <- X; Xm[, 3] <- as.numeric(X[, 3] > 0); Xm[sample(N*2, 10)] <- NA
f <- try1(runBatchMix(Xm, 100, 5, bv, "MVN_MIXED", initial_labels = lab, fixed = fixed, K_max = 3,
  column_type = c(0, 0, 1), batch_info = bi, class_hierarchy = A, hierarchy_share_scales = TRUE,
  shift_sd_prior_scale = 0.5, control = batchmixControl(translate_locations = TRUE), verbose = FALSE), "MIXED binary+missing")
if (!inherits(f, "try-error")) { print(summary(as.numeric(f$hierarchy_scale_node[3, 1, ]))) }
