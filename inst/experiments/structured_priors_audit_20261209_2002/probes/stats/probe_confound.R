# Confounding probe. Eight batches, cases in 1-4 and controls in 5-8.
# Operator a ran batches 1,2,3,5 and b ran 4,6,7,8 (3/4 association with
# disease). Technical shift: operator effect (sd 1) + residual (sd 0.2).
# Biology: in case batches class 1 is shifted by +1.5 on feature 1 (a real
# within-class difference) and class 1 is more prevalent (0.5 vs 0.2).
# Fit all batches; arms: no batch_info, operator, operator + disease.
# Score the case-minus-control difference of the batch-corrected data
# (inferred_dataset) by true class, feature 1 (truth 1.5, 0, 0).
suppressPackageStartupMessages(library(batchmix))
args <- commandArgs(TRUE); n_rep <- as.integer(args[1]); out <- args[2]
P <- 3; K <- 3; B <- 8; n_b <- 150
one <- function(arm, seed) {
  set.seed(seed)
  dis <- rep(c("case","control"), each = 4)
  op <- c("a","a","a","b","a","b","b","b")
  bi <- data.frame(operator = op, disease = dis, stringsAsFactors = FALSE)
  opeff <- matrix(rnorm(P * 2, 0, 1), P, dimnames = list(NULL, c("a","b")))
  shift <- opeff[, op] + matrix(rnorm(P * B, 0, 0.2), P, B)
  mu <- matrix(rnorm(P * K, 0, 3), P, K)
  batch <- rep(1:B, each = n_b)
  lab <- unlist(lapply(1:B, function(b) sample(1:K, n_b, TRUE, prob = if (dis[b] == "case") c(.5,.25,.25) else c(.2,.4,.4))))
  bio <- ifelse(dis[batch] == "case" & lab == 1, 1.5, 0)
  X <- t(mu[, lab] + shift[, batch]) + matrix(rnorm(length(lab) * P), ncol = P)
  X[, 1] <- X[, 1] + bio
  fixed <- rbinom(length(lab), 1, 0.2)
  info <- switch(arm, none = NULL, op = bi[, "operator", drop = FALSE], opdis = bi)
  set.seed(seed + 1e5)
  fit <- runBatchMix(X, n_iter = 3000, thin = 10, batch_vec = batch, type = "MVN",
    initial_labels = lab, fixed = fixed, K_max = K, batch_info = info, shift_sd_prior_scale = 0.5,
    control = batchmixControl(translate_locations = TRUE), verbose = FALSE)
  pc <- processMCMCChain(fit, 1000)
  Y <- pc$inferred_dataset
  case <- dis[batch] == "case"
  diffk <- sapply(1:K, function(k) mean(Y[case & lab == k, 1]) - mean(Y[!case & lab == k, 1]))
  rawk <- sapply(1:K, function(k) mean(X[case & lab == k, 1]) - mean(X[!case & lab == k, 1]))
  tau <- if (!is.null(info)) apply(matrix(pc$batch_info_scale, nrow = ncol(info)), 1, median) else c(NA, NA)
  tau <- c(tau, NA)[1:2]
  acc <- mean(pc$pred[fixed == 0] == lab[fixed == 0])
  c(corr1 = diffk[1], corr2 = diffk[2], corr3 = diffk[3], raw1 = rawk[1], tau_op = tau[1], tau_dis = tau[2], acc = acc)
}
res <- list()
for (arm in c("none","op","opdis")) for (r in seq_len(n_rep)) {
  v <- try(one(arm, 5500 + r), silent = TRUE)
  if (inherits(v, "try-error")) { cat("FAIL", arm, r, v, "\n"); next }
  res[[length(res) + 1]] <- data.frame(arm = arm, rep = r, t(v))
}
d <- do.call(rbind, res); write.csv(d, out, row.names = FALSE)
print(aggregate(. ~ arm, d[, -2], function(x) round(c(mean = mean(x), se = sd(x)/sqrt(length(x))), 3), na.action = na.pass))
cat("DONE\n")
