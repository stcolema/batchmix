# Misspecification probe for new-batch prediction from batch covariates.
# Fit on batches 1-7, predict class locations mu_k + m_8 from covariates.
# Scenarios: WS (well specified), MULT (multiplicative per-feature gain
# driven by operator), CLASSDEP (buffer-age effect only on class 1),
# EXTRAP (linear truth, new batch age 14, training 1-8), SATUR (saturating
# age effect, new age 14), NEWLEVEL (unseen operator), OUTLIER (one training
# batch has an extra +3 shift on all features).
suppressPackageStartupMessages(library(batchmix))
args <- commandArgs(TRUE); n_rep <- as.integer(args[1]); out <- args[2]
n_iter <- 3000L; thin <- 10L; burn <- 1000L
P <- 3; K <- 3; B <- 8; n_b <- 100

gen <- function(scen) {
  op <- c("a","a","b","b","c","c","a","b")
  age <- c(1,3,2,8,5,6,4,7)
  if (scen %in% c("EXTRAP","SATUR")) age[8] <- 14
  if (scen == "NEWLEVEL") op[8] <- "d"
  mach <- c("m1","m2","m1","m2","m1","m2","m2","m1")
  bi <- data.frame(operator = op, machine = mach, buffer_age = age, stringsAsFactors = FALSE)
  az <- (age - mean(age[1:7])) / sd(age[1:7])
  lev <- unique(op)
  opeff <- matrix(rnorm(P * length(lev), 0, 1.5), P, dimnames = list(NULL, lev))
  slope <- rnorm(P, 0, 0.5)
  agepart <- if (scen == "SATUR") outer(slope, 2 * tanh(az / 2)) else outer(slope, az)
  shift <- opeff[, op] + agepart + matrix(rnorm(P * B, 0, 0.2), P, B)
  if (scen == "OUTLIER") shift[, 3] <- shift[, 3] + 3
  mu <- matrix(rnorm(P * K, 0, 3), P, K)
  gain <- matrix(0, P, B)
  if (scen == "MULT") {
    u <- matrix(rnorm(P * length(lev), 0, 0.15), P, dimnames = list(NULL, lev))
    gain <- u[, op]
  }
  # class-specific extra effect of age on class 1
  cdep <- matrix(0, P, B)
  if (scen == "CLASSDEP") cdep <- outer(rnorm(P, 0, 0.8), az)
  batch <- rep(1:B, each = n_b)
  lab <- sample(1:K, B * n_b, TRUE)
  loc <- function(k, b) mu[, k] * (1 + gain[, b]) + shift[, b] + (k == 1) * cdep[, b]
  X <- t(sapply(seq_along(lab), function(i) loc(lab[i], batch[i]) + rnorm(P) * (1 + gain[, batch[i]])))
  truth8 <- sapply(1:K, function(k) loc(k, 8))
  list(X = X, batch = batch, lab = lab, fixed = rbinom(length(lab), 1, 0.2), bi = bi, truth8 = truth8)
}

one <- function(scen, use_info, seed) {
  set.seed(seed)
  sim <- gen(scen)
  tr <- sim$batch <= 7
  set.seed(seed + 1e5)
  fit <- runBatchMix(sim$X[tr, ], n_iter = n_iter, thin = thin, batch_vec = sim$batch[tr], type = "MVN",
    initial_labels = sim$lab[tr], fixed = sim$fixed[tr], K_max = K,
    batch_info = if (use_info) sim$bi[1:7, ] else NULL, shift_sd_prior_scale = 0.5,
    control = batchmixControl(translate_locations = TRUE), verbose = FALSE)
  pc <- processMCMCChain(fit, burn)
  pr <- suppressMessages(predictNewBatch(pc, sim$X[tr, ], sim$batch[tr],
    new_batch_info = if (use_info) sim$bi[8, , drop = FALSE] else NULL))
  err <- cover <- width <- NULL
  for (k in 1:K) {
    d <- pc$means[, k, ] + pr$shift_draws
    q <- apply(d, 1, quantile, c(.05, .5, .95))
    err <- c(err, q[2, ] - sim$truth8[, k]); cover <- c(cover, sim$truth8[, k] >= q[1, ] & sim$truth8[, k] <= q[3, ])
    width <- c(width, q[3, ] - q[1, ])
  }
  delta_2 <- mean(diag(cov(sim$X[tr, ])))
  acc <- mean(pc$pred[sim$fixed[tr] == 0] == sim$lab[tr][sim$fixed[tr] == 0])
  c(rmse = sqrt(mean(err^2)), coverage = mean(cover), width = mean(width),
    shift_sd = median(sqrt(delta_2 * pc$lambda_2)), acc = acc)
}

scens <- c("WS","MULT","CLASSDEP","EXTRAP","SATUR","NEWLEVEL","OUTLIER")
res <- list()
for (s in scens) for (ui in c(TRUE, FALSE)) for (r in seq_len(n_rep)) {
  v <- try(one(s, ui, 7700 + r), silent = TRUE)
  if (inherits(v, "try-error")) { cat("FAIL", s, ui, r, v, "\n"); next }
  res[[length(res) + 1]] <- data.frame(scen = s, use_info = ui, rep = r, t(v))
}
d <- do.call(rbind, res)
write.csv(d, out, row.names = FALSE)
print(aggregate(cbind(rmse, coverage, width, shift_sd, acc) ~ use_info + scen, d, mean), digits = 3)
w <- reshape(d[, c("scen","use_info","rep","rmse")], idvar = c("scen","rep"), timevar = "use_info", direction = "wide")
print(aggregate(I(rmse.TRUE - rmse.FALSE) ~ scen, w, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))), digits = 3)
cat("DONE\n")
