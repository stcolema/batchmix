suppressPackageStartupMessages(library(batchmix))
set.seed(1)
N <- 300; P <- 2
lab <- rep(1:3, length.out = N); X <- matrix(rnorm(N*P), N, P) + cbind(3*lab, 0)
fixed <- rbinom(N, 1, 0.5)
r <- try(runBatchMix(X, 200, 10, rep(1, N), "MVN", initial_labels = lab, fixed = fixed, K_max = 3, shift_sd_prior_scale = 0.5, verbose = FALSE))
if (!inherits(r, "try-error")) cat("B=1 lambda range", range(r$lambda_2), " m range", range(r$batch_shift), "\n")
# no batch effect, many batches, one tiny batch
bv <- c(rep(1:5, each = 59), rep(6, 5))
r <- runBatchMix(X, 2000, 10, bv, "MVN", initial_labels = lab, fixed = fixed, K_max = 3, shift_sd_prior_scale = 0.5,
  batch_info = data.frame(op = c("a","a","b","b","c","c")), control = batchmixControl(translate_locations = TRUE), verbose = FALSE)
cat("no-effect: lambda quantiles", signif(quantile(r$lambda_2, c(0, .05, .5, .95)), 3), "\n")
cat("tau quantiles", signif(quantile(r$batch_info_scale, c(0, .05, .5, .95)), 3), "\n")
