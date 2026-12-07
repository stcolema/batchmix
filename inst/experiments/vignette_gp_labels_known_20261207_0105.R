## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE, comment = "#>",
  fig.width = 7, fig.height = 4, out.width = "100%"
)


## ----libraries, message = FALSE-----------------------------------------------
library(batchmix)
library(ggplot2)

okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#000000")
options(ggplot2.discrete.colour = okabe_ito, ggplot2.discrete.fill = okabe_ito)
theme_set(theme_minimal(base_size = 11))


set.seed(2024)
B <- 12
time <- sort(round(runif(B, 0, 24), 1)) # irregular collection times

# Outbreak at 6 months, peak at 10, intervention to 16, second wave at 18
prevalence <- function(t) {
  ifelse(t < 6, 0.05,
    ifelse(t < 10, 0.30 + 0.40 * (t - 6) / 4,
      ifelse(t < 16, 0.70 - 0.55 * (t - 10) / 6,
        ifelse(t < 18, 0.15,
          ifelse(t < 21, 0.40 + 0.15 * (t - 18) / 3, 0.55 - 0.30 * (t - 21) / 3)
        )
      )
    )
  )
}
p_true <- prevalence(time)

n_b <- rpois(B, 80)
N <- sum(n_b)
batch <- rep(seq_len(B), n_b)
true_class <- rbinom(N, 1, p_true[batch]) + 1 # 1 = negative, 2 = positive

mu <- rbind(c(0, 0), c(2, 2))
shift_true <- rnorm(B, 0.3, 0.6) # assay shift, unrelated to time
scale_true <- 1 + exp(rnorm(B, -1, 0.6)) # variance inflation
noise <- matrix(rnorm(N * 2), N, 2)
X <- mu[true_class, ] + noise * sqrt(scale_true[batch]) + shift_true[batch]

# Controls: the four most extreme samples of each class in each batch
score <- rowSums(X)
fixed <- integer(N)
for (b in seq_len(B)) {
  for (k in 1:2) {
    idx <- which(batch == b & true_class == k)
    ord <- if (k == 1) order(score[idx]) else order(-score[idx])
    fixed[idx[ord][seq_len(min(4, length(idx)))]] <- 1L
  }
}
known_class <- ifelse(fixed == 1, true_class, NA)


suppressPackageStartupMessages(library(posterior))
n_iter <- 12000; burn <- n_iter / 2
initial_labels <- generateInitialLabels(1, K = 2, fixed = fixed, labels = known_class)
weight_summ <- function(f) {
  n_saved <- dim(f[[1]]$w_batch)[3]; keep <- (n_saved / 2 + 1):n_saved
  per <- sapply(seq_len(B), function(b) {
    m <- sapply(f, function(ch) ch$w_batch[b, 2, keep])
    c(rhat = rankNormalizedRhat(m)$rhat, ess = ess_bulk(m))
  })
  c(max_rhat = max(per["rhat", ]), min_ess = min(per["ess", ]))
}
out <- list()
fixed_all <- rep(1L, N)
for (seed in 1:3) for (known in c(FALSE, TRUE)) for (ess in c(FALSE, TRUE)) {
  set.seed(seed)
  fx <- if (known) fixed_all else fixed
  lab0 <- generateInitialLabels(1, K = 2, fixed = fx, labels = if (known) true_class else known_class)
  tm <- system.time(f <- fitBatchMix(X, n_chains = 4, n_iter = n_iter, thin = 20, batch_vec = batch,
    type = "MVN", K_max = 2, initial_labels = lab0, fixed = fx,
    batch_weight_prior = "gp", batch_coordinates = time, sample_gp_hyperparameters = TRUE,
    control = batchmixControl(gp_sampler = if (ess) "ess" else "rw"), verbose = FALSE))[["elapsed"]]
  r <- weight_summ(f)
  out[[length(out) + 1]] <- data.frame(seed = seed, labels_known = known, ess_sampler = ess, sec = tm, t(r))
  print(tail(out, 1)[[1]])
}
write.csv(do.call(rbind, out), "vignette_gp_labels_known_20261207_0105_results.csv", row.names = FALSE)
cat("DONE\n")
