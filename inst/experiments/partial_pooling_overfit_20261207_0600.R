# Does the default pp_mu_prior_sd = 10 empty surplus mixture components, and
# does that depend on the prior sd, K_max and the number of true clusters?
# Partial-pooling MVN fits, unsupervised, B = 4 batches of 120 items with
# batch-specific compositions (Dirichlet(2)), unit-variance Gaussian clusters
# 2.5 apart along the first coordinate (moderate overlap), 20 datasets per cell.
# Reported per cell: mean over datasets of the posterior-mean number of
# components holding at least 2% of the items, and of the mean adjusted Rand
# index (ARI) between sampled allocations and the truth (second half of the chain).
suppressPackageStartupMessages({library(batchmix); library(parallel)})
B <- 4L; n_b <- 120L; n_iter <- 4000L; thin <- 10L
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); cs <- function(x) sum(choose(x, 2))
  s <- cs(tab); sa <- cs(rowSums(tab)); sb <- cs(colSums(tab)); e <- sa * sb / choose(n, 2)
  if (isTRUE(all.equal(0.5 * (sa + sb), e))) return(1)
  (s - e) / (0.5 * (sa + sb) - e)
}
one <- function(job) {
  set.seed(job$seed)
  K <- job$K_true; batch <- rep(seq_len(B), each = n_b)
  cl <- unlist(lapply(seq_len(B), function(b) { p <- rgamma(K, 2); sample(seq_len(K), n_b, TRUE, p / sum(p)) }))
  X <- cbind(rnorm(B * n_b, 2.5 * (cl - 1)), rnorm(B * n_b))
  fit <- fitBatchMix(X, n_chains = 1, n_iter = n_iter, thin = thin, batch_vec = batch, type = "MVN",
                     K_max = job$K_max, batch_weight_prior = "partial_pooling",
                     pp_mu_prior_sd = job$sd, verbose = FALSE)[[1]]
  S <- fit$samples; keep <- (nrow(S) / 2 + 1):nrow(S)
  occ <- sapply(keep, function(i) sum(tabulate(S[i, ] + 1, job$K_max) >= 0.02 * ncol(S)))
  a <- sapply(keep, function(i) ari(S[i, ], cl))
  c(occupied = mean(occ), ari = mean(a))
}
grid <- expand.grid(K_true = c(2, 3, 4), K_max = c(5, 8, 12), sd = c(1, 2.5, 5, 10))
jobs <- do.call(c, lapply(seq_len(nrow(grid)), function(g) lapply(1:20, function(r)
  c(as.list(grid[g, ]), list(rep = r, seed = 7000 + 100 * g + r)))))
res <- mclapply(jobs, function(j) try(one(j)), mc.cores = 4)
ok <- !vapply(res, inherits, TRUE, "try-error")
cat("failed fits:", sum(!ok), "\n")
d <- do.call(rbind, lapply(which(ok), function(i) data.frame(jobs[[i]][c("K_true", "K_max", "sd", "rep")], t(res[[i]]))))
out <- aggregate(cbind(occupied, ari) ~ K_true + K_max + sd, d, mean)
out$n <- as.vector(table(interaction(d$K_true, d$K_max, d$sd))[match(interaction(out$K_true, out$K_max, out$sd), names(table(interaction(d$K_true, d$K_max, d$sd))))])
print(out, digits = 3, row.names = FALSE)
write.csv(out, "partial_pooling_overfit_20261207_0600_results.csv", row.names = FALSE); cat("DONE\n")
