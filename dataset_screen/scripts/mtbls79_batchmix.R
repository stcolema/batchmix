# Fit batchmix to the first five principal components of MTBLS79.
#
# Usage: Rscript mtbls79_batchmix.R <data_dir> <out_dir> <stamp>
#   data_dir holds mtbls79_raw_{X,meta}.csv and mtbls79_authors_{X,meta}.csv,
#   exported from Dataset10a (not batch-corrected) and Dataset10b (the
#   authors' QC-based correction) of MetaboLights MTBLS79.
#
# Two fits, four chains each:
#   unsupervised     K_max = 3, no labels
#   semi-supervised  K = 3; the pooled QCs (a class present in every batch)
#                    and 20% of the cow and sheep spectra, stratified by batch,
#                    are labelled
# The PCA basis is estimated on the uncorrected data, so PC2 is largely batch.

suppressPackageStartupMessages({
  library(batchmix)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
out_dir <- args[2]
stamp <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(out_dir, paste0(stamp, "_", name))

set.seed(20261212)
n_pc <- 5
n_chains <- 4
n_iter <- 20000
thin <- 20
burn <- n_iter / 2

# Data ------------------------------------------------------------------------
X_raw <- as.matrix(read.csv(file.path(data_dir, "mtbls79_raw_X.csv"), row.names = 1, check.names = FALSE))
meta <- read.csv(file.path(data_dir, "mtbls79_raw_meta.csv"), row.names = 1)
X_auth <- as.matrix(read.csv(file.path(data_dir, "mtbls79_authors_X.csv"), row.names = 1, check.names = FALSE))
stopifnot(identical(colnames(X_raw), colnames(X_auth)))

class_lab <- c(C = "Cow", S = "Sheep", QC = "Pooled QC")
cls <- factor(class_lab[meta$Class], levels = class_lab)
batch <- as.integer(meta$batch)
individual <- meta$Class2

pca <- prcomp(X_raw, center = TRUE, scale. = FALSE)
ve <- pca$sdev^2 / sum(pca$sdev^2)
Y <- pca$x[, seq_len(n_pc)]
pc_names <- paste0("PC", seq_len(n_pc))
colnames(Y) <- pc_names
cat(sprintf("Variance explained by PC1-%d: %s (total %.1f%%)\n", n_pc,
  paste(sprintf("%.1f%%", 100 * ve[seq_len(n_pc)]), collapse = ", "), 100 * sum(ve[seq_len(n_pc)])))

# The authors' corrected spectra, projected onto the same basis.
Y_auth <- sweep(X_auth, 2, pca$center) %*% pca$rotation[, seq_len(n_pc)]
colnames(Y_auth) <- pc_names

# Labels ----------------------------------------------------------------------
K <- 3
truth <- as.integer(cls) # 1 cow, 2 sheep, 3 QC

fixed_semi <- as.integer(cls == "Pooled QC")
for (b in unique(batch)) {
  for (k in 1:2) {
    idx <- which(batch == b & truth == k)
    n_lab <- max(1, round(0.2 * length(idx)))
    fixed_semi[idx[sample.int(length(idx), n_lab)]] <- 1L
  }
}
labels_semi <- ifelse(fixed_semi == 1, truth, NA)
cat("Labelled items by class and batch (semi-supervised):\n")
print(table(class = cls[fixed_semi == 1], batch = batch[fixed_semi == 1]))

# Fits ------------------------------------------------------------------------
fit_chains <- function(fixed, labels) {
  init <- generateInitialLabels(alpha = 1, K = K, fixed = fixed, labels = labels)
  fitBatchMix(Y,
    n_chains = n_chains, n_iter = n_iter, thin = thin,
    batch_vec = batch, type = "MVN", K_max = K,
    initial_labels = init, fixed = fixed, verbose = FALSE
  )
}
t0 <- Sys.time()
fit_semi <- fit_chains(fixed_semi, labels_semi)
fit_unsup <- fit_chains(rep(0L, nrow(Y)), rep(NA_integer_, nrow(Y)))
cat("Sampling time:", format(round(Sys.time() - t0, 1)), "\n")

cat("\n== Semi-supervised fit ==\n"); print(fit_semi)
cat("\n== Unsupervised fit ==\n"); print(fit_unsup)

# Labelling -------------------------------------------------------------------
ari <- function(a, b) {
  tab <- table(a, b)
  ch2 <- function(x) sum(x * (x - 1) / 2)
  idx <- ch2(tab); ea <- ch2(rowSums(tab)); eb <- ch2(colSums(tab)); n2 <- ch2(sum(tab))
  expd <- ea * eb / n2
  (idx - expd) / ((ea + eb) / 2 - expd)
}

pooled_semi <- predictFromMultipleChains(fit_semi, burn)
pooled_unsup <- predictFromMultipleChains(fit_unsup, burn)

unl <- fixed_semi == 0
p_true_semi <- pooled_semi$allocation_probability[cbind(seq_along(truth), truth)]
cat(sprintf("\nSemi-supervised: accuracy on %d unlabelled items = %.3f; min P(true class) = %.3f\n",
  sum(unl), mean(pooled_semi$pred[unl] == truth[unl]), min(p_true_semi[unl])))
cat("Semi-supervised confusion (unlabelled items):\n")
print(table(truth = cls[unl], predicted = factor(pooled_semi$pred[unl], 1:K, levels(cls))))

cat(sprintf("\nUnsupervised: ARI vs (cow, sheep, QC) = %.3f; clusters found = %d\n",
  ari(pooled_unsup$pred, truth), length(unique(pooled_unsup$pred))))
print(table(truth = cls, cluster = pooled_unsup$pred))

# Each unsupervised chain on its own: which partition did it settle in?
for (i in seq_along(fit_unsup)) {
  pc_i <- processMCMCChain(fit_unsup[[i]], burn)
  ll <- mean(fit_unsup[[i]]$complete_likelihood[-seq_len(burn / thin)])
  cat(sprintf("\nUnsupervised chain %d: mean complete-data log-likelihood %.0f, ARI vs class %.2f\n", i, ll, ari(pc_i$pred, truth)))
  print(table(group = interaction(cls, ifelse(batch %in% 7:8, "batches 7-8", "batches 1-6"), sep = ", "), cluster = pc_i$pred))
}

# Co-clustering certainty for the unsupervised fit: each item's mean posterior
# probability of sharing a cluster with the members of its point-estimate cluster.
alloc_draws <- do.call(rbind, lapply(fit_unsup, function(f) {
  keep <- seq_len(nrow(f$samples)) > burn / thin
  f$samples[keep, , drop = FALSE]
}))
psm <- createSimilarityMat(alloc_draws)
cocluster <- sapply(seq_along(truth), function(i) {
  same <- setdiff(which(pooled_unsup$pred == pooled_unsup$pred[i]), i)
  mean(psm[i, same])
})

# Corrected data --------------------------------------------------------------
best_semi <- processMCMCChain(getBestChain(fit_semi, burn), burn)
best_unsup <- processMCMCChain(getBestChain(fit_unsup, burn), burn)
Y_bm_semi <- best_semi$inferred_dataset; colnames(Y_bm_semi) <- pc_names
Y_bm_unsup <- best_unsup$inferred_dataset; colnames(Y_bm_unsup) <- pc_names

# Metrics on the biological spectra:
#  eta2_batch  share of within-class variance explained by batch
#  icc         intraclass correlation of the same individual across batches,
#              within species (one-way ANOVA estimator); batch noise lowers it
#  sd_ratio    within-class SD relative to the raw data (shows shrinkage)
bio <- cls != "Pooled QC"
metrics <- function(M, keep, label) {
  do.call(rbind, lapply(pc_names, function(p) {
    y <- M[keep, p]; g_cls <- cls[keep]; b <- batch[keep]; ind <- individual[keep]
    r <- y - ave(y, g_cls)
    eta <- var(ave(r, b)) / var(r)
    ni <- table(ind); k <- length(ni); N <- sum(ni)
    msb <- sum(ni * (tapply(r, ind, mean) - mean(r))^2) / (k - 1)
    msw <- sum((r - ave(r, ind))^2) / (N - k)
    n0 <- (N - sum(ni^2) / N) / (k - 1)
    data.frame(data = label, PC = p, eta2_batch = eta,
      icc = (msb - msw) / (msb + (n0 - 1) * msw), sd_within = sd(r))
  }))
}
keep_auth <- bio & rownames(Y) %in% rownames(Y_auth)
Y_auth_full <- Y * NA; Y_auth_full[rownames(Y_auth), ] <- Y_auth
met <- rbind(
  metrics(Y, bio, "Uncorrected"),
  metrics(Y_auth_full, keep_auth, "Authors' correction"),
  metrics(Y_bm_semi, bio, "batchmix, semi-supervised"),
  metrics(Y_bm_unsup, bio, "batchmix, unsupervised")
)
met$sd_ratio <- met$sd_within / rep(met$sd_within[met$data == "Uncorrected"], 4)
cat("\nBatch and replicate metrics on the biological spectra:\n")
print(format(met[, c("data", "PC", "eta2_batch", "icc", "sd_ratio")], digits = 2), row.names = FALSE)
write.csv(met, out("metrics.csv"), row.names = FALSE)

# Posterior predictive check, per batch mean and SD of each PC ----------------
post <- do.call(c, lapply(fit_semi, simulatePosteriorPredictive, batch_vec = batch, n_draws = 50, burn = burn, seed = 1))
bstat <- function(M, f) sapply(split(as.data.frame(M), batch), function(d) sapply(d, f))
ppc <- do.call(rbind, lapply(c("mean", "sd"), function(s) {
  f <- match.fun(s)
  reps <- simplify2array(lapply(post, function(r) bstat(r$X, f)))
  data.frame(stat = s, PC = rep(pc_names, 8), batch = rep(sort(unique(batch)), each = n_pc),
    observed = as.vector(bstat(Y, f)),
    lower = as.vector(apply(reps, 1:2, quantile, 0.05)),
    upper = as.vector(apply(reps, 1:2, quantile, 0.95)))
}))
outside <- with(ppc, observed < lower | observed > upper)
cat(sprintf("\nPPC (semi-supervised): %d of %d per-batch statistics outside their 90%% intervals\n", sum(outside), length(outside)))
print(ppc[outside, ], row.names = FALSE)

# Figures ---------------------------------------------------------------------
class_col <- c(Cow = "#257de0", Sheep = "#f47230", `Pooled QC` = "#00b894")
class_shape <- c(Cow = 16, Sheep = 17, `Pooled QC` = 15)
theme_set(theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(),
  legend.position = "top", strip.text = element_text(face = "bold", hjust = 0)))

long <- function(M, label) {
  data.frame(data = label, batch = factor(batch), class = cls, M[, 1:3, drop = FALSE], check.names = FALSE)[!is.na(M[, 1]), ]
}
versions <- c("Uncorrected", "Authors' correction", "batchmix, semi-supervised")
dd <- rbind(long(Y, versions[1]), long(Y_auth_full, versions[2]), long(Y_bm_semi, versions[3]))
dd$data <- factor(dd$data, versions)

# Figure 1: each PC by batch, before and after correction.
d1 <- tidyr::pivot_longer(dd, all_of(c("PC1", "PC2", "PC3")), names_to = "PC")
fig1 <- ggplot(d1, aes(batch, value, colour = class, shape = class)) +
  geom_point(position = position_jitter(width = 0.18, height = 0, seed = 1), size = 1.6, alpha = 0.85) +
  facet_grid(PC ~ data, scales = "free_y") +
  scale_colour_manual(values = class_col, name = NULL) + scale_shape_manual(values = class_shape, name = NULL) +
  labs(x = "Batch", y = "Score",
    title = "Batch offsets on PC2 and PC3 (mainly batches 7 and 8) are removed by batchmix",
    subtitle = sprintf("MTBLS79, first three of the %d PCs fitted. PC1 = %.0f%%, PC2 = %.0f%%, PC3 = %.0f%% of variance (uncorrected).",
      n_pc, 100 * ve[1], 100 * ve[2], 100 * ve[3]))
ggsave(out("fig1_scores_by_batch.png"), fig1, width = 9, height = 6.5, dpi = 200, bg = "white")

# Figure 2: PC1 vs PC2.
fig2 <- ggplot(dd, aes(PC1, PC2, colour = class, shape = class)) +
  geom_point(size = 1.6, alpha = 0.85) +
  facet_wrap(~data, nrow = 1) +
  scale_colour_manual(values = class_col, name = NULL) + scale_shape_manual(values = class_shape, name = NULL) +
  labs(title = "Corrected data: species separate on PC1; the batch 7-8 offset on PC2 is removed",
    subtitle = "batchmix output is each item's posterior-mean batch-free signal, so it is shrunk towards its class mean")
ggsave(out("fig2_pc1_pc2.png"), fig2, width = 9, height = 3.8, dpi = 200, bg = "white")

# Figure 3: labelling.
d3 <- rbind(
  data.frame(fit = "Semi-supervised: P(true class)", batch = batch, class = cls,
    value = p_true_semi, labelled = ifelse(fixed_semi == 1, "Labelled", "Unlabelled")),
  data.frame(fit = "Unsupervised: co-clustering with own cluster", batch = batch, class = cls,
    value = cocluster, labelled = "Unlabelled")
)
fig3 <- ggplot(d3, aes(factor(batch), value, colour = class, shape = class)) +
  geom_point(position = position_jitter(width = 0.2, height = 0, seed = 2), size = 1.6, alpha = 0.85) +
  facet_grid(labelled ~ fit) +
  scale_colour_manual(values = class_col, name = NULL) + scale_shape_manual(values = class_shape, name = NULL) +
  scale_y_continuous(limits = c(NA, 1)) +
  labs(x = "Batch", y = "Posterior probability",
    title = "Labelling certainty by item",
    subtitle = sprintf("Semi-supervised accuracy on unlabelled items %.0f%%; unsupervised ARI against cow/sheep/QC %.2f",
      100 * mean(pooled_semi$pred[unl] == truth[unl]), ari(pooled_unsup$pred, truth)))
ggsave(out("fig3_labelling.png"), fig3, width = 9, height = 5, dpi = 200, bg = "white")

# Figure 4: batch shifts as contrasts with the mean batch (identified), with
# the authors' implied per-batch offsets for comparison.
# as_draws() drops the default burn-in (half the chain), which equals `burn`.
shift <- posterior::as_draws_rvars(fit_semi)$batch_shift # PCs x batches
contrast <- shift - posterior::rvar_apply(shift, 1, posterior::rvar_mean)
cat(sprintf("\nMax R-hat: batch-shift levels %.2f, contrasts %.3f\n",
  max(posterior::rhat(shift)), max(posterior::rhat(contrast))))
d4 <- expand.grid(PC = pc_names, batch = factor(1:8))
d4$mean <- as.vector(posterior::E(contrast))
d4$lo <- as.vector(posterior::quantile2(contrast, 0.05))
d4$hi <- as.vector(posterior::quantile2(contrast, 0.95))
fig4 <- ggplot(d4, aes(y = batch)) +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_pointrange(aes(x = mean, xmin = lo, xmax = hi), size = 0.25) +
  facet_wrap(~PC, nrow = 1, scales = "free_x") +
  labs(x = "Shift relative to the average batch (posterior mean, 90% interval)", y = "Batch",
    title = "Estimated batch shifts, semi-supervised fit")
ggsave(out("fig4_batch_shifts.png"), fig4, width = 9, height = 3.4, dpi = 200, bg = "white")

# Figure 5: diagnostics.
fig5 <- (plotLikelihoods(fit_semi, burn = burn) + labs(title = "Semi-supervised", x = "Iteration", y = "Complete-data log-likelihood")) +
  (plotLikelihoods(fit_unsup, burn = burn) + labs(title = "Unsupervised", x = "Iteration", y = NULL))
ggsave(out("fig5_traces.png"), fig5, width = 9, height = 3.4, dpi = 200, bg = "white")

saveRDS(list(fit_semi = fit_semi, fit_unsup = fit_unsup, Y = Y, meta = meta, fixed_semi = fixed_semi, pooled_semi = pooled_semi,
  pooled_unsup = pooled_unsup, Y_bm_semi = Y_bm_semi, Y_bm_unsup = Y_bm_unsup, metrics = met, ppc = ppc),
  out("results.rds"))
cat("\nDone.\n")
