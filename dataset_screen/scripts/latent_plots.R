# Figures comparing the latent-space Gibbs prototype with PCA + batchmix.
# Usage: Rscript latent_plots.R <data_dir> <latent_dir> <stamp>
#   data_dir:   batchmix_pc_shift_contrasts.csv (PCA + batchmix shifts)
#   latent_dir: <stamp>_latent_shift_contrasts.csv, <stamp>_latent_corrected_pcs.csv
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]; latent_dir <- args[2]; stamp <- args[3]
out <- function(name) file.path(latent_dir, paste0(stamp, "_", name))

theme_set(theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(),
  legend.position = "top", strip.text = element_text(face = "bold", hjust = 0)))

# Shift contrasts in the PC1-5 basis.
bm <- read.csv(file.path(data_dir, "batchmix_pc_shift_contrasts.csv"))
bm$model <- "PCA + batchmix (5 PCs)"
lt <- read.csv(file.path(latent_dir, paste0(stamp, "_latent_shift_contrasts.csv")))
lt <- lt[lt$mode == "semi", ]
lt$model <- paste0("Latent model, d = ", lt$d)
sh <- rbind(bm[, c("model", "PC", "batch", "mean", "lo", "hi")], lt[, c("model", "PC", "batch", "mean", "lo", "hi")])
sh$model <- factor(sh$model, c("PCA + batchmix (5 PCs)", "Latent model, d = 5", "Latent model, d = 10"))
model_col <- c("#191919", "#257de0", "#f47230")
model_shape <- c(16, 17, 15)
f1 <- ggplot(sh, aes(y = factor(batch), x = mean, xmin = lo, xmax = hi, colour = model, shape = model)) +
  geom_vline(xintercept = 0, colour = "grey75") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.25) +
  facet_wrap(~PC, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = model_col, name = NULL) + scale_shape_manual(values = model_shape, name = NULL) +
  labs(x = "Batch shift relative to the average batch, projected on each PC (posterior mean, 90% interval)", y = "Batch",
    title = "The two models agree on the batch shifts where batch is strong (PC2, PC3)",
    subtitle = "Semi-supervised fits. The latent model estimates shifts in all 2,488 peaks; shown here projected onto the PCA axes.")
ggsave(out("fig_shift_comparison.png"), f1, width = 10, height = 3.8, dpi = 200, bg = "white")

# Corrected scores on PC2 and PC3.
cp <- read.csv(file.path(latent_dir, paste0(stamp, "_latent_corrected_pcs.csv")))
cp <- cp[cp$version %in% c("Uncorrected", "PCA + batchmix", "Latent model, d = 5"), ]
cp$version <- factor(cp$version, c("Uncorrected", "PCA + batchmix", "Latent model, d = 5"))
cp$class <- factor(c(C = "Cow", S = "Sheep", QC = "Pooled QC")[cp$cls], c("Cow", "Sheep", "Pooled QC"))
long <- rbind(transform(cp, PC = "PC2", value = PC2), transform(cp, PC = "PC3", value = PC3))
class_col <- c(Cow = "#257de0", Sheep = "#f47230", `Pooled QC` = "#00b894")
class_shape <- c(Cow = 16, Sheep = 17, `Pooled QC` = 15)
f2 <- ggplot(long, aes(factor(batch), value, colour = class, shape = class)) +
  geom_point(position = position_jitter(width = 0.18, height = 0, seed = 1), size = 1.5, alpha = 0.85) +
  facet_grid(PC ~ version, scales = "free_y") +
  scale_colour_manual(values = class_col, name = NULL) + scale_shape_manual(values = class_shape, name = NULL) +
  labs(x = "Batch", y = "Score",
    title = "Corrected data on the two batch-dominated PCs",
    subtitle = "Latent model: batch shift removed and residuals rescaled, not shrunk to class means; PCA + batchmix: posterior-mean batch-free signal")
ggsave(out("fig_corrected_scores.png"), f2, width = 9, height = 5, dpi = 200, bg = "white")
