# Usage: Rscript run_geweke_block.R <seed> <n_sc>
# Geweke test of the collapsed shift/scale block alone (see geweke_block.cpp).
# z-scores use batch means over 400 batches.
args <- commandArgs(TRUE)
Sys.setenv(PKG_CPPFLAGS = paste0("-I", normalizePath("../../../src")))
Rcpp::sourceCpp("geweke_block.cpp")
set.seed(as.integer(args[1])); n <- as.integer(args[2])
o <- blockGeweke(1e6, n, 0.5)
nm <- c("loglam2", "m00", "m13")
bm <- function(x, nb = 400) { b <- split(x, cut(seq_along(x), nb, labels = FALSE)); sd(vapply(b, mean, 0)) / sqrt(nb) }
for (j in 1:3) { a <- o$mc[, j]; b <- o$sc[, j]; if (sd(a) == 0) next
  z <- (mean(b) - mean(a)) / sqrt(var(a)/length(a) + bm(b)^2)
  zq <- sapply(c(.05,.25,.5,.75,.95), function(p) { q <- quantile(a, p); i <- as.numeric(b <= q); (mean(i) - p) / sqrt(bm(i)^2 + p*(1-p)/length(a)) })
  cat(sprintf("%-8s %8.4f %8.4f z %6.2f | %s\n", nm[j], mean(a), mean(b), z, paste(sprintf("%5.1f", zq), collapse=" "))) }
