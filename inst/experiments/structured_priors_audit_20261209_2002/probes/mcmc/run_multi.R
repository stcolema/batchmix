# Usage: Rscript run_multi.R <seed> <n_chains> <chain_len> <thin> <shift_hn> <translate> <structured> <sample_m_scale> <out>
args <- commandArgs(TRUE)
seed <- as.integer(args[1]); nch <- as.integer(args[2]); len <- as.integer(args[3]); thin <- as.integer(args[4])
hn <- as.numeric(args[5]); tr <- as.logical(args[6]); st <- as.logical(args[7]); smM <- as.logical(args[8]); out <- args[9]
Sys.setenv(PKG_CPPFLAGS = paste0("-I", normalizePath("/home/user/batchmix/src")))
Rcpp::sourceCpp("gw_multi.cpp", cacheDir = "/tmp/claude-0/s/685317286829/scratchpad/audit/mcmc/gw/cache")
set.seed(seed)
t0 <- Sys.time()
o <- gewekeMVN(FALSE, 400000, nch * len, thin, 0.7, 40, 0.5, 40, 40, smM, FALSE, seed, FALSE, FALSE, hn, tr, st, len)
cat("elapsed", format(Sys.time() - t0), "\n")
saveRDS(o, out)
nm <- c("mu00","mu11","logdet0","cov0_00","corr0","m00","m11","S00","S11","N0","w0","mu00*m00","loglam2","coef00","logtau0","node00","logkap_h","logomega","mu00+m00")
ch <- rep(seq_len(nch), each = len)
cat(sprintf("%-9s %8s | between-chain z of indicators at MC quantiles (5,25,50,75,95%%) | z(mean) | IAT(ind75) \n", "stat", "SCmean"))
iat <- function(x) { x <- x - mean(x); if (var(x) == 0) return(NA); a <- acf(x, lag.max = min(2000, length(x) - 1), plot = FALSE)$acf[-1]; k <- which(a < 0.05)[1]; if (is.na(k)) k <- length(a); 1 + 2 * sum(a[seq_len(k)]) }
for (j in seq_len(ncol(o$mc))) {
  a <- o$mc[, j]; b <- o$sc[, j]; if (sd(a) == 0) next
  zq <- sapply(c(.05, .25, .5, .75, .95), function(p) { q <- quantile(a, p); ind <- as.numeric(b <= q)
    cm <- tapply(ind, ch, mean); se <- sqrt(var(cm) / nch + p * (1 - p) / length(a)); (mean(ind) - p) / se })
  cm <- tapply(b, ch, mean); zm <- (mean(b) - mean(a)) / sqrt(var(cm) / nch + var(a) / length(a))
  # IAT of the 75% indicator within chains (average over first 5 chains)
  q75 <- quantile(a, .75); it <- mean(sapply(1:min(5, nch), function(c) iat(as.numeric(b[ch == c] <= q75))))
  cat(sprintf("%-9s %8.4f | %s | %6.2f | %7.1f\n", nm[j], mean(b), paste(sprintf("%5.1f", zq), collapse = " "), zm, it))
}
