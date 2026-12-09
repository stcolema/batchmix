# Usage: Rscript blk_exact.R <seed> <n_iter> <lam_true> <tau_true>
args <- commandArgs(TRUE); seed <- as.integer(args[1]); n_iter <- as.integer(args[2])
lam_true <- as.numeric(args[3]); tau_true <- as.numeric(args[4]); sat <- length(args) >= 5 && args[5] == "sat"
Sys.setenv(PKG_CPPFLAGS = paste0("-I", normalizePath("/home/user/batchmix/src")))
Rcpp::sourceCpp("blk_exact.cpp", cacheDir = "/tmp/claude-0/s/685317286829/scratchpad/audit/mcmc/blk/cache")
set.seed(seed)
P <- 2; delta2 <- 1.7; hn <- 0.5; tau_sd <- 0.5
if (sat) { B <- 4; Z <- scale(cbind(c(1, 0, 0, 0), c(0, 1, 0, 0), c(0, 0, 1, 0)), scale = FALSE); grp <- c(0L, 0L, 0L)
} else { B <- 6; Z <- scale(cbind(c(-1, -1, 0, 0, 1, 1), c(0.3, -0.5, 1.2, -0.7, 0.1, -0.4)), scale = FALSE); grp <- c(0L, 0L) }
C <- lapply(1:B, function(b) { A <- matrix(rnorm(P * P), P); A %*% t(A) * 0.3 + 0.05 * diag(P) })
Cinv <- array(0, c(P, P, B)); for (b in 1:B) Cinv[, , b] <- solve(C[[b]])
alpha <- matrix(rnorm(P * ncol(Z), 0, sqrt(delta2) * tau_true), P)
m <- alpha %*% t(Z) + matrix(rnorm(P * B, 0, sqrt(delta2) * lam_true), P)
Y <- m + sapply(1:B, function(b) t(chol(C[[b]])) %*% rnorm(P))
# exact log posterior on (eta = log lambda, u = log tau)
ZZ <- Z %*% t(Z)
yv <- as.vector(Y)  # feature fastest within batch
Cblk <- matrix(0, P * B, P * B); for (b in 1:B) { i <- (b - 1) * P + 1:P; Cblk[i, i] <- C[[b]] }
lp <- function(eta, u) {
  lam2 <- exp(2 * eta); t2 <- exp(2 * u)
  S <- Cblk + delta2 * lam2 * diag(P * B) + delta2 * t2 * kronecker(ZZ, diag(P))
  R <- chol(S); z <- backsolve(R, yv, transpose = TRUE)
  -sum(log(diag(R))) - 0.5 * sum(z^2) - lam2 / (2 * hn^2) + eta - t2 / (2 * tau_sd^2) + u
}
ge <- seq(-25, 1, length.out = 841); gu <- seq(-25, 1, length.out = 841)
L <- outer(ge, gu, Vectorize(lp)); W <- exp(L - max(L)); W <- W / sum(W)
pe <- rowSums(W); pu <- colSums(W)
t0 <- Sys.time()
o <- blkChain(Y, Cinv, Z, grp, delta2, hn, tau_sd, TRUE, n_iter, seed, 0.25, 0.5)$draws
cat("elapsed", format(Sys.time() - t0), "\n")
keep <- o[-(1:1000), ]
bm <- function(x, nb = 50) { b <- split(x, cut(seq_along(x), nb, labels = FALSE)); sd(vapply(b, mean, 0)) / sqrt(nb) }
iat <- function(x) { x <- x - mean(x); a <- acf(x, lag.max = 500, plot = FALSE)$acf[-1]; k <- which(a < 0.05)[1]; if (is.na(k)) k <- 500; 1 + 2 * sum(a[1:k]) }
cat(sprintf("grid mass eta<-9: %.2e, u<-9: %.2e; chain frac eta<-9: %.2e\n", sum(pe[ge < -9]), sum(pu[gu < -9]), mean(keep[,1] < -9))); cat(sprintf("lam_true %.3f tau_true %.3f; IAT log lambda %.1f, log tau %.1f\n", lam_true, tau_true, iat(keep[, 1]), iat(keep[, 2])))
for (v in 1:2) {
  g <- if (v == 1) ge else gu; pm <- if (v == 1) pe else pu; x <- keep[, v]
  cdf <- cumsum(pm); qs <- sapply(c(.05, .25, .5, .75, .95), function(p) g[which(cdf >= p)[1]])
  pex <- sapply(qs, function(q) sum(pm[g < q - 1e-12]) + 0.5 * sum(pm[abs(g - q) < 1e-12]))
  z <- sapply(seq_along(qs), function(i) { ind <- as.numeric(x <= qs[i]); (mean(ind) - pex[i]) / bm(ind) })
  cat(sprintf("%s: exact mean %.4f chain mean %.4f (z %.2f) | quantile-indicator z %s\n", c("log lambda", "log tau")[v],
    sum(g * pm), mean(x), (mean(x) - sum(g * pm)) / bm(x), paste(sprintf("%5.1f", z), collapse = " ")))
}
