# Penalised-complexity prior on the GP standard deviation tau = sqrt(gp_tau2):
# tau ~ Exponential(rate), calibrated so that P(tau > upper) = 0.05
# (Simpson et al. 2017). Base model: no batch variation (tau = 0).
.gpPCProb <- 0.05

# Default `upper`: the 95% quantile of tau under each kernel's default
# Inverse-Gamma(2, rate) prior on tau2 (rates 4, 20 and 1500), so the upper tail
# is unchanged and only the lower tail (weak variation) differs.
.gpPCDefaultUpper <- function(gp_kernel) {
  switch(gp_kernel, matern32 = 3.4, rw1 = 7.5, rw2 = 65)
}

.gpPCRate <- function(gp_sd_prior, gp_sd_upper, gp_kernel) {
  if (!identical(gp_sd_prior, "pc")) {
    if (!is.null(gp_sd_upper)) warning("gp_sd_upper is ignored unless gp_sd_prior = \"pc\".")
    return(0)
  }
  if (is.null(gp_sd_upper)) gp_sd_upper <- .gpPCDefaultUpper(gp_kernel)
  if (!is.numeric(gp_sd_upper) || length(gp_sd_upper) != 1L || !is.finite(gp_sd_upper) || gp_sd_upper <= 0) {
    stop("gp_sd_upper must be NULL or a single positive number.")
  }
  -log(.gpPCProb) / gp_sd_upper
}
