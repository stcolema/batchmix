#' @title Rank-normalized split-Rhat and effective sample size
#' @description Computes the rank-normalized, folded, split-\eqn{\hat{R}}
#' convergence diagnostic and the associated bulk/tail effective sample
#' sizes (ESS) for a set of parallel MCMC chains, following Vehtari, Gelman,
#' Simpson, Carpenter & Burkner (2021), "Rank-normalization, folding, and
#' localization: An improved \eqn{\hat{R}} for assessing convergence of
#' MCMC", \emph{Bayesian Analysis} 16(2), 667-718 - the diagnostic that
#' superseded the classical Gelman-Rubin \eqn{\hat{R}} (Gelman & Rubin,
#' 1992) precisely because the classical version can fail to detect
#' non-convergence in the tails of a distribution, or when chains have very
#' different (but individually stable) variances. This is what
#' \code{rstan}/\code{posterior}/\code{bayesplot} report by default as of
#' Stan 2.29+.
#'
#' Rank-normalizing (replacing each draw by its rank across all chains,
#' transformed to a standard normal quantile) before computing the
#' classical split-\eqn{\hat{R}} formula makes the diagnostic robust to
#' heavy tails and insensitive to the parameter's actual scale; "folding"
#' (repeating the same computation on \eqn{|\theta - \mathrm{median}(\theta)|}
#' and taking the worse of the two) additionally catches chains that agree
#' on location but disagree on scale. \eqn{\hat{R}} values comfortably above
#' 1.01 indicate chains that have not mixed (Vehtari et al., 2021,
#' recommend 1.01 as the threshold, tightened from the older folklore
#' value of 1.1).
#'
#' The bulk ESS is the effective sample size of the rank-normalized split
#' chains; the tail ESS is the smaller of the ESS of the indicators of the 5\%
#' and 95\% quantiles (Vehtari et al., 2021, Section 4.2), which is \code{NA} if
#' either indicator is constant, as in \code{posterior}. The estimators follow \code{posterior} and
#' agree with its \code{rhat()}, \code{ess_bulk()} and \code{ess_tail()}.
#'
#' @param chains A numeric matrix, iterations (rows) x chains (columns), OR
#' a list of numeric vectors (one per chain, need not be equal length after
#' removing burn-in elsewhere - they are truncated to the shortest).
#' @return A list with \code{rhat} (the reported \eqn{\hat{R}}, i.e.
#' \code{max(rhat_bulk, rhat_tail)}), \code{rhat_bulk}, \code{rhat_tail},
#' \code{ess_bulk} and \code{ess_tail}.
#' @references Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. &
#' Burkner, P-C. (2021). Rank-normalization, folding, and localization: An
#' improved \eqn{\hat{R}} for assessing convergence of MCMC. \emph{Bayesian
#' Analysis}, 16(2), 667-718.
#' @export
#' @examples
#' set.seed(1)
#' # Three well-mixed chains targeting the same distribution
#' good_chains <- matrix(rnorm(3000), ncol = 3)
#' rankNormalizedRhat(good_chains)$rhat
#'
#' # Three chains that have not mixed (different means)
#' bad_chains <- cbind(rnorm(1000, 0), rnorm(1000, 2), rnorm(1000, -2))
#' rankNormalizedRhat(bad_chains)$rhat
rankNormalizedRhat <- function(chains) {
  if (is.list(chains)) {
    min_len <- min(vapply(chains, length, integer(1)))
    chains <- vapply(chains, function(x) utils::tail(x, min_len), numeric(min_len))
  }
  if (!is.matrix(chains) || !is.numeric(chains)) {
    stop("`chains` must be a numeric matrix (iterations x chains) or a list of numeric vectors.")
  }
  if (anyNA(chains) || any(!is.finite(chains))) {
    return(list(
      rhat = NA_real_, rhat_bulk = NA_real_, rhat_tail = NA_real_,
      ess_bulk = NA_real_, ess_tail = NA_real_
    ))
  }
  if (nrow(chains) < 4) {
    stop("Need at least 4 iterations per chain (after burn-in) to split.")
  }

  # Split each chain in half (split-Rhat): doubles the number of chains
  # compared, at half the length, so within-chain non-stationarity shows up
  # as a between-"chain" discrepancy too.
  split_chains <- .splitChains(chains)

  bulk <- .rhatAndEss(.rankNormalize(split_chains))
  # Fold about the median of all draws before splitting, as 'posterior' does;
  # with an odd number of draws the split drops the middle one, which would
  # otherwise move the median.
  folded <- .rhatAndEss(.rankNormalize(.splitChains(abs(chains - stats::median(chains)))))

  # Tail ESS (Vehtari et al., 2021, Section 4.2): the smaller of the ESS of the
  # indicators of the 5% and 95% quantiles; undefined (NA) if either indicator is
  # constant, as in 'posterior'.
  # The cut-offs come from the chains before splitting, which matters for an odd
  # number of draws (the split drops the middle one).
  q <- stats::quantile(chains, c(0.05, 0.95), names = FALSE, type = 7)
  ess_q <- vapply(q, function(cut) {
    ind <- .splitChains((chains <= cut) * 1)
    if (all(ind == ind[1])) {
      return(NA_real_)
    }
    .rhatAndEss(ind)$ess
  }, numeric(1))

  list(
    rhat = max(bulk$rhat, folded$rhat),
    rhat_bulk = bulk$rhat,
    rhat_tail = folded$rhat,
    ess_bulk = bulk$ess,
    ess_tail = if (anyNA(ess_q)) NA_real_ else min(ess_q)
  )
}

# Split every chain into two halves, dropping the middle draw if n is odd
.splitChains <- function(x) {
  n <- nrow(x)
  half <- n %/% 2
  cbind(x[seq_len(half), , drop = FALSE], x[n - half + seq_len(half), , drop = FALSE])
}

# Rank-normalise jointly over all draws, across all chains (the ranks must pool
# the chains to be comparable): z = qnorm((r - 3/8) / (S + 1/4)), Blom's
# formula, as in the 'posterior' package.
.rankNormalize <- function(x) {
  r <- rank(x, ties.method = "average")
  z <- stats::qnorm((r - 3 / 8) / (length(r) + 1 / 4))
  matrix(z, nrow = nrow(x), ncol = ncol(x))
}

# Rhat and ESS for (already transformed, split) draws, iterations x chains
.rhatAndEss <- function(x) {
  n <- nrow(x)
  W <- mean(apply(x, 2, stats::var))
  B <- n * stats::var(colMeans(x))
  var_plus <- ((n - 1) / n) * W + B / n
  rhat <- if (W > 0) sqrt(var_plus / W) else NA_real_
  list(rhat = rhat, ess = .effectiveSampleSize(x, W, var_plus))
}

# Multi-chain ESS: rho_t = 1 - (W - mean_j acov_j(t)) / var_plus, with the pairs
# of adjacent autocorrelations summed while positive, made monotone
# non-increasing (Geyer's initial monotone sequence), and the final term added
# as in Vehtari et al. (2021, Section 3.2, eq. 10) and the Stan reference
# manual ("Effective sample size"). The autocovariances use the 1 / n divisor;
# only the lag-0 term is rescaled to the unbiased variance (inside W). As in
# Stan, tau is bounded below by 1 / log10(S) to avoid absurdly large ESS.
.effectiveSampleSize <- function(x, W, var_plus) {
  n <- nrow(x)
  m <- ncol(x)
  total <- m * n
  # Too few draws to estimate any autocorrelation structure: assume none, so a
  # short chain reads as "low ESS" instead of failing
  if (!is.finite(var_plus) || var_plus <= 0 || n < 6) {
    return(if (n < 6) total else NA_real_)
  }

  acov <- vapply(seq_len(m), function(j) {
    stats::acf(x[, j], lag.max = n - 1, plot = FALSE, type = "covariance", demean = TRUE)$acf[, 1, 1]
  }, numeric(n))
  mean_acov <- rowMeans(acov)

  rho_at <- function(lag) 1 - (W - mean_acov[lag + 1]) / var_plus
  rho <- numeric(n)
  rho[1] <- 1
  rho[2] <- rho_at(1)
  even <- 1
  odd <- rho[2]
  t <- 0
  while (t < n - 5 && is.finite(even + odd) && (even + odd) > 0) {
    t <- t + 2
    even <- rho_at(t)
    odd <- rho_at(t + 1)
    if (is.finite(even + odd) && (even + odd) >= 0) {
      rho[t + 1] <- even
      rho[t + 2] <- odd
    }
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) {
      rho[t + 1] <- (rho[t - 1] + rho[t]) / 2
      rho[t + 2] <- rho[t + 1]
    }
  }
  max_t <- t
  if (is.finite(even) && even > 0) {
    rho[max_t + 1] <- even
  }
  tau <- -1 + 2 * sum(rho[seq_len(max_t)]) + rho[max_t + 1]
  tau <- max(tau, 1 / log10(total))
  total / tau
}

#' @title BICM: a posterior-simulation analogue of BIC
#' @description Returns the BICM of Raftery, Newton, Satagopan & Krivitsky
#' (2007, "Estimating the integrated likelihood via posterior simulation
#' using the harmonic mean identity", in \emph{Bayesian Statistics 8}, OUP,
#' eq. 18),
#' \deqn{\mathrm{BICM} = 2 \hat{\ell}_{\max} - \hat{d} \log N,}
#' where \eqn{\hat{\ell}_{\max} = \bar{\ell} + s^2_\ell} and
#' \eqn{\hat{d} = 2 s^2_\ell}, with \eqn{\bar{\ell}} and \eqn{s^2_\ell} the
#' mean and variance of the log-likelihood over the retained posterior
#' draws. Equivalently \eqn{\mathrm{BICM} = 2\{\bar{\ell} - s^2_\ell(\log N - 1)\}}.
#' The estimators come from the approximation that
#' \eqn{\ell_{\max} - \ell_t} is Gamma(d/2, 1) a posteriori, so that its
#' mean and variance are both \eqn{d/2}. \eqn{\hat{d}} is an effective number
#' of parameters, estimated from the draws rather than counted. Higher is
#' better, as elsewhere in this package.
#'
#' The log-likelihood is the chain's \code{observed_likelihood} trace: each
#' unlabelled item's density marginalised over its label,
#' \eqn{\log \sum_k w_k f(x_n \mid \theta_k)}, and each labelled
#' (\code{fixed}) item's joint density at its known label. Raftery et al.
#' advise against estimating \eqn{\ell_{\max}} by the largest log-likelihood
#' among the draws, which can fall well short of it when there are many
#' parameters; earlier versions of this function did that.
#'
#' \strong{Caveats.} (i) The Gamma approximation, and BIC's asymptotic
#' justification, are weak for mixtures, whose posteriors are not regular;
#' treat BICM as a rough guide and prefer predictive criteria
#' (\code{\link{pointwiseLogLik}} with the \code{loo} package) for fully
#' Bayesian comparison. (ii) \eqn{\hat{d}} depends on the posterior variance
#' of the log-likelihood, so it needs enough well-mixed draws; check
#' convergence first (\code{\link{assessConvergence}}). (iii) \eqn{N}, the
#' number of items, is taken as the sample size; Raftery et al. note that
#' the sample size is not always well defined in hierarchical models.
#' (iv) The likelihood is that of the sampler's working data: for an item
#' with missing entries (and for the probit/censored columns of
#' \code{type = "MVN_MIXED"}) it includes the imputed or latent values
#' rather than integrating them out, so BICM is not the criterion for the
#' observed data when there are missing, censored or binary entries and
#' should not be used to compare against a model without them.
#' @param chain A single chain, as returned by
#' \code{\link{batchSemiSupervisedMixtureModel}} (or one element of the
#' output of \code{\link{fitBatchMix}}).
#' @param burn Number of iterations to discard as burn-in. Defaults to half
#' the chain length, or the adaptation period \code{n_burn} of an
#' auto-tuned chain if that is longer, as in \code{\link{assessConvergence}}.
#' @return A single number: the BICM of the chain, with attributes
#' \code{l_max} (\eqn{\hat{\ell}_{\max}}) and \code{d_eff} (\eqn{\hat{d}}).
#' @references Raftery, A. E., Newton, M. A., Satagopan, J. M. and
#' Krivitsky, P. N. (2007). Estimating the integrated likelihood via
#' posterior simulation using the harmonic mean identity. In
#' \emph{Bayesian Statistics 8}, 1-45. Oxford University Press.
#' @export
calcBICM <- function(chain, burn = NULL) {
  loglik <- as.vector(chain$observed_likelihood)
  if (length(loglik) == 0L) {
    stop("chain has no observed_likelihood trace.")
  }
  N <- chain$N
  if (is.null(N)) {
    stop("chain does not record N, the number of items.")
  }
  n_iter <- chain$n_iter
  thin <- chain$thin
  if (is.null(burn)) {
    burn <- .defaultBurn(chain)
  }
  # A chain already trimmed by processMCMCChain() holds fewer draws than the
  # sampler saved; its burn-in has been applied, so do not drop more.
  already_burned <- !is.null(n_iter) && !is.null(thin) && length(loglik) < floor(n_iter / thin)
  first_retained <- if (is.null(thin) || already_burned) 1L else .firstRetainedDraw(burn, thin)
  loglik <- loglik[min(first_retained, length(loglik)):length(loglik)]
  if (length(loglik) < 2L) {
    stop("BICM needs at least two retained draws.")
  }

  s2 <- stats::var(loglik)
  l_max <- mean(loglik) + s2
  d_eff <- 2 * s2
  structure(2 * l_max - d_eff * log(N), l_max = l_max, d_eff = d_eff)
}

#' @title Assess MCMC convergence across chains and identify the best chain
#' @description The single entry point for the convergence-checking part of
#' the Bayesian workflow this package supports: computes the
#' rank-normalized split-\eqn{\hat{R}} and bulk/tail ESS (see
#' \code{\link{rankNormalizedRhat}}) for a set of chains from
#' \code{\link{runMCMCChains}}, and identifies which chain has the best
#' (highest, post-burn-in mean) BIC.
#'
#' \strong{Why the complete-data log-likelihood/BIC trace, not the raw
#' cluster parameters}: mixture models are only identified up to a
#' permutation of the cluster labels ("label switching") - cluster 1 in one
#' chain may correspond to cluster 2 in another, purely by chance, with no
#' bearing on convergence. Computing \eqn{\hat{R}} directly on the raw
#' \code{mu}/\code{cov}/\code{m}/\code{S} arrays would conflate genuine
#' non-convergence with harmless label permutation and can be badly
#' misleading. The complete-data log-likelihood (and BIC, a fixed
#' transformation of it) is invariant to label permutation, so it is the
#' safe default target for this diagnostic; see Stephens (2000), "Dealing
#' with label switching in mixture models", JRSS-B 62(4), and Celeux, Hurn
#' & Robert (2000), JASA 95(451), for the label-switching problem in
#' general, and \code{\link{minVI}} for point-estimate summarisation that
#' works around it via the posterior similarity matrix instead of the raw
#' labels.
#' @param mcmc_chains Output of \code{\link{runMCMCChains}}.
#' @param burn Number of iterations to discard as burn-in before computing
#' diagnostics. Defaults to half the chain length, or the adaptation period
#' \code{n_burn} of an auto-tuned chain if that is longer: draws taken while
#' the proposals were adapting do not come from one fixed Markov kernel.
#' @param statistic Which permutation-invariant trace to assess
#' convergence on: \code{"complete_likelihood"} (default),
#' \code{"observed_likelihood"} or \code{"BIC"}.
#' @return A list with \code{rhat}, \code{ess_bulk}, \code{ess_tail} (from
#' \code{\link{rankNormalizedRhat}} on \code{statistic}), \code{chain_bic}
#' (a vector of each chain's post-burn-in mean BIC), \code{chain_bicm}
#' (each chain's BICM, see \code{\link{calcBICM}}; use this, not the mean
#' BIC, to compare models), \code{best_chain} (the
#' index of the chain with the highest mean BIC) and \code{statistic} (which
#' trace was used).
#' @export
assessConvergence <- function(mcmc_chains,
                              burn = NULL,
                              statistic = c("complete_likelihood", "observed_likelihood", "BIC")) {
  statistic <- match.arg(statistic)
  n_chains <- length(mcmc_chains)
  if (n_chains < 2) {
    stop("Need at least 2 chains to assess convergence.")
  }

  n_iter <- mcmc_chains[[1]]$n_iter
  thin <- mcmc_chains[[1]]$thin
  if (is.null(burn)) {
    burn <- max(vapply(mcmc_chains, .defaultBurn, numeric(1)))
  }
  first_retained <- .firstRetainedDraw(burn, thin)

  traces <- lapply(mcmc_chains, function(ch) {
    n_saved <- length(ch[[statistic]])
    ch[[statistic]][min(first_retained, n_saved):n_saved]
  })

  diag <- rankNormalizedRhat(traces)

  chain_bic <- vapply(mcmc_chains, function(ch) {
    n_saved <- length(ch$BIC)
    mean(ch$BIC[min(first_retained, n_saved):n_saved])
  }, numeric(1))

  chain_bicm <- vapply(mcmc_chains, function(ch) as.numeric(calcBICM(ch, burn = burn)), numeric(1))

  structure(
    list(
      rhat = diag$rhat,
      rhat_bulk = diag$rhat_bulk,
      rhat_tail = diag$rhat_tail,
      ess_bulk = diag$ess_bulk,
      ess_tail = diag$ess_tail,
      chain_bic = chain_bic,
      chain_bicm = chain_bicm,
      best_chain = which.max(chain_bic),
      statistic = statistic
    ),
    class = "batchmix_convergence"
  )
}

#' @title Extract the best chain from a set of MCMC chains
#' @description Returns the single chain identified as "best" (highest
#' post-burn-in mean BIC) by \code{\link{assessConvergence}} - a convenience
#' for any downstream step that needs one chain rather than a pooled set
#' (\code{\link{predictFromMultipleChains}} pools all chains instead, which
#' is usually preferable when every chain has converged; use this when you
#' specifically want a single representative chain, e.g. to inspect or
#' \code{\link{continueChain}}). If \code{mcmc_chains} was produced by
#' \code{\link{runMCMCChains}}, its attached \code{"best_chain"}/
#' \code{"convergence"} attributes are reused rather than recomputed;
#' otherwise \code{\link{assessConvergence}} is called on the fly.
#' @param mcmc_chains Output of \code{\link{runMCMCChains}}.
#' @param burn Only used if convergence has not already been attached/
#' computed; see \code{\link{assessConvergence}}.
#' @return The single best chain (a named list, as returned by
#' \code{\link{batchSemiSupervisedMixtureModel}}), with its convergence
#' diagnostics attached as \code{attr(., "convergence")}.
#' @export
getBestChain <- function(mcmc_chains, burn = NULL) {
  convergence <- attr(mcmc_chains, "convergence")
  best_chain <- attr(mcmc_chains, "best_chain")

  if (is.null(convergence) || is.null(best_chain)) {
    convergence <- assessConvergence(mcmc_chains, burn = burn)
    best_chain <- convergence$best_chain
  }

  out <- mcmc_chains[[best_chain]]
  attr(out, "convergence") <- convergence
  out
}
