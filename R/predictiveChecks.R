#' @title Simulate from the prior predictive distribution
#' @description Draws parameters from the model's priors (never conditioning
#' on any observed cluster/batch likelihood) and simulates full replicate
#' datasets from them, for a prior predictive check - "does the model, before
#' seeing any data, generate datasets that look like the kind of thing we
#' expect to see?" (Gelman, Carlin, Stern, Dunson, Vehtari & Rubin, 2013,
#' \emph{Bayesian Data Analysis}, 3rd ed., Section 6.1 and 6.3-6.4; Gelman et
#' al., 2020, "Bayesian Workflow", arXiv:2011.01808, Section 2.1). This is
#' the standard first check in a Bayesian workflow, done before the model
#' ever touches the real clustering/batch structure: if simulated datasets
#' routinely look absurd (implausible scales, degenerate clusters, batch
#' shifts far larger than any plausible batch effect), that is a sign the
#' prior - not yet the data or the likelihood - needs reconsidering.
#'
#' The priors used here are empirical-Bayes (their location/scale are
#' derived from \code{X}'s own summary statistics, exactly as the real
#' sampler's constructor computes them - see \code{src/mvnSampler.cpp} /
#' \code{src/mvnSamplerSeparationStrategy.cpp}), so this is not a check of
#' a data-independent prior; it checks whether the empirical-Bayes
#' construction itself produces sensible simulated data at this \code{K}/
#' \code{B}, before any label or cluster/batch structure has been fit.
#'
#' \strong{'MVN', 'MVT', 'MVN_LKJ' and 'MVN_MIXED' are supported.} For
#' \code{type = "MVN_MIXED"}, every column simulates the same underlying
#' latent Gaussian draw as \code{"MVN_LKJ"} (the model \code{"MVN_MIXED"}
#' shares with it), then binary/probit-linked columns
#' (\code{column_type == 1}) are thresholded at 0 (Albert & Chib, 1993) to
#' produce the replicated \{0, 1\} observation - matching \code{sigma}/
#' \code{S} being fixed at 1 for those columns in \code{sampleCovPrior()}/
#' \code{sampleSPrior()} (\code{src/mvnSamplerMixed.cpp}), the standard
#' probit-identification device. Every replicate is fully observed (no
#' \code{NA}/censoring), including at cells missing or censored in the real
#' data: the model's own assumption is that those cells are draws from
#' exactly the same distribution as every other cell (ignorable
#' missingness; censoring only affects what is *recorded*, not the
#' underlying generative draw), so simulating them like any other cell is
#' the model-consistent replicate. \code{\link{plotPredictiveCheck}}'s
#' \code{censor_code} argument then censors the real data and the
#' replicates at common limits, so that like is compared with like - see
#' its documentation.
#'
#' @param X Data matrix (items in rows), used only to derive the
#' empirical-Bayes prior location/scale (its own values are never reused
#' directly) - the same summary statistics
#' (\code{colMeans(X)}/\code{cov(X)}) that \code{batchSemiSupervisedMixtureModel()}
#' computes internally when \code{type} is 'MVN', 'MVT', 'MVN_LKJ' or
#' 'MVN_MIXED'. Missing entries (\code{NA}/\code{NaN}) are allowed here too -
#' they are replaced by their column mean only for this hyperparameter
#' derivation (mirroring the C++ samplers' own empirical-Bayes setup
#' exactly), never imputed via the real per-sweep data augmentation used in
#' an actual fit, since a prior predictive draw does not condition on any
#' observed data at all. For \code{type = "MVN_MIXED"}, binary columns'
#' raw \{0, 1\} values are used as-is for this derivation too (again
#' mirroring the C++ constructor exactly), not any latent-scale transform.
#' @param batch_vec Observed batch label for each row of X.
#' @param K_max The number of clusters to simulate.
#' @param type One of 'MVN', 'MVT', 'MVN_LKJ', 'MVN_MIXED' (see
#' \code{\link{batchSemiSupervisedMixtureModel}} for what each means).
#' @param column_type Only used if \code{type = "MVN_MIXED"}: a P-vector,
#' \code{0} for a continuous column, \code{1} for a binary/probit column -
#' see \code{\link{batchSemiSupervisedMixtureModel}}. Required for that type.
#' @param alpha Symmetric Dirichlet concentration for the prior cluster
#' weights (ignored if \code{concentration} is given); defaults to
#' \code{1 / K_max}, as in the fitting functions. Only used when the
#' weights are global (\code{batch_weight_prior = "global"}).
#' @param concentration K-vector of Dirichlet concentrations for the prior
#' cluster weights; defaults to \code{rep(alpha, K)}. Only used when the
#' weights are global.
#' @param m_scale The batch-shift prior scale hyperparameter. \code{NULL}
#' (the default, matching the fitting functions, which sample it) draws it
#' afresh for every dataset from its InvGamma(3, 1) hyperprior; a number
#' fixes it, as \code{sample_m_scale = FALSE} does when fitting.
#' @param rho,theta Shape and scale of the batch-scale prior,
#' \eqn{S_{b,p} - 1 \sim \mathrm{InvGamma}(\rho, \theta)}; with
#' \code{sample_s_scale = TRUE} they fix the prior mean
#' \eqn{\theta / (\rho - 1)} while \eqn{\rho} is redrawn (see below).
#' @param sample_s_scale,s_scale_shape,s_scale_rate If \code{TRUE} (the
#' default, matching the fitting functions) the concentration of the
#' batch-scale prior is drawn for every dataset as \eqn{\rho - 2 \sim
#' \mathrm{Gamma}(}\code{s_scale_shape}\eqn{,}\code{s_scale_rate}\eqn{)},
#' with \eqn{\theta} set to keep the prior mean fixed; \code{FALSE} uses
#' the given \code{rho}, \code{theta} as they are.
#' @param batch_weight_prior \code{"partial_pooling"}, \code{"global"} or
#' \code{NULL} (the default: partial pooling if there is more than one
#' batch, otherwise global), as in \code{\link{runBatchMix}}. Under partial
#' pooling each class's logit (weights are their softmax) has a
#' population mean \eqn{N(0, }\code{pp_mu_prior_sd}\eqn{^2)} (over the K
#' classes, restricted to sum to zero) and variance
#' InvGamma(\code{pp_tau2_shape}, \code{pp_tau2_rate}), and each batch's
#' logit is drawn from them; the returned \code{params$w_batch} holds
#' the resulting B x K weights. (\code{"gp"} is not simulated.)
#' @param kappa Prior precision multiplier of the cluster means, as in
#' \code{\link{runBatchMix}}.
#' @param pp_tau2_shape,pp_tau2_rate,pp_mu_prior_sd Partial-pooling
#' hyperparameters; see \code{batch_weight_prior}.
#' @param eta LKJ concentration parameter; only used if \code{type} is
#' 'MVN_LKJ' or 'MVN_MIXED'.
#' @param t_df_shape,t_df_rate,t_df_loc Hyperparameters of the (shifted
#' Gamma) prior on the cluster degrees of freedom; only used if \code{type}
#' is 'MVT'. Defaults match \code{mvtSampler}'s own defaults
#' (\code{psi = 2, chi = 0.1, t_loc = 2}).
#' @param n_datasets Number of independent prior predictive datasets to
#' draw.
#' @param K Deprecated; use \code{K_max}.
#' @param batch_info,batch_info_scale,sample_batch_info_scale Batch-level
#' covariates for the batch-shift prior, as in \code{\link{runBatchMix}}.
#' @param class_hierarchy,hierarchy_kappa,hierarchy_kappa_shape,hierarchy_kappa_rate,hierarchy_node_scale,sample_hierarchy_node_scale,hierarchy_share_scales
#' Class hierarchy for the class-mean (and, optionally, marginal standard
#' deviation) prior, as in \code{\link{runBatchMix}}; here
#' \code{class_hierarchy} has one row per simulated component.
#' @param shift_sd_prior_scale Half-normal prior scale for the batch-shift
#' standard deviation, as in \code{\link{runBatchMix}}.
#' @return A list of length \code{n_datasets}; each element is a list with
#' \code{X} (the simulated, fully-observed N x P data matrix), \code{labels}
#' (the simulated N-vector of prior cluster draws, 0-indexed) and
#' \code{params} (the drawn mu/cov/m/S and weights \code{w} - the
#' N-weighted average across batches under partial pooling, with the per-batch
#' weights in \code{w_batch} - and rho, and t_df if \code{type ==
#' "MVT"}).
#' @seealso \code{\link{simulatePosteriorPredictive}},
#' \code{\link{plotPredictiveCheck}}
#' @export
simulatePriorPredictive <- function(X,
                                    batch_vec,
                                    K_max,
                                    type = c("MVN", "MVT", "MVN_LKJ", "MVN_MIXED"),
                                    column_type = NULL,
                                    alpha = NULL,
                                    concentration = NULL,
                                    m_scale = NULL,
                                    rho = 3.0,
                                    theta = 1.0,
                                    sample_s_scale = TRUE,
                                    s_scale_shape = 2.0,
                                    s_scale_rate = 1.0,
                                    batch_weight_prior = NULL,
                                    pp_tau2_shape = 2.0,
                                    pp_tau2_rate = 1.0,
                                    pp_mu_prior_sd = 10.0,
                                    kappa = 0.01,
                                    eta = 1.0,
                                    t_df_shape = 2.0,
                                    t_df_rate = 0.1,
                                    t_df_loc = 2.0,
                                    n_datasets = 1,
                                    K = NULL,
                                    batch_info = NULL,
                                    batch_info_scale = 0.5,
                                    sample_batch_info_scale = TRUE,
                                    class_hierarchy = NULL,
                                    hierarchy_kappa = NULL,
                                    hierarchy_kappa_shape = 1.0,
                                    hierarchy_kappa_rate = 1.0,
                                    hierarchy_node_scale = 1.0,
                                    sample_hierarchy_node_scale = TRUE,
                                    hierarchy_share_scales = FALSE,
                                    shift_sd_prior_scale = NULL) {
  K_max <- .batchmixRenamedArg(
    if (missing(K_max)) NULL else K_max, K, "K_max", "K", "simulatePriorPredictive",
    required = TRUE
  )
  K <- K_max
  type <- match.arg(type)
  is_mixed <- type == "MVN_MIXED"

  if (!is.matrix(X)) {
    stop("X is not a matrix. Data should be in matrix format.")
  }
  if (length(batch_vec) != nrow(X)) {
    stop("The number of rows in X and the number of batch labels are not equal.")
  }

  N <- nrow(X)
  P <- ncol(X)

  if (is_mixed) {
    if (is.null(column_type)) {
      stop("column_type must be supplied when type = 'MVN_MIXED'.")
    }
    if (length(column_type) != P) {
      stop("column_type must have one entry per column of X (length P).")
    }
  }

  batch_info_prep <- .prepareBatchInfo(batch_info, batch_vec, length(unique(batch_vec)))
  if (!is.null(class_hierarchy)) {
    class_hierarchy <- as.matrix(class_hierarchy)
    if (nrow(class_hierarchy) != K || !all(class_hierarchy %in% c(0, 1))) {
      stop("class_hierarchy must be a K_max x J 0/1 matrix.")
    }
  }
  if (isTRUE(hierarchy_share_scales) && (is.null(class_hierarchy) || !type %in% c("MVN_LKJ", "MVN_MIXED"))) {
    stop("hierarchy_share_scales = TRUE needs a class_hierarchy and type 'MVN_LKJ' or 'MVN_MIXED'.")
  }

  if (!any(batch_vec == 0)) {
    batch_vec <- as.numeric(as.factor(batch_vec)) - 1
  }
  B <- length(unique(batch_vec))

  if (is.null(concentration)) {
    concentration <- rep(if (is.null(alpha)) 1 / K else alpha, K)
  }

  if (is.null(batch_weight_prior)) {
    batch_weight_prior <- if (B > 1) "partial_pooling" else "global"
  } else {
    batch_weight_prior <- match.arg(batch_weight_prior, c("partial_pooling", "global"))
  }
  s_scale_prior_mean <- theta / (rho - 1.0)
  if (sample_s_scale && rho <= 2) {
    stop("sample_s_scale = TRUE requires rho > 2.")
  }

  # Empirical-Bayes hyperparameters. Mirrors mvnSampler::mvnSampler() /
  # mvnSamplerSeparationStrategy::mvnSamplerSeparationStrategy() exactly
  # (kappa is the user-settable prior precision multiplier of the cluster
  # means, default 0.01, in both), including their
  # column-mean imputation of any missing entry for this one-off
  # calculation only (see imputeColumnMeans() in
  # src/genericFunctions.cpp) - this function never fits a model to X, so
  # there is no per-sweep augmentation step to mirror beyond that.
  nu <- P + 2
  X_imputed <- X
  if (anyNA(X_imputed)) {
    col_means <- colMeans(X_imputed, na.rm = TRUE)
    for (p in seq_len(P)) {
      na_idx <- is.na(X_imputed[, p])
      X_imputed[na_idx, p] <- col_means[p]
    }
  }
  xi <- colMeans(X_imputed)
  global_cov <- stats::cov(X_imputed)
  iw_scale <- global_cov / K^(2 / P)
  delta_2 <- mean(diag(global_cov))
  sample_m_scale <- is.null(m_scale)
  lambda_2 <- if (sample_m_scale) NA_real_ else m_scale
  # m(p, b) ~ N(batch_shift_prior_mean, delta_2 * lambda_2), i.e. standard
  # deviation sqrt(delta_2 * lambda_2) - see sampleMPrior() in
  # src/mvnSampler.cpp/mvnSamplerSeparationStrategy.cpp:
  # batch_shift_prior_precision there is a PRECISION (1 / (delta_2 *
  # lambda_2)), so the standard deviation multiplying the standard normal
  # draw is its inverse square root, not the precision (or its reciprocal)
  # directly.
  batch_shift_prior_scale <- if (sample_m_scale) NA_real_ else sqrt(delta_2 * lambda_2)
  S_loc <- 1.0

  # Feature variances: the scale of the class-hierarchy node effects
  # (mvnSampler::initialiseClassHierarchy()).
  feature_var <- apply(X_imputed, 2, stats::var)
  feature_var[!(feature_var > 0)] <- 1

  draw_cov <- function(log_sigma_mean = rep(0.5 * log(0.72), P), log_sigma_sd = 1.0) {
    if (type == "MVN_LKJ" || is_mixed) {
      # Fixed (data-independent) priors: R_k ~ LKJ(eta), log(sigma_{k,p}) ~
      # N(beta, xi) with beta/xi the same fixed constants as
      # mvnSamplerSeparationStrategy.h (beta = 0.5 * log(0.72), xi = 1.0),
      # unless the class hierarchy shares them (hierarchy_share_scales).
      R_k <- sampleLKJCorrelationMatrix(P, eta)
      sigma_k <- exp(stats::rnorm(P, mean = log_sigma_mean, sd = log_sigma_sd))
      # Binary columns' marginal SD is fixed at 1 (the standard probit
      # identification device - see sampleCovPrior() in
      # src/mvnSamplerMixed.cpp); correlations are still free.
      if (is_mixed) {
        sigma_k[column_type == 1] <- 1.0
      }
      diag(sigma_k, P) %*% R_k %*% diag(sigma_k, P)
    } else {
      # Inverse-Wishart(iw_scale, nu).
      solve(stats::rWishart(1, nu, solve(iw_scale))[, , 1])
    }
  }

  simulate_one <- function() {
    # Batch-specific prior weights. Partial pooling: each class's logit has
    # a population mean and variance, and every batch's logit is an
    # exchangeable draw around them (sampler::updatePartialPoolingWeights()).
    # Global: one weight vector, w ~ Dirichlet(concentration), via the same
    # Gamma-normalisation sampler::updateWeights() uses when every N_k is 0.
    if (batch_weight_prior == "partial_pooling") {
      # K exchangeable logits per batch (no reference class): population
      # mean mu ~ N(0, pp_mu_prior_sd^2 I) restricted to sum(mu) = 0, class
      # variances tau2_k ~ InvGamma, eta_bk ~ N(mu_k, tau2_k), weights =
      # softmax(eta_b) (sampler::updatePartialPoolingWeights()).
      pp_mu <- stats::rnorm(K, 0, pp_mu_prior_sd)
      pp_mu <- pp_mu - mean(pp_mu)
      pp_tau2 <- 1 / stats::rgamma(K, shape = pp_tau2_shape, rate = pp_tau2_rate)
      eta <- matrix(stats::rnorm(B * K, rep(pp_mu, each = B), sqrt(rep(pp_tau2, each = B))), nrow = B)
      expo <- exp(eta - apply(eta, 1, max))
      w_batch <- expo / rowSums(expo)
      N_b <- tabulate(batch_vec + 1L, nbins = B)
      w <- as.numeric(crossprod(N_b, w_batch) / sum(N_b))
    } else {
      g <- stats::rgamma(K, shape = concentration, rate = 1)
      w <- g / sum(g)
      w_batch <- matrix(w, B, K, byrow = TRUE)
    }

    # Batch-shift prior scale (sampled per dataset when m_scale = NULL, as the
    # sampler's own default does) and batch-scale concentration.
    shift_scale <- if (sample_m_scale && !is.null(shift_sd_prior_scale)) {
      sqrt(delta_2) * abs(stats::rnorm(1, 0, shift_sd_prior_scale))
    } else if (sample_m_scale) {
      sqrt(delta_2 / stats::rgamma(1, shape = 3, rate = 1))
    } else {
      batch_shift_prior_scale
    }
    if (sample_s_scale) {
      rho_draw <- 2 + stats::rgamma(1, shape = s_scale_shape, rate = s_scale_rate)
      theta_draw <- s_scale_prior_mean * (rho_draw - 1)
    } else {
      rho_draw <- rho
      theta_draw <- theta
    }

    # Class hierarchy (mvnSampler.h): node effects nu, the lineage
    # dispersion kappa_h and, optionally, shared log standard deviations.
    mu_centre <- matrix(xi, P, K)
    kappa_k <- rep(kappa, K)
    log_sigma_mean <- matrix(0.5 * log(0.72), P, K)
    log_sigma_sd <- rep(1.0, K)
    if (!is.null(class_hierarchy)) {
      J <- ncol(class_hierarchy)
      has_parent <- rowSums(class_hierarchy) > 0
      kappa_h <- if (is.null(hierarchy_kappa)) {
        stats::rgamma(1, shape = hierarchy_kappa_shape, rate = hierarchy_kappa_rate)
      } else {
        hierarchy_kappa
      }
      omega <- if (isTRUE(sample_hierarchy_node_scale)) {
        abs(stats::rnorm(1)) * hierarchy_node_scale
      } else {
        hierarchy_node_scale
      }
      nu <- matrix(stats::rnorm(P * J, 0, omega * sqrt(feature_var)), P, J)
      mu_centre <- mu_centre + nu %*% t(class_hierarchy)
      kappa_k[has_parent] <- kappa_h
      if (isTRUE(hierarchy_share_scales)) {
        s_h <- abs(stats::rnorm(1))
        w_h <- abs(stats::rnorm(1))
        zeta <- matrix(stats::rnorm(P * J, 0, w_h), P, J)
        if (is_mixed) zeta[column_type == 1, ] <- 0
        log_sigma_mean <- log_sigma_mean + zeta %*% t(class_hierarchy)
        log_sigma_sd[has_parent] <- s_h
      }
    }

    mu <- matrix(0, P, K)
    cov <- array(0, dim = c(P, P, K))
    t_df <- rep(NA_real_, K)
    for (k in seq_len(K)) {
      cov[, , k] <- draw_cov(log_sigma_mean[, k], log_sigma_sd[k])
      mu[, k] <- as.numeric(.mvtnormCholRnorm(mu_centre[, k], cov[, , k] / kappa_k[k]))
      if (type == "MVT") {
        t_df[k] <- t_df_loc + stats::rgamma(1, shape = t_df_shape, rate = t_df_rate)
      }
    }

    # Batch-level covariates (mvnSampler.h): the shifts' prior centre is a
    # regression on them.
    m_centre <- matrix(0, P, B)
    if (!is.null(batch_info_prep)) {
      G <- length(batch_info_prep$covariates)
      tau <- if (isTRUE(sample_batch_info_scale)) abs(stats::rnorm(G)) * batch_info_scale else rep(batch_info_scale, G)
      sd_col <- sqrt(delta_2) * tau[batch_info_prep$group]
      alpha_coef <- matrix(stats::rnorm(P * length(sd_col), 0, rep(sd_col, each = P)), P)
      m_centre <- alpha_coef %*% t(batch_info_prep$Z)
    }

    m <- matrix(0, P, B)
    S <- matrix(0, P, B)
    for (b in seq_len(B)) {
      m[, b] <- m_centre[, b] + stats::rnorm(P, mean = 0, sd = 1) * shift_scale
      S[, b] <- S_loc + 1 / stats::rgamma(P, shape = rho_draw, rate = theta_draw)
      # Binary columns' batch scale is fixed at 1 too (sampleSPrior() in
      # src/mvnSamplerMixed.cpp) - the same identification device as sigma.
      if (is_mixed) {
        S[column_type == 1, b] <- 1.0
      }
    }

    labels <- vapply(seq_len(N), function(n) {
      sample.int(K, 1L, prob = w_batch[batch_vec[n] + 1L, ])
    }, integer(1)) - 1L

    X_sim <- matrix(NA_real_, N, P)
    for (n in seq_len(N)) {
      k <- labels[n] + 1L
      b <- batch_vec[n] + 1L
      mean_sum <- mu[, k] + m[, b]
      # matrix(..., nrow = P): cov[, , k] collapses to a bare scalar
      # (breaking diag<-, which needs an actual matrix) whenever P == 1 - a
      # perfectly ordinary univariate dataset.
      cov_comb <- matrix(cov[, , k], nrow = P)
      diag(cov_comb) <- diag(cov_comb) * S[, b]

      if (type == "MVT") {
        z <- .mvtnormCholRnorm(rep(0, P), cov_comb)
        w_chisq <- stats::rchisq(1, df = t_df[k]) / t_df[k]
        z <- mean_sum + as.numeric(z) / sqrt(w_chisq)
      } else {
        z <- mean_sum + as.numeric(.mvtnormCholRnorm(rep(0, P), cov_comb))
      }

      # Binary/probit columns: threshold the latent draw at 0 (Albert &
      # Chib, 1993) to get the replicated {0, 1} observation; continuous
      # columns keep the latent draw as-is.
      if (is_mixed) {
        z[column_type == 1] <- as.numeric(z[column_type == 1] > 0)
      }
      X_sim[n, ] <- z
    }

    list(
      X = X_sim,
      labels = labels,
      params = list(mu = mu, cov = cov, m = m, S = S, w = w, w_batch = w_batch, rho = rho_draw, t_df = t_df)
    )
  }

  replicate(n_datasets, simulate_one(), simplify = FALSE)
}

#' @title Simulate from the posterior predictive distribution
#' @description For a sample of retained MCMC iterations, simulates a
#' replicate dataset from that iteration's drawn parameters and cluster
#' allocations - a posterior predictive check: "does the fitted model
#' generate datasets that look like the data we actually observed?" (Gelman
#' et al., 2013, \emph{BDA3}, Section 6.3; McElreath, 2020, \emph{Statistical
#' Rethinking}, 2nd ed., Section 3.3.2 for the single-parameter intuition,
#' Ch. 12/14 for hierarchical/multilevel posterior predictive checks in the
#' same spirit as this package's batch structure; Gelman et al., 2020,
#' "Bayesian Workflow", Section 2.2). Unlike \code{\link{simulatePriorPredictive}},
#' this uses parameter values already stored in \code{mcmc_output} directly
#' - no prior/empirical-Bayes formula is re-derived here, so there is no risk
#' of drifting out of sync with the sampler's own math.
#'
#' Every model type returned by \code{batchSemiSupervisedMixtureModel()} is
#' supported, via the stored \code{mean_sum} and the cluster-by-batch covariance rebuilt from \code{covariance}/\code{batch_scale} (and
#' \code{t_df} for MVT) arrays: \code{"MVN"}, \code{"MVT"}, \code{"MVN_LKJ"}
#' directly, and \code{"MVN_MIXED"} by additionally thresholding
#' binary/probit-linked columns (\code{column_type == 1}) at 0 (Albert &
#' Chib, 1993) after the same latent Gaussian draw - see
#' \code{\link{simulatePriorPredictive}}'s documentation for the same device
#' and why missing/censored cells are not specially handled here (every
#' replicate is fully observed; \code{\link{plotPredictiveCheck}}'s
#' \code{censor_code} argument censors both sides at common limits).
#' @param mcmc_output Output of \code{\link{batchSemiSupervisedMixtureModel}}/
#' \code{\link{runBatchMix}}.
#' @param batch_vec The batch label used to fit \code{mcmc_output} (0- or
#' 1-indexed; matched against \code{mcmc_output$B} either way).
#' @param column_type Only used if \code{mcmc_output$type == "MVN_MIXED"}: a
#' P-vector, \code{0} for a continuous column, \code{1} for a binary/probit
#' column - the same vector originally passed to
#' \code{\link{batchSemiSupervisedMixtureModel}}. Required for that type
#' (not stored in \code{mcmc_output} itself).
#' @param n_draws Number of posterior iterations to replicate from (sampled
#' without replacement from the retained, post-burn-in iterations).
#' @param burn Number of *original* MCMC iterations (not thinned samples) to
#' discard as burn-in before drawing from the remaining ones.
#' @param seed Optional seed for reproducible draw selection.
#' @return A list of length \code{n_draws}; each element is a list with
#' \code{X} (the simulated, fully-observed N x P replicate) and
#' \code{iteration} (the index, into the thinned/retained samples, the
#' replicate was drawn from).
#' @seealso \code{\link{simulatePriorPredictive}},
#' \code{\link{plotPredictiveCheck}}
#' @export
simulatePosteriorPredictive <- function(mcmc_output,
                                        batch_vec,
                                        column_type = NULL,
                                        n_draws = 50,
                                        burn = 0,
                                        seed = NULL) {
  is_mixed <- isTRUE(mcmc_output$type == "MVN_MIXED")
  P <- mcmc_output$P
  if (is_mixed) {
    if (is.null(column_type)) {
      stop("column_type must be supplied when mcmc_output$type == 'MVN_MIXED'.")
    }
    if (length(column_type) != P) {
      stop("column_type must have one entry per column (length mcmc_output$P).")
    }
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }

  n_iter <- mcmc_output$n_iter
  thin <- mcmc_output$thin
  n_saved <- nrow(mcmc_output$samples)
  K <- mcmc_output$K_max
  B <- mcmc_output$B
  is_mvt <- isTRUE(mcmc_output$type == "MVT")

  if (!any(batch_vec == 0)) {
    batch_vec <- as.numeric(as.factor(batch_vec)) - 1
  }
  N <- length(batch_vec)

  first_retained <- .firstRetainedDraw(burn, thin)
  if (first_retained > n_saved) {
    stop("No retained iterations remain after applying `burn`.")
  }
  eligible <- seq.int(first_retained, n_saved)
  # Indexing, not sample(eligible): with one eligible draw, sample() would
  # draw from 1:eligible instead.
  draw_idx <- eligible[sample.int(length(eligible), size = min(n_draws, length(eligible)))]

  simulate_one <- function(r) {
    labels_r <- mcmc_output$samples[r, ]
    # matrix(..., nrow = P), not a bare [, , r] drop: indexing a single
    # slice off a 3D array silently collapses to a 1D vector whenever the
    # remaining (K * B) dimension is 1 too (e.g. K_max = B = 1), breaking
    # the column indexing below.
    mean_sum_r <- matrix(mcmc_output$mean_sum[, , r], nrow = P) # P x (K * B)
    cov_comb_r <- .covCombFromDraws(mcmc_output$covariance, mcmc_output$batch_scale, r, P, K, B) # P x (P * K * B)

    X_sim <- matrix(NA_real_, N, P)
    for (n in seq_len(N)) {
      k <- labels_r[n]
      b <- batch_vec[n]
      kb <- k * B + b

      mean_sum_kb <- mean_sum_r[, kb + 1]
      cov_comb_kb <- cov_comb_r[, (kb * P + 1):(kb * P + P)]

      if (is_mvt) {
        t_df_k <- mcmc_output$t_df[r, k + 1]
        z <- .mvtnormCholRnorm(rep(0, P), cov_comb_kb)
        w_chisq <- stats::rchisq(1, df = t_df_k) / t_df_k
        z <- mean_sum_kb + as.numeric(z) / sqrt(w_chisq)
      } else {
        z <- mean_sum_kb + as.numeric(.mvtnormCholRnorm(rep(0, P), cov_comb_kb))
      }

      # Binary/probit columns: threshold the latent draw at 0 (Albert &
      # Chib, 1993); continuous columns keep the latent draw as-is.
      if (is_mixed) {
        z[column_type == 1] <- as.numeric(z[column_type == 1] > 0)
      }
      X_sim[n, ] <- z
    }

    list(X = X_sim, iteration = r)
  }

  lapply(draw_idx, simulate_one)
}

# Draws one row from N(mean, cov) via a Cholesky factor, tolerating a
# covariance matrix that is only positive semi-definite (a Metropolis
# proposal or an early-chain draw can occasionally leave cov_comb on the
# boundary) by falling back to Higham's nearest-PD-matrix correction rather
# than erroring. Kept dependency-free (no mvtnorm/MASS import) since this is
# the only place such a draw is needed.
.mvtnormCholRnorm <- function(mean, cov) {
  P <- length(mean)
  ch <- tryCatch(
    chol(cov),
    error = function(e) {
      eig <- eigen((cov + t(cov)) / 2, symmetric = TRUE)
      vals <- pmax(eig$values, 1e-8)
      chol(eig$vectors %*% diag(vals, P) %*% t(eig$vectors))
    }
  )
  mean + as.numeric(stats::rnorm(P) %*% ch)
}
