#' @title Labelled class moments
#' @description Centres for the starting class means and covariances, from
#' the labelled items: each class's sample mean, and its sample covariance
#' shrunk towards the pooled within-class covariance with a pseudo-count of
#' P + 1, so that a class with very few labelled items still gets a usable
#' covariance. Rows with a missing entry are ignored. Used by
#' \code{batchSemiSupervisedMixtureModel()} when
#' \code{control$initialise_from_labels} is \code{TRUE} and no starting
#' values were passed; \code{jitterStartingValues()} then draws each chain's
#' start around these centres.
#' @param X The N x P data matrix.
#' @param labels Labels coded 0 to K - 1.
#' @param fixed Vector of 0s and 1s, 1 for a labelled item.
#' @param K The number of components.
#' @return A list with \code{means} (P x K, or \code{NULL} unless every class
#' has a complete labelled row), \code{covariance} (P x P x K, or \code{NULL}
#' unless the means are set and the pooled within-class covariance has at
#' least P degrees of freedom and is positive definite), \code{spread} (the
#' covariance, or else a diagonal matrix of the column variances of X,
#' repeated K times; it scales the noise on the means) and \code{n} (the
#' number of complete labelled rows in each class).
#' @noRd
labelledClassMoments <- function(X, labels, fixed, K) {
  P <- ncol(X)
  complete <- stats::complete.cases(X)
  rows <- lapply(seq_len(K) - 1, function(k) which(fixed == 1 & labels == k & complete))
  n_k <- lengths(rows)

  out <- list(means = NULL, covariance = NULL, spread = NULL, n = n_k)
  if (any(n_k == 0)) {
    return(out)
  }

  out$means <- matrix(vapply(rows, function(i) colMeans(X[i, , drop = FALSE]), numeric(P)), P, K)
  scatter <- lapply(rows, function(i) {
    Z <- sweep(X[i, , drop = FALSE], 2, colMeans(X[i, , drop = FALSE]))
    crossprod(Z)
  })

  df_pool <- sum(n_k - 1)
  if (df_pool >= P) {
    pooled <- Reduce(`+`, scatter) / df_pool
    if (isPositiveDefinite(pooled)) {
      kappa <- P + 1
      out$covariance <- array(
        vapply(seq_len(K), function(k) (scatter[[k]] + kappa * pooled) / (n_k[k] - 1 + kappa), matrix(0, P, P)),
        dim = c(P, P, K)
      )
    }
  }

  out$spread <- out$covariance
  if (is.null(out$spread)) {
    v <- apply(X[complete, , drop = FALSE], 2, stats::var)
    v[!is.finite(v) | v <= 0] <- 1
    out$spread <- array(diag(v, P), dim = c(P, P, K))
  }
  out
}

#' @title Jitter starting values
#' @description Draws one chain's starting class means and covariances around
#' the centres from \code{labelledClassMoments()}, so that chains start apart
#' (between-chain diagnostics such as R-hat assume dispersed starting points)
#' and a class with few labelled items is not started as if its moments were
#' known. Class k's mean is drawn from N(centre, spread / n_eff) and its
#' covariance from a Wishart with mean the centre and n_eff degrees of
#' freedom (at least P + 2), where n_eff = min(n_k, n_cap). With many labels
#' the cap keeps the noise mild but present: about 0.14 within-class SDs on
#' the mean and a relative SD of about 0.2 on the covariance at n_cap = 50.
#' @param moments The output of \code{labelledClassMoments()}.
#' @param n_cap Cap on the number of labelled items the noise is scaled by.
#' @return \code{moments} with \code{means} and \code{covariance} replaced by
#' draws (each left \code{NULL} if it was).
#' @noRd
jitterStartingValues <- function(moments, n_cap = 50) {
  if (is.null(moments$means)) {
    return(moments)
  }
  P <- nrow(moments$means)
  K <- ncol(moments$means)
  n_eff <- pmin(moments$n, n_cap)
  for (k in seq_len(K)) {
    # matrix(): with P = 1, [, , k] drops to a scalar.
    L <- chol(matrix(moments$spread[, , k], P, P) / n_eff[k])
    moments$means[, k] <- moments$means[, k] + drop(crossprod(L, stats::rnorm(P)))
    if (!is.null(moments$covariance)) {
      nu <- max(n_eff[k], P + 2)
      Sigma <- matrix(moments$covariance[, , k], P, P)
      moments$covariance[, , k] <- stats::rWishart(1, nu, Sigma / nu)[, , 1]
    }
  }
  moments
}

isPositiveDefinite <- function(S) {
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  all(is.finite(ev)) && min(ev) > 1e-8 * max(mean(ev), .Machine$double.eps)
}
