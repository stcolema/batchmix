#!/usr/bin/Rscript
#' @title Check proposal windows
#' @description Checks the proposal windows are acceptable.
#' @param mu_proposal_window The proposal window for the cluster mean proposal
#' kernel. The proposal density is a Gaussian distribution, the window is the
#' variance.
#' @param cov_proposal_window The proposal window for the cluster covariance
#' proposal kernel. The proposal density is a Wishart distribution, this
#' argument is the reciprocal of the degree of freedom.
#' @param m_proposal_window The proposal window for the batch mean proposal
#'  kernel. The proposal density is a Gaussian distribution, the window is the
#' variance.
#' @param S_proposal_window The proposal window for the batch standard deviation
#'  proposal kernel. The proposal density is a Gamma distribution, this
#' argument is the reciprocal of the rate.
#' @param t_df_proposal_window The proposal window for the degrees of freedom
#' for the multivariate t distribution (not used if type is not 'MVT'). The
#' proposal density is a Gamma distribution, this argument is the reciprocal of
#' the rate.
#' @param verbose Logical indicating if a warning should be printed if proposal
#' windows are outside their expected scale.
#' @param r_proposal_window,sigma_proposal_window,gamma_proposal_window,eta_proposal_window,gp_hyperparameter_proposal_window,s_scale_proposal_window
#' The remaining proposal windows (see \code{\link{batchmixControl}}), checked
#' in the same way when given. \code{sigma_proposal_window}, like the
#' covariance, batch-scale and degrees-of-freedom windows, is used through its
#' reciprocal.
#' @return No return value, called for side effects
#' @examples
#' batchmix:::checkProposalWindows(0.1, 0.2, 0.3, 0.1, 0.4, 0.3)
checkProposalWindows <- function(mu_proposal_window,
                                 cov_proposal_window,
                                 m_proposal_window,
                                 S_proposal_window,
                                 t_df_proposal_window,
                                 verbose = TRUE,
                                 r_proposal_window = NULL,
                                 sigma_proposal_window = NULL,
                                 gamma_proposal_window = NULL,
                                 eta_proposal_window = NULL,
                                 gp_hyperparameter_proposal_window = NULL,
                                 s_scale_proposal_window = NULL) {
  windows <- list(
    mu_proposal_window = mu_proposal_window,
    cov_proposal_window = cov_proposal_window,
    m_proposal_window = m_proposal_window,
    S_proposal_window = S_proposal_window,
    t_df_proposal_window = t_df_proposal_window,
    r_proposal_window = r_proposal_window,
    sigma_proposal_window = sigma_proposal_window,
    gamma_proposal_window = gamma_proposal_window,
    eta_proposal_window = eta_proposal_window,
    gp_hyperparameter_proposal_window = gp_hyperparameter_proposal_window,
    s_scale_proposal_window = s_scale_proposal_window
  )
  windows <- windows[!vapply(windows, is.null, logical(1))]

  bad <- !vapply(windows, function(w) {
    is.numeric(w) && length(w) == 1L && is.finite(w) && w > 0
  }, logical(1))
  if (any(bad)) {
    stop(
      "Proposal windows must be single positive numbers (normally between 0 and 1); ",
      "not: ", paste(names(windows)[bad], collapse = ", "), "."
    )
  }

  reciprocal_used <- c("cov_proposal_window", "S_proposal_window", "t_df_proposal_window", "sigma_proposal_window")
  too_wide <- intersect(reciprocal_used, names(windows))
  too_wide <- too_wide[unlist(windows[too_wide]) >= 1.0]
  if (length(too_wide) > 0 && verbose) {
    warning(paste0(
      "The proposal windows for the covariance matrix, the batch scale, the ",
      "degrees of freedom and the marginal standard deviations are normally ",
      "expected to be less than 1.0 (", paste(too_wide, collapse = ", "), ")."
    ))
  }
  NULL
}
