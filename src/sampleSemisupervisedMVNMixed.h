// sampleSemisupervisedMVNMixed.h
// =============================================================================
// include guard
#ifndef SAMPLESEMISUPERVISEDMVNMIXED_H
#define SAMPLESEMISUPERVISEDMVNMIXED_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "mvnSamplerMixed.h"

// =============================================================================
// sampleSemisupervisedMVNMixed function header

//' @title Sample semi-supervised mixed continuous/binary/missing/censored
//' MVN mixture model
//' @description Performs MCMC sampling for a mixture model with batch
//' effects, an LKJ prior on the cluster correlation structure, and a
//' shared latent Gaussian layer supporting binary (probit-linked) columns
//' alongside continuous ones, plus missing-at-random and left/right
//' censored continuous entries. ``fixed`` labels are respected (a ``fixed``
//' vector of all zeroes gives the fully unsupervised model).
//' @param X The data matrix (items in rows). Continuous columns hold the
//' observed value, or NaN for a missing entry, or the known censoring
//' bound for a censored entry (see censor_code). Binary columns hold 0/1,
//' or NaN for a missing outcome.
//' @param K The number of components to model.
//' @param B The number of batches to model.
//' @param labels Vector item labels to initialise from.
//' @param batch_vec Observed batch labels.
//' @param fixed Binary vector of the items that are fixed in their initial
//' label.
//' @param column_type P-vector: 0 for continuous, 1 for binary (probit).
//' @param censor_code N x P matrix; 0 = not censored, 1 = left-censored,
//' 2 = right-censored.
//' @param mu_proposal_window,r_proposal_window,sigma_proposal_window,m_proposal_window,S_proposal_window
//' Metropolis-Hastings proposal windows.
//' @param n_iter The number of iterations to run.
//' @param thin The thinning factor.
//' @param concentration K-vector, the prior concentration for the class
//' weights.
//' @param m_scale,rho,theta Hyperparameters for the batch shift/scale
//' priors.
//' @param eta LKJ concentration parameter.
//' @param sample_m_scale Should the batch shift hyperparameter be sampled?
//' @param auto_tune,n_burn,include_interaction,gamma_proposal_window,a_gamma,b_gamma,weight_prior_type,batch_coordinates,gp_tau2,gp_length_scale,eta_proposal_window,sample_gp_hyperparameters,gp_hyperparameter_proposal_window,pp_tau2_shape,pp_tau2_rate,pp_mu_prior_sd
//' Auto-tuning, interaction-term and GP-correlated-weight options; see
//' sampleSemisupervisedMVN() for the full description of each.
//' @param gp_kernel_type Integer; 0 = stationary Matern-3/2 (legacy), 1 =
//' Wiener process (random walk) with diffuse level, 2 = integrated Wiener
//' process (second-order random walk) with diffuse level and slope - both
//' non-stationary; ``batch_coordinates`` must then be non-negative (the R
//' layer rescales them to [0, 1]). Only used if ``weight_prior_type`` is 2.
//' @param sample_s_scale Bool; if true, the batch-scale prior's
//' concentration (rho) is estimated by Metropolis-Hastings rather than
//' held fixed at ``rho``; the prior mean of the batch scale stays fixed. See
//' ``sampleSemisupervisedMVN()``.
//' @param a_s,b_s Shape/rate of the Gamma hyperprior on (rho - 2); only
//' used if ``sample_s_scale`` is true.
//' @param s_scale_proposal_window Proposal window for the concentration's
//' Metropolis-Hastings update; only used if ``sample_s_scale`` is true.
//' @param initial_mu,initial_cov,initial_m,initial_S Initial values of the
//' class means (P x K), class covariances (P x P x K), batch shifts and batch
//' scales (P x B); used only where the matching ``*_initialised`` flag is
//' true. Binary columns keep sigma = 1 and S = 1 whatever is supplied.
//' @param mu_initialised,cov_initialised,m_initialised,S_initialised Flags
//' for which initial values were supplied.
//' @param warm_start A named list of sampler state to resume from (see
//' continueChain()): eta_logit, pp_mu, pp_tau2, gp_beta, gamma,
//' tau2_interaction and lambda_2. An empty list starts from the defaults.
//' @return A named list of MCMC samples and diagnostics.
// [[Rcpp::export]]
Rcpp::List sampleSemisupervisedMVNMixed(
    arma::mat X,
    arma::uword K,
    arma::uword B,
    arma::uvec labels,
    arma::uvec batch_vec,
    arma::uvec fixed,
    arma::uvec column_type,
    arma::umat censor_code,
    double mu_proposal_window,
    double r_proposal_window,
    double sigma_proposal_window,
    double m_proposal_window,
    double S_proposal_window,
    arma::uword n_iter,
    arma::uword thin,
    arma::vec concentration,
    double m_scale,
    double rho,
    double theta,
    double eta,
    bool sample_m_scale,
    bool auto_tune,
    arma::uword n_burn,
    bool include_interaction,
    double gamma_proposal_window,
    double a_gamma,
    double b_gamma,
    arma::uword weight_prior_type,
    arma::vec batch_coordinates,
    double gp_tau2,
    double gp_length_scale,
    arma::uword gp_kernel_type,
    double eta_proposal_window,
    bool sample_gp_hyperparameters,
    double gp_hyperparameter_proposal_window,
    double pp_tau2_shape,
    double pp_tau2_rate,
    double pp_mu_prior_sd,
    bool sample_s_scale,
    double a_s,
    double b_s,
    double s_scale_proposal_window,
    arma::mat initial_mu,
    arma::cube initial_cov,
    arma::mat initial_m,
    arma::mat initial_S,
    bool mu_initialised,
    bool cov_initialised,
    bool m_initialised,
    bool S_initialised,
    Rcpp::List warm_start
);

#endif /* SAMPLESEMISUPERVISEDMVNMIXED_H */
