// sampleSemisupervisedMVNMixed.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "sampleSemisupervisedMVNMixed.h"
# include "semisupervisedChain.h"

// =============================================================================
// sampleSemisupervisedMVNMixed function implementation; the chain itself is
// run by runSemisupervisedChain() in semisupervisedChain.h.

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
    arma::mat initial_mu,
    arma::cube initial_cov,
    arma::mat initial_m,
    arma::mat initial_S,
    bool mu_initialised,
    bool cov_initialised,
    bool m_initialised,
    bool S_initialised,
    Rcpp::List settings
) {

  ChainSettings cs(settings);
  mvnSamplerMixed my_sampler(K,
    B,
    mu_proposal_window,
    r_proposal_window,
    sigma_proposal_window,
    m_proposal_window,
    S_proposal_window,
    labels,
    batch_vec,
    concentration,
    X,
    fixed,
    m_scale,
    rho,
    theta,
    sample_m_scale,
    eta,
    column_type,
    censor_code,
    cs.sample_s_scale
  );
  InitialValues init = {initial_mu, initial_cov, initial_m, initial_S,
    mu_initialised, cov_initialised, m_initialised, S_initialised};
  MixedChainExtras extras;
  return runSemisupervisedChain(my_sampler, extras, cs, init, n_iter, thin, sample_m_scale);
}
