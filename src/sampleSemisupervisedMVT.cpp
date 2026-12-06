// sampleSemisupervisedMVT.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "sampleSemisupervisedMVT.h"
# include "semisupervisedChain.h"

// =============================================================================
// sampleSemisupervisedMVT function implementation; the chain itself is
// run by runSemisupervisedChain() in semisupervisedChain.h.

Rcpp::List sampleSemisupervisedMVT (
  arma::mat X,
  arma::uword K,
  arma::uword B,
  arma::uvec labels,
  arma::uvec batch_vec,
  arma::uvec fixed,
  double mu_proposal_window,
  double cov_proposal_window,
  double m_proposal_window,
  double S_proposal_window,
  double t_df_proposal_window,
  arma::uword n_iter,
  arma::uword thin,
  arma::vec concentration,
  double m_scale,
  double rho,
  double theta,
  arma::mat initial_mu,
  arma::cube initial_cov,
  arma::vec initial_df,
  arma::mat initial_m,
  arma::mat initial_S,
  bool mu_initialised,
  bool cov_initialised,
  bool df_initialised,
  bool m_initialised,
  bool S_initialised,
  bool sample_m_scale,
  Rcpp::List settings
) {

  ChainSettings cs(settings);
  mvtSampler my_sampler(K,
    B,
    mu_proposal_window,
    cov_proposal_window,
    m_proposal_window,
    S_proposal_window,
    t_df_proposal_window,
    labels,
    batch_vec,
    concentration,
    X,
    fixed,
    m_scale,
    rho,
    theta,
    sample_m_scale,
    cs.sample_s_scale
  );
  InitialValues init = {initial_mu, initial_cov, initial_m, initial_S,
    mu_initialised, cov_initialised, m_initialised, S_initialised};
  MVTChainExtras extras(initial_df, df_initialised);
  return runSemisupervisedChain(my_sampler, extras, cs, init, n_iter, thin, sample_m_scale);
}
