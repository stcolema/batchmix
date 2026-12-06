// predictNewBatchMVNMixed.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "predictNewBatchMVNMixed.h"
# include "predictionChain.h"

// =============================================================================
// predictNewBatchMVNMixed function implementation; the composition sampler is
// runPrediction() in predictionChain.h.

Rcpp::List predictNewBatchMVNMixed(
    Rcpp::List inputs,
    arma::uvec column_type,
    arma::umat censor_code,
    arma::umat censor_code_new
) {
  PredictionInputs in(inputs);
  arma::umat censor_code_full = arma::join_cols(censor_code, censor_code_new);
  // The mu/r/sigma proposal windows and eta (the LKJ concentration) are
  // inert: R and sigma are frozen in prediction mode.
  mvnSamplerMixed my_sampler(
    in.K, in.B_new,
    1.0, 1.0, 1.0, in.m_proposal_window, in.S_proposal_window,
    in.init_labels, in.batch_vec_full, in.concentration, in.X_full, in.fixed_full,
    in.m_scale, in.rho, in.theta, in.sample_m_scale,
    1.0,
    column_type, censor_code_full
  );
  MixedPredictionExtras extras;
  return runPrediction(my_sampler, extras, in);
}
