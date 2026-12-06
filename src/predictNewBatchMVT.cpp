// predictNewBatchMVT.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "predictNewBatchMVT.h"
# include "predictionChain.h"

// =============================================================================
// predictNewBatchMVT function implementation; the composition sampler is
// runPrediction() in predictionChain.h.

Rcpp::List predictNewBatchMVT(
    Rcpp::List inputs,
    arma::mat t_df_draws,
    double t_df_proposal_window
) {
  PredictionInputs in(inputs);
  // The mu/cov/t_df proposal windows are inert: those parameters are frozen
  // in prediction mode.
  mvtSampler my_sampler(
    in.K, in.B_new,
    1.0, 1.0, in.m_proposal_window, in.S_proposal_window, t_df_proposal_window,
    in.init_labels, in.batch_vec_full, in.concentration, in.X_full, in.fixed_full,
    in.m_scale, in.rho, in.theta, in.sample_m_scale
  );
  MVTPredictionExtras extras(t_df_draws);
  return runPrediction(my_sampler, extras, in);
}
