// predictNewBatchMVNSeparationStrategy.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "predictNewBatchMVNSeparationStrategy.h"
# include "predictionChain.h"

// =============================================================================
// predictNewBatchMVNSeparationStrategy function implementation; the composition sampler is
// runPrediction() in predictionChain.h.

Rcpp::List predictNewBatchMVNSeparationStrategy(Rcpp::List inputs) {
  PredictionInputs in(inputs);
  // The mu/r/sigma proposal windows are inert: those parameters are frozen
  // in prediction mode.
  mvnSamplerSeparationStrategy my_sampler(
    in.K, in.B_new,
    1.0, 1.0, 1.0, in.m_proposal_window, in.S_proposal_window,
    in.init_labels, in.batch_vec_full, in.concentration, in.X_full, in.fixed_full,
    in.m_scale, in.rho, in.theta, in.sample_m_scale
  );
  NoPredictionExtras extras;
  return runPrediction(my_sampler, extras, in);
}
