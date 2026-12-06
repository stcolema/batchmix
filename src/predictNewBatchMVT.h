// predictNewBatchMVT.h
// =============================================================================
// include guard
#ifndef PREDICTNEWBATCHMVT_H
#define PREDICTNEWBATCHMVT_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "mvtSampler.h"

// =============================================================================
// predictNewBatchMVT function header

//' @title Predict a new batch (MVT), given its own data
//' @description As \code{predictNewBatchMVN()}, but for the multivariate
//' t sampler - see that function's documentation for the full design
//' (composition sampling restricted to one new batch via
//' \code{sampler::predict_mode}). The only addition is \code{t_df_draws}:
//' each cluster's degrees-of-freedom parameter is frozen at its posterior
//' draw's value throughout prediction, exactly like the cluster mean/
//' covariance (\code{mvtSampler::metropolisStep()} skips
//' \code{clusterDFMetropolis()} whenever \code{predict_mode} is set - see
//' src/mvtSampler.cpp).
//' @inheritParams predictNewBatchMVN
//' @param t_df_draws n_draws x K matrix of cluster degrees-of-freedom.
//' @param t_df_proposal_window Inert (t_df is never proposed during
//' prediction); accepted only for constructor-signature parity.
// [[Rcpp::export]]
Rcpp::List predictNewBatchMVT(
    Rcpp::List inputs,
    arma::mat t_df_draws,
    double t_df_proposal_window
);

#endif /* PREDICTNEWBATCHMVT_H */
