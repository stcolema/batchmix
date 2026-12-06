// predictNewBatchMVNSeparationStrategy.h
// =============================================================================
// include guard
#ifndef PREDICTNEWBATCHMVNSEPARATIONSTRATEGY_H
#define PREDICTNEWBATCHMVNSEPARATIONSTRATEGY_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "mvnSamplerSeparationStrategy.h"

// =============================================================================
// predictNewBatchMVNSeparationStrategy function header

//' @title Predict a new batch (MVN_LKJ), given its own data
//' @description As \code{predictNewBatchMVN()}, but for the LKJ
//' separation-strategy sampler (\code{type = "MVN_LKJ"}) - see that
//' function's documentation for the full design. The cluster covariance
//' is frozen directly via \code{cov_draws} exactly as for MVN; its
//' internal correlation/variance decomposition (R/sigma) is never
//' touched during prediction (\code{rMHStep()}/\code{sigmaMHStep()} are
//' skipped whenever \code{predict_mode} is set - see
//' src/mvnSamplerSeparationStrategy.cpp), since only the resulting
//' covariance matrix, not its decomposition, is needed for prediction.
//' @inheritParams predictNewBatchMVN
// [[Rcpp::export]]
Rcpp::List predictNewBatchMVNSeparationStrategy(Rcpp::List inputs);

#endif /* PREDICTNEWBATCHMVNSEPARATIONSTRATEGY_H */
