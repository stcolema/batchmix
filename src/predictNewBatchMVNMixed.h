// predictNewBatchMVNMixed.h
// =============================================================================
// include guard
#ifndef PREDICTNEWBATCHMVNMIXED_H
#define PREDICTNEWBATCHMVNMIXED_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "mvnSamplerMixed.h"

// =============================================================================
// predictNewBatchMVNMixed function header

//' @title Predict a new batch (MVN_MIXED), given its own data
//' @description As \code{predictNewBatchMVN()}, but for the mixed-type
//' sampler (\code{type = "MVN_MIXED"}, continuous/binary/censored
//' columns) - see that function's documentation for the full design.
//' \code{column_type} (which columns are continuous/binary/censored) is
//' per-COLUMN metadata fixed at training time and so applies unchanged to
//' \code{X_new}; \code{censor_code_new} is \code{X_new}'s own per-item
//' censoring indicator, in the same convention as the original fit's
//' \code{censor_code}.
//' @inheritParams predictNewBatchMVN
//' @param column_type P-vector as at training time (0 = continuous,
//' 1 = binary/probit, 2 = censored - see \code{sampleSemisupervisedMVNMixed()}).
//' @param censor_code N x P matrix, the training data's censoring indicator;
//' 0 = not censored, 1 = left-censored, 2 = right-censored.
//' @param censor_code_new N_new x P matrix, \code{X_new}'s own censoring
//' indicator (same convention as the original fit's \code{censor_code}).
// [[Rcpp::export]]
Rcpp::List predictNewBatchMVNMixed(
    Rcpp::List inputs,
    arma::uvec column_type,
    arma::umat censor_code,
    arma::umat censor_code_new
);

#endif /* PREDICTNEWBATCHMVNMIXED_H */
