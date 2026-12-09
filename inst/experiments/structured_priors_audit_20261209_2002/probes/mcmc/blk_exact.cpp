// Exact-posterior check of sampleShiftsCollapsed(): fixed Gaussian pseudo-data
// y_b ~ N(m_b, C_b); compare chain marginals of (log lambda, log tau) to a 2-D grid.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include "pdfs.cpp"
#include "genericFunctions.cpp"
#include "sampler.cpp"
#include "mvnSampler.cpp"
using namespace arma;

class blockSampler : public mvnSampler {
public:
  using mvnSampler::mvnSampler;
  cube Cinv; mat y;
  void shiftLikelihoodTerms(cube& H, mat& h) override {
    H = Cinv; h.set_size(P, B);
    for (uword b = 0; b < B; b++) h.col(b) = Cinv.slice(b) * y.col(b);
  }
};

// [[Rcpp::export]]
Rcpp::List blkChain(arma::mat Y, arma::cube Cinv, arma::mat Z, arma::uvec group, double delta2,
                    double hn, double tau_sd, bool use_info, unsigned n_iter, unsigned seed,
                    double lam2_init, double tau_init) {
  uword P = Y.n_rows, B = Y.n_cols, N = 2 * B, K = 1;
  mat X = randn<mat>(N, P);
  uvec labels(N, fill::zeros), fixed(N, fill::zeros), batch_vec = regspace<uvec>(0, N - 1) / 2;
  vec conc = ones<vec>(K);
  blockSampler s(K, B, 0.5, 50.0, 0.5, 50.0, labels, batch_vec, conc, X, fixed, 1.0, 3.0, 1.0, false);
  s.delta_2 = delta2;
  s.shift_sd_prior_scale = hn; s.sample_m_scale = true;
  if (use_info) { s.initialiseBatchInfo(Z, group, true, tau_sd); s.batch_info_scale.fill(tau_init); }
  s.Cinv = Cinv; s.y = Y;
  s.mu.zeros(P, K);
  s.lambda_2 = lam2_init; s.batch_shift_prior_precision = 1.0 / (s.delta_2 * s.lambda_2);
  s.m = Y;
  mat out(n_iter, 4);
  for (unsigned i = 0; i < n_iter; i++) {
    s.sampleShiftsCollapsed();
    out(i, 0) = 0.5 * std::log(s.lambda_2);
    out(i, 1) = use_info ? std::log(s.batch_info_scale(0)) : 0.0;
    out(i, 2) = s.m(0, 0);
    out(i, 3) = use_info ? s.batch_info_coef(0, 0) : 0.0;
  }
  return Rcpp::List::create(Rcpp::Named("draws") = out);
}
