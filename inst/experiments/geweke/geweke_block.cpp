// Geweke test of sampleShiftsCollapsed() alone: (lambda, tau, alpha, m) with a
// Gaussian pseudo-likelihood y_b ~ N(m_b, C_b), C_b fixed and anisotropic.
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
Rcpp::List blockGeweke(uword n_mc, uword n_sc, double hn, double tau_sd, bool sample_tau, bool use_info) {
  uword P = 2, B = 4, N = 8, K = 1;
  mat X = randn<mat>(N, P);
  uvec labels(N, fill::zeros), fixed(N, fill::zeros), batch_vec = regspace<uvec>(0, N - 1) / 2;
  vec conc = ones<vec>(K);
  blockSampler s(K, B, 0.5, 50.0, 0.5, 50.0, labels, batch_vec, conc, X, fixed, 1.0, 3.0, 1.0, false);
  s.delta_2 = 1.7;
  s.shift_sd_prior_scale = hn; s.sample_m_scale = true;
  mat Z = {{-1.0, 0.5}, {0.0, -1.0}, {1.0, 0.5}, {0.3, -0.2}};
  if (use_info) s.initialiseBatchInfo(Z, uvec{0, 1}, sample_tau, tau_sd);
  s.Cinv.set_size(P, P, B);
  for (uword b = 0; b < B; b++) {
    mat A = randn<mat>(P, P); mat C = A * A.t() + 0.05 * eye<mat>(P, P);
    s.Cinv.slice(b) = inv_sympd(C);
  }
  s.mu.zeros(P, K);
  auto drawPrior = [&]() {
    double lam = std::abs(randn<double>()) * hn;
    s.lambda_2 = lam * lam; s.batch_shift_prior_precision = 1.0 / (s.delta_2 * s.lambda_2);
    if (use_info) s.sampleBatchInfoPrior();
    for (uword b = 0; b < B; b++) s.m.col(b) = s.m_prior_mean.col(b) + std::sqrt(s.delta_2 * s.lambda_2) * randn<vec>(P);
  };
  auto drawY = [&]() {
    s.y.set_size(P, B);
    for (uword b = 0; b < B; b++) {
      mat C = inv_sympd(s.Cinv.slice(b));
      s.y.col(b) = s.m.col(b) + chol(C, "lower") * randn<vec>(P);
    }
  };
  auto stats = [&]() {
    vec o(7, fill::zeros);
    o(0) = std::log(s.lambda_2); o(1) = s.m(0, 0); o(2) = s.m(1, 3);
    if (use_info) { o(3) = s.batch_info_coef(0, 0); o(4) = s.batch_info_coef(1, 1);
      o(5) = std::log(s.batch_info_scale(0)); o(6) = std::log(s.batch_info_scale(1)); }
    return o;
  };
  mat mc(n_mc, 7), sc(n_sc, 7);
  for (uword i = 0; i < n_mc; i++) { drawPrior(); mc.row(i) = stats().t(); }
  drawPrior();
  for (uword i = 0; i < n_sc; i++) { drawY(); s.sampleShiftsCollapsed(); sc.row(i) = stats().t(); }
  return Rcpp::List::create(Rcpp::Named("mc") = mc, Rcpp::Named("sc") = sc);
}
