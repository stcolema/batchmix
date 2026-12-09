// mvnSampler.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "pdfs.h"
# include "sampler.h"
# include "mvnSampler.h"

// =============================================================================
// namespace
using namespace Rcpp ;
using namespace arma ;

// =============================================================================
// mvnSampler class

mvnSampler::mvnSampler(                           
  arma::uword _K,
  arma::uword _B,
  double _mu_proposal_window,
  double _cov_proposal_window,
  double _m_proposal_window,
  double _S_proposal_window,
  arma::uvec _labels,
  arma::uvec _batch_vec,
  arma::vec _concentration,
  arma::mat _X,
  arma::uvec _fixed,
  double _m_scale,
  double _rho,
  double _theta,
  bool _sample_m_scale,
  bool _sample_s_scale
) : sampler(_K,
_B,
_labels,
_batch_vec,
_concentration,
_X,
_fixed) {
  
  // Empirical-Bayes prior hyperparameters below need a finite matrix -
  // mean()/cov() do not skip NaN - so use a column-mean-imputed copy for
  // this one-off calculation only. It has no bearing on the actual
  // per-sweep missing-data augmentation carried out by updateLatentData(),
  // which works from the untouched X_raw/items_to_augment (see sampler.h)
  // instead; X/X_t themselves are also given the same starting fill-in
  // below, purely as a safe placeholder until updateLatentData() first
  // runs (see the driver loop in sampleSemisupervisedMVN.cpp).
  mat X_imputed = imputeColumnMeans(X);

  mat global_cov = arma::cov(X_imputed);

  n_param_cluster = 1 + P + P * (P + 1) * 0.5;
  n_param_batch = 2 * P;

  // Prior hyperparameters and proposal parameters
  nu = P + 2;

  // Mean
  mat mean_mat = mean(X_imputed, 0).t();
  xi = mean_mat.col(0);

  // Empirical-Bayes inverse-Wishart scale: the global covariance shrunk by
  // K^(2/P), so each of the K components is a priori a fraction of the total spread.
  scale = global_cov / std::pow(K, 2.0 / (double) P);
  
  // The mean of the prior distribution for the batch shift, m, parameter
  delta_2 = 0.0;
  lambda_2 = _m_scale;
  m_scale = _m_scale;
  
  // Prior precision is the inverse of something on the scale of 1/10 the global 
  // covariance
  delta_2 = accu(global_cov.diag()) / (double) P ;
  batch_shift_prior_precision = 1.0 / (delta_2 * lambda_2);
  
  t = 1.0 / ((accu(global_cov.diag()) / P ) * m_scale);
  
  // Hyperparameters for the batch scale. s_scale_prior_mean is fixed here,
  // once, from the user's ORIGINAL (rho, theta) - see sample_s_scale's
  // documentation in mvnSampler.h for why only the concentration (rho),
  // never this mean, can be re-estimated.
  rho = _rho;
  theta = _theta;
  sample_s_scale = _sample_s_scale;
  s_scale_prior_mean = theta / (rho - 1.0);
  if(sample_s_scale && rho <= 2.0) {
    Rcpp::stop("sample_s_scale = TRUE requires rho > 2 (the batch-scale concentration is sampled on log(rho - 2) so that S_b has a finite prior variance); got rho = %f.", rho);
  }

  // Set the size of the objects to hold the component specific parameters
  mu.set_size(P, K);
  mu.zeros();
  
  cov.set_size(P, P, K);
  cov.zeros();
  
  // Set the size of the objects to hold the batch specific parameters
  m.set_size(P, B);
  m.zeros();
  m_prior_mean.set_size(P, B);
  m_prior_mean.fill(batch_shift_prior_mean);
  
  // We are assuming a diagonal structure in the batch scale
  S.set_size(P, B);
  S.zeros();
  
  // Count the number of times proposed values are accepted
  cov_count = zeros<uvec>(K);
  mu_count = zeros<uvec>(K);
  m_count = zeros<uvec>(B);
  S_count = zeros<uvec>(B);
  
  // These will hold vertain matrix operations to avoid computational burden
  // The log determinant of each cluster covariance
  cov_log_det = zeros<vec>(K);
  
  // The log determinant of the covariance combination
  cov_comb_log_det.set_size(K, B);
  cov_comb_log_det.zeros();
  
  // The possible combinations for the sum of the cluster and batch means
  mean_sum.set_size(P, K * B);
  mean_sum.zeros();
  
  // The combination of each possible cluster and batch covariance
  cov_comb.set_size(P, P, K * B);
  cov_comb.zeros();
  
  // Inverse of the cluster covariance
  cov_inv.set_size(P, P, K);
  cov_inv.zeros();
  
  // The inverse of the covariance combination
  cov_comb_inv.set_size(P, P, K * B);
  cov_comb_inv.zeros();
  
  // The batch corrected data
  Y.set_size(N, P);
  Y.zeros();

  // Working complete-data copy: seed missing (NaN) entries of X/X_t with
  // the observed column mean as a safe placeholder. updateLatentData()
  // (called at the top of every MCMC sweep - see the driver loop in
  // sampleSemisupervisedMVN.cpp) replaces this with a proper draw from the
  // full conditional before it is ever used in a likelihood; this fill-in
  // only guards against reading uninitialised/NaN memory before that first
  // call.
  for(uword p = 0; p < P; p++) {
    for(uword n = 0; n < N; n++) {
      if(!std::isfinite(X(n, p))) {
        X(n, p) = X_imputed(n, p);
      }
    }
  }
  X_t = X.t();

  // The proposal windows for the cluster and batch parameters
  mu_proposal_window = _mu_proposal_window;
  cov_proposal_window = _cov_proposal_window;
  m_proposal_window = _m_proposal_window;
  S_proposal_window = _S_proposal_window;
  
  // flag indicating if the hyperparameter on the batch shift is sampled or not
  sample_m_scale = _sample_m_scale;
};

void mvnSampler::sampleCovPrior() {
  for(uword k = 0; k < K; k++){
    cov.slice(k) = iwishrnd(scale, nu);
  }
};

void mvnSampler::sampleMuPrior() {
  for(uword k = 0; k < K; k++){
    mu.col(k) = mvnrnd(classPriorMean(k), (1.0/classKappa(k)) * cov.slice(k), 1);
  }
};

void mvnSampler::sampleSPrior() {
  for(uword b = 0; b < B; b++){
    for(uword p = 0; p < P; p++){
      if(hasUnitScale(p)) {
        S(p, b) = 1.0;
      } else {
        S(p, b) = S_loc + 1.0 / randg<double>( distr_param(rho, 1.0 / theta ) );
      }
    }
  }
};

void mvnSampler::sampleMPrior() {
  // batch_shift_prior_precision is a precision (1 / (delta_2 * lambda_2)),
  // so the prior standard deviation is its inverse square root, not the
  // precision itself.
  double batch_shift_prior_sd = std::sqrt(1.0 / batch_shift_prior_precision);
  for(uword b = 0; b < B; b++){
    for(uword p = 0; p < P; p++){
      m(p, b) = randn<double>() * batch_shift_prior_sd + m_prior_mean(p, b);
    }
  }
};

void mvnSampler::sampleFromPriors() {
  if(sample_m_scale) {
    sampleMScalePrior();
  }
  sampleCovPrior();
  if(use_class_hierarchy) {
    sampleClassHierarchyPrior();
  }
  sampleMuPrior();
  sampleSPrior();
  if(use_batch_info) {
    sampleBatchInfoPrior();
  }
  sampleMPrior();
  if(include_interaction) {
    sampleGammaPrior();
  }
};

void mvnSampler::sampleMScalePrior() {
  if(shift_sd_prior_scale > 0.0) {
    lambda_2 = std::pow(shift_sd_prior_scale * arma::randn<double>(), 2.0);
  } else {
    lambda_2 = rInvGamma(a, b);
  }
  batch_shift_prior_precision = 1.0 / (delta_2 * lambda_2);
}

void mvnSampler::sampleMScalePosterior() {
  if(shift_sd_prior_scale > 0.0) {
    Rcpp::stop("The half-normal shift-scale prior is updated by sampleShiftsCollapsed().");
  }
  // The shifts' deviations from their prior centre (all zero centres
  // unless batch covariates are used).
  double ss = accu(pow(m - m_prior_mean, 2.0));
  lambda_2 = rInvGamma(a + 0.5 * P * B, ss / (2.0 * delta_2) + b);
  batch_shift_prior_precision = 1.0 / (delta_2 * lambda_2);
}

void mvnSampler::shiftLikelihoodTerms(arma::cube& H, arma::mat& h) {
  // Residuals x_n - (mu_k + gamma_kb) summed by (k, b): mean_sum minus the
  // shift is mu_k plus any interaction term.
  arma::mat r = arma::zeros<arma::mat>(P, K * B);
  arma::uvec n_kb = arma::zeros<arma::uvec>(K * B);
  for(arma::uword n = 0; n < N; n++) {
    arma::uword kb = labels(n) * B + batch_vec(n);
    r.col(kb) += X_t.col(n);
    n_kb(kb)++;
  }
  H.zeros(P, P, B);
  h.zeros(P, B);
  for(arma::uword k = 0; k < K; k++) {
    for(arma::uword b = 0; b < B; b++) {
      arma::uword kb = k * B + b;
      if(n_kb(kb) == 0) {
        continue;
      }
      arma::vec resid = r.col(kb) - n_kb(kb) * (mean_sum.col(kb) - m.col(b));
      H.slice(b) += n_kb(kb) * cov_comb_inv.slice(kb);
      h.col(b) += cov_comb_inv.slice(kb) * resid;
    }
  }
}

void mvnSampler::sampleShiftsCollapsed() {
  arma::cube H;
  arma::mat h;
  shiftLikelihoodTerms(H, h);

  // In each batch's eigenbasis of H_b (eigenvalues e >= 0) the shift's
  // likelihood and its N(m0_b, s^2 I) prior factorise over coordinates, so
  // with tau = 1 / s^2, a = e + tau and g = h + tau m0 (rotated),
  //   log int L(m) N(m; m0, s^2 I) dm
  //     = sum_i [log(tau) - log(a_i) + (h_i^2 + 2 tau h_i m0_i - tau e_i m0_i^2) / a_i] / 2,
  // written so that no terms of order tau cancel when tau is large.
  arma::mat E(P, B), ht(P, B), m0t(P, B);
  arma::cube Q(P, P, B);
  for(arma::uword b = 0; b < B; b++) {
    arma::vec e;
    arma::mat q;
    arma::eig_sym(e, q, arma::symmatu(H.slice(b)));
    E.col(b) = arma::clamp(e, 0.0, arma::datum::inf);
    Q.slice(b) = q;
    ht.col(b) = q.t() * h.col(b);
    m0t.col(b) = q.t() * m_prior_mean.col(b);
  }
  // With batch covariates the regression on the shifts' prior mean is
  // collapsed too: alpha and the centred tau_g step see the shifts only
  // through their marginal, so a small shift variance cannot pin alpha to
  // the current m (and so lambda to alpha, and so on: a funnel that drove
  // lambda_2 below 1e-16 in a test fit). Integrating m_b out of
  // N(m_b; m0_b, s^2 I) exp(-m_b' H_b m_b / 2 + h_b' m_b) leaves
  // exp(-m0_b' W_b m0_b / 2 + v_b' m0_b) with, in the same eigenbasis,
  // W_b = diag(tau e / (e + tau)) and v_b = diag(tau / (e + tau)) h.
  if(use_batch_info) {
    double tau = batch_shift_prior_precision;
    arma::cube W(P, P, B);
    arma::mat v(P, B);
    for(arma::uword b = 0; b < B; b++) {
      arma::vec a_b = E.col(b) + tau;
      W.slice(b) = Q.slice(b) * arma::diagmat(tau * E.col(b) / a_b) * Q.slice(b).t();
      v.col(b) = Q.slice(b) * (tau * ht.col(b) / a_b);
    }
    sampleBatchInfoCoefCollapsed(W, v);
    if(sample_batch_info_scale) {
      sampleBatchInfoScaleCentred();
    }
    updateBatchShiftPriorMean();
    for(arma::uword b = 0; b < B; b++) {
      m0t.col(b) = Q.slice(b).t() * m_prior_mean.col(b);
    }
  }

  double s2_prior = std::pow(shift_sd_prior_scale, 2.0);
  auto log_f = [&](double eta) {
    double lam2 = std::exp(2.0 * eta), tau = 1.0 / (delta_2 * lam2);
    // lambda ~ HalfNormal(shift_sd_prior_scale), plus the Jacobian of
    // eta = log(lambda).
    double out = -0.5 * lam2 / s2_prior + eta;
    for(arma::uword b = 0; b < B; b++) {
      for(arma::uword i = 0; i < P; i++) {
        double e_i = E(i, b), h_i = ht(i, b), m0_i = m0t(i, b), a_i = e_i + tau;
        out += 0.5 * (std::log(tau) - std::log(a_i)
          + (h_i * h_i + 2.0 * tau * h_i * m0_i - tau * e_i * m0_i * m0_i) / a_i);
      }
    }
    return std::isfinite(out) ? out : -arma::datum::inf;
  };
  double eta = sliceSample(0.5 * std::log(lambda_2), log_f);
  lambda_2 = std::exp(2.0 * eta);
  batch_shift_prior_precision = 1.0 / (delta_2 * lambda_2);

  // m_b | lambda, rest ~ N(A^-1 g, A^-1), diagonal in the same basis.
  double tau = batch_shift_prior_precision;
  for(arma::uword b = 0; b < B; b++) {
    arma::vec a_b = E.col(b) + tau;
    arma::vec mt = (ht.col(b) + tau * m0t.col(b)) / a_b
      + arma::randn<arma::vec>(P) / arma::sqrt(a_b);
    m.col(b) = Q.slice(b) * mt;
    m_count(b)++;
  }
  for(arma::uword k = 0; k < K; k++) {
    for(arma::uword b = 0; b < B; b++) {
      mean_sum.col(k * B + b) = mu.col(k) + m.col(b);
      if(include_interaction) {
        mean_sum.col(k * B + b) += gamma.slice(b).col(k);
      }
    }
  }

  // The non-centred tau_g step conditions on the shifts, so it comes only
  // after they are redrawn (van Dyk & Jiao, 2015, J. Comput. Graph.
  // Statist. 24(2): no step that reads m may sit between the collapsed
  // draws and the draw of m).
  if(use_batch_info) {
    if(sample_batch_info_scale) {
      sampleBatchInfoScaleNonCentred();
    }
    updateBatchShiftPriorMean();
  }
}

void mvnSampler::translateLocations() {
  // Log density of c: -sum_b ||m_b + c - m0_b||^2 / (2 s^2)
  //   - sum_k kappa_k (mu_k - c - mu0_k)' Sigma_k^-1 (mu_k - c - mu0_k) / 2,
  // so c ~ N(Q^-1 h, Q^-1) with the Q and h below.
  arma::mat Q = (B * batch_shift_prior_precision) * arma::eye(P, P);
  arma::vec h = batch_shift_prior_precision * arma::sum(m_prior_mean - m, 1);
  for(arma::uword k = 0; k < K; k++) {
    double kappa_k = classKappa(k);
    Q += kappa_k * cov_inv.slice(k);
    h += kappa_k * (cov_inv.slice(k) * (mu.col(k) - classPriorMean(k)));
  }
  Q = arma::symmatu(Q);
  arma::mat U;
  if(!arma::chol(U, Q)) {
    return;
  }
  // Q = U'U: mean solves U'U c = h; noise U^-1 z has covariance Q^-1.
  arma::vec c_mean = arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), h));
  arma::vec c = c_mean + arma::solve(arma::trimatu(U), arma::randn<arma::vec>(P));
  mu.each_col() -= c;
  m.each_col() += c;
  for(arma::uword k = 0; k < K; k++) {
    for(arma::uword b = 0; b < B; b++) {
      mean_sum.col(k * B + b) = mu.col(k) + m.col(b);
      if(include_interaction) {
        mean_sum.col(k * B + b) += gamma.slice(b).col(k);
      }
    }
  }
}

// Metropolis-Hastings update for rho, the batch-scale InvGamma family's
// concentration parameter (S(p,b) - S_loc ~ InvGamma(rho, theta) iid over
// every (p,b) cell) - the partial-pooling analogue of sampleMScalePosterior()
// above for the SCALE side, but a Metropolis rather than Gibbs step, since
// (rho, theta) enter the InvGamma density non-conjugately once theta is
// pinned to rho via s_scale_prior_mean (see mvnSampler.h's documentation
// on sample_s_scale for why theta cannot be freed independently: a uniform
// rescaling of every S_b is exactly compensated by an inverse rescaling of
// every cluster covariance, so only the CONCENTRATION around a fixed mean
// is identifiable, not the mean itself).
//
// Proposes on log(rho - 2) (rho > 2 throughout, for a finite prior
// variance of S_b - S_loc) via a symmetric random walk, recomputing theta
// to keep the prior mean fixed at s_scale_prior_mean for the proposed rho
// too, then compares the FULL InvGamma log-density (not just the terms
// that vary with S_b, unlike sLogKernel()'s per-batch kernel) summed over
// every (p, b) cell, since the normalising constant itself depends on
// (rho, theta) here and does not cancel - the same reason
// gpHyperparameterMetropolis() must use the full multinomial-logit
// likelihood rather than a kernel. The +log(rho - 2)/+log(rho_proposed - 2)
// terms are the log-Jacobian of that log-transform (an ordinary change-of-
// variables correction for a symmetric-in-log proposal, exactly as
// gpHyperparameterMetropolis()'s own +log_tau2_proposed/+log_length_scale_proposed
// terms are for its own log-scale proposals).
void mvnSampler::sScaleConcentrationMetropolis() {

  double log_conc_current = std::log(rho - 2.0);
  double log_conc_proposed = log_conc_current + randn() * s_scale_proposal_window;
  double rho_proposed = 2.0 + std::exp(log_conc_proposed);
  double theta_proposed = s_scale_prior_mean * (rho_proposed - 1.0);

  // A column with its scale fixed at 1 (see unit_scale_cols) holds no
  // draw from the batch-scale family, so it does not inform rho.
  double current_score = 0.0, proposed_score = 0.0;
  for (uword b = 0; b < B; b++) {
    for (uword p = 0; p < P; p++) {
      if(hasUnitScale(p)) {
        continue;
      }
      double s_b_p = S(p, b) - S_loc;
      current_score += invGammaLogLikelihood(s_b_p, rho, theta);
      proposed_score += invGammaLogLikelihood(s_b_p, rho_proposed, theta_proposed);
    }
  }

  current_score += gammaLogLikelihood(rho - 2.0, a_s, b_s) + std::log(rho - 2.0);
  proposed_score += gammaLogLikelihood(rho_proposed - 2.0, a_s, b_s) + std::log(rho_proposed - 2.0);

  double u = randu();
  double acceptance_prob = mhAcceptProb(proposed_score - current_score);

  if (u < acceptance_prob) {
    rho = rho_proposed;
    theta = theta_proposed;
    s_scale_count++;
  }
}

// Update the common matrix manipulations to avoid recalculating N times
void mvnSampler::matrixCombinations() {
  
  for(uword k = 0; k < K; k++) {
    cov_inv.slice(k) = inv_sympd(cov.slice(k));
    cov_log_det(k) = log_det(cov.slice(k)).real();
    for(uword b = 0; b < B; b++) {
      cov_comb.slice(k * B + b) = cov.slice(k);
      for(uword p = 0; p < P; p++) {
        cov_comb.slice(k * B + b)(p, p) *= S(p, b);
      }
      cov_comb_log_det(k, b) = log_det(cov_comb.slice(k * B + b)).real();
      cov_comb_inv.slice(k * B + b) = inv_sympd(cov_comb.slice(k * B + b));

      mean_sum.col(k * B + b) = mu.col(k) + m.col(b);
      if(include_interaction) {
        mean_sum.col(k * B + b) += gamma.slice(b).col(k);
      }
    }
  }
};

// See the header comment for the provenance/derivation; this is a direct
// port of mvnSamplerMixed::updateLatentData() with the binary/censoring
// branches removed.
void mvnSampler::updateLatentData() {

  vec z_i(P), eta_mean(P);
  double cond_mean = 0.0, cond_var = 0.0, cond_sd = 0.0, lambda_pp = 0.0;
  uword k = 0, b = 0, kb = 0;

  for(auto& n : items_to_augment) {

    k = labels(n);
    b = batch_vec(n);
    kb = k * B + b;

    z_i = X_t.col(n);
    eta_mean = mean_sum.col(kb);

    for(uword p = 0; p < P; p++) {

      if(std::isfinite(X_raw_t(p, n))) {
        continue;
      }

      lambda_pp = cov_comb_inv(p, p, kb);
      cond_var = 1.0 / lambda_pp;
      cond_mean = eta_mean(p) - cond_var * (
        dot(cov_comb_inv.slice(kb).row(p), z_i - eta_mean) - lambda_pp * (z_i(p) - eta_mean(p))
      );
      cond_sd = std::sqrt(cond_var);

      z_i(p) = cond_mean + cond_sd * randn();
    }

    X_t.col(n) = z_i;
  }

  X = X_t.t();
};

// The log likelihood of a item belonging to each cluster given the batch label.
arma::vec mvnSampler::itemLogLikelihood(arma::vec x, arma::uword b) {
  
  double exponent = 0.0;
  vec ll(K), dist_to_mean(P), m_b(B);
  ll.zeros();
  dist_to_mean.zeros();
  m_b = m.col(b);
  
  for(uword k = 0; k < K; k++){
    
    // The exponent part of the MVN pdf
    dist_to_mean = x - mean_sum.col(k * B + b);
    exponent = as_scalar(dist_to_mean.t() * cov_comb_inv.slice(k * B + b) * dist_to_mean);
    
    // Normal log likelihood
    ll(k) = -0.5 *(cov_comb_log_det(k, b) + exponent + (double) P * log(2.0 * M_PI));
  }
  
  return(ll);
};

double mvnSampler::groupLikelihood(arma::uvec inds,
                               arma::uvec group_inds,
                               arma::vec cov_det,
                               arma::mat mean_sum,
                               arma::cube cov_inv){
  
  uword c = 0;
  double score = 0.0;
  vec dist_from_mean(P);
  
  for (auto& n : inds) {
    c = group_inds(n);
    dist_from_mean = X_t.col(n) - mean_sum.col(c);
    score += as_scalar(cov_det(c) + (dist_from_mean.t() * cov_inv.slice(c) * dist_from_mean));
  }
  return (-0.5 * score);
}


double mvnSampler::mLogKernel(arma::uword b, arma::vec m_b, arma::mat mean_sum) {
  
  double score = 0.0;
  vec dist_from_mean(P);
  dist_from_mean.zeros();
  
  score = groupLikelihood(batch_ind(b),
    labels,
    cov_comb_log_det.col(b),
    mean_sum,
    cov_comb_inv.slices(KB_inds + b)
  );
  
  for(uword p = 0; p < P; p++) {
    score += -0.5 * (batch_shift_prior_precision * std::pow(m_b(p) - m_prior_mean(p, b), 2.0) );
  }

  return score;
};

double mvnSampler::sLogKernel(arma::uword b, 
                          arma::vec S_b, 
                          arma::vec cov_comb_log_det,
                          arma::cube cov_comb_inv) {
  
  double score = 0.0;
  vec dist_from_mean(P);
  dist_from_mean.zeros();
  
  score = groupLikelihood(batch_ind(b),
    labels,
    cov_comb_log_det,
    mean_sum.cols(KB_inds + b),
    cov_comb_inv
  );
  
  // The S ~ S_loc + InvGamma(rho, theta) prior is summed over the free
  // columns only. A column with its scale fixed at 1 = S_loc sits where
  // that density is undefined (log(0) and theta / 0 would make the kernel,
  // and the acceptance probability of the whole batch, NaN).
  for(uword p = 0; p < P; p++) {
    if(hasUnitScale(p)) {
      continue;
    }
    score +=  -((rho + 1) * std::log(S_b(p) - S_loc) + theta / (S_b(p) - S_loc));
  }
  return score;
};

double mvnSampler::muLogKernel(arma::uword k, arma::vec mu_k, arma::mat mean_sum) {
  
  double score = 0.0;
  uvec cluster_ind = find(labels == k);
  vec dist_from_mean(P);
  
  score = groupLikelihood(cluster_ind,
    batch_vec,
    cov_comb_log_det.row(k).t(),
    mean_sum,
    cov_comb_inv.slices(k * B + B_inds)
  );
  
  vec centre = classPriorMean(k);
  score += -0.5 * as_scalar(classKappa(k) * ((mu_k - centre).t() *  cov_inv.slice(k) * (mu_k - centre)));
  
  return score;
};

double mvnSampler::covLogKernel(arma::uword k, 
                            arma::mat cov_k, 
                            double cov_log_det,
                            arma::mat cov_inv,
                            arma::vec cov_comb_log_det,
                            arma::cube cov_comb_inv) {
  
  // uword b = 0;
  double score = 0.0;
  vec dist_from_mean(P);
  uvec cluster_ind = find(labels == k);
  
  score = groupLikelihood(cluster_ind,
    batch_vec,
    cov_comb_log_det,
    mean_sum.cols(k * B + B_inds),
    cov_comb_inv
  );
  
  vec centre = classPriorMean(k);
  score += -0.5 * ( as_scalar((nu + P + 2) * cov_log_det + classKappa(k) * ((mu.col(k) - centre).t() * cov_inv * (mu.col(k) - centre)) + trace(scale * cov_inv)) );
  
  return score;
};

void mvnSampler::batchScaleMetropolis() {
  
  bool next = false;
  double u = 0.0, proposed_model_score = 0.0, acceptance_prob = 0.0, current_model_score = 0.0;
  vec S_proposed(P), proposed_cov_comb_log_det(K);
  cube proposed_cov_comb(P, P, K), proposed_cov_comb_inv(P, P, K);
  
  S_proposed.zeros();
  proposed_cov_comb_log_det.zeros();
  proposed_cov_comb.zeros();
  proposed_cov_comb_inv.zeros();
  
  for(uword b = 0; b < B; b++) {

    // Predicting a new batch (see sampler.h): every OTHER batch's scale is
    // one of the fixed inputs the composition draw conditions on.
    if(predict_mode && b != predict_batch) {
      continue;
    }

    next = false;
    acceptance_prob = 0.0, proposed_model_score = 0.0, current_model_score = 0.0;
    proposed_cov_comb.zeros();

    // A column with its scale fixed at 1 (see unit_scale_cols) is never
    // proposed, so it keeps its current value.
    S_proposed = S.col(b);
    
    for(uword p = 0; p < P; p++) {
      if(hasUnitScale(p)) {
        continue;
      }
      if((S(p, b) - S_loc) * S_proposal_window < 0.0){ 
        Rcpp::stop("\n\nCurent batch scale equals S_loc");
      }
      if( (1.0 / S_proposal_window) < 0.0) {
        Rcpp::stop("\n\nCurent batch scale proposal window is some how negative?");
      }
      S_proposed(p) = S_loc + randg( distr_param( (S(p, b) - S_loc) * S_proposal_window, 1.0 / S_proposal_window) );
      
      if(S_proposed(p) <= S_loc) {
        next = true;
      }

      // Metropolis-Hastings correction for the asymmetric Gamma proposal.
      // proposed_model_score must accumulate log pi(proposed) + log q(current | proposed)
      // (the REVERSE proposal density: current evaluated under a proposal
      // centred at proposed), and current_model_score must accumulate
      // log pi(current) + log q(proposed | current) (the FORWARD density,
      // i.e. the density of the draw actually taken to get S_proposed).
      // Swapping these (as a previous version of this code did) silently
      // biases the chain: verified by simulating this exact proposal
      // against a known Gamma(5, 2) target, where the swapped assignment
      // recovers a posterior mean of ~1.41 instead of the true 2.5.
      current_model_score += gammaLogLikelihood(S_proposed(p) - S_loc, (S(p, b) - S_loc) * S_proposal_window, S_proposal_window);
      proposed_model_score += gammaLogLikelihood(S(p, b) - S_loc, (S_proposed(p) - S_loc) * S_proposal_window, S_proposal_window);
    }
    
    if(next) {
      continue;
    }
    
    proposed_cov_comb = cov;
    // Inflating the diagonal of a PD matrix keeps it PD in exact arithmetic,
    // but cov.slice(k) can sit near the edge of the PD cone numerically. A
    // failed inversion rejects the proposal rather than aborting the
    // chain.
    bool cov_ok = true;
    for(uword k = 0; k < K; k++) {
      for(uword p = 0; p < P; p++) {
        proposed_cov_comb.slice(k)(p, p) *= S_proposed(p);
      }
      proposed_cov_comb_log_det(k) = log_det(proposed_cov_comb.slice(k)).real();
      cov_ok = arma::inv_sympd(proposed_cov_comb_inv.slice(k), proposed_cov_comb.slice(k));
      if(!cov_ok) {
        break;
      }
    }
    if(!cov_ok) {
      continue;
    }
    
    proposed_model_score += sLogKernel(b, 
      S_proposed, 
      proposed_cov_comb_log_det,
      proposed_cov_comb_inv
    );
    
    current_model_score += sLogKernel(b, 
      S.col(b), 
      cov_comb_log_det.col(b),
      cov_comb_inv.slices(KB_inds + b)
    );
    
    u = randu();
    acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
    
    if(u < acceptance_prob){
      S.col(b) = S_proposed;
      S_count(b)++;
      
      for(uword k = 0; k < K; k++) {
        cov_comb.slice(k * B + b) = proposed_cov_comb.slice(k);
        cov_comb_log_det(k, b) = proposed_cov_comb_log_det(k);
        cov_comb_inv.slice(k * B + b) = proposed_cov_comb_inv.slice(k);
      }
    }
  }
};

void mvnSampler::batchShiftMetorpolis() {
  
  double u = 0.0, 
    proposed_model_score = 0.0, 
    acceptance_prob = 0.0, 
    current_model_score = 0.0;
  
  vec m_proposed(P);
  mat proposed_mean_sum(P, K);
  m_proposed.zeros();
  
  for(arma::uword b = 0; b < B; b++) {
    // Predicting a new batch (see sampler.h): every OTHER batch's shift is
    // one of the fixed inputs the composition draw conditions on.
    if(predict_mode && b != predict_batch) {
      continue;
    }

    for(arma::uword p = 0; p < P; p++){
      // The proposal window is now a diagonal matrix of common entries.
      m_proposed(p) = (arma::randn() * m_proposal_window) + m(p, b);
    }
    
    for(arma::uword k = 0; k < K; k++) {
      proposed_mean_sum.col(k) = mu.col(k) + m_proposed;
      if(include_interaction) {
        proposed_mean_sum.col(k) += gamma.slice(b).col(k);
      }
    }

    // We have a symmetric proposal density so the posterior kernel is the only
    // thing we're interested in
    proposed_model_score = mLogKernel(b, m_proposed, proposed_mean_sum);
    current_model_score = mLogKernel(b, m.col(b), mean_sum.cols(KB_inds + b));
    

    u = arma::randu();
    acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
    
    // If we accept the proposed value, update our count of acceptances, the 
    // batch shift and the mean sum
    if(u < acceptance_prob){
      m.col(b) = m_proposed;
      m_count(b)++;
      
      for(arma::uword k = 0; k < K; k++) {
        mean_sum.col(k * B + b) = proposed_mean_sum.col(k);
      }
    }
  }
};

void mvnSampler::clusterCovarianceMetropolis() {
  
  double u = 0.0, 
    proposed_model_score = 0.0, 
    acceptance_prob = 0.0, 
    current_model_score = 0.0, 
    proposed_cov_log_det = 0.0;
  
  arma::vec proposed_cov_comb_log_det(B);
  arma::mat cov_proposed(P, P), proposed_cov_inv(P, P);
  arma::cube proposed_cov_comb(P, P, B), proposed_cov_comb_inv(P, P, B);
  
  cov_proposed.zeros();
  proposed_cov_inv.zeros();
  proposed_cov_comb_log_det.zeros();
  proposed_cov_comb.zeros();
  proposed_cov_comb_inv.zeros();
  
  for(arma::uword k = 0; k < K ; k++) {
    
    proposed_cov_comb.zeros();
    
    acceptance_prob = 0.0, proposed_model_score = 0.0, current_model_score = 0.0;
    bool comb_ok = true;
    
    // If no items in the class, sample from the prior distribution.
    if(N_k(k) == 0){
      // A numerically singular draw is skipped (the current covariance is
      // kept) rather than aborting the whole fit.
      if(!arma::iwishrnd(cov_proposed, scale, nu) || !arma::inv_sympd(proposed_cov_inv, cov_proposed)) {
        continue;
      }
      proposed_cov_log_det = arma::log_det(cov_proposed).real();
      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb.slice(b) = cov_proposed;
        for(arma::uword p = 0; p < P; p++) {
          proposed_cov_comb.slice(b)(p, p) *= S(p, b);
        }
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
        if(!arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b))) {
          comb_ok = false;
          break;
        }
      }
      if(!comb_ok) {
        continue;
      }
    } else {
      
      // Proposal density is a Wishart with an expected value of the current 
      // covariance matrix
      // A numerically singular proposal is rejected, not allowed to abort.
      if(!arma::wishrnd(cov_proposed, cov.slice(k) / cov_proposal_window, cov_proposal_window)) {
        continue;
      }
      
      // Log probability under the proposal density
      proposed_model_score = wishartLogLikelihood(cov.slice(k), cov_proposed / cov_proposal_window, cov_proposal_window, P);
      current_model_score = wishartLogLikelihood(cov_proposed, cov.slice(k) / cov_proposal_window, cov_proposal_window, P);
      
      if(!arma::inv_sympd(proposed_cov_inv, cov_proposed)) {
        continue;
      }
      proposed_cov_log_det = arma::log_det(cov_proposed).real();
      
      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb.slice(b) = cov_proposed;
        for(arma::uword p = 0; p < P; p++) {
          proposed_cov_comb.slice(b)(p, p) *= S(p, b);
        }
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
        if(!arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b))) {
          comb_ok = false;
          break;
        }
      }
      if(!comb_ok) {
        continue;
      }
  
      // The proposed model score is updated by the posterior kernel with the 
      // proposed covariance, it's log determinant, inverse and the new 
      // likelihood covariance
      proposed_model_score += covLogKernel(k, 
        cov_proposed,
        proposed_cov_log_det,
        proposed_cov_inv,
        proposed_cov_comb_log_det,
        proposed_cov_comb_inv
      );
      
      // The current model score is based on the posterior kernel for the current
      // covariance matrix
      current_model_score += covLogKernel(k, 
        cov.slice(k), 
        cov_log_det(k),
        cov_inv.slice(k),
        cov_comb_log_det.row(k).t(),
        cov_comb_inv.slices(k * B + B_inds)
      );
      
      // Accept or reject
      u = arma::randu();
      acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
      
    }
    if( (u < acceptance_prob) || (N_k(k) == 0) ){
      cov.slice(k) = cov_proposed;
      // A forced prior draw for an empty cluster is not a Metropolis
      // acceptance; counting it would inflate the acceptance rate that
      // drives adaptation and is reported to the user.
      if(N_k(k) > 0) {
        cov_count(k)++;
      }
      
      cov_inv.slice(k) = proposed_cov_inv;
      cov_log_det(k) = proposed_cov_log_det;
      for(arma::uword b = 0; b < B; b++) {
        cov_comb.slice(k * B + b) = proposed_cov_comb.slice(b);
        cov_comb_log_det(k, b) = proposed_cov_comb_log_det(b);
        cov_comb_inv.slice(k * B + b) = proposed_cov_comb_inv.slice(b);
      }
    }
  }
};

void mvnSampler::clusterMeanMetropolis() {
  
  double u = 0.0, proposed_model_score = 0.0, acceptance_prob = 0.0, current_model_score = 0.0;
  arma::vec mu_proposed(P);
  arma::mat proposed_mean_sum(P, B);
  
  mu_proposed.zeros();
  proposed_mean_sum.zeros();
  
  for(arma::uword k = 0; k < K ; k++) {
    if(N_k(k) == 0){
      mu_proposed = arma::mvnrnd(classPriorMean(k), (1.0/classKappa(k)) * cov.slice(k), 1);
      for(arma::uword b = 0; b < B; b++) {
        proposed_mean_sum.col(b) = mu_proposed + m.col(b);
        if(include_interaction) {
          proposed_mean_sum.col(b) += gamma.slice(b).col(k);
        }
      }
    } else {
      // Random walk shaped like the cluster's own covariance,
      // mu' = mu + window * chol(Sigma_k) z, z ~ N(0, I). Sigma_k is fixed
      // while mu is updated, so the proposal is symmetric and needs no
      // Hastings term. An isotropic step (as used previously) is poorly
      // matched to a correlated or unequal-variance cluster: it must be
      // small enough for the tightest direction and so crawls along the
      // widest. The window is now in units of the cluster's own spread.
      arma::mat chol_cov_k;
      if(!arma::chol(chol_cov_k, cov.slice(k), "lower")) {
        chol_cov_k = arma::diagmat(arma::sqrt(cov.slice(k).diag()));
      }
      mu_proposed = mu.col(k) + mu_proposal_window * (chol_cov_k * arma::randn<arma::vec>(P));
      for(arma::uword b = 0; b < B; b++) {
        proposed_mean_sum.col(b) = mu_proposed + m.col(b);
        if(include_interaction) {
          proposed_mean_sum.col(b) += gamma.slice(b).col(k);
        }
      }

      // The prior is included in the kernel
      proposed_model_score = muLogKernel(k, mu_proposed, proposed_mean_sum);
      current_model_score = muLogKernel(k, mu.col(k), mean_sum.cols(k * B + B_inds));
      
      u = arma::randu();
      acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
      
    }
    
    if((u < acceptance_prob) || (N_k(k) == 0)) {
      mu.col(k) = mu_proposed;
      // Forced prior draws (empty cluster) are not acceptances.
      if(N_k(k) > 0) {
        mu_count(k)++;
      }
      
      for(arma::uword b = 0; b < B; b++) {
        mean_sum.col(k * B + b) = proposed_mean_sum.col(b);
      }
      
    }
  }
};

// Block Metropolis-Hastings update for gamma(p, ., .), one feature p at a
// time: propose a whole K x B perturbation, project it onto the
// sum-to-zero subspace (doubleCenterMatrix(), sampler.h/.cpp - keeps the
// proposal, and hence gamma itself, confined to that subspace given it
// starts there), and accept/reject the whole K x B move for that feature
// as one block, scored against the FULL dataset (a single (k,b) cell
// cannot be moved on its own without breaking the sum-to-zero constraint
// for the rest of its row/column, so cell-at-a-time updates are not an
// option here - see the "why" in sampler.h's interaction-term section).
void mvnSampler::interactionMetropolis() {

  arma::uvec combined_group = labels * B + batch_vec;

  for(arma::uword p = 0; p < P; p++) {

    arma::mat raw_perturbation(K, B);
    for(arma::uword k = 0; k < K; k++) {
      for(arma::uword b = 0; b < B; b++) {
        raw_perturbation(k, b) = arma::randn() * gamma_proposal_window;
      }
    }
    arma::mat perturbation = doubleCenterMatrix(raw_perturbation);

    arma::mat proposed_mean_sum = mean_sum;
    double prior_current = 0.0, prior_proposed = 0.0;
    arma::mat current_gamma_p(K, B), proposed_gamma_p(K, B);
    arma::vec delta_cell(K * B);

    for(arma::uword k = 0; k < K; k++) {
      for(arma::uword b = 0; b < B; b++) {
        current_gamma_p(k, b) = gamma(p, k, b);
        proposed_gamma_p(k, b) = current_gamma_p(k, b) + perturbation(k, b);

        prior_current += -0.5 * std::pow(current_gamma_p(k, b), 2.0) / tau2_interaction(p);
        prior_proposed += -0.5 * std::pow(proposed_gamma_p(k, b), 2.0) / tau2_interaction(p);

        delta_cell(k * B + b) = proposed_gamma_p(k, b) - current_gamma_p(k, b);
        proposed_mean_sum(p, k * B + b) = mean_sum(p, k * B + b) + delta_cell(k * B + b);
      }
    }

    // Symmetric (Gaussian, projected) proposal: no Hastings correction needed.
    // Only feature p of the cell means moves, so score the change in the
    // data log-likelihood directly instead of re-evaluating both full
    // quadratic forms for every item (see interactionLogLikDeltaImpl()).
    double log_ratio = interactionLogLikDeltaImpl(X_t, combined_group, mean_sum, cov_comb_inv, p, delta_cell, arma::vec())
      + prior_proposed - prior_current;

    double u = arma::randu();
    double acceptance_prob = mhAcceptProb(log_ratio);

    if(u < acceptance_prob) {
      for(arma::uword k = 0; k < K; k++) {
        for(arma::uword b = 0; b < B; b++) {
          gamma(p, k, b) = proposed_gamma_p(k, b);
        }
      }
      mean_sum.row(p) = proposed_mean_sum.row(p);
      gamma_count(p)++;
    }
  }
};

void mvnSampler::updateBatchCorrectedData() {

  // Posterior mean of each item's latent batch-free signal under the
  // fitted model; see batchCorrectedPosteriorMean() in genericFunctions.cpp
  // for the derivation. mean_sum(., k * B + b) = mu_k + m_b (+ gamma_{k,b}
  // when the interaction term is in use), so the interaction, being part of
  // the batch's contribution to the mean, is removed here just as m_b is.
  Y = batchCorrectedPosteriorMean(X_t, labels, batch_vec, B, mu, mean_sum, cov, cov_comb_inv);
}

void mvnSampler::updateClusterCovariance() {
  clusterCovarianceMetropolis();
};

void mvnSampler::metropolisStep() {

  // Predicting a new batch (see sampler.h): cluster parameters, the
  // shift-prior hyperparameter lambda_2/m_scale, and the interaction
  // term's own hyperparameter/other-batch values are all fixed inputs the
  // composition draw conditions on, not things one new batch's data
  // should update. batchScaleMetropolis()/batchShiftMetorpolis() stay
  // unconditional - they restrict themselves to predict_batch internally.
  if(!predict_mode) {
    // Metropolis step for cluster parameters; the covariance goes first
    // (see updateClusterCovariance() in mvnSampler.h)
    updateClusterCovariance();
    clusterMeanMetropolis();
    if(use_class_hierarchy) {
      updateClassHierarchy();
    }

    // Under the half-normal shift-scale prior the covariate effects are
    // updated inside sampleShiftsCollapsed().
    if(use_batch_info && shift_sd_prior_scale <= 0.0) {
      updateBatchInfo();
    }
    if(sample_m_scale && shift_sd_prior_scale <= 0.0) {
      sampleMScalePosterior();
    }
    if(sample_s_scale) {
      sScaleConcentrationMetropolis();
    }
  }

  // Metropolis step for batch parameters (the shifts, and lambda_2 with
  // them, by the collapsed Gibbs step under the half-normal prior)
  batchScaleMetropolis();
  if(shift_sd_prior_scale > 0.0 && !predict_mode) {
    sampleShiftsCollapsed();
  } else {
    batchShiftMetorpolis();
  }
  if(translate_locations && !predict_mode) {
    translateLocations();
  }

  if(include_interaction && !predict_mode) {
    interactionMetropolis();
    sampleTauInteractionPosterior();
  }
};

// =============================================================================
// Batch-level covariates (opt-in; see mvnSampler.h for the model).

void mvnSampler::initialiseBatchInfo(
  const arma::mat& Z,
  const arma::uvec& group,
  bool sample_scale,
  double scale_prior_sd
) {
  use_batch_info = Z.n_cols > 0;
  if(!use_batch_info) {
    return;
  }
  if(Z.n_rows != B) {
    Rcpp::stop("batch_info: the design matrix must have one row per batch.");
  }
  if(group.n_elem != Z.n_cols) {
    Rcpp::stop("batch_info: one group index is needed per design column.");
  }
  if(!(scale_prior_sd > 0.0)) {
    Rcpp::stop("batch_info_scale must be positive.");
  }
  arma::uword G = arma::max(group) + 1;
  batch_info_Z = Z;
  batch_info_group = group;
  sample_batch_info_scale = sample_scale;
  batch_info_scale_prior_sd = scale_prior_sd;
  // When the scales are not sampled they stay at this value.
  batch_info_scale = arma::vec(G).fill(scale_prior_sd);
  batch_info_coef = arma::zeros<arma::mat>(P, Z.n_cols);
  updateBatchShiftPriorMean();
}

void mvnSampler::updateBatchShiftPriorMean() {
  m_prior_mean = batch_info_coef * batch_info_Z.t();
}

void mvnSampler::sampleBatchInfoPrior() {
  if(sample_batch_info_scale) {
    for(arma::uword g = 0; g < batch_info_scale.n_elem; g++) {
      batch_info_scale(g) = std::abs(arma::randn<double>()) * batch_info_scale_prior_sd;
    }
  }
  double delta = std::sqrt(delta_2);
  for(arma::uword j = 0; j < batch_info_Z.n_cols; j++) {
    double sd_j = delta * batch_info_scale(batch_info_group(j));
    for(arma::uword p = 0; p < P; p++) {
      batch_info_coef(p, j) = arma::randn<double>() * sd_j;
    }
  }
  updateBatchShiftPriorMean();
}

void mvnSampler::updateBatchInfo() {
  sampleBatchInfoCoef();
  if(sample_batch_info_scale) {
    sampleBatchInfoScaleCentred();
    sampleBatchInfoScaleNonCentred();
  }
  updateBatchShiftPriorMean();
}

// Standardised scales of the covariate effects, alpha_j = d_j eps_j with
// d_j = delta tau_g(j) and eps ~ N(0, I) a priori. Drawing eps keeps every
// posterior precision finite however small a tau_g becomes (the direct form
// has 1 / tau^2 on its diagonal).
arma::vec mvnSampler::batchInfoEffectSd() {
  arma::uword J = batch_info_Z.n_cols;
  arma::vec d(J);
  for(arma::uword j = 0; j < J; j++) {
    d(j) = std::sqrt(delta_2) * batch_info_scale(batch_info_group(j));
  }
  return d;
}

void mvnSampler::sampleBatchInfoCoef() {
  // alpha | m, lambda_2, tau: the features are independent a priori and
  // share the design, so one J x J posterior precision serves them all.
  const arma::mat& Z = batch_info_Z;
  arma::uword J = Z.n_cols;
  double resid_var = delta_2 * lambda_2;
  arma::vec d = batchInfoEffectSd();
  arma::mat ZD = Z.each_row() % d.t(); // B x J
  arma::mat Q = ZD.t() * ZD / resid_var + arma::eye(J, J);
  arma::mat U;
  if(!arma::chol(U, arma::symmatu(Q))) {
    Rcpp::stop("batch_info: the posterior precision of the covariate effects is not positive definite.");
  }
  arma::mat rhs = ZD.t() * m.t() / resid_var; // J x P
  arma::mat post_mean = arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), rhs));
  arma::mat eps_t = post_mean + arma::solve(arma::trimatu(U), arma::randn<arma::mat>(J, P));
  batch_info_coef = (eps_t.each_col() % d).t();
}

void mvnSampler::sampleBatchInfoCoefCollapsed(const arma::cube& W, const arma::mat& v) {
  // alpha | lambda_2, tau with the shifts integrated out: batch b
  // contributes -mu0' W_b mu0 / 2 + mu0' v_b with mu0 = alpha z_b, i.e.
  // (z_b z_b') (x) W_b to the precision of vec(alpha) (feature fastest) and
  // z_b (x) v_b to its linear term. W_b is bounded by H_b as the shift
  // variance goes to zero, so this does not lock to the shifts.
  const arma::mat& Z = batch_info_Z;
  arma::uword J = Z.n_cols, PJ = P * J;
  arma::mat prec = arma::zeros<arma::mat>(PJ, PJ);
  arma::vec lin = arma::zeros<arma::vec>(PJ);
  for(arma::uword b = 0; b < B; b++) {
    arma::vec z_b = Z.row(b).t();
    prec += arma::kron(z_b * z_b.t(), W.slice(b));
    lin += arma::kron(z_b, v.col(b));
  }
  arma::vec dd = arma::kron(batchInfoEffectSd(), arma::ones<arma::vec>(P));
  arma::mat Q = (prec.each_col() % dd).each_row() % dd.t();
  Q.diag() += 1.0;
  arma::mat U;
  if(!arma::chol(U, arma::symmatu(Q))) {
    Rcpp::stop("batch_info: the posterior precision of the covariate effects is not positive definite.");
  }
  arma::vec rhs = dd % lin;
  arma::vec post_mean = arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), rhs));
  arma::vec eps = post_mean + arma::solve(arma::trimatu(U), arma::randn<arma::vec>(PJ));
  batch_info_coef = arma::reshape(dd % eps, P, J);
}

void mvnSampler::sampleBatchInfoScaleCentred() {
  // tau_g | alpha, on u = log(tau_g), under the half-normal prior.
  double s2 = std::pow(batch_info_scale_prior_sd, 2.0);
  for(arma::uword g = 0; g < batch_info_scale.n_elem; g++) {
    arma::uvec cols = arma::find(batch_info_group == g);
    double n = (double) (P * cols.n_elem);
    double ss = arma::accu(arma::square(batch_info_coef.cols(cols))) / delta_2;
    auto log_f = [&](double u) {
      double t2 = std::exp(2.0 * u);
      return -n * u - ss / (2.0 * t2) - t2 / (2.0 * s2) + u;
    };
    batch_info_scale(g) = std::exp(sliceSample(std::log(batch_info_scale(g)), log_f, 1.0));
  }
}

void mvnSampler::sampleBatchInfoScaleNonCentred() {
  // tau_g | alpha_g / tau_g, m. The shifts are Gaussian in tau_g given the
  // standardised effects, so with the half-normal prior the conditional is
  // a normal truncated to (0, Inf) (the interweaving of Yu & Meng, 2011).
  const arma::mat& Z = batch_info_Z;
  double resid_var = delta_2 * lambda_2, s2 = std::pow(batch_info_scale_prior_sd, 2.0);
  for(arma::uword g = 0; g < batch_info_scale.n_elem; g++) {
    arma::uvec cols = arma::find(batch_info_group == g);
    arma::mat a_tilde = batch_info_coef.cols(cols) / batch_info_scale(g);
    arma::mat D = a_tilde * Z.cols(cols).t(); // P x B
    arma::mat R0 = m - (batch_info_coef * Z.t() - batch_info_coef.cols(cols) * Z.cols(cols).t());
    double prec = arma::accu(D % D) / resid_var + 1.0 / s2;
    double mean = (arma::accu(R0 % D) / resid_var) / prec;
    // Positive by construction; the floor only guards against underflow.
    double tau_new = std::max(rTruncNormPositive(mean, 1.0 / std::sqrt(prec)), 1e-300);
    batch_info_scale(g) = tau_new;
    batch_info_coef.cols(cols) = a_tilde * tau_new;
  }
}

// =============================================================================
// Class hierarchy (opt-in; see mvnSampler.h for the model).

void mvnSampler::initialiseClassHierarchy(
  const arma::mat& A,
  bool sample_kappa,
  double kappa_init,
  double kappa_shape,
  double kappa_rate,
  bool sample_node_scale,
  double node_scale,
  bool share_scales
) {
  use_class_hierarchy = A.n_cols > 0;
  use_scale_hierarchy = use_class_hierarchy && share_scales;
  if(!use_class_hierarchy) {
    return;
  }
  if(A.n_rows != K) {
    Rcpp::stop("class_hierarchy must have one row per component (K_max).");
  }
  if(!(kappa_init > 0.0) || !(kappa_shape > 0.0) || !(kappa_rate > 0.0) || !(node_scale > 0.0)) {
    Rcpp::stop("class hierarchy: the dispersion and node-scale settings must be positive.");
  }
  hierarchy_A = A;
  hierarchy_has_parent = arma::conv_to<arma::uvec>::from(arma::sum(A, 1) > 0);
  sample_hierarchy_kappa = sample_kappa;
  hierarchy_kappa = kappa_init;
  hierarchy_kappa_shape = kappa_shape;
  hierarchy_kappa_rate = kappa_rate;
  sample_hierarchy_node_scale = sample_node_scale;
  hierarchy_node_scale_prior_sd = node_scale;
  hierarchy_node_scale = node_scale;

  // Per-feature variance of the data: the scale of the node effects.
  arma::mat X_imputed = imputeColumnMeans(X_raw);
  hierarchy_feature_var = arma::var(X_imputed, 0, 0).t();
  hierarchy_feature_var.elem(arma::find(hierarchy_feature_var <= 0.0)).fill(1.0);

  hierarchy_node = arma::zeros<arma::mat>(P, A.n_cols);
  if(use_scale_hierarchy) {
    hierarchy_scale_node = arma::zeros<arma::mat>(P, A.n_cols);
  }
  kappa_k = arma::vec(K);
  for(arma::uword k = 0; k < K; k++) {
    kappa_k(k) = hierarchy_has_parent(k) ? hierarchy_kappa : kappa;
  }
  updateClassPriorMean();
}

void mvnSampler::updateClassPriorMean() {
  mu_prior_mean = hierarchy_node * hierarchy_A.t();
  mu_prior_mean.each_col() += xi;
  for(arma::uword k = 0; k < K; k++) {
    kappa_k(k) = hierarchy_has_parent(k) ? hierarchy_kappa : kappa;
  }
}

void mvnSampler::sampleClassHierarchyPrior() {
  if(sample_hierarchy_kappa) {
    hierarchy_kappa = arma::randg<double>(arma::distr_param(hierarchy_kappa_shape, 1.0 / hierarchy_kappa_rate));
  }
  if(sample_hierarchy_node_scale) {
    hierarchy_node_scale = std::abs(arma::randn<double>()) * hierarchy_node_scale_prior_sd;
  }
  arma::vec node_sd = hierarchy_node_scale * arma::sqrt(hierarchy_feature_var);
  for(arma::uword j = 0; j < hierarchy_A.n_cols; j++) {
    hierarchy_node.col(j) = node_sd % arma::randn<arma::vec>(P);
  }
  updateClassPriorMean();
}

void mvnSampler::updateClassHierarchy() {
  arma::uword J = hierarchy_A.n_cols, PJ = P * J;

  // nu | mu, cov, kappa_k, omega. With vec(nu) stacking the node effects
  // (feature fastest), class k contributes kappa_k (a_k a_k') (x) cov_k^-1
  // to the precision and kappa_k a_k (x) cov_k^-1 (mu_k - xi) to the linear
  // term; classes without an ancestor have a_k = 0 and contribute nothing.
  arma::mat Q = arma::zeros<arma::mat>(PJ, PJ);
  arma::vec lin = arma::zeros<arma::vec>(PJ);
  for(arma::uword k = 0; k < K; k++) {
    if(!hierarchy_has_parent(k)) {
      continue;
    }
    arma::rowvec a_k = hierarchy_A.row(k);
    arma::mat prec_k = kappa_k(k) * cov_inv.slice(k);
    Q += arma::kron(a_k.t() * a_k, prec_k);
    lin += arma::kron(a_k.t(), prec_k * (mu.col(k) - xi));
  }
  arma::vec prior_prec = arma::repmat(
    1.0 / (std::pow(hierarchy_node_scale, 2.0) * hierarchy_feature_var), J, 1
  );
  Q.diag() += prior_prec;
  arma::mat U;
  if(!arma::chol(U, arma::symmatu(Q))) {
    Rcpp::stop("class hierarchy: the posterior precision of the node effects is not positive definite.");
  }
  arma::vec post_mean = arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), lin));
  arma::vec draw = post_mean + arma::solve(arma::trimatu(U), arma::randn<arma::vec>(PJ));
  hierarchy_node = arma::reshape(draw, P, J);
  updateClassPriorMean();

  // kappa_h | mu, nu, cov: Gamma, from the classes under a node.
  if(sample_hierarchy_kappa) {
    double n_h = 0.0, quad = 0.0;
    for(arma::uword k = 0; k < K; k++) {
      if(!hierarchy_has_parent(k)) {
        continue;
      }
      arma::vec d = mu.col(k) - mu_prior_mean.col(k);
      quad += arma::as_scalar(d.t() * cov_inv.slice(k) * d);
      n_h += 1.0;
    }
    hierarchy_kappa = arma::randg<double>(arma::distr_param(
      hierarchy_kappa_shape + 0.5 * n_h * P,
      1.0 / (hierarchy_kappa_rate + 0.5 * quad)
    ));
    updateClassPriorMean();
  }

  // omega | nu, on log(omega), under the half-normal prior.
  if(sample_hierarchy_node_scale) {
    double n = (double) PJ;
    double ss = 0.0;
    for(arma::uword j = 0; j < J; j++) {
      ss += arma::accu(arma::square(hierarchy_node.col(j)) / hierarchy_feature_var);
    }
    double s2 = std::pow(hierarchy_node_scale_prior_sd, 2.0);
    auto log_f = [&](double u) {
      double t2 = std::exp(2.0 * u);
      return -n * u - ss / (2.0 * t2) - t2 / (2.0 * s2) + u;
    };
    hierarchy_node_scale = std::exp(sliceSample(std::log(hierarchy_node_scale), log_f, 1.0));
  }
}
