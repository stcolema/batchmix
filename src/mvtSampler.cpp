// mvtSampler.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "pdfs.h"
# include "sampler.h"
# include "mvnSampler.h"
# include "mvtSampler.h"

// =============================================================================
// namespace
using namespace Rcpp ;
using namespace arma ;

// =============================================================================
// mvtSampler class

mvtSampler::mvtSampler(                           
  arma::uword _K,
  arma::uword _B,
  double _mu_proposal_window,
  double _cov_proposal_window,
  double _m_proposal_window,
  double _S_proposal_window,
  double _t_df_proposal_window,
  // double _rho,
  // double _theta,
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
) : mvnSampler(
  _K,
  _B,
  _mu_proposal_window,
  _cov_proposal_window,
  _m_proposal_window,
  _S_proposal_window,
  _labels,
  _batch_vec,
  _concentration,
  _X,
  _fixed,
  _m_scale,
  _rho,
  _theta,
  _sample_m_scale,
  _sample_s_scale
) {
  
  // Per occupied component: a weight, a mean, a covariance and the degrees
  // of freedom; per batch: a shift and a scale vector.
  n_param_cluster = 2 + P + P * (P + 1) * 0.5;
  n_param_batch = 2 * P;
  
  t_df.set_size(K);
  t_df.zeros();
  
  pdf_coef.set_size(K);
  pdf_coef.zeros();
  
  t_df_count.set_size(K);
  t_df_count.zeros();
  
  // The proposal windows for the cluster and batch parameters
  t_df_proposal_window = _t_df_proposal_window;
};

double mvtSampler::calcPDFCoef(double t_df){
  double x = std::lgamma(0.5 * (t_df + P)) - std::lgamma(0.5 * t_df) - 0.5 * P * log(t_df);
  return x;
};

void mvtSampler::sampleDFPrior() {
  for(arma::uword k = 0; k < K; k++){
    // Draw from a shifted gamma distribution (i.e. gamma with location parameter)
    t_df(k) = t_loc + arma::randg<double>( arma::distr_param(psi, 1.0 / chi));
  }
};

void mvtSampler::sampleFromPriors() {
  if(sample_m_scale) {
    sampleMScalePrior();
  }
  sampleCovPrior();
  if(use_class_hierarchy) {
    sampleClassHierarchyPrior();
  }
  sampleMuPrior();
  sampleDFPrior();
  sampleSPrior();
  if(use_batch_info) {
    sampleBatchInfoPrior();
  }
  sampleMPrior();
  if(include_interaction) {
    sampleGammaPrior();
  }
};

// Update the common matrix manipulations to avoid recalculating N times
void mvtSampler::matrixCombinations() {
  
  for(arma::uword k = 0; k < K; k++) {
    pdf_coef(k) = calcPDFCoef(t_df(k));
    cov_inv.slice(k) = arma::inv_sympd(cov.slice(k));
    cov_log_det(k) = arma::log_det(cov.slice(k)).real();
    
    for(arma::uword b = 0; b < B; b++) {
      cov_comb.slice(k * B + b) = cov.slice(k); // + arma::diagmat(S.col(b))
      for(arma::uword p = 0; p < P; p++) {
        cov_comb.slice(k * B + b)(p, p) *= S(p, b);
      }
      cov_comb_log_det(k, b) = arma::log_det(cov_comb.slice(k * B + b)).real();
      cov_comb_inv.slice(k * B + b) = arma::inv_sympd(cov_comb.slice(k * B + b));

      mean_sum.col(k * B + b) = mu.col(k) + m.col(b);
      if(include_interaction) {
        mean_sum.col(k * B + b) += gamma.slice(b).col(k);
      }
    }
  }
};

// See the header comment for the Gaussian-scale-mixture derivation.
void mvtSampler::updateLatentData() {

  arma::vec z_i(P), eta_mean(P);
  double cond_mean = 0.0, cond_var = 0.0, cond_sd = 0.0, lambda_pp = 0.0,
    maha_sq = 0.0, u_n = 0.0;
  arma::uword k = 0, b = 0, kb = 0;

  for(auto& n : items_to_augment) {

    k = labels(n);
    b = batch_vec(n);
    kb = k * B + b;

    z_i = X_t.col(n);
    eta_mean = mean_sum.col(kb);

    // Full conditional of the scale-mixture weight given the item's
    // current complete row (a mix of observed entries and last sweep's
    // imputed values): Gamma((df + P) / 2, (df + Mahalanobis^2) / 2) - the
    // standard conjugate update for a Gaussian scale mixture (Liu & Rubin,
    // 1995; see the header comment).
    maha_sq = arma::as_scalar((z_i - eta_mean).t() * cov_comb_inv.slice(kb) * (z_i - eta_mean));
    u_n = rGamma((t_df(k) + (double) P) / 2.0, (t_df(k) + maha_sq) / 2.0);

    for(arma::uword p = 0; p < P; p++) {

      if(std::isfinite(X_raw_t(p, n))) {
        continue;
      }

      // Conditional mean is exactly the Gaussian-case formula (the u_n
      // scale factor cancels out of it algebraically); only the
      // conditional variance carries the 1/u_n scaling of the N(mean_sum,
      // cov_comb / u_n) representation.
      lambda_pp = cov_comb_inv(p, p, kb);
      cond_var = 1.0 / (lambda_pp * u_n);
      cond_mean = eta_mean(p) - (1.0 / lambda_pp) * (
        arma::dot(cov_comb_inv.slice(kb).row(p), z_i - eta_mean) - lambda_pp * (z_i(p) - eta_mean(p))
      );
      cond_sd = std::sqrt(cond_var);

      z_i(p) = cond_mean + cond_sd * arma::randn();
    }

    X_t.col(n) = z_i;
  }

  X = X_t.t();
};

// The log likelihood of a item belonging to each cluster given the batch label.
arma::vec mvtSampler::itemLogLikelihood(arma::vec x, arma::uword b) {
  
  double u = 0.0, v = 0.0;
  arma::vec ll(K), dist_to_mean(P);
  ll.zeros();
  dist_to_mean.zeros();
  
  for(arma::uword k = 0; k < K; k++){
    
    // The exponent part of the MVN pdf
    dist_to_mean = x - mean_sum.col(k * B + b);
    
    u = arma::as_scalar(dist_to_mean.t() * cov_comb_inv.slice(k * B + b) * dist_to_mean);
    v = (t_df(k) + P) * log(1.0 + (1/t_df(k)) * u);
    
    // MVT Likelihood for cluster k
    ll(k) = pdf_coef(k) - 0.5 * (cov_comb_log_det(k, b) + v + P * log(M_PI));
    
  }
  
  return(ll);
};

double mvtSampler::clusterLikelihood(
    double t_df,
    arma::uvec cluster_ind,
    arma::vec cov_det,
    arma::mat mean_sum,
    arma::cube cov_inv
) {
  
  arma::uword b = 0;
  double score = 0.0;
  arma::vec dist_from_mean(P);
  
  for (auto& n : cluster_ind) {
    b = batch_vec(n);
    dist_from_mean = X_t.col(n) - mean_sum.col(b);
    score += cov_det(b) + (t_df + P) * log(1 + (1/t_df) * arma::as_scalar(dist_from_mean.t() * cov_inv.slice(b) * dist_from_mean));
  }
  return (-0.5 * score);
}

double mvtSampler::batchLikelihood(
  arma::uvec batch_inds,
  arma::uvec labels,
  arma::vec cov_det,
  arma::vec t_df,
  arma::mat mean_sum,
  arma::cube cov_inv
) {
  
  arma::uword k = 0;
  double score = 0.0;
  arma::vec dist_from_mean(P);
  
  for (auto& n : batch_inds) {
    k = labels(n);
    dist_from_mean = X_t.col(n) - mean_sum.col(k);
    score += cov_det(k) + (t_df(k) + P) * log(1 + (1/t_df(k)) * arma::as_scalar(dist_from_mean.t() * cov_inv.slice(k) * dist_from_mean));
  }
  return (-0.5 * score);
}

double mvtSampler::mLogKernel(arma::uword b, arma::vec m_b, arma::mat mean_sum) {
  
  double score = 0.0;
  arma::vec dist_from_mean(P);
  dist_from_mean.zeros();
  
  score = batchLikelihood(batch_ind(b), 
    labels, 
    cov_comb_log_det.col(b),
    t_df,
    mean_sum,
    cov_comb_inv.slices(KB_inds + b)
  );
  
  for(arma::uword p = 0; p < P; p++) {
    score += -0.5 * batch_shift_prior_precision * std::pow(m_b(p) - m_prior_mean(p, b), 2.0);
  }
  return score;
};

double mvtSampler::sLogKernel(arma::uword b,
  arma::vec S_b,
  arma::vec cov_comb_log_det,
  arma::cube cov_comb_inv
) {
  
  double score = 0.0;
  arma::vec dist_from_mean(P);
  dist_from_mean.zeros();

  score = batchLikelihood(batch_ind(b), 
    labels, 
    cov_comb_log_det,
    t_df,
    mean_sum.cols(KB_inds + b),
    cov_comb_inv
  );
  
  for(arma::uword p = 0; p < P; p++) {
    score += -((rho + 1) * std::log(S_b(p) - S_loc) + theta / (S_b(p) - S_loc));
  }
  return score;
};

double mvtSampler::muLogKernel(arma::uword k, arma::vec mu_k, arma::mat mean_sum) {
  
  double score = 0.0;
  arma::uvec cluster_ind = arma::find(labels == k);
  arma::vec dist_from_mean(P);
  
  score = clusterLikelihood(
    t_df(k),
    cluster_ind,
    cov_comb_log_det.row(k).t(),
    mean_sum,
    cov_comb_inv.slices(k * B + B_inds)
  );
  arma::vec centre = classPriorMean(k);
  score += -0.5 * arma::as_scalar(classKappa(k) * ((mu_k - centre).t() *  cov_inv.slice(k) * (mu_k - centre)));
  return score;
};

double mvtSampler::covLogKernel(arma::uword k, 
  arma::mat cov_k,
  double cov_log_det,
  arma::mat cov_inv,
  arma::vec cov_comb_log_det,
  arma::cube cov_comb_inv
) {
  
  double score = 0.0;
  arma::uvec cluster_ind = arma::find(labels == k);
  arma::vec dist_from_mean(P);
  
  score = clusterLikelihood(
    t_df(k),
    cluster_ind,
    cov_comb_log_det,
    mean_sum.cols(k * B + B_inds),
    cov_comb_inv
  );
  
  arma::vec centre = classPriorMean(k);
  score += -0.5 *( arma::as_scalar((nu + P + 2) * cov_log_det 
      + classKappa(k) * ((mu.col(k) - centre).t() * cov_inv * (mu.col(k) - centre)) 
      + arma::trace(scale * cov_inv)
    )
  );

  return score;
};

double mvtSampler::dfLogLikelihood(arma::uword k, 
  double t_df,
  double pdf_coef
) {
  
  arma::uword b = 0;
  double score = 0.0;
  arma::uvec cluster_ind = arma::find(labels == k);
  arma::vec dist_from_mean(P);
  for (auto& n : cluster_ind) {
    b = batch_vec(n);
    dist_from_mean = X_t.col(n) - mean_sum.col(k * B + b);
    score += pdf_coef - 0.5 * (t_df + P) * log(1 + (1/t_df) * arma::as_scalar(dist_from_mean.t() * cov_comb_inv.slice(k * B + b) * dist_from_mean));
  }
  return score;
};

// The shifted Gamma(psi, chi) prior on the degrees of freedom, up to a constant
double mvtSampler::dfLogPrior(double t_df) const {
  return (psi - 1) * log(t_df - t_loc) - chi * (t_df - t_loc);
};

double mvtSampler::dfLogKernel(arma::uword k, 
  double t_df,
  double pdf_coef
) {
  double score = dfLogLikelihood(k, t_df, pdf_coef);
  score += dfLogPrior(t_df);
  return score;
};

void mvtSampler::clusterDFMetropolis() {
  double u = 0.0,
    proposed_model_score = 0.0, 
    acceptance_prob = 0.0, 
    current_model_score = 0.0, 
    t_df_proposed = 0.0, 
    proposed_pdf_coef = 0.0;
  
  for(arma::uword k = 0; k < K ; k++) {
    proposed_model_score = 0.0, acceptance_prob = 0.0, current_model_score = 0.0, t_df_proposed = 0.0, proposed_pdf_coef = 0.0;
    if(N_k(k) == 0){
      t_df_proposed = t_loc + arma::randg<double>( arma::distr_param(psi, 1.0 / chi));
      proposed_pdf_coef = calcPDFCoef(t_df_proposed);
    } else {
      
      // Propose a new value for the degrees of freedom
      t_df_proposed = t_loc + arma::randg( arma::distr_param( (t_df(k) - t_loc) * t_df_proposal_window, 1.0 / t_df_proposal_window) );
      
      // A degenerate draw (randg underflowing to the boundary t_loc, or
      // overflowing) has an undefined proposal density: reject it.
      if(!(std::isfinite(t_df_proposed) && t_df_proposed - t_loc > 1e-10)) {
        continue;
      }

      // Proposed value
      proposed_pdf_coef = calcPDFCoef(t_df_proposed);
      
      // Asymmetric proposal density
      proposed_model_score = gammaLogLikelihood(t_df(k) - t_loc, (t_df_proposed - t_loc) * t_df_proposal_window, t_df_proposal_window);
      current_model_score = gammaLogLikelihood(t_df_proposed - t_loc, (t_df(k) - t_loc) * t_df_proposal_window, t_df_proposal_window);
      
      // The prior is included in the kernel
      proposed_model_score += dfLogKernel(k, t_df_proposed, proposed_pdf_coef);
      current_model_score += dfLogKernel(k, t_df(k), pdf_coef(k));
      
      u = arma::randu();
      acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
      
    }
    
    if((u < acceptance_prob) || (N_k(k) == 0)) {
      t_df(k) = t_df_proposed;
      // Forced prior draws (empty cluster) are not acceptances.
      if(N_k(k) > 0) {
        t_df_count(k)++;
      }
      pdf_coef(k) = proposed_pdf_coef;
    }
  }
}

// Block Metropolis-Hastings update for gamma(p, ., .) - see
// mvnSampler::interactionMetropolis() for the sum-to-zero-subspace
// derivation; the only difference here is the Student-t (rather than
// Gaussian) data log-likelihood used to score each candidate.
void mvtSampler::interactionMetropolis() {

  arma::uvec combined_group = labels * B + batch_vec;
  arma::vec t_df_item(N);
  for(arma::uword n = 0; n < N; n++) {
    t_df_item(n) = t_df(labels(n));
  }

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

    double log_ratio = interactionLogLikDeltaImpl(X_t, combined_group, mean_sum, cov_comb_inv, p, delta_cell, t_df_item)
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

void mvtSampler::metropolisStep() {

  // Predicting a new batch (see sampler.h): see the identical guard in
  // mvnSampler::metropolisStep() for why cluster parameters (here
  // including t_df), lambda_2/m_scale, and the interaction term are all
  // frozen while batchScaleMetropolis()/batchShiftMetorpolis() (inherited
  // from mvnSampler, already restricted to predict_batch internally) stay
  // unconditional.
  if(!predict_mode) {
    // Metropolis step for cluster parameters
    clusterCovarianceMetropolis();
    clusterMeanMetropolis();
    if(use_class_hierarchy) {
      updateClassHierarchy();
    }
    clusterDFMetropolis();

    if(use_batch_info) {
      updateBatchInfo();
    }
    if(sample_m_scale) {
      sampleMScalePosterior();
    }
    if(sample_s_scale) {
      sScaleConcentrationMetropolis();
    }
  }

  // Metropolis step for batch parameters
  batchScaleMetropolis();
  batchShiftMetorpolis();
  if(translate_locations && !predict_mode) {
    translateLocations();
  }

  if(include_interaction && !predict_mode) {
    interactionMetropolis();
    sampleTauInteractionPosterior();
  }
};

