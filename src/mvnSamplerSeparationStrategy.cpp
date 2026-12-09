// mvnSamplerSeparationStrategy.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "pdfs.h"
# include "sampler.h"
# include "mvnSamplerSeparationStrategy.h"

// =============================================================================
// namespace
using namespace Rcpp ;
using namespace arma ;

// =============================================================================
// mvnSamplerSeparationStrategy class

mvnSamplerSeparationStrategy::mvnSamplerSeparationStrategy(
  arma::uword _K,
  arma::uword _B,
  double _mu_proposal_window,
  double _r_proposal_window,
  double _sigma_proposal_window,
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
  double _eta,
  bool _sample_s_scale
) : mvnSampler(_K,
  _B,
  _mu_proposal_window,
  // The inverse-Wishart covariance move is never run here, so its
  // proposal window is unused.
  0.0,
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

  // mvnSampler's constructor sets the shared hyperparameters and sizes the
  // shared state. Its BIC parameter count also holds here: (R_k, sigma_k)
  // is a bijective reparameterisation of a general covariance matrix
  // (P * (P - 1) / 2 free correlations plus P standard deviations).
  eta = _eta;

  // The marginal standard deviations, as a P x K matrix and as K diagonal
  // matrices, and the correlation matrices
  sigma.set_size(P, K);
  sigma.zeros();
  Sigma_mat.set_size(P, P, K);
  Sigma_mat.zeros();
  R.set_size(P, P, K);
  R.zeros();

  // Acceptance counts for the R and sigma moves
  r_count = zeros<uvec>(K);
  sigma_count = zeros<uvec>(K);

  // log det(R_k), refreshed in matrixCombinations()
  r_log_det = zeros<vec>(K);

  r_proposal_window = _r_proposal_window;
  sigma_proposal_window = _sigma_proposal_window;
};

void mvnSamplerSeparationStrategy::sampleCovPrior() {
  vec log_sigma(P);
  log_sigma.zeros();
  mat cov_check;
  if(use_scale_hierarchy) {
    sampleScaleHierarchyPrior();
  }
  for(uword k = 0; k < K; k++){
    // R/sigma are each individually valid by construction (LKJ always
    // gives a PD correlation matrix; exp() of a normal draw is always
    // positive), but their product can, with vanishingly small
    // probability, be PD in exact arithmetic yet numerically singular in
    // floating point once R sits close to the boundary of the PD cone
    // (confirmed empirically - see sigmaMHStep()/rMHStep()'s equivalent
    // comments). matrixCombinations() runs immediately after
    // sampleFromPriors() and unconditionally inverts cov.slice(k), so an
    // initial draw this pathological would crash the sampler before a
    // single sweep ran; redraw (a negligible-measure rejection of the
    // pathological tail, not a bias on the prior) rather than let that
    // happen.
    bool ok = false;
    const uword max_attempts = 50;
    for(uword attempt = 0; attempt < max_attempts && !ok; attempt++) {
      R.slice(k) = sampleLKJCorrelationMatrix(P, eta);
      if(use_scale_hierarchy) {
        for(uword p = 0; p < P; p++) {
          log_sigma(p) = logSigmaPriorMean(k, p) + logSigmaPriorSd(k) * randn<double>();
        }
      } else {
        log_sigma = randn<vec>(P, distr_param(log_sigma_prior_mean, log_sigma_prior_sd));
      }

      sigma.col(k) = exp(log_sigma);
      for(uword p = 0; p < P; p++) {
        if(hasUnitScale(p)) {
          sigma(p, k) = 1.0;
        }
      }
      Sigma_mat.slice(k).diag() = sigma.col(k);

      cov.slice(k) = Sigma_mat.slice(k) * R.slice(k) * Sigma_mat.slice(k);
      ok = arma::inv_sympd(cov_check, cov.slice(k));
    }
  }
};

void mvnSamplerSeparationStrategy::decomposeCovariance() {
  for(uword k = 0; k < K; k++) {
    arma::vec sd = arma::sqrt(cov.slice(k).diag());
    if(any(sd <= 0.0) || !sd.is_finite()) {
      Rcpp::stop("initial covariance must have a positive, finite diagonal.");
    }
    arma::mat d_inv = arma::diagmat(1.0 / sd);
    arma::mat R_k = d_inv * cov.slice(k) * d_inv;
    R_k = 0.5 * (R_k + R_k.t());
    R_k.diag().ones();

    // A column with its scale fixed at 1 (see unit_scale_cols) keeps the
    // correlations of the supplied covariance but has unit variance.
    for(uword p = 0; p < P; p++) {
      if(hasUnitScale(p)) {
        sd(p) = 1.0;
      }
    }

    sigma.col(k) = sd;
    Sigma_mat.slice(k).zeros();
    Sigma_mat.slice(k).diag() = sd;
    R.slice(k) = R_k;
    cov.slice(k) = Sigma_mat.slice(k) * R_k * Sigma_mat.slice(k);
  }
};

void mvnSamplerSeparationStrategy::matrixCombinations() {
  // rMHStep() scores the CURRENT state with r_log_det(k), which is
  // otherwise only ever refreshed when a proposal is accepted; until then
  // it would sit at its zero initial value rather than log det(R_k),
  // mis-scoring the LKJ term (eta - 1) * log det(R_k) for every eta != 1.
  // R is left at zero (and r_log_det with it) when it was never set, e.g.
  // in prediction mode where R is not updated.
  for(uword k = 0; k < K; k++) {
    double r_log_det_val = 0.0, r_sign = 0.0;
    if(arma::log_det(r_log_det_val, r_sign, R.slice(k)) && r_sign > 0.0 && std::isfinite(r_log_det_val)) {
      r_log_det(k) = r_log_det_val;
    }
  }
  mvnSampler::matrixCombinations();
};

double mvnSamplerSeparationStrategy::rLogKernel(uword k,
                              double r_log_det,
                              vec cov_comb_log_det,
                              mat cov,
                              mat cov_inverse,
                              cube cov_comb_inv
)
{
  double score = 0.0, exponent = 0.0;
  uvec cluster_ind = find(labels == k);
  vec dist_from_prior = mu.col(k) - classPriorMean(k);

  score = groupLikelihood(cluster_ind,
    batch_vec,
    cov_comb_log_det,
    mean_sum.cols(k * B + B_inds),
    cov_comb_inv
  );

  exponent = arma::as_scalar(dist_from_prior.t() * cov_inverse * dist_from_prior);

  // LKJ(eta) prior on R (unnormalised; the normalising constant depends
  // only on eta and P, not on R, so it cancels in the Metropolis ratio),
  // plus the contribution of the mu | cov conditional prior that depends
  // on cov through R.
  score += (eta - 1.0) * r_log_det
    -0.5 * classKappa(k) * exponent
    -0.5 * log_det((1.0 / classKappa(k)) * cov).real();

  return score;
};

double mvnSamplerSeparationStrategy::sigmaLogKernel(uword k,
                                  vec cov_comb_log_det,
                                  mat sigma_mat,
                                  mat cov,
                                  mat cov_inverse,
                                  cube cov_comb_inv
) {
  double score = 0.0, exponent = 0.0;
  uvec cluster_ind = find(labels == k);
  arma::vec dist_from_prior = mu.col(k) - classPriorMean(k);
  
  score = groupLikelihood(cluster_ind,
                          batch_vec,
                          cov_comb_log_det,
                          mean_sum.cols(k * B + B_inds),
                          cov_comb_inv
  );
  exponent = arma::as_scalar(dist_from_prior.t() * cov_inverse * dist_from_prior);

  // Log-normal prior: log(sigma_{k,p}) ~ Normal(a, s^2), with
  // a = log_sigma_prior_mean and s = log_sigma_prior_sd (matching how it is
  // drawn in sampleCovPrior()).
  // Evaluated at the candidate/current value actually passed in
  // (sigma_mat), NOT the class member sigma (which, critically, is the
  // *other* cluster's value unless k == 0, and in any case is not the
  // value being scored by this call - using it here was the bug).
  //
  // sigma is proposed on its own scale (Gamma random walk), so the target
  // needs the log-normal density with respect to d(sigma), which carries a
  // 1 / sigma factor: log f(sigma) = -log(sigma) - (log sigma - a)^2 /
  // (2 s^2) + const. Omitting the -log(sigma) term targets
  // LogNormal(a + s^2, s) instead (sigma * LogNormal(a, s) is
  // proportional to it).
  double s_k = logSigmaPriorSd(k);
  for(uword p = 0; p < P; p++) {
    score += -std::log(sigma_mat(p))
      - std::pow(log(sigma_mat(p)) - logSigmaPriorMean(k, p), 2.0) / (2.0 * s_k * s_k);
  }
  
  score += -0.5 * log_det((1.0 / classKappa(k)) * cov).real()
    -0.5 * classKappa(k) * exponent;
  
  // Rcpp::Rcout << "SIGMA KERNEL: Finished.\n\n";
  
  return score;
};

void mvnSamplerSeparationStrategy::rMHStep() {
  double u = 0.0,
    proposed_model_score = 0.0,
    acceptance_prob = 0.0,
    current_model_score = 0.0,
    proposed_r_log_det = 0.0,
    proposed_cov_log_det = 0.0,
    log_jacobian_ratio = 0.0;

  arma::vec proposed_cov_comb_log_det(B);
  arma::mat R_proposed(P, P),
    proposed_cov(P, P),
    proposed_cov_inv(P, P);
  arma::cube proposed_cov_comb(P, P, B), proposed_cov_comb_inv(P, P, B);

  R_proposed.zeros();
  proposed_cov.zeros();
  proposed_cov_inv.zeros();
  proposed_cov_comb_log_det.zeros();
  proposed_cov_comb.zeros();
  proposed_cov_comb_inv.zeros();

  for(arma::uword k = 0; k < K ; k++) {

    proposed_cov_comb.zeros();

    acceptance_prob = 0.0, proposed_model_score = 0.0, current_model_score = 0.0;

    // If no items in the class, sample from the prior distribution.
    //
    // R_proposed is a fresh, unconstrained LKJ(eta) draw, combined here
    // with Sigma_mat.slice(k) - the CURRENT sigma, which sigmaMHStep()'s
    // own empty-cluster branch may itself have freshly redrawn from its
    // log-normal prior on a previous sweep (see the comment
    // there). Neither draw is extreme on its own, but the combination is,
    // with vanishingly small but nonzero probability over many thousands
    // of sweeps, PD in exact arithmetic yet numerically singular in
    // floating point (confirmed empirically) - inv_sympd() throwing on
    // that is a real, reproducible crash. Redraw R_proposed (a
    // negligible-measure rejection of the pathological tail, not a bias
    // on the prior) up to max_attempts times using the non-throwing
    // two-argument inv_sympd(), and if every attempt is still numerically
    // degenerate, leave this cluster's R/cov untouched for this sweep
    // rather than crash.
    if(N_k(k) == 0){
      bool ok = false;
      const arma::uword max_attempts = 50;
      for(arma::uword attempt = 0; attempt < max_attempts && !ok; attempt++) {

        R_proposed = sampleLKJCorrelationMatrix(P, eta);
        proposed_cov = Sigma_mat.slice(k) * R_proposed * Sigma_mat.slice(k);
        ok = arma::inv_sympd(proposed_cov_inv, proposed_cov);
        if(!ok) {
          continue;
        }

        for(arma::uword b = 0; b < B; b++) {
          proposed_cov_comb.slice(b) = proposed_cov;
          for(arma::uword p = 0; p < P; p++) {
            proposed_cov_comb.slice(b)(p, p) *= S(p, b);
          }
          ok = arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b));
          if(!ok) {
            break;
          }
        }
      }

      if(!ok) {
        continue;
      }

      proposed_r_log_det = arma::log_det(R_proposed).real();
      proposed_cov_log_det = arma::log_det(proposed_cov).real();
      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
      }
    } else {

      // Random-walk proposal via the Cholesky-factor/partial-correlation
      // reparameterisation (buildCorrelationCholeskyFromZ /
      // choleskyToPartialCorrelations / logJacobianZToR in
      // genericFunctions.h), rather than a direct random walk on R's
      // pairwise entries. Any candidate Z in (-1,1)^(P(P-1)/2) yields a
      // valid PD correlation matrix, so no positive-definiteness
      // rejection is ever needed here (unlike the previous pairwise
      // Fisher-z approach) - and the geometry is far better behaved:
      // random-walk proposals directly on pairwise correlations do not
      // respect the curved, bounded geometry of the correlation-matrix
      // manifold, and were found (via extensive diagnosis - see the
      // package's development notes) to leave the *joint* R/sigma chain
      // stuck in a self-consistent but biased region indefinitely, even
      // though each 1-D conditional was independently verified exactly
      // correct. This is the standard fix (Stan Reference Manual,
      // "Cholesky Factors of Correlation Matrices"; McElreath,
      // *Statistical Rethinking*, ch. 14).
      // arma::chol()'s 2-argument (output-parameter) form is the
      // non-throwing one: it returns false, rather than throwing, on
      // failure, and on failure leaves L_current EMPTY (0x0) rather than
      // P x P. The return value was not being checked here, so a failure
      // silently fed an empty matrix into choleskyToPartialCorrelations(),
      // which indexes it assuming P x P - an out-of-bounds crash
      // (confirmed empirically via gdb backtrace), not a hypothetical.
      // R.slice(k) is always a valid correlation matrix in exact
      // arithmetic (every acceptance in this file now checks inv_sympd()
      // succeeds first - see the comments above), but "invertible enough
      // for inv_sympd" and "well-conditioned enough for a stable Cholesky
      // factorisation" are not quite the same numerical threshold, so a
      // just-barely-accepted R can still fail here. Treat that the same
      // way every other numerically-degenerate case in this file is
      // treated: skip this cluster's correlation update for this sweep
      // (no candidate proposal can be formed, so there is nothing to
      // accept or reject) rather than crash.
      mat L_current;
      bool chol_ok = arma::chol(L_current, R.slice(k), "lower");
      if(!chol_ok) {
        continue;
      }
      mat Z_current = choleskyToPartialCorrelations(L_current, P);
      mat Z_proposed = Z_current;

      for(uword i = 1; i < P; i++) {
        for(uword j = 0; j < i; j++) {
          double w_ij_proposed = std::atanh(Z_current(i, j)) + arma::randn() * r_proposal_window;
          Z_proposed(i, j) = std::tanh(w_ij_proposed);
        }
      }

      mat L_proposed = buildCorrelationCholeskyFromZ(Z_proposed, P);
      R_proposed = L_proposed * L_proposed.t();

      // Full log-Jacobian: the composition of the tanh unconstraining
      // layer (per free partial correlation) and the partial-correlation-
      // to-R layer.
      double tanh_jac_current = 0.0, tanh_jac_proposed = 0.0;
      for(uword i = 1; i < P; i++) {
        for(uword j = 0; j < i; j++) {
          tanh_jac_current += std::log(1.0 - Z_current(i, j) * Z_current(i, j));
          tanh_jac_proposed += std::log(1.0 - Z_proposed(i, j) * Z_proposed(i, j));
        }
      }

      log_jacobian_ratio = (logJacobianZToR(Z_proposed, P) + tanh_jac_proposed)
        - (logJacobianZToR(Z_current, P) + tanh_jac_current);

      proposed_model_score = log_jacobian_ratio;

      proposed_cov = Sigma_mat.slice(k) * R_proposed * Sigma_mat.slice(k);
      // The Cholesky/partial-correlation reparameterisation guarantees
      // R_proposed is PD in exact arithmetic for any Z in (-1,1)^(P(P-1)/2)
      // - but it does not keep R_proposed away from the boundary of the PD
      // cone, and a proposal legitimately close to that boundary (e.g. two
      // dimensions with a highly correlated random-walk state) can be PD
      // in exact arithmetic yet numerically singular in floating point
      // (confirmed empirically: a real proposal here had eigenvalues down
      // to ~1.4e-4, with the smallest nominally -1.3e-16 after symmetrising
      // - a genuine near-singular case, not a coding bug in the
      // reparameterisation). The textbook-correct treatment of a proposal
      // whose target density is numerically undefined is to treat it as
      // automatically rejected (acceptance probability 0), exactly like
      // the `next`/`continue` pattern already used elsewhere in this file
      // for degenerate individual-parameter proposals - not to retry with
      // a different proposal, which is only appropriate for the
      // unconditional prior draw used in the N_k(k) == 0 branch above.
      bool cov_ok = arma::inv_sympd(proposed_cov_inv, proposed_cov);
      if(!cov_ok) {
        continue;
      }
      proposed_r_log_det = arma::log_det(R_proposed).real();
      proposed_cov_log_det = arma::log_det(proposed_cov).real();

      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb.slice(b) = proposed_cov;
        for(arma::uword p = 0; p < P; p++) {
          proposed_cov_comb.slice(b)(p, p) *= S(p, b);
        }
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
        cov_ok = arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b));
        if(!cov_ok) {
          break;
        }
      }
      if(!cov_ok) {
        continue;
      }

      // The proposed model score is updated by the posterior kernel with the
      // proposed covariance, it's log determinant, inverse and the new
      // likelihood covariance
      proposed_model_score += rLogKernel(k,
                                         proposed_r_log_det,
                                         proposed_cov_comb_log_det,
                                         proposed_cov,
                                         proposed_cov_inv,
                                         proposed_cov_comb_inv
      );

      // The current model score is based on the posterior kernel for the current
      // covariance matrix
      current_model_score = rLogKernel(k,
                                        r_log_det(k),
                                        cov_comb_log_det.row(k).t(),
                                        cov.slice(k),
                                        cov_inv.slice(k),
                                        cov_comb_inv.slices(k * B + B_inds)
      );

      // Accept or reject
      u = arma::randu();
      acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);

    }
    if( (u < acceptance_prob) || (N_k(k) == 0) ){
      // Forced prior draws (empty cluster) are not acceptances.
      if(N_k(k) > 0) {
        r_count(k)++;
      }

      R.slice(k) = R_proposed;
      r_log_det(k) = proposed_r_log_det;
      
      cov.slice(k) = proposed_cov;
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

void mvnSamplerSeparationStrategy::sigmaMHStep() {
  bool next = false;
  
  double u = 0.0, 
    proposed_model_score = 0.0, 
    acceptance_prob = 0.0, 
    current_model_score = 0.0, 
    proposed_cov_log_det = 0.0;
  
  arma::vec sigma_proposed(P), proposed_cov_comb_log_det(B);
  arma::mat sigma_mat_proposed(P, P),proposed_cov(P, P), proposed_cov_inv(P, P);
  arma::cube proposed_cov_comb(P, P, B), proposed_cov_comb_inv(P, P, B);
  
  sigma_proposed.zeros();
  sigma_mat_proposed.zeros();
  
  proposed_cov.zeros();
  proposed_cov_inv.zeros();
  proposed_cov_comb_log_det.zeros();
  proposed_cov_comb.zeros();
  proposed_cov_comb_inv.zeros();
  
  for(arma::uword k = 0; k < K ; k++) {
    
    sigma_mat_proposed.diag() = sigma.col(k);
    // A column with its scale fixed at 1 (see unit_scale_cols) is never
    // proposed or redrawn, so it keeps its current value.
    sigma_proposed = sigma.col(k);
    next = false;
    
    proposed_cov_comb.zeros();
    
    acceptance_prob = 0.0, proposed_model_score = 0.0, current_model_score = 0.0;
    
    // If no items in the class, sample fresh from the prior distribution
    // (matching sampleCovPrior()'s log_sigma ~ N(log_sigma_prior_mean,
    // log_sigma_prior_sd^2), sigma = exp(log_sigma))
    // rather than an uncorrected, force-accepted random walk off the
    // cluster's current (possibly stale) sigma - see clusterMeanMetropolis()'s
    // N_k(k)==0 branch for the same pattern applied to mu.
    //
    // A fresh log-normal draw is, with vanishingly small but
    // nonzero probability over many thousands of sweeps, extreme enough
    // (log_sigma_prior_sd = 1 on the log scale) that sigma_mat_proposed * R.slice(k) *
    // sigma_mat_proposed is PD in exact arithmetic but numerically
    // singular in floating point once R sits close to the boundary of the
    // PD cone (LKJ(eta) does not keep correlations away from that
    // boundary) - inv_sympd() throwing on that is a real, reproducible
    // crash (confirmed empirically), not a hypothetical. The single-arg
    // inv_sympd() used everywhere else in this file assumes that never
    // happens; here, where the whole point is an unconstrained fresh draw
    // every sweep an empty cluster persists, redraw (a negligible-measure
    // rejection of the pathological tail, not a bias on the prior) up to
    // max_attempts times using the non-throwing two-argument inv_sympd(),
    // and if every attempt is still numerically degenerate, leave this
    // cluster's sigma/cov untouched for this sweep rather than crash - the
    // same "reject this sweep's proposal" behaviour degenerate/singular
    // proposals already get via `next`/`continue` in the branch below.
    if(N_k(k) == 0){

      bool ok = false;
      const arma::uword max_attempts = 50;
      for(arma::uword attempt = 0; attempt < max_attempts && !ok; attempt++) {

        // Both branches draw the free sigma_{k,p} from the same prior. They
        // differ only in how they consume the random-number stream (a
        // vector draw takes its normals in pairs), and are kept apart so
        // that a seed reproduces the draws of earlier versions for both
        // MVN_LKJ and MVN_MIXED.
        if(use_scale_hierarchy) {
          for(uword p = 0; p < P; p++) {
            if(!hasUnitScale(p)) {
              sigma_proposed(p) = std::exp(logSigmaPriorMean(k, p) + logSigmaPriorSd(k) * arma::randn<double>());
            }
          }
        } else if(unit_scale_cols.is_empty()) {
          sigma_proposed = arma::exp(arma::randn<vec>(P, distr_param(log_sigma_prior_mean, log_sigma_prior_sd)));
        } else {
          for(uword p = 0; p < P; p++) {
            if(!hasUnitScale(p)) {
              sigma_proposed(p) = std::exp(arma::randn(distr_param(log_sigma_prior_mean, log_sigma_prior_sd)));
            }
          }
        }
        sigma_mat_proposed.diag() = sigma_proposed;

        proposed_cov = sigma_mat_proposed * R.slice(k) * sigma_mat_proposed;
        ok = arma::inv_sympd(proposed_cov_inv, proposed_cov);
        if(!ok) {
          continue;
        }

        for(arma::uword b = 0; b < B; b++) {
          proposed_cov_comb.slice(b) = proposed_cov;
          for(arma::uword p = 0; p < P; p++) {
            proposed_cov_comb.slice(b)(p, p) *= S(p, b);
          }
          ok = arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b));
          if(!ok) {
            break;
          }
        }
      }

      if(!ok) {
        // Every attempt was numerically degenerate - leave this cluster's
        // parameters untouched this sweep rather than propagate a matrix
        // inv_sympd() could not invert.
        continue;
      }

      proposed_cov_log_det = arma::log_det(proposed_cov).real();
      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
      }
    } else {

      // Gamma random-walk proposal for each free sigma_{k,p}, with mean
      // equal to its current value
      for(uword p = 0; p < P; p++) {

        if(hasUnitScale(p)) {
          continue;
        }

        sigma_proposed(p) = randg( distr_param( sigma(p, k) * sigma_proposal_window, 1.0 / sigma_proposal_window) );

        if(sigma_proposed(p) <= 1e-8) {
          next = true;
        }

        // Asymmetric proposal density (see the derivation/empirical check
        // above): reverse density q(current|proposed) -> proposed_model_score,
        // forward density q(proposed|current) -> current_model_score.
        proposed_model_score += gammaLogLikelihood(sigma(p, k), sigma_proposed(p) * sigma_proposal_window, sigma_proposal_window);
        current_model_score += gammaLogLikelihood(sigma_proposed(p), sigma(p, k) * sigma_proposal_window, sigma_proposal_window);
      }
      
      if(next) {
        continue;
      }
      
      // Rcpp::Rcout << "\n\nSIGMA MH: Value proposed.\n";
      
      sigma_mat_proposed.diag() = sigma_proposed;
      
      proposed_cov = sigma_mat_proposed * R.slice(k) * sigma_mat_proposed;
      // Same reasoning as rMHStep()'s non-empty branch: a proposal can be
      // PD in exact arithmetic (R.slice(k) is always a valid correlation
      // matrix, sigma_proposed always positive) yet numerically singular
      // in floating point when R.slice(k) sits close to the boundary of
      // the PD cone - treat that as an automatic reject (acceptance
      // probability 0), not a retry.
      bool cov_ok = arma::inv_sympd(proposed_cov_inv, proposed_cov);
      if(!cov_ok) {
        continue;
      }
      proposed_cov_log_det = arma::log_det(proposed_cov).real();

      for(arma::uword b = 0; b < B; b++) {
        proposed_cov_comb.slice(b) = proposed_cov;
        for(arma::uword p = 0; p < P; p++) {
          proposed_cov_comb.slice(b)(p, p) *= S(p, b);
        }
        proposed_cov_comb_log_det(b) = arma::log_det(proposed_cov_comb.slice(b)).real();
        cov_ok = arma::inv_sympd(proposed_cov_comb_inv.slice(b), proposed_cov_comb.slice(b));
        if(!cov_ok) {
          break;
        }
      }
      if(!cov_ok) {
        continue;
      }

      // The proposed model score is updated by the posterior kernel with the
      // proposed covariance, it's log determinant, inverse and the new 
      // likelihood covariance
      
      // Rcpp::Rcout << "\n\nSIGMA MH: Calculate posterior kernel.\n";
      
      proposed_model_score += sigmaLogKernel(k, 
                                             proposed_cov_comb_log_det,
                                             sigma_proposed,
                                             proposed_cov,
                                             proposed_cov_inv,
                                             proposed_cov_comb_inv
      );
      
      // The current model score is based on the posterior kernel for the current
      // covariance matrix
      
      current_model_score += sigmaLogKernel(k, 
                                        cov_comb_log_det.row(k).t(),
                                        sigma.col(k),
                                        cov.slice(k),
                                        cov_inv.slice(k),
                                        cov_comb_inv.slices(k * B + B_inds)
      );
      
      // Rcpp::Rcout << "\n\nSIGMA MH: MH step.\n";
      
      // Accept or reject
      u = arma::randu();
      acceptance_prob = mhAcceptProb(proposed_model_score - current_model_score);
      
      // Rcpp::Rcout << "\n\nSIGMA MH: acceptance probability calculated.";
      
    }
    if( (u < acceptance_prob) || (N_k(k) == 0) ){
      
      // Rcpp::Rcout << "SIGMA MH: Update count.\n";
      // Forced prior draws (empty cluster) are not acceptances.
      if(N_k(k) > 0) {
        sigma_count(k)++;
      }

      // Rcpp::Rcout << "SIGMA MH: Update sigma.\n";
      sigma.col(k) = sigma_proposed;
      Sigma_mat.slice(k).diag() = sigma_proposed;
      
      
      // Rcpp::Rcout << "SIGMA MH: Update cov.\n";
      cov.slice(k) = proposed_cov;
      cov_inv.slice(k) = proposed_cov_inv;
      cov_log_det(k) = proposed_cov_log_det;
      
      // Rcpp::Rcout << "SIGMA MH: Update combination items.\n";
      for(arma::uword b = 0; b < B; b++) {
        
        // Rcpp::Rcout << "SIGMA MH: Update combination covariance.\n";
        cov_comb.slice(k * B + b) = proposed_cov_comb.slice(b);
        // Rcpp::Rcout << "SIGMA MH: Update combination covariance determinant.\n";
        cov_comb_log_det(k, b) = proposed_cov_comb_log_det(b);
        
        // Rcpp::Rcout << "SIGMA MH: Update combination inverse.\n";
        cov_comb_inv.slice(k * B + b) = proposed_cov_comb_inv.slice(b);
      }
      // Rcpp::Rcout << "SIGMA MH: Updated combination items.\n";
    }
  }
};

void mvnSamplerSeparationStrategy::updateClusterCovariance() {
  rMHStep();
  sigmaMHStep();
  if(use_scale_hierarchy) {
    updateScaleHierarchy();
  }
};

// =============================================================================
// Class-hierarchy sharing of the marginal standard deviations (opt-in; see
// the header).

void mvnSamplerSeparationStrategy::sampleScaleHierarchyPrior() {
  double s0 = hierarchy_scale_prior_sd;
  hierarchy_scale_sd = std::abs(arma::randn<double>()) * s0;
  hierarchy_scale_node_sd = std::abs(arma::randn<double>()) * s0;
  hierarchy_scale_node = hierarchy_scale_node_sd * arma::randn<arma::mat>(P, hierarchy_A.n_cols);
  for(arma::uword p = 0; p < P; p++) {
    if(hasUnitScale(p)) {
      hierarchy_scale_node.row(p).zeros();
    }
  }
}

void mvnSamplerSeparationStrategy::updateScaleHierarchy() {
  arma::uvec parented = arma::find(hierarchy_has_parent == 1);
  arma::uvec free_cols(P);
  arma::uword n_free = 0;
  for(arma::uword p = 0; p < P; p++) {
    if(!hasUnitScale(p)) {
      free_cols(n_free++) = p;
    }
  }
  free_cols.resize(n_free);
  if(parented.n_elem == 0 || n_free == 0) {
    return;
  }
  arma::uword J = hierarchy_A.n_cols;
  arma::mat A_h = hierarchy_A.rows(parented); // H x J
  // Deviations of the parented classes' log standard deviations from the
  // fixed overall prior mean (H x free features).
  arma::mat Y = arma::log(sigma.submat(free_cols, parented)).t() - log_sigma_prior_mean;

  // zeta | log sigma: a conjugate regression per feature, one design.
  double s2 = hierarchy_scale_sd * hierarchy_scale_sd,
    w2 = hierarchy_scale_node_sd * hierarchy_scale_node_sd;
  arma::mat Q = A_h.t() * A_h / s2;
  Q.diag() += 1.0 / w2;
  arma::mat U;
  if(!arma::chol(U, Q)) {
    Rcpp::stop("class hierarchy: the posterior precision of the scale node effects is not positive definite.");
  }
  arma::mat rhs = A_h.t() * Y / s2; // J x free features
  arma::mat post_mean = arma::solve(arma::trimatu(U), arma::solve(arma::trimatl(U.t()), rhs));
  arma::mat draw = post_mean + arma::solve(arma::trimatu(U), arma::randn<arma::mat>(J, n_free));
  hierarchy_scale_node.rows(free_cols) = draw.t();

  double prior_var = hierarchy_scale_prior_sd * hierarchy_scale_prior_sd;
  auto scaleStep = [&](double current, double n, double ss) {
    auto log_f = [&](double u) {
      double t2 = std::exp(2.0 * u);
      return -n * u - ss / (2.0 * t2) - t2 / (2.0 * prior_var) + u;
    };
    return std::exp(sliceSample(std::log(current), log_f, 1.0));
  };

  // s_h | log sigma, zeta and w | zeta, each on the log scale under its
  // half-normal prior.
  arma::mat resid = Y - A_h * draw;
  hierarchy_scale_sd = scaleStep(hierarchy_scale_sd, (double) resid.n_elem, arma::accu(arma::square(resid)));
  hierarchy_scale_node_sd = scaleStep(hierarchy_scale_node_sd, (double) draw.n_elem, arma::accu(arma::square(draw)));
}
