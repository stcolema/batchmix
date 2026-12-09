// mvnSamplerSeparationStrategy.h
// =============================================================================
// include guard
#ifndef MVNSAMPLERSEPSTRAT_H
#define MVNSAMPLERSEPSTRAT_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "mvnSampler.h"

// =============================================================================
// mvnSamplerSeparationStrategy class

// //' @name mvnSamplerSeparationStrategy
// //' @title Multivariate Normal mixture type
// //' @description The sampler for the Multivariate Normal mixture model for batch effects.
// //' @field new Constructor \itemize{
// //' \item Parameter: K - the number of components to model.
// //' \item Parameter: B - the number of batches present.
// //' \item Parameter: labels - N-vector of unsigned integers denoting initial 
// //' clustering of the data .
// //' \item Parameter: batch_vec - N-vector of unsigned integers denoting 
// //' the observed grouping variable.
// //' \item Parameter: concentration - K- vector of the prior hyperparameter for 
// //' the class weights
// //' \item Parameter: X - an N x P matrix of the observed data to model.
// //' }
// //' @field updateWeights Update the weights of each component based on current 
// //' clustering.
// //' @field updateAllocation Sample a new clustering. 
// //' @field sampleFromPrior Sample values for the batch and class parameters from
// //' their prior distributions.
// //' @field calcBIC Calculate the BIC of the model.
// //' @field logLikelihood Calculate the log-likelihood of a given data point in each
// //' component. \itemize{
// //' \item Parameter: x - a data point.
// //' \item Parameter: b - the associated batch label.
// //' }
// //' @field updateBatchCorrectedData Transform the observed dataset based on 
// //' sampled parameter values to a batch-corrected dataset.
// //' @return custom mvnSamplerSeparationStrategy class.
class mvnSamplerSeparationStrategy: public mvnSampler {
  
public:

  // Everything this model shares with mvnSampler (the batch parameters,
  // the cluster means and their prior, the likelihood, the latent-data
  // step and the bookkeeping matrices) is inherited. Only the cluster
  // covariance differs: here it is cov_k = diag(sigma_k) R_k diag(sigma_k),
  // with an LKJ prior on the correlation matrix R_k and independent
  // log-normal priors on the marginal standard deviations sigma_k, in
  // place of mvnSampler's inverse-Wishart (Barnard, McCulloch & Meng,
  // 2000). mvnSampler's inverse-Wishart members (nu, scale,
  // cov_proposal_window, cov_count) are carried but unused.

  // LKJ concentration parameter for the correlation matrix prior, R ~
  // LKJ(eta). eta = 1 is uniform over the space of correlation matrices;
  // eta > 1 shrinks correlations towards 0 (Lewandowski, Kurowicka & Joe,
  // 2009).
  double eta = 1.0,

    // Log-normal prior on the marginal standard deviations:
    // log(sigma_{k,p}) ~ Normal(log_sigma_prior_mean, log_sigma_prior_sd^2).
    log_sigma_prior_mean = 0.5 * log(0.72),
    log_sigma_prior_sd = 1.0,

    // Proposal windows (initialised but assigned values by user)
    r_proposal_window = 0.0,
    sigma_proposal_window = 0.0;

  arma::uvec r_count, sigma_count;
  arma::vec r_log_det;
  arma::mat sigma;
  arma::cube R, Sigma_mat;
  
  mvnSamplerSeparationStrategy(                           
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
    double _eta = 1.0,
    bool _sample_s_scale = false
  );
  
  // Destructor
  virtual ~mvnSamplerSeparationStrategy() { };

  // Class-hierarchy sharing of the marginal standard deviations (opt-in;
  // use_scale_hierarchy, see mvnSampler.h). With the hierarchy's
  // membership matrix A,
  //
  //   log sigma_{k,p} ~ N(a + sum_j A(k, j) zeta_{p,j}, s_k^2)
  //   zeta_{p,j} ~ N(0, w^2),  s_h ~ HalfNormal(0, 1),  w ~ HalfNormal(0, 1)
  //
  // where a = log_sigma_prior_mean, s_k = log_sigma_prior_sd for a class
  // with no ancestor and s_h for a class under a node. So classes of one
  // lineage share how spread out each feature is, as well as where it sits
  // (the mean hierarchy). Without it both functions return the original
  // fixed values, so the sampler is unchanged.
  double logSigmaPriorMean(arma::uword k, arma::uword p) const {
    if(!use_scale_hierarchy || !hierarchy_has_parent(k)) {
      return log_sigma_prior_mean;
    }
    return log_sigma_prior_mean + arma::dot(hierarchy_A.row(k), hierarchy_scale_node.row(p));
  }
  double logSigmaPriorSd(arma::uword k) const {
    return (use_scale_hierarchy && hierarchy_has_parent(k)) ? hierarchy_scale_sd : log_sigma_prior_sd;
  }
  void sampleScaleHierarchyPrior();
  void updateScaleHierarchy();
  
  // Draws R_k ~ LKJ(eta) and sigma_k from its log-normal prior.
  virtual void sampleCovPrior() override;

  // Refreshes r_log_det, then mvnSampler's combinations.
  virtual void matrixCombinations() override;

  // Sets sigma, Sigma_mat and R from cov (used when cov is supplied as a
  // starting value), so that the state the R and sigma moves act on agrees
  // with cov.
  virtual void decomposeCovariance();

  // The posterior log kernels for R_k and sigma_k
  virtual double rLogKernel(uword k,
    double r_log_det,
    vec cov_comb_log_det,
    mat cov,
    mat cov_inverse,
    cube cov_comb_inv
  );
  virtual double sigmaLogKernel(uword k,
                                vec cov_comb_log_det,
                                mat sigma_mat,
                                mat cov,
                                mat cov_inverse,
                                cube cov_comb_inv
  );
  
  // Metropolis-Hastings moves for the correlation matrices and the
  // marginal standard deviations
  virtual void rMHStep();
  virtual void sigmaMHStep();

  // The cluster-covariance move of mvnSampler::metropolisStep():
  // rMHStep() then sigmaMHStep().
  virtual void updateClusterCovariance() override;

};

#endif /* MVNSAMPLERSEPSTRAT_H */