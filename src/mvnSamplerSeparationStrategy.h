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