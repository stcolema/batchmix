// mvnSampler.h
// =============================================================================
// include guard
#ifndef MVNSAMPLER_H
#define MVNSAMPLER_H

// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "sampler.h"
# include "genericFunctions.h"

// =============================================================================
// mvnSampler class

// //' @name mvnSampler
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
// //' @return custom mvnSampler class.
class mvnSampler: public sampler {
  
public:
  
  bool sample_m_scale = true;

  // Partial pooling for the batch SCALE's own population concentration
  // (opt-in; default false - see sampler.h's predict_mode note and the
  // design comment above sScaleConcentrationMetropolis() in mvnSampler.cpp
  // for why this can only touch the *concentration*, not the *mean*, of
  // the batch-scale prior: a uniform rescaling of every S_b is exactly
  // compensated by an inverse rescaling of every cluster covariance
  // (cov_comb = cov_k * diag(S_b)), the same non-identifiability the
  // batch-shift/cluster-mean pair already has and already fixes by
  // pinning the shift prior's mean at 0 - see batch_shift_prior_mean).
  // s_scale_prior_mean = theta0 / (rho0 - 1) is fixed at construction from
  // the user's ORIGINAL rho/theta (mirroring delta_2's role for the
  // shift); theta is then kept in sync as s_scale_prior_mean * (rho - 1)
  // every time rho moves, so the prior MEAN of S_b - S_loc never changes,
  // only how tightly batches concentrate around it (larger rho = tighter).
  bool sample_s_scale = false;

  double kappa = 0.01,
    nu = 0.0,
    // Hyperparameters for the batch mean
    batch_shift_prior_mean = 0.0,
    batch_shift_prior_precision = 1.0,
    delta_2 = 0.0,
    t = 0.0,
    m_scale = 0.01,
    lambda_2 = 0.01,

    // Hyperparameters for the batch scale. These choices expects sampled
    // values in the range of 1.2 to 2.0 which seems a sensible prior belief.
    // rho becomes a free, estimated parameter when sample_s_scale is true
    // (see above) - theta is then a DEPENDENT quantity, not a second free
    // parameter (see s_scale_prior_mean).
    rho = 3.0,
    theta = 1.0,
    S_loc = 1.0, // this gives the batch scale a support of (1.0, \infty)

    // Hyperparameters for sampling m_scale
    a = 3.0,
    b = 1.0,

    // Hyperparameters for sampling the scale concentration (rho), only
    // used if sample_s_scale is true: (rho - 2) ~ Gamma(a_s, b_s) a priori
    // (rho > 2 throughout, for a finite prior variance of S_b); s_scale_a/b
    // default to a prior mean of rho - 2 = a_s / b_s = 2, i.e. rho = 4,
    // close to this package's own pre-existing rho = 3 default.
    s_scale_prior_mean = 0.0,
    a_s = 2.0,
    b_s = 1.0,
    s_scale_proposal_window = 0.1,

    // Proposal windows (initialised but assigned values by user)
    mu_proposal_window = 0.0,
    cov_proposal_window = 0.0,
    m_proposal_window = 0.0,
    S_proposal_window = 0.0;

  arma::uword s_scale_count = 0;

  // Columns whose batch scale is fixed at 1 rather than sampled, as is
  // their marginal standard deviation in the LKJ-based samplers: the binary
  // (probit) columns of mvnSamplerMixed, whose latent scale is not
  // identified (Chib & Greenberg, 1998). One 0/1 entry per column in
  // mvnSamplerMixed; empty, meaning every column is free, in the other
  // samplers.
  arma::uvec unit_scale_cols;
  bool hasUnitScale(arma::uword p) const {
    return !unit_scale_cols.is_empty() && unit_scale_cols(p) == 1;
  }

  arma::uvec mu_count, cov_count, m_count, S_count;
  arma::vec xi, cov_log_det;

  // Centre of each batch shift's prior, m_{p,b} ~ N(m_prior_mean(p, b),
  // delta_2 * lambda_2). Every entry is batch_shift_prior_mean (0) unless
  // batch-level covariates are used (see below), so without them the
  // model, and every random draw, is unchanged.
  arma::mat m_prior_mean;

  // ===========================================================================
  // Batch-level covariates (opt-in; use_batch_info). Batches that share a
  // processing condition (operator, instrument, reagent lot) or have similar
  // values of a continuous covariate (buffer age) are expected to have
  // similar shifts. The shift prior's centre becomes a regression on the
  // batch design matrix Z (B x J, built and centred in R; see
  // .prepareBatchInfo()):
  //
  //   m_{p,b} = sum_j Z(b, j) alpha(p, j) + e_{p,b},  e ~ N(0, delta_2 lambda_2)
  //   alpha(p, j) ~ N(0, delta_2 tau_{g(j)}^2),  tau_g ~ HalfNormal(0, s^2)
  //
  // Each covariate g (a factor's centred one-hot columns, or a standardised
  // numeric column) has one scale tau_g, shared across the P features: with
  // few levels a per-feature variance would not be estimable. This is the
  // multilevel model with group-level predictors (Gelman & Hill, 2007,
  // ch. 12-13) and the variance-component view of Gelman (2005, Ann.
  // Statist. 33(1)); the half-normal prior on the scale follows Gelman
  // (2006, Bayesian Analysis 1(3)). The residual e_{p,b} is kept, so causes
  // missing from Z still have somewhere to go.
  //
  // Updates (updateBatchInfo()): alpha | m is a conjugate Gaussian
  // regression per feature; each tau_g is then moved twice, by a slice
  // sampler given alpha (centred) and by an exact truncated-normal draw
  // given alpha / tau_g and m (non-centred), so that neither a strongly nor
  // a weakly informed tau_g stalls (the interweaving of Yu & Meng, 2011,
  // J. Comput. Graph. Statist. 20(3); Papaspiliopoulos, Roberts & Skold,
  // 2007, Statist. Sci. 22(1)). Under the half-normal shift-scale prior,
  // alpha and the centred tau_g step are instead drawn with the shifts
  // integrated out, inside sampleShiftsCollapsed().
  bool use_batch_info = false, sample_batch_info_scale = true;
  arma::mat batch_info_Z, batch_info_coef;
  arma::uvec batch_info_group;
  arma::vec batch_info_scale;
  double batch_info_scale_prior_sd = 0.5;
  void initialiseBatchInfo(
    const arma::mat& Z,
    const arma::uvec& group,
    bool sample_scale,
    double scale_prior_sd
  );
  void updateBatchShiftPriorMean();
  void sampleBatchInfoPrior();
  void updateBatchInfo();
  arma::vec batchInfoEffectSd();
  void sampleBatchInfoCoef();
  void sampleBatchInfoCoefCollapsed(const arma::cube& W, const arma::mat& v);
  void sampleBatchInfoScaleCentred();
  void sampleBatchInfoScaleNonCentred();

  // ===========================================================================
  // Class hierarchy (opt-in; use_class_hierarchy). Known relationships
  // between classes (e.g. cell types of one lineage) let related classes
  // share information about their means. With A the K x J membership matrix
  // (A(k, j) = 1 if class k descends from internal node j, ancestors
  // included):
  //
  //   mu_k | cov_k ~ N(xi + nu a_k, cov_k / kappa_k)
  //   nu_{p,j} ~ N(0, omega^2 g_p),  omega ~ HalfNormal(0, s_omega^2)
  //   kappa_k = kappa (the user's) if class k has no ancestor node, else
  //   kappa_h ~ Gamma(shape_h, rate_h)
  //
  // where a_k is row k of A and g_p the variance of feature p (the same
  // empirical-Bayes scale as delta_2). A class with no ancestor keeps the
  // original diffuse prior; a class under a node is centred on its
  // lineage's location, nu, with a dispersion kappa_h learnt from how far
  // the classes sit from their nodes in units of their own covariance.
  // Conditional on nu and kappa_h this is the original conjugate prior with
  // a class-specific centre and precision multiplier, so every existing
  // update of mu and cov is unchanged apart from reading those two
  // quantities (classPriorMean(), classKappa()); without a hierarchy they
  // are xi and kappa, and no extra random numbers are drawn.
  //
  // Updates (updateClassHierarchy()): nu | mu, cov is Gaussian (P*J
  // dimensions), kappa_h | mu, nu, cov is Gamma, and omega | nu is slice
  // sampled.
  bool use_class_hierarchy = false, sample_hierarchy_kappa = true,
    sample_hierarchy_node_scale = true;
  arma::mat hierarchy_A, hierarchy_node, mu_prior_mean;
  arma::vec kappa_k, hierarchy_feature_var;
  arma::uvec hierarchy_has_parent;
  double hierarchy_kappa = 1.0, hierarchy_kappa_shape = 1.0,
    hierarchy_kappa_rate = 1.0, hierarchy_node_scale = 1.0,
    hierarchy_node_scale_prior_sd = 1.0;
  // Sharing of the marginal standard deviations along the hierarchy (opt-in
  // on top of it; MVN_LKJ and MVN_MIXED only, which parameterise the
  // covariance through them - see mvnSamplerSeparationStrategy.h). Held
  // here so that the chain driver can store and restore it for every type.
  bool use_scale_hierarchy = false;
  arma::mat hierarchy_scale_node;
  double hierarchy_scale_sd = 1.0, hierarchy_scale_node_sd = 1.0,
    hierarchy_scale_prior_sd = 1.0;

  arma::vec classPriorMean(arma::uword k) const {
    return use_class_hierarchy ? arma::vec(mu_prior_mean.col(k)) : xi;
  }
  double classKappa(arma::uword k) const {
    return use_class_hierarchy ? kappa_k(k) : kappa;
  }
  void initialiseClassHierarchy(
    const arma::mat& A,
    bool sample_kappa,
    double kappa_init,
    double kappa_shape,
    double kappa_rate,
    bool sample_node_scale,
    double node_scale,
    bool share_scales = false
  );
  void updateClassPriorMean();
  void sampleClassHierarchyPrior();
  void updateClassHierarchy();
  arma::mat scale, mu, m, S, cov_comb_log_det, mean_sum, Y;
  arma::cube cov, cov_inv, cov_comb, cov_comb_inv;
  
  using sampler::sampler;
  
  mvnSampler(                           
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
    bool _sample_s_scale = false
  );
  
  // Destructor
  virtual ~mvnSampler() { };
  
  // Parameter specific priors (sampleCovPrior/sampleSPrior are virtual
  // because the LKJ and mixed-type samplers replace them)
  virtual void sampleCovPrior();
  void sampleMuPrior();
  virtual void sampleSPrior();
  void sampleMPrior();
  
  // M_scale hyperparameter. By default lambda_2 ~ InvGamma(a, b), so the
  // shift standard deviation is sqrt(delta_2 * lambda_2). If
  // shift_sd_prior_scale > 0, sqrt(lambda_2) instead has a half-normal
  // prior with that scale (opt-in): unlike the inverse gamma it puts
  // positive density at zero, so it does not rule out small batch effects
  // (Gelman, 2006, Bayesian Anal. 1(3)).
  double shift_sd_prior_scale = 0.0;
  void sampleMScalePrior();
  void sampleMScalePosterior();

  // With that prior, lambda_2 given the shifts has an improper-looking
  // spike at zero whenever the shifts sit near their prior centre (it
  // behaves like lambda^-(PB-1)), and the shifts given a tiny lambda_2
  // cannot move: a funnel that traps the one-at-a-time updates. Instead,
  // for the Gaussian likelihoods each batch's shift given everything else
  // is Gaussian, log L(m_b) = -m_b' H_b m_b / 2 + h_b' m_b + const, so
  // lambda is drawn with every m_b integrated out and the m_b are then
  // drawn exactly given lambda: a partially collapsed Gibbs step (van Dyk
  // & Park, 2008, J. Am. Statist. Assoc. 103(482)). shiftLikelihoodTerms()
  // fills H (P x P x B) and h (P x B); the prior-only samplers override it
  // to return zeros, and the Student-t sampler, whose shift conditional is
  // not Gaussian, refuses.
  virtual void shiftLikelihoodTerms(arma::cube& H, arma::mat& h);
  void sampleShiftsCollapsed();

  // Translation move (opt-in; translate_locations). The likelihood depends
  // on mu_k and m_b only through mu_k + m_b, so (mu_k - c, m_b + c) leaves
  // it unchanged for any c in R^P and only the priors decide where the
  // common level sits. Updating mu and m one at a time moves along this
  // direction very slowly. This draws c from its exact (Gaussian)
  // conditional and applies it: the generalised Gibbs step for the
  // translation group (Liu & Sabatti, 2000, Biometrika 87(2)), which leaves
  // the posterior invariant and has nothing to tune.
  bool translate_locations = false;
  void translateLocations();

  // Batch-scale concentration hyperparameter (opt-in; see sample_s_scale
  // above). No closed-form Gibbs update exists (unlike lambda_2's conjugate
  // InvGamma-InvGamma pair), so this is a Metropolis-Hastings step.
  virtual void sScaleConcentrationMetropolis();
  
  // Update the common matrix manipulations to avoid recalculating N times
  virtual void matrixCombinations();

  // The Gibbs step that redraws every missing (NaN) entry of X from its
  // full conditional given the other entries of the same item and the
  // current parameters (a systematic-scan Gibbs sweep within each item),
  // writing the result into the inherited X/X_t. Must be called once per
  // MCMC sweep, before updateAllocation()/metropolisStep() (see the driver
  // loop in sampleSemisupervisedMVN.cpp), so every missing entry is
  // redrawn from the current parameter state every sweep - not imputed
  // once and held fixed. See mvnSamplerMixed::updateLatentData() (the
  // Albert & Chib 1993 / Dunson 2000 conditional-Gaussian-via-precision-
  // matrix construction this is a direct port of, binary/censoring
  // branches removed) and mvtSampler::updateLatentData() (the Student-t
  // analogue, overriding this). Items with nothing missing (every item
  // when X has no missing data at all) are skipped via items_to_augment,
  // so this draws nothing - and leaves every existing golden-master test
  // unaffected - whenever X is complete.
  virtual void updateLatentData();
  
  // The likelihood for a specific batch or class
  virtual double groupLikelihood(arma::uvec inds,
                                 arma::uvec group_inds,
                                 arma::vec cov_det,
                                 arma::mat mean_sum,
                                 arma::cube cov_inv);
  
  // The posterior log kernels for each parameters
  virtual double mLogKernel(arma::uword b, arma::vec m_b, arma::mat mean_sum);
  virtual double sLogKernel(arma::uword b, 
    arma::vec S_b, 
    arma::vec cov_comb_log_det,
    arma::cube cov_comb_inv
  );
  
  virtual double muLogKernel(arma::uword k, arma::vec mu_k, arma::mat mean_sum);
  virtual double covLogKernel(arma::uword k, 
    arma::mat cov_k, 
    double cov_log_det,
    arma::mat cov_inv,
    arma::vec cov_comb_log_det,
    arma::cube cov_comb_inv
  );
  
  // Metropolis-Hastings sampling for the batch scale and class covariance
  virtual void batchScaleMetropolis();
  virtual void clusterCovarianceMetropolis();

  // The cluster-covariance move of metropolisStep(), run before the
  // cluster means: clusterCovarianceMetropolis() here, the R and sigma
  // moves in mvnSamplerSeparationStrategy. The means must come after it:
  // for an empty cluster, mu_k | cov_k is drawn from N(xi, cov_k / kappa),
  // so it has to see the covariance just redrawn from its prior, or
  // (mu_k, cov_k) would not be a draw from their joint prior. For an
  // occupied cluster the order does not affect validity.
  virtual void updateClusterCovariance();
  
  // Metropolis sampling for the batch shift and class mean
  virtual void batchShiftMetorpolis();
  virtual void clusterMeanMetropolis();

  // Batch x cluster interaction term (opt-in; see sampler.h). Inert
  // no-ops in effect (gamma stays zero, never called from metropolisStep)
  // unless initialiseInteraction(true, ...) has been called.
  virtual void interactionMetropolis();
  
  // Update our inferred, batch-corrected dataset based on the current sampled 
  // values
  virtual void updateBatchCorrectedData();
  
  // Used in determining problems - probably unnecessary now.
  // virtual void checkPositiveDefinite(arma::uword r);
  
  // Mixture specific functions
  virtual void metropolisStep() override;
  virtual void sampleFromPriors() override;
  virtual arma::vec itemLogLikelihood(arma::vec x, arma::uword b) override;

};

#endif /* MVNSAMPLER_H */