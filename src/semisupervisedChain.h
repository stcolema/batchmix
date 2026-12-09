// semisupervisedChain.h
// =============================================================================
// One MCMC driver for every model type. Each sampleSemisupervised*() entry
// point builds its own sampler and a small "extras" object holding what is
// specific to that type (the covariance proposal windows it adapts, the
// draws only it records, any post-processing of user-supplied initial
// values), then hands both to runSemisupervisedChain(). Everything else - the
// order of the updates, adaptation of the shared proposal windows, thinning,
// and the returned list - lives here once.
//
// An extras class provides:
//   void applyInitialValues(SamplerT& s, const InitialValues& init);
//   void allocate(arma::uword n_saved, arma::uword K);
//   void snapshot(const SamplerT& s);
//   void adapt(SamplerT& s, double n_adapt) const;
//   void record(const SamplerT& s, arma::uword save_int);
//   void write(const SamplerT& s, Rcpp::List& out, arma::uword n_iter) const;
// =============================================================================
#ifndef SEMISUPERVISEDCHAIN_H
#define SEMISUPERVISEDCHAIN_H

# include <RcppArmadillo.h>
# include "genericFunctions.h"
# include "mvnSampler.h"
# include "mvtSampler.h"
# include "mvnSamplerSeparationStrategy.h"
# include "mvnSamplerMixed.h"

// Settings shared by every model type, passed from R as one named list
// (built in batchSemiSupervisedMixtureModel()). Reading by name means a
// missing or misspelt setting fails loudly rather than shifting the
// arguments after it.
struct ChainSettings {

  // Adapt every proposal window by Robbins-Monro diminishing adaptation
  // (see robbinsMonroUpdate()) during the first n_burn iterations, then
  // freeze it so the retained chain has the right stationary distribution.
  bool auto_tune;
  arma::uword n_burn;

  // Batch x cluster interaction in the mean, gamma_kb ~ N(0, tau2), with
  // tau2 ~ InvGamma(a_gamma, b_gamma).
  bool include_interaction;
  double gamma_proposal_window, a_gamma, b_gamma;

  // 0 = one global weight vector; 1 = batch-specific weights with
  // exchangeable logits partially pooled around a population mean
  // (pp_mu_prior_sd) and variance (InvGamma(pp_tau2_shape, pp_tau2_rate));
  // 2 = batch-specific weights whose logits follow a Gaussian process over
  // batch_coordinates (length B; anything else defaults to 0, ..., B - 1).
  // gp_kernel_type: 0 = Matern-3/2, 1 = random walk, 2 = integrated random
  // walk; the last two ignore gp_length_scale.
  arma::uword weight_prior_type;
  arma::vec batch_coordinates;
  double gp_tau2, gp_length_scale;
  arma::uword gp_kernel_type;
  double eta_proposal_window;
  bool gp_use_ess, gp_use_pg;
  double gp_tau_pc_rate;
  // Prior precision multiplier of the cluster means, mu_k | cov_k ~ N(xi, cov_k / kappa).
  double kappa;
  bool sample_gp_hyperparameters;
  double gp_hyperparameter_proposal_window,
    pp_tau2_shape,
    pp_tau2_rate,
    pp_mu_prior_sd;

  // Estimate the batch-scale prior's concentration rho, with
  // (rho - 2) ~ Gamma(a_s, b_s); its prior mean stays fixed (see
  // mvnSampler::sScaleConcentrationMetropolis()).
  bool sample_s_scale;
  double a_s, b_s, s_scale_proposal_window;

  // Batch-level covariates for the batch-shift prior (see mvnSampler.h):
  // a B x J centred design and the covariate (group) each column belongs
  // to. An empty design switches the feature off.
  arma::mat batch_info_Z;
  arma::uvec batch_info_group;
  bool sample_batch_info_scale;
  double batch_info_scale;

  // Class hierarchy for the class-mean prior (see mvnSampler.h): a K x J
  // membership matrix; empty switches the feature off.
  arma::mat class_hierarchy;
  bool sample_hierarchy_kappa, sample_hierarchy_node_scale, hierarchy_share_scales;
  double hierarchy_kappa, hierarchy_kappa_shape, hierarchy_kappa_rate,
    hierarchy_node_scale;

  // Half-normal prior scale for the shift standard deviation (0: the
  // default inverse-gamma prior on lambda_2) and the translation move
  // (see mvnSampler.h).
  double shift_sd_prior_scale;
  bool translate_locations;

  // Sampler state to resume from (see continueChain()); empty to start
  // from the defaults.
  Rcpp::List warm_start;

  explicit ChainSettings(const Rcpp::List& settings) :
    auto_tune(Rcpp::as<bool>(settings["auto_tune"])),
    n_burn(Rcpp::as<arma::uword>(settings["n_burn"])),
    include_interaction(Rcpp::as<bool>(settings["include_interaction"])),
    gamma_proposal_window(Rcpp::as<double>(settings["gamma_proposal_window"])),
    a_gamma(Rcpp::as<double>(settings["a_gamma"])),
    b_gamma(Rcpp::as<double>(settings["b_gamma"])),
    weight_prior_type(Rcpp::as<arma::uword>(settings["weight_prior_type"])),
    batch_coordinates(Rcpp::as<arma::vec>(settings["batch_coordinates"])),
    gp_tau2(Rcpp::as<double>(settings["gp_tau2"])),
    gp_length_scale(Rcpp::as<double>(settings["gp_length_scale"])),
    gp_kernel_type(Rcpp::as<arma::uword>(settings["gp_kernel_type"])),
    eta_proposal_window(Rcpp::as<double>(settings["eta_proposal_window"])),
    gp_use_ess(settings.containsElementNamed("gp_use_ess") && Rcpp::as<bool>(settings["gp_use_ess"])),
    gp_use_pg(settings.containsElementNamed("gp_use_pg") && Rcpp::as<bool>(settings["gp_use_pg"])),
    gp_tau_pc_rate(settings.containsElementNamed("gp_tau_pc_rate") ? Rcpp::as<double>(settings["gp_tau_pc_rate"]) : 0.0),
    kappa(settings.containsElementNamed("kappa") ? Rcpp::as<double>(settings["kappa"]) : 0.01),
    sample_gp_hyperparameters(Rcpp::as<bool>(settings["sample_gp_hyperparameters"])),
    gp_hyperparameter_proposal_window(Rcpp::as<double>(settings["gp_hyperparameter_proposal_window"])),
    pp_tau2_shape(Rcpp::as<double>(settings["pp_tau2_shape"])),
    pp_tau2_rate(Rcpp::as<double>(settings["pp_tau2_rate"])),
    pp_mu_prior_sd(Rcpp::as<double>(settings["pp_mu_prior_sd"])),
    sample_s_scale(Rcpp::as<bool>(settings["sample_s_scale"])),
    a_s(Rcpp::as<double>(settings["a_s"])),
    b_s(Rcpp::as<double>(settings["b_s"])),
    s_scale_proposal_window(Rcpp::as<double>(settings["s_scale_proposal_window"])),
    batch_info_Z(settings.containsElementNamed("batch_info_Z") ? Rcpp::as<arma::mat>(settings["batch_info_Z"]) : arma::mat()),
    batch_info_group(settings.containsElementNamed("batch_info_group") ? Rcpp::as<arma::uvec>(settings["batch_info_group"]) : arma::uvec()),
    sample_batch_info_scale(!settings.containsElementNamed("sample_batch_info_scale") || Rcpp::as<bool>(settings["sample_batch_info_scale"])),
    batch_info_scale(settings.containsElementNamed("batch_info_scale") ? Rcpp::as<double>(settings["batch_info_scale"]) : 0.5),
    class_hierarchy(settings.containsElementNamed("class_hierarchy") ? Rcpp::as<arma::mat>(settings["class_hierarchy"]) : arma::mat()),
    sample_hierarchy_kappa(!settings.containsElementNamed("sample_hierarchy_kappa") || Rcpp::as<bool>(settings["sample_hierarchy_kappa"])),
    sample_hierarchy_node_scale(!settings.containsElementNamed("sample_hierarchy_node_scale") || Rcpp::as<bool>(settings["sample_hierarchy_node_scale"])),
    hierarchy_kappa(settings.containsElementNamed("hierarchy_kappa") ? Rcpp::as<double>(settings["hierarchy_kappa"]) : 1.0),
    hierarchy_kappa_shape(settings.containsElementNamed("hierarchy_kappa_shape") ? Rcpp::as<double>(settings["hierarchy_kappa_shape"]) : 1.0),
    hierarchy_kappa_rate(settings.containsElementNamed("hierarchy_kappa_rate") ? Rcpp::as<double>(settings["hierarchy_kappa_rate"]) : 1.0),
    hierarchy_node_scale(settings.containsElementNamed("hierarchy_node_scale") ? Rcpp::as<double>(settings["hierarchy_node_scale"]) : 1.0),
    hierarchy_share_scales(settings.containsElementNamed("hierarchy_share_scales") && Rcpp::as<bool>(settings["hierarchy_share_scales"])),
    shift_sd_prior_scale(settings.containsElementNamed("shift_sd_prior_scale") ? Rcpp::as<double>(settings["shift_sd_prior_scale"]) : 0.0),
    translate_locations(settings.containsElementNamed("translate_locations") && Rcpp::as<bool>(settings["translate_locations"])),
    warm_start(Rcpp::as<Rcpp::List>(settings["warm_start"])) {}
};

// User-supplied starting values; each is used only if its flag is set.
struct InitialValues {
  arma::mat mu;
  arma::cube cov;
  arma::mat m;
  arma::mat S;
  bool mu_set, cov_set, m_set, S_set;
};

// -----------------------------------------------------------------------------
// Type-specific extras
// -----------------------------------------------------------------------------

// MVN: the cluster covariance has a Wishart proposal whose df is the window.
// A larger df is a smaller step, hence the reciprocal update; the df is
// floored at P, below which wishrnd() is not a valid proposal. MVT reuses
// all of this.
class MVNChainExtras {
public:
  arma::uvec prev_cov_count;

  void applyInitialValues(mvnSampler& s, const InitialValues& init) {}
  void allocate(arma::uword n_saved, arma::uword K) {}
  void snapshot(const mvnSampler& s) {
    prev_cov_count = s.cov_count;
  }
  void adapt(mvnSampler& s, double n_adapt) const {
    s.cov_proposal_window = std::max((double) s.P, robbinsMonroUpdateReciprocal(s.cov_proposal_window, meanAcceptanceOccupied(s.cov_count - prev_cov_count, s.N_k, 0.234), 0.234, n_adapt));
  }
  void record(const mvnSampler& s, arma::uword save_int) {}
  void write(const mvnSampler& s, Rcpp::List& out, arma::uword n_iter) const {
    out["cov_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.cov_count) / n_iter;
    out["final_cov_proposal_window"] = s.cov_proposal_window;
  }
};

// MVT: as MVN, plus each cluster's degrees of freedom. Its window is also
// reciprocal. The 0.44 target is the rate usually cited for one-dimensional
// Gaussian random-walk Metropolis (Roberts and Rosenthal, 2001, Statist.
// Sci. 16:351-367); this proposal is not a Gaussian random walk, so here it
// is a heuristic target rather than a derived optimum.
class MVTChainExtras : public MVNChainExtras {
public:
  arma::vec initial_df;
  bool df_set;
  arma::uvec prev_t_df_count;
  arma::mat t_df_saved;

  MVTChainExtras(arma::vec _initial_df, bool _df_set) :
    initial_df(_initial_df), df_set(_df_set) {}

  void applyInitialValues(mvtSampler& s, const InitialValues& init) {
    if(df_set) {
      s.t_df = initial_df;
    }
  }
  void allocate(arma::uword n_saved, arma::uword K) {
    t_df_saved = arma::zeros<arma::mat>(n_saved, K);
  }
  void snapshot(const mvtSampler& s) {
    MVNChainExtras::snapshot(s);
    prev_t_df_count = s.t_df_count;
  }
  void adapt(mvtSampler& s, double n_adapt) const {
    MVNChainExtras::adapt(s, n_adapt);
    s.t_df_proposal_window = robbinsMonroUpdateReciprocal(s.t_df_proposal_window, meanAcceptanceOccupied(s.t_df_count - prev_t_df_count, s.N_k, 0.44), 0.44, n_adapt);
  }
  void record(const mvtSampler& s, arma::uword save_int) {
    t_df_saved.row(save_int) = s.t_df.t();
  }
  void write(const mvtSampler& s, Rcpp::List& out, arma::uword n_iter) const {
    MVNChainExtras::write(s, out, n_iter);
    out["t_df"] = t_df_saved;
    out["t_df_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.t_df_count) / n_iter;
    out["final_t_df_proposal_window"] = s.t_df_proposal_window;
  }
};

// MVN_LKJ: the covariance is updated through its correlation matrix R and
// standard deviations sigma. The sigma window is a Gamma shape multiplier
// (larger = smaller step), hence the reciprocal update. A user-supplied
// covariance must be decomposed into (R, sigma) before the first sweep.
class LKJChainExtras {
public:
  arma::uvec prev_r_count, prev_sigma_count;

  void applyInitialValues(mvnSamplerSeparationStrategy& s, const InitialValues& init) {
    if(init.cov_set) {
      s.decomposeCovariance();
    }
  }
  void allocate(arma::uword n_saved, arma::uword K) {}
  void snapshot(const mvnSamplerSeparationStrategy& s) {
    prev_r_count = s.r_count;
    prev_sigma_count = s.sigma_count;
  }
  void adapt(mvnSamplerSeparationStrategy& s, double n_adapt) const {
    s.r_proposal_window = robbinsMonroUpdate(s.r_proposal_window, meanAcceptanceOccupied(s.r_count - prev_r_count, s.N_k, 0.234), 0.234, n_adapt);
    s.sigma_proposal_window = robbinsMonroUpdateReciprocal(s.sigma_proposal_window, meanAcceptanceOccupied(s.sigma_count - prev_sigma_count, s.N_k, 0.234), 0.234, n_adapt);
  }
  void record(const mvnSamplerSeparationStrategy& s, arma::uword save_int) {}
  void write(const mvnSamplerSeparationStrategy& s, Rcpp::List& out, arma::uword n_iter) const {
    out["r_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.r_count) / n_iter;
    out["sigma_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.sigma_count) / n_iter;
    out["final_r_proposal_window"] = s.r_proposal_window;
    out["final_sigma_proposal_window"] = s.sigma_proposal_window;
  }
};

// MVN_MIXED: as MVN_LKJ, but a binary column's batch scale is fixed at 1 for
// identification, whatever starting value was supplied.
class MixedChainExtras : public LKJChainExtras {
public:
  void applyInitialValues(mvnSamplerMixed& s, const InitialValues& init) {
    LKJChainExtras::applyInitialValues(s, init);
    if(init.S_set) {
      for(arma::uword p = 0; p < s.P; p++) {
        if(s.column_type(p) == 1) {
          s.S.row(p).ones();
        }
      }
    }
  }
};

// -----------------------------------------------------------------------------
// The driver
// -----------------------------------------------------------------------------

template <class SamplerT, class Extras>
Rcpp::List runSemisupervisedChain(
    SamplerT& s,
    Extras& extras,
    const ChainSettings& cs,
    const InitialValues& init,
    arma::uword n_iter,
    arma::uword thin,
    bool sample_m_scale
) {

  arma::uword K = s.K, B = s.B, P = s.P, N = s.N,
    n_saved = std::floor(n_iter / thin);

  s.a_s = cs.a_s;
  s.b_s = cs.b_s;
  s.s_scale_proposal_window = cs.s_scale_proposal_window;

  arma::vec batch_coordinates = cs.batch_coordinates;
  if(batch_coordinates.n_elem != B) {
    batch_coordinates = arma::regspace<arma::vec>(0, B - 1);
  }
  s.initialiseInteraction(cs.include_interaction, cs.gamma_proposal_window, cs.a_gamma, cs.b_gamma);
  s.initialiseBatchWeightPrior(cs.weight_prior_type, batch_coordinates, cs.gp_tau2,
    cs.gp_length_scale, cs.eta_proposal_window, cs.sample_gp_hyperparameters,
    cs.gp_hyperparameter_proposal_window, cs.pp_tau2_shape, cs.pp_tau2_rate,
    cs.pp_mu_prior_sd, cs.gp_kernel_type
  );
  s.gp_use_ess = cs.gp_use_ess && cs.weight_prior_type == 2;
  s.gp_use_pg = cs.gp_use_pg && cs.weight_prior_type == 2 && s.K == 2;
  // Split the diffuse level/slope out of the ellipse whenever ESS is on (a no-op for the Matern kernel).
  s.gp_ess_split_level = s.gp_use_ess;
  s.gp_tau_pc_rate = cs.weight_prior_type == 2 ? cs.gp_tau_pc_rate : 0.0;
  s.initialiseBatchInfo(cs.batch_info_Z, cs.batch_info_group, cs.sample_batch_info_scale, cs.batch_info_scale);
  const bool use_batch_info = s.use_batch_info;

  arma::umat class_record(n_saved, N, arma::fill::zeros);

  arma::vec BIC_record(n_saved, arma::fill::zeros),
    observed_likelihood(n_saved, arma::fill::zeros),
    complete_likelihood(n_saved, arma::fill::zeros),
    lambda_2_saved(n_saved, arma::fill::zeros),
    rho_saved(n_saved, arma::fill::zeros),
    gp_tau2_saved(n_saved, arma::fill::zeros),
    gp_length_scale_saved(n_saved, arma::fill::zeros);

  arma::mat weights_saved(n_saved, K, arma::fill::zeros),
    pp_mu_saved(K, n_saved, arma::fill::zeros),
    pp_tau2_saved(K, n_saved, arma::fill::zeros),
    gp_beta_saved(K, n_saved, arma::fill::zeros);

  arma::cube mean_sum_saved(P, K * B, n_saved, arma::fill::zeros),
    mu_saved(P, K, n_saved, arma::fill::zeros),
    m_saved(P, B, n_saved, arma::fill::zeros),
    cov_saved(P, K * P, n_saved, arma::fill::zeros),
    S_saved(P, B, n_saved, arma::fill::zeros),
    alloc(N, K, n_saved, arma::fill::zeros),
    batch_corrected_data(N, P, n_saved, arma::fill::zeros),
    gamma_saved(P, K * B, n_saved, arma::fill::zeros),
    w_batch_saved(B, K, n_saved, arma::fill::zeros),
    eta_logit_saved(B, K, n_saved, arma::fill::zeros);

  // latent_data duplicates the data matrix unless some entry is imputed or
  // augmented every sweep (missing, censored or binary values), so it is
  // only stored then; cov_comb is not stored at all, it is rebuilt in R from
  // `covariance` and `batch_scale` (see .covCombFromDraws()).
  // Batch-covariate effects and scales, stored only when that prior is used.
  arma::cube batch_info_coef_saved;
  arma::mat batch_info_scale_saved;
  if(use_batch_info) {
    batch_info_coef_saved.zeros(P, s.batch_info_Z.n_cols, n_saved);
    batch_info_scale_saved.zeros(s.batch_info_scale.n_elem, n_saved);
  }

  const bool save_latent = s.items_to_augment.n_elem > 0;
  arma::cube latent_data;
  if(save_latent) {
    latent_data.zeros(N, P, n_saved);
  }

  extras.allocate(n_saved, K);

  s.kappa = cs.kappa;
  s.shift_sd_prior_scale = cs.shift_sd_prior_scale;
  s.translate_locations = cs.translate_locations;
  s.initialiseClassHierarchy(cs.class_hierarchy, cs.sample_hierarchy_kappa,
    cs.hierarchy_kappa, cs.hierarchy_kappa_shape, cs.hierarchy_kappa_rate,
    cs.sample_hierarchy_node_scale, cs.hierarchy_node_scale, cs.hierarchy_share_scales);
  const bool use_class_hierarchy = s.use_class_hierarchy,
    use_scale_hierarchy = s.use_scale_hierarchy;
  arma::cube hierarchy_node_saved, hierarchy_scale_node_saved;
  arma::vec hierarchy_kappa_saved, hierarchy_node_scale_saved,
    hierarchy_scale_sd_saved, hierarchy_scale_node_sd_saved;
  if(use_class_hierarchy) {
    hierarchy_node_saved.zeros(P, s.hierarchy_A.n_cols, n_saved);
    hierarchy_kappa_saved.zeros(n_saved);
    hierarchy_node_scale_saved.zeros(n_saved);
  }
  if(use_scale_hierarchy) {
    hierarchy_scale_node_saved.zeros(P, s.hierarchy_A.n_cols, n_saved);
    hierarchy_scale_sd_saved.zeros(n_saved);
    hierarchy_scale_node_sd_saved.zeros(n_saved);
  }
  s.sampleFromPriors();

  if(init.mu_set) {
    s.mu = init.mu;
  }
  if(init.cov_set) {
    s.cov = init.cov;
  }
  if(init.m_set) {
    s.m = init.m;
  }
  if(init.S_set) {
    s.S = init.S;
  }
  extras.applyInitialValues(s, init);

  s.setWarmStartState(cs.warm_start);
  if(sample_m_scale && cs.warm_start.containsElementNamed("lambda_2")) {
    s.lambda_2 = Rcpp::as<double>(cs.warm_start["lambda_2"]);
    s.batch_shift_prior_precision = 1.0 / (s.delta_2 * s.lambda_2);
  }
  if(use_batch_info) {
    if(cs.warm_start.containsElementNamed("batch_info_coef")) {
      arma::mat coef_in = Rcpp::as<arma::mat>(cs.warm_start["batch_info_coef"]);
      if(coef_in.n_rows != P || coef_in.n_cols != s.batch_info_Z.n_cols) {
        Rcpp::stop("warm start: batch_info_coef must be P x J.");
      }
      s.batch_info_coef = coef_in;
    }
    if(cs.warm_start.containsElementNamed("batch_info_scale")) {
      arma::vec scale_in = Rcpp::as<arma::vec>(cs.warm_start["batch_info_scale"]);
      if(scale_in.n_elem != s.batch_info_scale.n_elem) {
        Rcpp::stop("warm start: batch_info_scale must have one entry per covariate.");
      }
      s.batch_info_scale = scale_in;
    }
    s.updateBatchShiftPriorMean();
  }
  if(use_class_hierarchy) {
    if(cs.warm_start.containsElementNamed("hierarchy_node")) {
      arma::mat node_in = Rcpp::as<arma::mat>(cs.warm_start["hierarchy_node"]);
      if(node_in.n_rows != P || node_in.n_cols != s.hierarchy_A.n_cols) {
        Rcpp::stop("warm start: hierarchy_node must be P x J.");
      }
      s.hierarchy_node = node_in;
    }
    if(cs.warm_start.containsElementNamed("hierarchy_kappa")) {
      s.hierarchy_kappa = Rcpp::as<double>(cs.warm_start["hierarchy_kappa"]);
    }
    if(cs.warm_start.containsElementNamed("hierarchy_node_scale")) {
      s.hierarchy_node_scale = Rcpp::as<double>(cs.warm_start["hierarchy_node_scale"]);
    }
    if(use_scale_hierarchy) {
      if(cs.warm_start.containsElementNamed("hierarchy_scale_node")) {
        arma::mat node_in = Rcpp::as<arma::mat>(cs.warm_start["hierarchy_scale_node"]);
        if(node_in.n_rows != P || node_in.n_cols != s.hierarchy_A.n_cols) {
          Rcpp::stop("warm start: hierarchy_scale_node must be P x J.");
        }
        s.hierarchy_scale_node = node_in;
      }
      if(cs.warm_start.containsElementNamed("hierarchy_scale_sd")) {
        s.hierarchy_scale_sd = Rcpp::as<double>(cs.warm_start["hierarchy_scale_sd"]);
      }
      if(cs.warm_start.containsElementNamed("hierarchy_scale_node_sd")) {
        s.hierarchy_scale_node_sd = Rcpp::as<double>(cs.warm_start["hierarchy_scale_node_sd"]);
      }
    }
    s.updateClassPriorMean();
  }
  s.matrixCombinations();

  // Acceptance counts at the start of the sweep, so that adaptation sees
  // this sweep's acceptances only.
  arma::uvec prev_mu_count, prev_m_count, prev_S_count, prev_gamma_count, prev_eta_count;
  arma::uword prev_gp_hyperparameter_count = 0, prev_s_scale_count = 0;
  auto snapshot = [&]() {
    prev_mu_count = s.mu_count;
    prev_m_count = s.m_count;
    prev_S_count = s.S_count;
    prev_gamma_count = s.gamma_count;
    prev_eta_count = s.eta_count;
    prev_gp_hyperparameter_count = s.gp_hyperparameter_count;
    prev_s_scale_count = s.s_scale_count;
    extras.snapshot(s);
  };
  snapshot();

  arma::uword save_int = 0;
  for(arma::uword r = 0; r < n_iter; r++) {

    Rcpp::checkUserInterrupt();

    // Complete the data given the current parameters. This runs for fixed
    // (label-known) items too; see the sampler headers.
    s.updateLatentData();

    s.updateWeights();
    s.metropolisStep();

    if(cs.auto_tune && r < cs.n_burn) {
      double n_adapt = (double) (r + 1);
      // Rates are averaged over occupied clusters only (empty clusters take
      // forced prior draws, not proposals). S_proposal_window is a Gamma
      // shape multiplier: larger means a smaller step, hence the reciprocal
      // update.
      s.mu_proposal_window = robbinsMonroUpdate(s.mu_proposal_window, meanAcceptanceOccupied(s.mu_count - prev_mu_count, s.N_k, 0.234), 0.234, n_adapt);
      extras.adapt(s, n_adapt);
      // Under the half-normal shift-scale prior the shifts are drawn
      // exactly (always "accepted"), so there is no step size to adapt;
      // the window keeps its starting value for predictNewBatch().
      if(s.shift_sd_prior_scale <= 0.0) {
        s.m_proposal_window = robbinsMonroUpdate(s.m_proposal_window, arma::mean(arma::conv_to<arma::vec>::from(s.m_count - prev_m_count)), 0.234, n_adapt);
      }
      s.S_proposal_window = robbinsMonroUpdateReciprocal(s.S_proposal_window, arma::mean(arma::conv_to<arma::vec>::from(s.S_count - prev_S_count)), 0.234, n_adapt);
      if(cs.include_interaction) {
        s.gamma_proposal_window = robbinsMonroUpdate(s.gamma_proposal_window, arma::mean(arma::conv_to<arma::vec>::from(arma::vectorise(s.gamma_count - prev_gamma_count))), 0.234, n_adapt);
      }
      if(cs.weight_prior_type > 0 && K > 1) {
        // ESS has no step size and does not count acceptances: leave the window alone.
        if(!s.gp_use_ess && !s.gp_use_pg) s.eta_proposal_window = robbinsMonroUpdate(s.eta_proposal_window, arma::mean(arma::conv_to<arma::vec>::from(s.eta_count - prev_eta_count)) / s.eta_moves_per_sweep, 0.234, n_adapt);
        if(cs.weight_prior_type == 2 && cs.sample_gp_hyperparameters) {
          double gp_hyper_rate = (double) (s.gp_hyperparameter_count - prev_gp_hyperparameter_count);
          s.gp_hyperparameter_proposal_window = robbinsMonroUpdate(s.gp_hyperparameter_proposal_window, gp_hyper_rate, 0.234, n_adapt);
        }
      }
      if(cs.sample_s_scale) {
        double s_scale_rate = (double) (s.s_scale_count - prev_s_scale_count);
        s.s_scale_proposal_window = robbinsMonroUpdate(s.s_scale_proposal_window, s_scale_rate, 0.234, n_adapt);
      }
    }
    snapshot();

    s.updateAllocation();

    if((r + 1) % thin == 0) {

      s.calcBIC();
      BIC_record(save_int) = s.BIC;
      observed_likelihood(save_int) = s.observed_likelihood;
      complete_likelihood(save_int) = s.complete_likelihood;

      class_record.row(save_int) = s.labels.t();
      alloc.slice(save_int) = s.alloc;

      weights_saved.row(save_int) = s.w.t();
      mu_saved.slice(save_int) = s.mu;
      m_saved.slice(save_int) = s.m;
      S_saved.slice(save_int) = s.S;
      mean_sum_saved.slice(save_int) = s.mean_sum;
      lambda_2_saved(save_int) = s.lambda_2;

      cov_saved.slice(save_int) = arma::reshape(arma::mat(s.cov.memptr(), s.cov.n_elem, 1, false), P, P * K);
      gamma_saved.slice(save_int) = arma::reshape(arma::mat(s.gamma.memptr(), s.gamma.n_elem, 1, false), P, K * B);

      w_batch_saved.slice(save_int) = s.w_batch;
      eta_logit_saved.slice(save_int) = s.eta_logit;
      gp_tau2_saved(save_int) = s.gp_tau2;
      gp_length_scale_saved(save_int) = s.gp_length_scale;
      rho_saved(save_int) = s.rho;
      pp_mu_saved.col(save_int) = s.pp_mu;
      pp_tau2_saved.col(save_int) = s.pp_tau2;
      gp_beta_saved.col(save_int) = s.gp_beta;

      if(use_class_hierarchy) {
        hierarchy_node_saved.slice(save_int) = s.hierarchy_node;
        hierarchy_kappa_saved(save_int) = s.hierarchy_kappa;
        hierarchy_node_scale_saved(save_int) = s.hierarchy_node_scale;
      }
      if(use_scale_hierarchy) {
        hierarchy_scale_node_saved.slice(save_int) = s.hierarchy_scale_node;
        hierarchy_scale_sd_saved(save_int) = s.hierarchy_scale_sd;
        hierarchy_scale_node_sd_saved(save_int) = s.hierarchy_scale_node_sd;
      }
      if(use_batch_info) {
        batch_info_coef_saved.slice(save_int) = s.batch_info_coef;
        batch_info_scale_saved.col(save_int) = s.batch_info_scale;
      }

      extras.record(s, save_int);

      s.updateBatchCorrectedData();
      batch_corrected_data.slice(save_int) = s.Y;
      if(save_latent) {
        latent_data.slice(save_int) = s.X;
      }

      save_int++;
    }
  }

  Rcpp::List out;
  out["samples"] = class_record;
  out["means"] = mu_saved;
  out["covariance"] = cov_saved;
  out["batch_shift"] = m_saved;
  out["batch_scale"] = S_saved;
  out["mean_sum"] = mean_sum_saved;
  out["weights"] = weights_saved;
  out["mu_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.mu_count) / n_iter;
  out["S_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.S_count) / n_iter;
  out["m_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.m_count) / n_iter;
  out["alloc"] = alloc;
  out["observed_likelihood"] = observed_likelihood;
  out["complete_likelihood"] = complete_likelihood;
  out["BIC"] = BIC_record;
  out["batch_corrected_data"] = batch_corrected_data;
  if(save_latent) {
    out["latent_data"] = latent_data;
  }
  out["lambda_2"] = lambda_2_saved;
  out["gamma"] = gamma_saved;
  out["tau2_interaction"] = s.tau2_interaction;
  out["gamma_acceptance_rate"] = arma::conv_to< arma::vec >::from(arma::vectorise(s.gamma_count)) / n_iter;
  out["w_batch"] = w_batch_saved;
  out["eta_logit"] = eta_logit_saved;
  out["eta_acceptance_rate"] = arma::conv_to< arma::vec >::from(s.eta_count) / (n_iter * s.eta_moves_per_sweep);
  out["gp_tau2"] = gp_tau2_saved;
  out["gp_length_scale"] = gp_length_scale_saved;
  out["pp_mu"] = pp_mu_saved;
  out["pp_tau2"] = pp_tau2_saved;
  out["gp_beta"] = gp_beta_saved;
  out["weight_prior_type"] = cs.weight_prior_type;
  out["gp_hyperparameter_acceptance_rate"] = (double) s.gp_hyperparameter_count / n_iter;
  out["final_mu_proposal_window"] = s.mu_proposal_window;
  out["final_m_proposal_window"] = s.m_proposal_window;
  out["final_S_proposal_window"] = s.S_proposal_window;
  out["final_gamma_proposal_window"] = s.gamma_proposal_window;
  out["final_eta_proposal_window"] = s.eta_proposal_window;
  out["final_gp_hyperparameter_proposal_window"] = s.gp_hyperparameter_proposal_window;
  out["rho"] = rho_saved;
  out["s_scale_prior_mean"] = s.s_scale_prior_mean;
  out["sample_s_scale"] = cs.sample_s_scale;
  out["s_scale_acceptance_rate"] = (double) s.s_scale_count / n_iter;
  out["final_s_scale_proposal_window"] = s.s_scale_proposal_window;
  if(use_class_hierarchy) {
    out["hierarchy_node"] = hierarchy_node_saved;
    out["hierarchy_kappa"] = hierarchy_kappa_saved;
    out["hierarchy_node_scale"] = hierarchy_node_scale_saved;
  }
  if(use_scale_hierarchy) {
    out["hierarchy_scale_node"] = hierarchy_scale_node_saved;
    out["hierarchy_scale_sd"] = hierarchy_scale_sd_saved;
    out["hierarchy_scale_node_sd"] = hierarchy_scale_node_sd_saved;
  }
  if(use_batch_info) {
    out["batch_info_coef"] = batch_info_coef_saved;
    out["batch_info_scale"] = batch_info_scale_saved;
  }
  extras.write(s, out, n_iter);
  return out;
}

#endif /* SEMISUPERVISEDCHAIN_H */
