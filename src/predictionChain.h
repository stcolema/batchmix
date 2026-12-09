// predictionChain.h
// =============================================================================
// One composition-sampling predictor for every model type. Each
// predictNewBatch*() entry point builds its own sampler from the parsed
// inputs and a small "extras" object for what is specific to that type,
// then calls runPrediction(). See predictNewBatchMVN.h for what the
// predictor does and the meaning of each input.
//
// An extras class provides:
//   void applyDraw(SamplerT& s, const PredictionInputs& in, arma::uword t);
// called once per retained posterior draw, after the shared parameters of
// draw t are loaded and before matrixCombinations().
// =============================================================================
#ifndef PREDICTIONCHAIN_H
#define PREDICTIONCHAIN_H

# include <RcppArmadillo.h>
# include "genericFunctions.h"
# include "mvnSampler.h"
# include "mvtSampler.h"
# include "mvnSamplerSeparationStrategy.h"
# include "mvnSamplerMixed.h"

// The inputs shared by every model type, passed from R as one named list
// (built in predictNewBatch()) and read by name, plus the quantities derived
// from them that every sampler's constructor needs.
struct PredictionInputs {

  arma::mat X, X_new;
  arma::uword K, B;
  arma::uvec batch_vec, fixed_new, labels_new_init;
  arma::umat label_draws;
  arma::cube means_draws, cov_draws, batch_shift_draws, batch_scale_draws;
  arma::mat shift_new_init, scale_new_init;
  // Prior centre of the new batch's shift for each draw (P x n_draws): zero
  // unless the model has batch-level covariates (see mvnSampler.h).
  arma::mat shift_prior_mean_new;
  double m_scale, shift_sd_prior_scale;
  arma::vec lambda_2_draws;
  bool sample_m_scale;
  double rho, theta;
  arma::vec rho_draws;
  double s_scale_prior_mean;
  bool sample_s_scale;
  arma::uword weight_prior_type;
  arma::mat weights_draws;
  arma::cube eta_logit_init_draws;
  arma::mat gp_beta_draws, pp_mu_draws, pp_tau2_draws;
  arma::vec gp_tau2_draws, gp_length_scale_draws;
  arma::uword gp_kernel_type;
  double pp_mu_prior_sd;
  arma::vec batch_coordinates_new;
  double eta_proposal_window, m_proposal_window, S_proposal_window;
  arma::uword n_pred_iter, pred_burn, pred_thin;

  // Derived. The new batch is appended as batch B (0-indexed), and every
  // original item is marked fixed so updateAllocation() never moves it.
  arma::uword N, P, N_new, B_new, predict_batch, n_draws;
  arma::mat X_full;
  arma::uvec batch_vec_full, fixed_full, init_labels;
  arma::vec concentration;

  explicit PredictionInputs(const Rcpp::List& a) :
    X(Rcpp::as<arma::mat>(a["X"])),
    X_new(Rcpp::as<arma::mat>(a["X_new"])),
    K(Rcpp::as<arma::uword>(a["K"])),
    B(Rcpp::as<arma::uword>(a["B"])),
    batch_vec(Rcpp::as<arma::uvec>(a["batch_vec"])),
    fixed_new(Rcpp::as<arma::uvec>(a["fixed_new"])),
    labels_new_init(Rcpp::as<arma::uvec>(a["labels_new_init"])),
    label_draws(Rcpp::as<arma::umat>(a["label_draws"])),
    means_draws(Rcpp::as<arma::cube>(a["means_draws"])),
    cov_draws(Rcpp::as<arma::cube>(a["cov_draws"])),
    batch_shift_draws(Rcpp::as<arma::cube>(a["batch_shift_draws"])),
    batch_scale_draws(Rcpp::as<arma::cube>(a["batch_scale_draws"])),
    shift_new_init(Rcpp::as<arma::mat>(a["shift_new_init"])),
    scale_new_init(Rcpp::as<arma::mat>(a["scale_new_init"])),
    shift_prior_mean_new(a.containsElementNamed("shift_prior_mean_new") ?
      Rcpp::as<arma::mat>(a["shift_prior_mean_new"]) :
      arma::zeros<arma::mat>(Rcpp::as<arma::mat>(a["shift_new_init"]).n_rows, Rcpp::as<arma::mat>(a["shift_new_init"]).n_cols)),
    m_scale(Rcpp::as<double>(a["m_scale"])),
    shift_sd_prior_scale(a.containsElementNamed("shift_sd_prior_scale") ?
      Rcpp::as<double>(a["shift_sd_prior_scale"]) : 0.0),
    lambda_2_draws(Rcpp::as<arma::vec>(a["lambda_2_draws"])),
    sample_m_scale(Rcpp::as<bool>(a["sample_m_scale"])),
    rho(Rcpp::as<double>(a["rho"])),
    theta(Rcpp::as<double>(a["theta"])),
    rho_draws(Rcpp::as<arma::vec>(a["rho_draws"])),
    s_scale_prior_mean(Rcpp::as<double>(a["s_scale_prior_mean"])),
    sample_s_scale(Rcpp::as<bool>(a["sample_s_scale"])),
    weight_prior_type(Rcpp::as<arma::uword>(a["weight_prior_type"])),
    weights_draws(Rcpp::as<arma::mat>(a["weights_draws"])),
    eta_logit_init_draws(Rcpp::as<arma::cube>(a["eta_logit_init_draws"])),
    gp_beta_draws(Rcpp::as<arma::mat>(a["gp_beta_draws"])),
    pp_mu_draws(Rcpp::as<arma::mat>(a["pp_mu_draws"])),
    pp_tau2_draws(Rcpp::as<arma::mat>(a["pp_tau2_draws"])),
    gp_tau2_draws(Rcpp::as<arma::vec>(a["gp_tau2_draws"])),
    gp_length_scale_draws(Rcpp::as<arma::vec>(a["gp_length_scale_draws"])),
    gp_kernel_type(Rcpp::as<arma::uword>(a["gp_kernel_type"])),
    pp_mu_prior_sd(Rcpp::as<double>(a["pp_mu_prior_sd"])),
    batch_coordinates_new(Rcpp::as<arma::vec>(a["batch_coordinates_new"])),
    eta_proposal_window(Rcpp::as<double>(a["eta_proposal_window"])),
    m_proposal_window(Rcpp::as<double>(a["m_proposal_window"])),
    S_proposal_window(Rcpp::as<double>(a["S_proposal_window"])),
    n_pred_iter(Rcpp::as<arma::uword>(a["n_pred_iter"])),
    pred_burn(Rcpp::as<arma::uword>(a["pred_burn"])),
    pred_thin(Rcpp::as<arma::uword>(a["pred_thin"])) {

    N = X.n_rows;
    P = X.n_cols;
    N_new = X_new.n_rows;
    B_new = B + 1;
    predict_batch = B;
    n_draws = means_draws.n_slices;

    X_full = arma::join_cols(X, X_new);
    arma::uvec batch_vec_new_part(N_new);
    batch_vec_new_part.fill(predict_batch);
    batch_vec_full = arma::join_cols(batch_vec, batch_vec_new_part);
    fixed_full = arma::join_cols(arma::uvec(N, arma::fill::ones), fixed_new);
    init_labels = arma::join_cols(label_draws.col(0), labels_new_init);

    // Inert: the weights are never resampled from this during prediction.
    concentration = arma::ones<arma::vec>(K);
  }
};

// -----------------------------------------------------------------------------
// Type-specific extras
// -----------------------------------------------------------------------------

// MVN and MVN_LKJ: nothing beyond the shared parameters. For MVN_LKJ the
// covariance is loaded directly; its R/sigma decomposition is never updated
// in prediction mode, so it is not needed.
class NoPredictionExtras {
public:
  template <class SamplerT>
  void applyDraw(SamplerT& s, const PredictionInputs& in, arma::uword t) {}
};

// MVT: each cluster's degrees of freedom are frozen at the draw's value
// (mvtSampler::metropolisStep() skips them in prediction mode);
// matrixCombinations() then recomputes the density constants from them.
class MVTPredictionExtras {
public:
  arma::mat t_df_draws;

  explicit MVTPredictionExtras(arma::mat _t_df_draws) : t_df_draws(_t_df_draws) {}

  void applyDraw(mvtSampler& s, const PredictionInputs& in, arma::uword t) {
    s.t_df = t_df_draws.row(t).t();
  }
};

// MVN_MIXED: binary (probit) columns have their batch scale fixed at 1 for
// identification (see unit_scale_cols in mvnSampler.h) and
// batchScaleMetropolis() never moves them, so the new batch's entries are
// pinned whatever their initial value.
class MixedPredictionExtras {
public:
  void applyDraw(mvnSamplerMixed& s, const PredictionInputs& in, arma::uword t) {
    for(arma::uword p = 0; p < in.P; p++) {
      if(s.column_type(p) == 1) {
        s.S(p, in.predict_batch) = 1.0;
      }
    }
  }
};

// -----------------------------------------------------------------------------
// The predictor
// -----------------------------------------------------------------------------

template <class SamplerT, class Extras>
Rcpp::List runPrediction(SamplerT& s, Extras& extras, const PredictionInputs& in) {

  arma::uword K = in.K, B = in.B, N = in.N, P = in.P, N_new = in.N_new,
    predict_batch = in.predict_batch, n_draws = in.n_draws;

  // delta_2, the empirical-Bayes scale of the batch-shift prior, is computed
  // from the data the sampler is constructed on. That is the training data
  // pooled with the new batch here, which differs from the value the model
  // was fitted with (and from the one predictNewBatch() uses to draw the
  // initial shift). Restore the fitted value, from the training data alone.
  arma::mat train_cov = arma::cov(imputeColumnMeans(in.X));
  s.delta_2 = arma::accu(train_cov.diag()) / (double) P;

  s.initialiseBatchWeightPrior(
    in.weight_prior_type, in.batch_coordinates_new,
    in.gp_tau2_draws.n_elem ? in.gp_tau2_draws(0) : 1.0,
    in.gp_length_scale_draws.n_elem ? in.gp_length_scale_draws(0) : 1.0,
    in.eta_proposal_window, false, 0.1, 2.0, 1.0, in.pp_mu_prior_sd, in.gp_kernel_type
  );

  s.sampleFromPriors();
  s.predict_mode = true;
  s.predict_batch = predict_batch;
  // Under the half-normal shift-scale prior the fit drew the shifts exactly
  // and never adapted m_proposal_window, so the new batch's shift is drawn
  // exactly too (mvnSampler::sampleShiftExact()).
  s.shift_sd_prior_scale = in.shift_sd_prior_scale;

  arma::uword n_pred_saved = 0;
  for (arma::uword sweep = 1; sweep <= in.n_pred_iter; sweep++) {
    if (sweep > in.pred_burn && (sweep - in.pred_burn) % in.pred_thin == 0) n_pred_saved++;
  }
  arma::uword n_total = n_draws * n_pred_saved;

  arma::umat label_new_out(n_total, N_new, arma::fill::zeros);
  arma::cube alloc_new_out(N_new, K, n_total, arma::fill::zeros);
  arma::mat shift_new_out(P, n_total, arma::fill::zeros);
  arma::mat scale_new_out(P, n_total, arma::fill::zeros);
  arma::mat weight_new_out(K, n_total, arma::fill::zeros);

  arma::uword save_idx = 0;

  for (arma::uword t = 0; t < n_draws; t++) {

    Rcpp::checkUserInterrupt();

    s.mu = in.means_draws.slice(t);
    for (arma::uword k = 0; k < K; k++) {
      s.cov.slice(k) = in.cov_draws.slice(t).cols(k * P, (k + 1) * P - 1);
    }

    s.m.cols(0, B - 1) = in.batch_shift_draws.slice(t);
    s.m.col(predict_batch) = in.shift_new_init.col(t);
    s.m_prior_mean.col(predict_batch) = in.shift_prior_mean_new.col(t);
    s.S.cols(0, B - 1) = in.batch_scale_draws.slice(t);
    s.S.col(predict_batch) = in.scale_new_init.col(t);

    s.lambda_2 = in.sample_m_scale ? in.lambda_2_draws(t) : in.m_scale;
    s.batch_shift_prior_precision = 1.0 / (s.delta_2 * s.lambda_2);

    // rho/theta are frozen at this draw's value throughout prediction
    // (sScaleConcentrationMetropolis() is never called - see
    // sampler::predict_mode); when the original fit did not sample rho,
    // rho_draws/s_scale_prior_mean are not meaningful and the constructor's
    // fixed rho/theta are left untouched.
    if (in.sample_s_scale) {
      s.rho = in.rho_draws(t);
      s.theta = in.s_scale_prior_mean * (s.rho - 1.0);
    }

    if (in.weight_prior_type == 0) {
      s.w = in.weights_draws.row(t).t();
    } else {
      s.eta_logit = in.eta_logit_init_draws.slice(t);
      if (in.weight_prior_type == 1) {
        s.pp_mu = in.pp_mu_draws.col(t);
        s.pp_tau2 = in.pp_tau2_draws.col(t);
      } else {
        s.gp_beta = in.gp_beta_draws.col(t);
        s.gp_tau2 = in.gp_tau2_draws(t);
        s.gp_length_scale = in.gp_length_scale_draws(t);
        double jitter_unused = 0.0;
        s.buildWellConditionedGPChol(
          s.gp_tau2, s.gp_length_scale,
          s.gp_cov, s.gp_chol, jitter_unused
        );
      }
      s.updateSimplexFromLogits();
    }

    extras.applyDraw(s, in, t);

    s.matrixCombinations();

    s.labels = arma::join_cols(in.label_draws.col(t), in.labels_new_init);
    for (arma::uword n = N; n < N + N_new; n++) {
      if (in.fixed_new(n - N) == 1) {
        s.alloc.row(n).zeros();
        s.alloc(n, s.labels(n)) = 1.0;
      }
    }

    for (arma::uword sweep = 1; sweep <= in.n_pred_iter; sweep++) {

      s.updateLatentData();
      s.updateWeights();
      s.metropolisStep();
      s.updateAllocation();

      if (sweep > in.pred_burn && (sweep - in.pred_burn) % in.pred_thin == 0) {
        label_new_out.row(save_idx) = s.labels.subvec(N, N + N_new - 1).t();
        alloc_new_out.slice(save_idx) = s.alloc.rows(N, N + N_new - 1);
        shift_new_out.col(save_idx) = s.m.col(predict_batch);
        scale_new_out.col(save_idx) = s.S.col(predict_batch);
        weight_new_out.col(save_idx) = (in.weight_prior_type == 0) ?
          s.w : s.w_batch.row(predict_batch).t();
        save_idx++;
      }
    }
  }

  Rcpp::List out;
  out["label_new"] = label_new_out;
  out["alloc_new"] = alloc_new_out;
  out["shift_new"] = shift_new_out;
  out["scale_new"] = scale_new_out;
  out["weight_new"] = weight_new_out;
  out["delta_2"] = s.delta_2;
  return out;
}

#endif /* PREDICTIONCHAIN_H */
