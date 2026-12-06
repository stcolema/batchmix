// mvnSamplerMixed.cpp
// =============================================================================
// included dependencies
# include <RcppArmadillo.h>
# include "pdfs.h"
# include "sampler.h"
# include "mvnSamplerMixed.h"

// =============================================================================
// namespace
using namespace Rcpp ;
using namespace arma ;

// =============================================================================
// mvnSamplerMixed class

// See the header: this exists purely to give the base class's NaN-
// intolerant empirical-Bayes prior calculations (mean(), cov() over the
// raw data) a finite matrix, before this class's own constructor body has
// a chance to run and set up the real (properly augmented) starting data.
arma::mat mvnSamplerMixed::imputeForPriorSetup(arma::mat X) {
  return imputeColumnMeans(X);
};

mvnSamplerMixed::mvnSamplerMixed(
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
  arma::uvec _column_type,
  arma::umat _censor_code,
  bool _sample_s_scale
) : mvnSamplerSeparationStrategy(_K,
_B,
_mu_proposal_window,
_r_proposal_window,
_sigma_proposal_window,
_m_proposal_window,
_S_proposal_window,
_labels,
_batch_vec,
_concentration,
mvnSamplerMixed::imputeForPriorSetup(_X),
_fixed,
_m_scale,
_rho,
_theta,
_sample_m_scale,
_eta,
_sample_s_scale
) {

  column_type = _column_type;

  // Binary columns have their batch scale and marginal standard deviation
  // fixed at 1 (see the class-level note in the header); every update of
  // those parameters skips them.
  unit_scale_cols = arma::conv_to<arma::uvec>::from(column_type == 1);

  // Per cluster: 1 (weight) + P (mean; free for every column, including
  // binary ones - only the SCALE of a binary column's latent variance is
  // unidentified, not its location) + P*(P-1)/2 (R's free off-diagonal
  // entries; also free for every column pair, including binary-binary and
  // binary-continuous pairs - correlations involving a probit-linked
  // column are identified, this is the standard tetrachoric/polyserial
  // correlation result) + n_continuous (sigma; only continuous columns
  // have a free marginal SD, binary columns are fixed at 1).
  //
  // Per batch: P (shift; free for every column) + n_continuous (scale;
  // only continuous columns are free).
  //
  // IMPORTANT CAVEAT: unlike the fully-continuous samplers, observed_likelihood
  // here is the log-density of the augmented complete data (X_t, including
  // the latent draws for binary/missing/censored entries), not the true
  // marginal log p(y | theta) of the observed outcomes - that would require
  // integrating out the augmented latent variables, e.g. via GHK simulation
  // of the relevant multivariate normal orthant probabilities, which is not
  // implemented. BIC values from this sampler are therefore only a rough,
  // within-model convergence/complexity diagnostic; they should not be
  // used to compare against BIC from a model with no binary/missing/
  // censored columns, or trusted for rigorous model selection, without
  // that correction.
  //
  // structuralExtraBICParams() adds the interaction term's and the
  // batch-specific weight prior's parameters when enabled; see
  // sampler::calcBIC().
  double n_continuous = (double) accu(column_type == 0);
  n_param_cluster = 1.0 + P + P * (P - 1) * 0.5 + n_continuous;
  n_param_batch = P + n_continuous;

  censor_code = _censor_code;
  X_raw = _X;
  X_raw_t = _X.t();

  // Initialise the working complete-data copy (the inherited X/X_t, which
  // this class overwrites every sweep): observed continuous values and
  // {0,1} binary values are kept as-is for now (sign-mapped below for
  // binary columns), censored entries start at their recorded bound, and
  // missing entries start at the observed column mean (continuous) or 0
  // (binary). updateLatentData() will move all of these to a proper draw
  // before they are ever used in a likelihood evaluation.
  X = X_raw;
  for(uword p = 0; p < P; p++) {
    if(column_type(p) == 1) {
      for(uword n = 0; n < N; n++) {
        if(std::isnan(X_raw(n, p))) {
          X(n, p) = 0.0;
        } else {
          X(n, p) = (X_raw(n, p) > 0.5) ? 1.0 : -1.0;
        }
      }
    } else {
      vec col_p = X_raw.col(p);
      uvec observed = find_finite(col_p);
      double col_mean = observed.n_elem > 0 ? mean(col_p.elem(observed)) : 0.0;
      for(uword n = 0; n < N; n++) {
        if(std::isnan(X_raw(n, p))) {
          X(n, p) = col_mean;
        }
      }
    }
  }
  X_t = X.t();

  // Items with nothing to augment (fully observed, continuous, not
  // censored) are skipped entirely by updateLatentData().
  std::vector<uword> to_augment;
  bool needs = false;
  for(uword n = 0; n < N; n++) {
    needs = false;
    for(uword p = 0; p < P; p++) {
      if(column_type(p) == 1 || std::isnan(X_raw(n, p)) || censor_code(n, p) != 0) {
        needs = true;
        break;
      }
    }
    if(needs) {
      to_augment.push_back(n);
    }
  }
  items_to_augment = arma::conv_to<uvec>::from(to_augment);
};

// The shared-latent-Gaussian data augmentation step (Albert & Chib, 1993;
// Chib & Greenberg, 1998; Dunson, 2000). For every item with at least one
// missing, censored or binary entry, cycle through those entries in a
// systematic-scan Gibbs sweep: the conditional distribution of z_p given
// every other current entry of the same item is Normal, and is obtained
// cheaply from the already-computed precision matrix cov_comb_inv (no
// per-item matrix inversion needed), then either used directly (missing),
// or truncated to the half-line/interval implied by the binary outcome or
// the censoring bound.
void mvnSamplerMixed::updateLatentData() {

  vec z_i(P), eta(P);
  double cond_mean = 0.0, cond_var = 0.0, cond_sd = 0.0, lambda_pp = 0.0;
  uword k = 0, b = 0, kb = 0, code = 0;
  bool is_missing = false, is_binary = false;

  for(auto& n : items_to_augment) {

    k = labels(n);
    b = batch_vec(n);
    kb = k * B + b;

    z_i = X_t.col(n);
    eta = mean_sum.col(kb);

    for(uword p = 0; p < P; p++) {

      is_binary = (column_type(p) == 1);
      is_missing = std::isnan(X_raw_t(p, n));
      code = is_binary ? 0 : censor_code(n, p);

      if(!is_binary && !is_missing && code == 0) {
        continue;
      }

      lambda_pp = cov_comb_inv(p, p, kb);
      cond_var = 1.0 / lambda_pp;
      cond_mean = eta(p) - cond_var * (
        arma::dot(cov_comb_inv.slice(kb).row(p), z_i - eta) - lambda_pp * (z_i(p) - eta(p))
      );
      cond_sd = std::sqrt(cond_var);

      if(is_binary) {
        if(is_missing) {
          z_i(p) = cond_mean + cond_sd * randn();
        } else if(X_raw_t(p, n) > 0.5) {
          z_i(p) = rTruncNorm(cond_mean, cond_sd, 0.0, arma::datum::inf);
        } else {
          z_i(p) = rTruncNorm(cond_mean, cond_sd, -arma::datum::inf, 0.0);
        }
      } else if(is_missing) {
        z_i(p) = cond_mean + cond_sd * randn();
      } else if(code == 1) {
        // Left-censored: the true value is below the recorded bound.
        z_i(p) = rTruncNorm(cond_mean, cond_sd, -arma::datum::inf, X_raw_t(p, n));
      } else if(code == 2) {
        // Right-censored: the true value is above the recorded bound.
        z_i(p) = rTruncNorm(cond_mean, cond_sd, X_raw_t(p, n), arma::datum::inf);
      }
    }

    X_t.col(n) = z_i;
  }

  X = X_t.t();
};
