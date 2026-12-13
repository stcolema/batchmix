// # include <RcppArmadillo.h>
// # include <math.h>
// # include <string>
// # include <iostream>

# include "sampler.h"
# include "genericFunctions.h"
# include "pdfs.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp ;
using namespace arma ;


// Parametrised class
sampler::sampler(
    arma::uword _K,
    arma::uword _B,
    arma::uvec _labels,
    arma::uvec _batch_vec,
    arma::vec _concentration,
    arma::mat _X,
    arma::uvec _fixed)
  {

    K = _K;
    B = _B;
    labels = _labels;
    batch_vec = _batch_vec;
    concentration = _concentration;
    X = _X;
    X_t = X.t();

    // Plausibly belongs in the MVN sampler. Used for selecting slices / columns
    // in the metropolis steps.
    KB_inds = linspace<uvec>(0, K - 1, K) * B;
    B_inds = linspace<uvec>(0, B - 1, B);

    // Dimensions
    N = X.n_rows;
    P = X.n_cols;

    // Missing-data bookkeeping (see sampler.h): X_raw/X_raw_t preserve
    // exactly what was passed in (including any NaN); items_to_augment
    // flags every row with at least one missing entry, generically, from
    // X_raw alone. mvnSamplerMixed additionally has censored/binary
    // entries to augment, so it recomputes (overwrites) this with its own
    // broader definition in its own constructor.
    X_raw = X;
    X_raw_t = X_t;
    std::vector<uword> rows_to_augment;
    for(uword n = 0; n < N; n++) {
      if(!X_t.col(n).is_finite()) {
        rows_to_augment.push_back(n);
      }
    }
    items_to_augment = conv_to<uvec>::from(rows_to_augment);

    // Class and batch populations
    N_k = zeros<uvec>(K);
    N_b = zeros<uvec>(B);

    // The batch labels won't ever change, so let's count them now
    for(uword b = 0; b < B; b++){
      N_b(b) = sum(batch_vec == b);
    }
    N_b_weights = N_b;

    // Weights
    // double x, y;
    w = zeros<mat>(K, 1);

    // Log likelihood (individual and model)
    ll = zeros<vec>(K);
    likelihood = zeros<vec>(N);

    // Class members
    members.set_size(N, K);
    members.zeros();

    // The indices of the members of each batch in the dataset
    batch_ind.set_size(B);
    for(uword b = 0; b < B; b++) {
      batch_ind(b) = find(batch_vec == b);
    }

    // Fixed (semi-supervised) labels. A fixed vector of all zeroes gives the
    // fully unsupervised model.
    fixed = _fixed;
    uvec fixed_ind = find(fixed == 1);

    // Allocation probability matrix. For fixed items this holds a one-hot
    // encoding of the known label; for unfixed items it is populated by
    // updateAllocation().
    alloc.set_size(N, K);
    alloc.zeros();
    for (auto& n : fixed_ind) {
      alloc(n, labels(n)) = 1.0;
    }

    // Interaction term and batch-specific weights default to entirely inert
    // (correctly-sized zero/identity structures) until/unless
    // initialiseInteraction()/initialiseBatchWeightPrior() are called from
    // a concrete sampler's constructor - this just guards against reading
    // uninitialised memory if a future sampler subclass forgets to opt in
    // explicitly.
    tau2_interaction = ones<vec>(P);
    gamma = zeros<cube>(P, K, B);
    gamma_count = zeros<uvec>(P);

    batch_coordinates = linspace<vec>(0, B - 1, B);
    gp_cov = eye<mat>(B, B);
    gp_chol = eye<mat>(B, B);
    w_batch = ones<mat>(B, K) / (double) K;
    eta_logit = zeros<mat>(B, K);
    eta_count = zeros<uvec>(K);
    pp_mu = zeros<vec>(K);
    pp_tau2 = ones<vec>(K);
    gp_beta = zeros<vec>(K);
  };

// Functions required of all mixture models
// Function to update class / mixture weights
void sampler::updateWeights(){

  // Used locally as the posterior concentration
  double a = 0.0;

  for (uword k = 0; k < K; k++) {
    // Find how many labels have the value
    members.col(k) = labels == k;
    N_k(k) = sum(members.col(k));
  }

  if(weight_prior_type > 0) {
    // Batch-specific weights, either partial-pooling (exchangeable) or
    // GP-correlated - see the section header comment in sampler.h. w
    // itself is kept in sync as the N_b-weighted average across batches,
    // purely for any code that reports/reads the single global weight
    // vector, but updateAllocation() uses w_batch directly in this mode.
    if(weight_prior_type == 1) {
      updatePartialPoolingWeights();
    } else {
      updateGPWeights();
      // gp_tau2/gp_length_scale/gp_chol are fixed at their posterior-draw
      // value throughout prediction (see sampler.h) - re-estimating them
      // from one new batch's data alone would contaminate the composition
      // draw with an update that is supposed to stay conditioned on, not
      // re-derived from, that draw.
      if(sample_gp_hyperparameters && !predict_mode) {
        gpHyperparameterMetropolis();
      }
    }
    return;
  }

  // The single shared weight vector is likewise frozen throughout
  // prediction (see sampler.h): it is one of the fixed inputs the
  // composition draw conditions on, not something the new batch's own
  // data should update.
  if(predict_mode) {
    return;
  }

  // The counts that inform w: every item, or only the unlabelled ones (see
  // setLabelsInformWeights()). N_k itself stays the count over all items,
  // since the class parameters use it.
  arma::uvec n_weight = N_k;
  if(!labels_inform_weights) {
    for (uword k = 0; k < K; k++) {
      n_weight(k) = accu((labels == k) % (fixed == 0));
    }
  }

  for (uword k = 0; k < K; k++) {
    // Update weights by sampling from a Gamma distribution
    a  = concentration(k) + (double) n_weight(k);
    w(k) = randg( distr_param(a, 1.0) );
  }

  // Convert the cluster weights (previously gamma distributed) to Dirichlet
  // distributed by normalising (if K = 2 this is a Beta)
  w = w / accu(w);

};

// Sample the class allocations
void sampler::updateAllocation() {

  double u = 0.0, max_comp_prob = 0.0;
  uvec uniqueK;
  vec comp_prob(K);

  complete_likelihood = 0.0;
  observed_likelihood = 0.0;

  for(uword n = 0; n < N; n++){

    // The mixture-specific log likelihood for each observation in each class
    ll = itemLogLikelihood(X_t.col(n), batch_vec(n));

    // Update with weights: batch-specific under the GP-correlated weight
    // model, the single global vector otherwise (unchanged default path).
    if(weight_prior_type > 0) {
      comp_prob = ll + log(w_batch.row(batch_vec(n)).t());
    } else {
      comp_prob = ll + log(w);
    }

    // The observed-data log-likelihood contribution of item n. For a free
    // (unfixed) item, the label is a latent variable to be marginalised
    // over: log sum_k w_k f(x_n|theta_k) = log sum_k exp(comp_prob(k)),
    // computed here via the log-sum-exp trick for numerical stability, NOT
    // accu(comp_prob) (which would sum the log-densities across components
    // rather than marginalising over them). For a fixed (semi-supervised)
    // item the label is observed data, not something to marginalise over -
    // its contribution is the joint density at the known label,
    // w_{y_n} f(x_n|theta_{y_n}) = comp_prob(labels(n)), not a
    // marginalisation that also (wrongly) weighs in every other component
    // the item is known not to belong to.
    // When labelled items do not inform the proportions (see
    // setLabelsInformWeights()) the contribution is f(x_n|theta_{y_n}) alone.
    if(fixed(n) == 1) {
      observed_likelihood += labels_inform_weights ? comp_prob(labels(n)) : ll(labels(n));
    } else {
      max_comp_prob = max(comp_prob);
      if(!std::isfinite(max_comp_prob)) {
        Rcpp::stop("updateAllocation: every component has a non-finite log-likelihood for item %d (numerically singular covariance or non-finite parameters)", (int) n + 1);
      }
      observed_likelihood += max_comp_prob + log(accu(exp(comp_prob - max_comp_prob)));
    }

    // Prediction and update. The uniform draw is made unconditionally (even
    // for fixed items) so that the RNG draw sequence - and therefore the
    // sampled values for every other parameter - does not depend on which
    // items happen to be fixed.
    u = randu<double>( );

    if(fixed(n) == 0) {
      // Handle overflow problems and then normalise to convert to
      // probabilities (max_comp_prob is only set for free items).
      comp_prob = exp(comp_prob - max_comp_prob);
      comp_prob = comp_prob / sum(comp_prob);

      // The cumulative sum can round to just below 1, in which case u could
      // exceed it and return K (out of range); clamp to the last component.
      labels(n) = std::min((arma::uword) sum(u > cumsum(comp_prob)), K - 1);

      // The allocation probability for each class
      alloc.row(n) = comp_prob.t();
    }

    // Update the complete likelihood based on the new labelling
    complete_likelihood += ll(labels(n));
  }

  // Number of occupied components (used in BIC calculation)
  uniqueK = unique(labels);
  K_occ = uniqueK.n_elem;
};

// =============================================================================
// Batch x cluster interaction term (opt-in; see the header for the model).

void sampler::initialiseInteraction(
  bool _include_interaction,
  double _gamma_proposal_window,
  double _a_gamma,
  double _b_gamma
) {
  include_interaction = _include_interaction;
  gamma_proposal_window = _gamma_proposal_window;
  a_gamma = _a_gamma;
  b_gamma = _b_gamma;

  tau2_interaction = ones<vec>(P);
  gamma = zeros<cube>(P, K, B);
  gamma_count = zeros<uvec>(P);
};

// See the section header comment in sampler.h for the derivation and
// provenance of this identity.
arma::mat sampler::doubleCenterMatrix(arma::mat M) {
  vec row_mean = mean(M, 1);
  rowvec col_mean = mean(M, 0);
  double grand_mean = mean(row_mean);
  mat centered = M;
  centered.each_col() -= row_mean;
  centered.each_row() -= col_mean;
  centered += grand_mean;
  return centered;
};

// Draws gamma(p, ., .) from an (unconstrained) iid N(0, tau2_interaction(p))
// matrix, then projects it onto the sum-to-zero subspace via
// doubleCenterMatrix() - the projected draw is a proper (singular)
// zero-mean Gaussian supported on that subspace, and is the correct prior
// for a sum-to-zero-constrained interaction term (see sampler.h).
void sampler::sampleGammaPrior() {
  for(uword p = 0; p < P; p++) {
    mat raw(K, B);
    for(uword k = 0; k < K; k++) {
      for(uword b = 0; b < B; b++) {
        raw(k, b) = randn() * std::sqrt(tau2_interaction(p));
      }
    }
    mat centered = doubleCenterMatrix(raw);
    for(uword k = 0; k < K; k++) {
      for(uword b = 0; b < B; b++) {
        gamma(p, k, b) = centered(k, b);
      }
    }
  }
};

// Conjugate Gibbs update: gamma(p, ., .), confined to the sum-to-zero
// subspace, has exactly (K-1)(B-1) effective degrees of freedom per
// feature (not K*B - the remaining K*B - (K-1)(B-1) directions are always
// exactly zero by construction, and must not be counted as data
// contributing to tau2_interaction's posterior, or its evidence would be
// inflated and the posterior biased towards implausibly small values -
// checked directly: using K*B here measurably over-shrunk tau2_interaction
// relative to the (K-1)(B-1) version in a simulation with a genuine
// interaction effect). tau2_interaction(p) ~ InvGamma(a_gamma, b_gamma) is
// conjugate to this, giving posterior
// InvGamma(a_gamma + (K-1)(B-1)/2, b_gamma + 0.5 * sum gamma(p,.,.)^2).
void sampler::sampleTauInteractionPosterior() {
  double n_eff = (double) ((K - 1) * (B - 1));
  for(uword p = 0; p < P; p++) {
    double sum_sq = 0.0;
    for(uword k = 0; k < K; k++) {
      for(uword b = 0; b < B; b++) {
        sum_sq += gamma(p, k, b) * gamma(p, k, b);
      }
    }
    tau2_interaction(p) = rInvGamma(a_gamma + 0.5 * n_eff, b_gamma + 0.5 * sum_sq);
  }
};

// See the header comment: extra free parameters (beyond calcBIC()'s
// baseline "K_occ cluster blocks + B batch blocks" count) from
// the opt-in interaction term and/or batch-specific weight prior.
double sampler::structuralExtraBICParams() const {
  double extra = 0.0;

  if (include_interaction && K_occ > 0 && B > 0) {
    // gamma(p, ., .) has exactly (K_occ-1)(B-1) effective degrees of
    // freedom per feature once confined to the sum-to-zero subspace - see
    // sampleTauInteractionPosterior() above.
    extra += (double) (K_occ - 1) * (double) (B - 1) * (double) P;
  }

  if (weight_prior_type > 0 && K_occ > 0) {
    // calcBIC()'s baseline counts one weight parameter per occupied
    // component (K_occ, via the "1 +" in n_param_cluster), i.e. a single
    // shared weight vector. Under a batch-specific weight prior there is
    // instead a full (K_occ - 1)-free-coordinate simplex per batch, plus
    // the hierarchical prior's own hyperparameters.
    extra += (double) (K_occ - 1) * (double) B - (double) K_occ;

    if (weight_prior_type == 1) {
      // Partial pooling: a sum-to-zero population mean (K_occ - 1 free
      // values, pp_mu) and a variance for each of the K_occ classes
      // (pp_tau2).
      extra += (double) (K_occ - 1) + (double) K_occ;
    } else if (weight_prior_type == 2) {
      // GP: one estimated, sum-to-zero intercept (gp_beta) per class - K_occ
      // - 1 free values, the GP analogue of partial pooling's pp_mu (see the
      // header for why this exists). tau2/length_scale are each a single
      // value SHARED across every class (unlike pp_mu/pp_tau2, which are
      // per-class), so they contribute only 2 extra parameters in total, and
      // only when actually estimated rather than fixed by the user.
      // Non-stationary kernels carry no separate intercept (the diffuse level
      // sits inside the kernel) and have a single estimable tau2.
      if (gp_kernel_type == 0) {
        extra += (double) (K_occ - 1);
      }
      if (sample_gp_hyperparameters) {
        extra += (gp_kernel_type == 0) ? 2.0 : 1.0;
      }
    }
  }

  return extra;
}

// =============================================================================
// Batch-specific mixing weights (opt-in; see the header for the model).

void sampler::initialiseBatchWeightPrior(
  arma::uword _weight_prior_type,
  arma::vec _batch_coordinates,
  double _gp_tau2,
  double _gp_length_scale,
  double _eta_proposal_window,
  bool _sample_gp_hyperparameters,
  double _gp_hyperparameter_proposal_window,
  double _pp_tau2_prior_shape,
  double _pp_tau2_prior_rate,
  double _pp_mu_prior_sd,
  arma::uword _gp_kernel_type
) {
  weight_prior_type = _weight_prior_type;
  batch_coordinates = _batch_coordinates;
  gp_tau2 = _gp_tau2;
  gp_length_scale = _gp_length_scale;
  eta_proposal_window = _eta_proposal_window;
  sample_gp_hyperparameters = _sample_gp_hyperparameters;
  gp_hyperparameter_proposal_window = _gp_hyperparameter_proposal_window;
  pp_tau2_prior_shape = _pp_tau2_prior_shape;
  pp_tau2_prior_rate = _pp_tau2_prior_rate;
  pp_mu_prior_sd = _pp_mu_prior_sd;
  gp_kernel_type = _gp_kernel_type;
  // Diffuse level/slope of the non-stationary kernels: the same prior scale
  // as the stationary model's per-class intercept.
  gp_level_var = pp_mu_prior_sd * pp_mu_prior_sd;
  gp_slope_var = pp_mu_prior_sd * pp_mu_prior_sd;
  if (gp_kernel_type > 2) {
    Rcpp::stop("gp_kernel_type must be 0, 1 or 2.");
  }
  // Scale of the tau2 prior (InvGamma(2, rate), mean = rate) for the
  // non-stationary kernels, on coordinates rescaled to [0, 1]. The default
  // prior for the stationary kernel (mean 4) is a logit VARIANCE; here tau2
  // is an innovation variance, and the same number means far less movement:
  // over a fifth of the span a Wiener process changes by sd sqrt(0.2 tau2)
  // and an integrated Wiener process by sd sqrt(0.008 tau2 / 3). The rates
  // below put the prior mean where each process can change by about 2
  // logits (a four-fold change in odds) over a fifth of the span: tau2 =
  // 20 and 1500. The tail of InvGamma(2, .) leaves room for much more or
  // much less, and sample_gp_hyperparameters = TRUE estimates it.
  if (weight_prior_type == 2 && gp_kernel_type == 1) {
    gp_tau2_prior_shape = 2.0;
    gp_tau2_prior_rate = 20.0;
  } else if (weight_prior_type == 2 && gp_kernel_type == 2) {
    gp_tau2_prior_shape = 2.0;
    gp_tau2_prior_rate = 1500.0;
  }

  if (weight_prior_type == 2 && gp_kernel_type != 0 && batch_coordinates.n_elem > 0 && batch_coordinates.min() < 0.0) {
    Rcpp::stop("Non-stationary GP kernels need non-negative batch coordinates.");
  }

  if (weight_prior_type == 2 && gp_kernel_type == 0 && batch_coordinates.n_elem >= 2) {
    // Empirical-Bayes calibration of the length-scale prior to
    // batch_coordinates' own scale: an Inverse-Gamma "boundary-avoiding"
    // prior (Betancourt, 2020, "Robust Gaussian Process Modeling," Stan
    // case study; the same principle - discourage length scales shorter
    // than the finest resolvable spacing or longer than the whole domain -
    // underlies the penalised-complexity range prior of Fuglstad, Simpson,
    // Lindgren & Rue, 2019, JASA 114(525)) with its 1st/99th percentiles
    // placed AT those two bounds (invGammaQuantileMatch(), tail_prob =
    // 0.01), via a real quantile match rather than a log-normal
    // approximation - Inverse-Gamma's much faster-decaying right tail is
    // the actual reason it is the standard choice here (see the header):
    // a log-normal calibrated the same way was verified to still let the
    // sampler wander into, and get stuck at, length scales in the hundreds
    // to thousands on data where a single pair of batches happened to be
    // collected close together while the rest were spread out - Inverse-
    // Gamma does not have the tail mass left to permit that once its
    // quantiles are pinned at sensible bounds.
    //
    // The lower bound uses the MEDIAN gap between consecutive batches, not
    // the bare minimum: the minimum is a single order statistic and easily
    // dominated by one coincidentally-close pair (exactly what produced
    // the log-normal failure above), whereas the median reflects the
    // typical, "worth resolving" spacing the GP is actually meant to act
    // on. The upper bound is the full span of batch_coordinates, which has
    // no such single-pair fragility (Betancourt, 2020, uses the same
    // median-gap-to-full-range pairing).
    vec sorted_bc = arma::sort(batch_coordinates);
    vec gaps = arma::diff(sorted_bc);
    gaps = gaps.elem(arma::find(gaps > 1e-8)); // drop exact ties (zero gap)
    double lower_bound = gaps.n_elem > 0 ? arma::median(gaps) : 1.0;
    double range_bc = sorted_bc(sorted_bc.n_elem - 1) - sorted_bc(0);
    if (range_bc > 1e-8 && lower_bound > 1e-8 && range_bc > lower_bound) {
      invGammaQuantileMatch(lower_bound, range_bc, 0.01, gp_length_scale_prior_shape, gp_length_scale_prior_rate);
    }
    // If gp_length_scale itself was left at its own (possibly now
    // badly-scaled) default, re-centre it on the newly-calibrated prior's
    // MODE (rate / (shape + 1); more stable than the mean when shape is
    // close to 1, where the mean can itself be large or undefined) rather
    // than starting the chain somewhere the prior has just decided is
    // implausible.
    if (!(gp_length_scale > 0.0)) {
      gp_length_scale = gp_length_scale_prior_rate / (gp_length_scale_prior_shape + 1.0);
    }
  }
  // A non-positive length scale means none was given (see
  // batchSemiSupervisedMixtureModel()); outside the calibrated case above the
  // default is 1.
  if (!(gp_length_scale > 0.0)) {
    gp_length_scale = 1.0;
  }

  // tau2 (the marginal variance ON THE LOGIT SCALE) has no coordinate-unit
  // dependence to calibrate against, so it is not touched above - but note
  // the header default (gp_tau2_prior_shape = 2, gp_tau2_prior_rate = 4,
  // mean tau2 = 4) is itself already the weakly-informative logit-scale
  // variance Gelman, Jakulin, Pittau & Su (2008, Annals of Applied
  // Statistics 2(4), "A weakly informative default prior distribution for
  // logistic and other regression models") recommend as a generic default
  // for logistic-regression coefficients (SD around 2.5, i.e. variance
  // around 6.25) - widened from an earlier, tighter (mean 1) default that
  // predated this comparison.

  // No fixed proportional jitter is safe for every possible
  // batch_coordinates configuration: batches collected close together in
  // time elsewhere in the same dataset as a batch far from everyone else
  // can still make the Gram matrix arbitrarily ill-conditioned regardless
  // of tau2 - verified directly (condition number ~1.75e4, at this
  // package's own previously-fixed jitter proportion, for 10 realistically
  // irregularly-spaced batches whose closest pair happened to be far
  // closer together than their farthest) - see buildWellConditionedGPChol()
  // for the escalation this now uses instead.
  buildWellConditionedGPChol(gp_tau2, gp_length_scale, gp_cov, gp_chol, gp_jitter);

  // Start from equal weights in every batch (eta = 0 for every class
  // coordinate, and the partial-pooling population mean/variance at their
  // prior means); updateWeights() then updates this via MH/Gibbs from the
  // first sweep, exactly as the unconstrained w vector is only ever set
  // via the Gibbs step in updateWeights(), never a separate "sample from
  // prior" call.
  w_batch = ones<mat>(B, K) / (double) K;
  eta_logit = zeros<mat>(B, K);
  eta_count = zeros<uvec>(K);
  eta_moves_per_sweep = (weight_prior_type == 1) ? (double) B : 1.0;
  pp_mu = zeros<vec>(K);
  pp_tau2 = ones<vec>(K) * (pp_tau2_prior_rate / std::max(pp_tau2_prior_shape - 1.0, 1e-6));
  // gp_beta plays the same role for "gp" that pp_mu plays for "partial
  // pooling" (see the header) - initialised at its own prior mean (0).
  gp_beta = zeros<vec>(K);
};

// Per-batch, per-cluster item counts under the current allocation, shared
// by every batch-weight-prior update.
arma::mat sampler::computeBatchClassCounts() {
  mat count_bk(B, K, fill::zeros);
  for(uword b = 0; b < B; b++) {
    for(uword k = 0; k < K; k++) {
      if(labels_inform_weights) {
        count_bk(b, k) = (double) accu((batch_vec == b) % (labels == k));
      } else {
        count_bk(b, k) = (double) accu((batch_vec == b) % (labels == k) % (fixed == 0));
      }
    }
  }
  return count_bk;
};

// Labelled items chosen because of their class carry no information about
// the class mix of their batch: under such (case-control) sampling their
// likelihood is p(x | class) and the mixing proportions describe the
// unlabelled items only. The weight updates then use the unlabelled items'
// counts, and the batch sizes N_b_weights in place of N_b. fixed never
// changes during a chain, so N_b_weights is computed once here.
void sampler::setLabelsInformWeights(bool value) {
  labels_inform_weights = value;
  N_b_weights = N_b;
  if(!value) {
    for(uword b = 0; b < B; b++) {
      N_b_weights(b) = accu((batch_vec == b) % (fixed == 0));
    }
  }
};

// =============================================================================
// Batch-specific weights on K exchangeable, softmax-linked logits.
//
// Batch b's weights are w_b = softmax(eta_b), eta_b in R^K, with NO reference
// class. (An earlier version fixed the last class's logit at 0 - the
// additive-log-ratio parameterisation - which makes the prior non-
// exchangeable over classes: the reference class was, a priori, far less
// likely to be the dominant one than any other. Using K logits with the same
// prior for every class removes that.) softmax is invariant to adding a
// constant to every logit of a batch, so the likelihood does not identify
// that common shift; it is identified by the prior alone, and is updated by
// its own exact Gibbs step below, which keeps the chain from wandering along
// a direction the data cannot inform.

// log sum_k exp(eta(b, k)), stably.
static double logSumExpRow(const arma::mat& eta, arma::uword b) {
  double m = eta.row(b).max();
  double total = 0.0;
  for(uword k = 0; k < eta.n_cols; k++) {
    total += std::exp(eta(b, k) - m);
  }
  return m + std::log(total);
}

// Multinomial log-likelihood (up to a constant) of every batch's class
// counts given its logits.
static double softmaxLogLik(const arma::mat& eta, const arma::mat& counts, const arma::vec& N_b_d) {
  double ll = 0.0;
  for(uword b = 0; b < eta.n_rows; b++) {
    ll += arma::accu(counts.row(b) % eta.row(b)) - N_b_d(b) * logSumExpRow(eta, b);
  }
  return ll;
}

// Converts the current logits eta_logit (B x K) to per-batch simplex weights
// w_batch (B x K) by a softmax; shared by every batch-weight-prior update.
// Restores the batch-weight logits and their hyperparameters, and the
// interaction term and its variances, from `state` (names as in the
// drivers' output: eta_logit B x K, pp_mu/pp_tau2/gp_beta length K, gamma
// P x (K * B) in the saved layout, tau2_interaction length P). Must run
// before matrixCombinations(), which folds gamma into mean_sum.
void sampler::setWarmStartState(const Rcpp::List& state) {
  if(state.size() == 0) {
    return;
  }

  if(weight_prior_type != 0 && state.containsElementNamed("eta_logit")) {
    arma::mat eta_in = Rcpp::as<arma::mat>(state["eta_logit"]);
    if(eta_in.n_rows != B || eta_in.n_cols != K) {
      Rcpp::stop("warm start: eta_logit must be B x K.");
    }
    eta_logit = eta_in;
    updateSimplexFromLogits();
  }

  if(weight_prior_type == 1) {
    if(state.containsElementNamed("pp_mu")) {
      pp_mu = Rcpp::as<arma::vec>(state["pp_mu"]);
    }
    if(state.containsElementNamed("pp_tau2")) {
      pp_tau2 = Rcpp::as<arma::vec>(state["pp_tau2"]);
    }
    if(pp_mu.n_elem != K || pp_tau2.n_elem != K) {
      Rcpp::stop("warm start: pp_mu and pp_tau2 must have length K.");
    }
  }

  if(weight_prior_type == 2 && state.containsElementNamed("gp_beta")) {
    gp_beta = Rcpp::as<arma::vec>(state["gp_beta"]);
    if(gp_beta.n_elem != K) {
      Rcpp::stop("warm start: gp_beta must have length K.");
    }
  }

  if(include_interaction) {
    if(state.containsElementNamed("gamma")) {
      arma::mat gamma_in = Rcpp::as<arma::mat>(state["gamma"]);
      if(gamma_in.n_rows != P || gamma_in.n_cols != K * B) {
        Rcpp::stop("warm start: gamma must be P x (K * B).");
      }
      gamma = arma::cube(gamma_in.memptr(), P, K, B);
    }
    if(state.containsElementNamed("tau2_interaction")) {
      tau2_interaction = Rcpp::as<arma::vec>(state["tau2_interaction"]);
      if(tau2_interaction.n_elem != P) {
        Rcpp::stop("warm start: tau2_interaction must have length P.");
      }
    }
  }
};

void sampler::updateSimplexFromLogits() {
  vec N_b_d = conv_to<vec>::from(N_b_weights);

  for(uword b = 0; b < B; b++) {
    double lse = logSumExpRow(eta_logit, b);
    for(uword k = 0; k < K; k++) {
      // Floor at the smallest positive normal double so log(w_batch) stays
      // finite in the allocation step.
      w_batch(b, k) = std::max(std::exp(eta_logit(b, k) - lse), 1e-300);
    }
  }

  // Keep the single global weight vector w in sync as the N_b-weighted
  // average across batches, for any code that still reads w directly.
  // Weighted by the items that inform the weights, or by all items if every
  // item is labelled.
  if(accu(N_b_d) == 0.0) {
    N_b_d = conv_to<vec>::from(N_b);
  }
  vec w_avg(K, fill::zeros);
  for(uword k = 0; k < K; k++) {
    w_avg(k) = accu(N_b_d % w_batch.col(k)) / accu(N_b_d);
  }
  w = w_avg;
};

// One sweep of the GP-structured batch-weight update: K independent GP
// priors, one per class, each over the B batches and centred on its own
// estimated intercept gp_beta(k) (see the header for why a bare zero-mean GP
// is a needlessly restrictive special case). Each class's B logits are
// updated by a block Metropolis-Hastings step (propose all B entries at
// once, accept/reject as a whole) holding every other class fixed (Ren, Du,
// Carin & Dunson, 2011; Linderman, Johnson & Adams, 2015). The target is
// softmaxLogLik() plus the GP log-prior, whose quadratic form
// (eta - beta)' Sigma^-1 (eta - beta) = ||L^-1 (eta - beta)||^2 is evaluated
// by a triangular solve against the Cholesky factor L, never by forming
// Sigma^-1 (Rasmussen & Williams, 2006, Gaussian Processes for Machine
// Learning, Algorithm 2.1). The common
// per-batch shift the likelihood cannot see is then redrawn exactly (its
// conditional is Gaussian with the GP covariance divided by K), and
// gp_beta by an exact generalised-least-squares Gibbs step with a
// sum-to-zero constraint (the intercepts are identified only up to a
// common constant, which the shift already absorbs).
void sampler::updateGPWeights() {

  mat count_bk = computeBatchClassCounts();
  vec N_b_d = conv_to<vec>::from(N_b_weights);
  vec ones_B = ones<vec>(B);
  // Sigma^-1 * v == solve(L', solve(L, v)) exactly, via triangular solves
  // against the Cholesky factor - never Sigma's explicit inverse; see
  // genericFunctions.h. gp_chol only changes in gpHyperparameterMetropolis().
  mat L = arma::trimatl(gp_chol);
  vec L_inv_ones = arma::solve(L, ones_B);

  vec eta_proposed(B), current_col(B);
  double u = 0.0, acceptance_prob = 0.0;

  // Split-level ESS set-up: eta_k = H theta_k + w_k, theta_k ~ N(0, diag(V)),
  // w_k ~ N(0, Sigma_w) with Sigma_w the kernel without its level and slope
  // terms (same jitter), so H V H' + Sigma_w equals the full covariance.
  const bool use_pg = gp_use_pg && K == 2 && !predict_mode;
  const bool split_level = !use_pg && gp_use_ess && gp_ess_split_level && gp_kernel_type != 0 && !predict_mode;
  mat H, L_w;
  vec V;
  if(split_level) {
    if(gp_kernel_type == 1) {
      H = ones<mat>(B, 1);
      V = vec({gp_level_var});
    } else {
      H = ones<mat>(B, 2);
      H.col(1) = batch_coordinates;
      V = vec({gp_level_var, gp_slope_var});
    }
    double jit = gp_jitter;
    bool ok = false;
    for(uword attempt = 0; attempt < 12 && !ok; attempt++) {
      mat cov_w = gpKernelMatrix(batch_coordinates, gp_kernel_type, gp_tau2, gp_length_scale, jit, 0.0, 0.0);
      ok = arma::chol(L_w, cov_w, "lower");
      jit *= 10.0;
    }
    if(!ok) {
      Rcpp::stop("Cholesky factorisation of the GP covariance without its level failed.");
    }
  }

  if(use_pg) {
    // d_b = eta_b0 - eta_b1 is the only function of the logits in the
    // likelihood: w_b0 = 1 / (1 + exp(-d_b)), so the counts are binomial in
    // logit(w_b0) (N_b: N_b_weights). With omega_b ~ PG(N_b, d_b), d | omega is Gaussian with
    // precision Sigma_d^-1 + diag(omega), Sigma_d = 2 Sigma (the two classes
    // have independent GP priors with the same covariance), prior mean
    // gp_beta(0) - gp_beta(1) and linear term kappa_b = n_b0 - N_b / 2. The
    // sum s = eta_.0 + eta_.1 is independent of d under the prior and absent
    // from the likelihood, so it is redrawn from its prior N(beta_0 + beta_1,
    // 2 Sigma); eta_.0 = (s + d) / 2, eta_.1 = (s - d) / 2.
    vec d = eta_logit.col(0) - eta_logit.col(1);
    vec omega(B);
    for(uword b = 0; b < B; b++) {
      omega(b) = rpgInt(N_b_weights(b), d(b));
    }
    vec kappa_b = count_bk.col(0) - 0.5 * N_b_d;
    mat L_inv = arma::solve(L, arma::eye<mat>(B, B));
    mat prior_prec = 0.5 * L_inv.t() * L_inv;
    prior_prec = 0.5 * (prior_prec + prior_prec.t());
    vec m_d = (gp_beta(0) - gp_beta(1)) * ones_B;
    mat Q = prior_prec;
    Q.diag() += omega;
    mat Lq;
    // Q = prior precision + diag(omega) has a positive margin, so a failed
    // factorisation signals non-finite omega or an ill-formed prior: keep the
    // current logits for this sweep rather than abort the whole fit.
    if(Q.is_finite() && arma::chol(Lq, Q, "lower")) {
      vec rhs = kappa_b + prior_prec * m_d;
      vec d_mean = arma::solve(arma::trimatu(Lq.t()), arma::solve(arma::trimatl(Lq), rhs));
      vec d_new = d_mean + arma::solve(arma::trimatu(Lq.t()), randn<vec>(B));
      vec s_new = (gp_beta(0) + gp_beta(1)) * ones_B + std::sqrt(2.0) * (L * randn<vec>(B));
      eta_logit.col(0) = 0.5 * (s_new + d_new);
      eta_logit.col(1) = 0.5 * (s_new - d_new);
    }
  }

  for(uword k = 0; k < (use_pg ? 0 : K); k++) {

    if(split_level) {
      mat eta_try = eta_logit;
      auto loglik = [&](const vec& col) {
        eta_try.col(k) = col;
        return softmaxLogLik(eta_try, count_bk, N_b_d);
      };
      const uword d = H.n_cols;
      // Exact refresh of theta given eta (generalised least squares with the
      // w covariance), then w = eta - H theta. This is a Gibbs move on the
      // extended (theta, w) target.
      mat A = arma::solve(arma::trimatl(L_w), H);
      mat P = A.t() * A;
      P.diag() += 1.0 / V;
      vec rhs = A.t() * arma::solve(arma::trimatl(L_w), vec(eta_logit.col(k)));
      mat chol_P;
      if(!arma::chol(chol_P, P)) {
        Rcpp::stop("GP split-level update: the level/slope precision is not positive definite (non-finite batch-weight logits or batch_coordinates?)");
      }
      vec theta_k = arma::solve(P, rhs) + arma::solve(arma::trimatu(chol_P), randn<vec>(d));
      vec w = eta_logit.col(k) - H * theta_k;

      // ESS on w (prior N(0, Sigma_w)) holding theta fixed.
      {
        vec nu = L_w * randn<vec>(B);
        vec base = H * theta_k;
        double log_y = loglik(base + w) + std::log(randu());
        double ang = 2.0 * M_PI * randu();
        double ang_min = ang - 2.0 * M_PI, ang_max = ang;
        for(uword shrink = 0; shrink < 200; shrink++) {
          vec w_new = w * std::cos(ang) + nu * std::sin(ang);
          if(loglik(base + w_new) > log_y) { w = w_new; break; }
          if(ang < 0.0) ang_min = ang; else ang_max = ang;
          ang = ang_min + (ang_max - ang_min) * randu();
        }
      }
      // ESS on theta (prior N(0, diag V)) holding w fixed.
      {
        vec nu = arma::sqrt(V) % randn<vec>(d);
        double log_y = loglik(H * theta_k + w) + std::log(randu());
        double ang = 2.0 * M_PI * randu();
        double ang_min = ang - 2.0 * M_PI, ang_max = ang;
        for(uword shrink = 0; shrink < 200; shrink++) {
          vec th_new = theta_k * std::cos(ang) + nu * std::sin(ang);
          if(loglik(H * th_new + w) > log_y) { theta_k = th_new; break; }
          if(ang < 0.0) ang_min = ang; else ang_max = ang;
          ang = ang_min + (ang_max - ang_min) * randu();
        }
      }
      eta_logit.col(k) = H * theta_k + w;
      continue;
    }

    if(gp_use_ess && !predict_mode) {
      // Elliptical slice sampling of class k's logits given the others. The
      // prior is exactly N(gp_beta(k) 1, Sigma), so the acceptance test uses
      // the likelihood alone and there is no step size to tune.
      mat eta_try = eta_logit;
      auto loglik = [&](const vec& col) {
        eta_try.col(k) = col;
        return softmaxLogLik(eta_try, count_bk, N_b_d);
      };
      vec centre = gp_beta(k) * ones_B;
      vec f = eta_logit.col(k) - centre;
      vec nu = L * randn<vec>(B);
      double log_y = loglik(eta_logit.col(k)) + std::log(randu());
      double theta = 2.0 * M_PI * randu();
      double theta_min = theta - 2.0 * M_PI, theta_max = theta;
      for(uword shrink = 0; shrink < 200; shrink++) {
        vec f_new = f * std::cos(theta) + nu * std::sin(theta);
        vec col_new = centre + f_new;
        if(loglik(col_new) > log_y) {
          eta_logit.col(k) = col_new;
          break;
        }
        if(theta < 0.0) theta_min = theta; else theta_max = theta;
        theta = theta_min + (theta_max - theta_min) * randu();
      }
      // If the bracket collapses without acceptance (numerically only), the
      // state stays put, which leaves the target invariant.
      continue;
    }

    current_col = eta_logit.col(k);
    eta_proposed = current_col;
    if(predict_mode) {
      // Every OTHER batch's logits are fixed inputs this draw conditions on
      // (they already reflect all of the original data, via the posterior
      // draw this sweep loop was seeded from) - only predict_batch's own
      // entry is free. Scoring with the SAME joint GP kernel below (which
      // takes the full B-vector) is exactly the correct GP conditional
      // update: the other entries act as fixed conditioning values.
      eta_proposed(predict_batch) += randn() * eta_proposal_window;
    } else {
      // Prior-shaped (preconditioned) random walk: the increment has the GP's
      // own correlation, L z. An isotropic step is hopeless for the smooth,
      // strongly correlated kernels (an integrated Wiener process accepted
      // ~4% of isotropic steps and under-dispersed the prior-only chain),
      // and costs nothing for the rough ones.
      eta_proposed += (L * randn<vec>(B)) * eta_proposal_window;
    }

    mat eta_proposed_mat = eta_logit;
    eta_proposed_mat.col(k) = eta_proposed;

    double proposed_score = softmaxLogLik(eta_proposed_mat, count_bk, N_b_d)
      - 0.5 * arma::dot(arma::solve(L, eta_proposed - gp_beta(k)), arma::solve(L, eta_proposed - gp_beta(k)));
    double current_score = softmaxLogLik(eta_logit, count_bk, N_b_d)
      - 0.5 * arma::dot(arma::solve(L, current_col - gp_beta(k)), arma::solve(L, current_col - gp_beta(k)));

    u = randu();
    acceptance_prob = mhAcceptProb(proposed_score - current_score);

    if(u < acceptance_prob) {
      eta_logit.col(k) = eta_proposed;
      eta_count(k)++;
    }
  }

  if(predict_mode) {
    // gp_beta and the GP hyperparameters are population quantities fixed at
    // the posterior draw's value (see sampler.h) - one new batch must not
    // update them.
    updateSimplexFromLogits();
    return;
  }

  // Exact Gibbs draw of the common shift c (a B-vector added to every
  // class's logits): the likelihood is invariant to it, and given the
  // K GP priors N(gp_beta(k) 1, Sigma) its conditional is Gaussian with
  // mean (1/K) sum_k (gp_beta(k) 1 - eta_.k) and covariance Sigma / K.
  vec shift_mean(B, fill::zeros);
  for(uword k = 0; k < K; k++) {
    shift_mean += gp_beta(k) * ones_B - eta_logit.col(k);
  }
  shift_mean /= (double) K;
  vec shift = shift_mean + (L * randn<vec>(B)) / std::sqrt((double) K);
  for(uword k = 0; k < K; k++) {
    eta_logit.col(k) += shift;
  }

  // Gibbs update gp_beta | eta, gp_cov (conjugate Normal-Normal generalised
  // least squares): eta_.k = beta_k 1 + w, w ~ N(0, gp_cov), with prior
  // beta_k ~ N(0, pp_mu_prior_sd^2), gives posterior precision 1' Sigma^-1 1
  // + 1/pp_mu_prior_sd^2 (the same for every class) and posterior mean
  // (that precision)^-1 * 1' Sigma^-1 eta_.k (Gelman et al., 2013, BDA3,
  // Section 14.8). Constraining the intercepts to sum to zero - the prior
  // restricted to that hyperplane - is done by conditioning the independent
  // posterior draws on their sum, which for equal variances is subtracting
  // their mean.
  if (gp_kernel_type != 0) {
    // Non-stationary kernels hold the diffuse level inside the covariance;
    // there is no separate intercept to update (gp_beta stays 0).
    updateSimplexFromLogits();
    return;
  }
  double precision_beta = arma::dot(L_inv_ones, L_inv_ones) + 1.0 / (pp_mu_prior_sd * pp_mu_prior_sd);
  double post_var_beta = 1.0 / precision_beta;
  vec beta_star(K);
  for(uword k = 0; k < K; k++) {
    vec L_inv_eta = arma::solve(L, eta_logit.col(k));
    double post_mean_beta = post_var_beta * arma::dot(L_inv_ones, L_inv_eta);
    beta_star(k) = post_mean_beta + randn() * std::sqrt(post_var_beta);
  }
  gp_beta = beta_star - arma::mean(beta_star);

  updateSimplexFromLogits();
};

// One sweep of the partial-pooling (exchangeable) batch-weight update:
// eta_{b,k} | mu_k, tau2_k ~ N(mu_k, tau2_k) independently over batches b
// and classes k (mu = (mu_1..mu_K) constrained to sum to zero, tau2_k
// InvGamma) - no assumed order or distance between batches, in contrast to
// updateGPWeights(), and the same prior for every class, so the model is
// exchangeable over classes. eta_b is updated by scalar Metropolis-Hastings
// steps (the multinomial-logit likelihood isn't conjugate to anything), then
// the per-batch common shift the likelihood cannot see by an exact Gibbs
// step, then mu and tau2 by exact Gibbs steps (Gelman & Hill, 2007, ch. 12).
void sampler::updatePartialPoolingWeights() {

  mat count_bk = computeBatchClassCounts();
  vec N_b_d = conv_to<vec>::from(N_b_weights);

  // The likelihood (multinomial counts) and the exchangeable prior both
  // factorise over batches, so each batch's entries are updated by their own
  // scalar Metropolis steps, holding every other batch and class fixed. A
  // single joint block random walk (as the GP update must use, since its
  // prior correlates the batches) has an acceptance rate that falls with B
  // and forces a tiny window on every batch to suit the worst one. When
  // predicting a new batch only predict_batch's own entries are free; every
  // other batch's logits stay at the fixed posterior-draw value this sweep
  // loop was seeded with.
  const uword b_first = predict_mode ? predict_batch : 0;
  const uword b_last = predict_mode ? predict_batch + 1 : B;

  for(uword b = b_first; b < b_last; b++) {
    for(uword k = 0; k < K; k++) {
      double current_eta = eta_logit(b, k);
      double current_lse = logSumExpRow(eta_logit, b);
      double proposed_eta = current_eta + randn() * eta_proposal_window;

      eta_logit(b, k) = proposed_eta;
      double proposed_lse = logSumExpRow(eta_logit, b);

      double log_ratio = count_bk(b, k) * (proposed_eta - current_eta)
        - N_b_d(b) * (proposed_lse - current_lse)
        - 0.5 * (std::pow(proposed_eta - pp_mu(k), 2.0) - std::pow(current_eta - pp_mu(k), 2.0)) / pp_tau2(k);

      double u = randu();
      if(u < mhAcceptProb(log_ratio)) {
        eta_count(k)++;
      } else {
        eta_logit(b, k) = current_eta;
      }
    }

    // Exact Gibbs draw of batch b's common shift c: softmax is invariant to
    // it, and given eta_bk + c ~ N(mu_k, tau2_k) its conditional is Gaussian
    // with precision sum_k 1 / tau2_k.
    double shift_precision = arma::accu(1.0 / pp_tau2);
    double shift_mean = arma::accu((pp_mu - eta_logit.row(b).t()) / pp_tau2) / shift_precision;
    double shift = shift_mean + randn() / std::sqrt(shift_precision);
    eta_logit.row(b) += shift;
  }

  if(predict_mode) {
    // pp_mu/pp_tau2 are population hyperparameters fixed at the posterior
    // draw's value (see sampler.h) - one new batch must not update them.
    updateSimplexFromLogits();
    return;
  }

  // Gibbs update mu | eta, tau2 with prior mu ~ N(0, pp_mu_prior_sd^2 I)
  // restricted to sum(mu) = 0. The posterior is the independent Normal
  // (per-class precision 1/sd^2 + B/tau2_k) restricted to that hyperplane,
  // i.e. the unconstrained draw conditioned on its sum being zero.
  double prior_precision = 1.0 / (pp_mu_prior_sd * pp_mu_prior_sd);
  vec post_var(K), mu_star(K);
  for(uword k = 0; k < K; k++) {
    double post_precision = prior_precision + (double) B / pp_tau2(k);
    post_var(k) = 1.0 / post_precision;
    double post_mean = post_var(k) * (arma::accu(eta_logit.col(k)) / pp_tau2(k));
    mu_star(k) = post_mean + randn() * std::sqrt(post_var(k));
  }
  pp_mu = mu_star - post_var * (arma::accu(mu_star) / arma::accu(post_var));

  // Gibbs update tau2_k | eta_.k, mu_k (conjugate InverseGamma), per class.
  for(uword k = 0; k < K; k++) {
    double sum_sq = arma::accu(arma::square(eta_logit.col(k) - pp_mu(k)));
    pp_tau2(k) = rInvGamma(pp_tau2_prior_shape + 0.5 * (double) B, pp_tau2_prior_rate + 0.5 * sum_sq);
  }

  updateSimplexFromLogits();
};

// Builds a Matern-3/2 GP covariance matrix and its LOWER-triangular
// Cholesky factor for a candidate (tau2, length_scale) pair, escalating
// the diagonal jitter geometrically from a tau2-scaled starting point
// until chol() succeeds - the modern standard safeguard for a covariance
// matrix whose conditioning depends on the (here, potentially very
// irregular) input locations, not just on tau2/length_scale in isolation
// (GPyTorch's/GPflow's escalating default jitter; Gardner, Pleiss, Bindel,
// Weinberger & Wilson, 2018, "GPyTorch," NeurIPS). A single fixed
// proportion of tau2 (this package's first attempt at this fix) is not
// safe for every batch_coordinates configuration: verified directly to
// still leave a condition number of ~1.75e4 for a realistic set of 10
// irregularly-spaced batches whose closest pair is far closer together
// than its farthest. Deliberately factorises via chol(), not inv_sympd():
// every consumer (updateGPWeights() and the whitening step in
// gpHyperparameterMetropolis() below) only ever needs a triangular solve
// against this factor, never the covariance's explicit inverse - see
// updateGPWeights() for why that is the numerically-preferred approach.
void sampler::buildWellConditionedGPChol(
  double tau2, double length_scale,
  arma::mat& cov, arma::mat& chol_factor, double& jitter_used
) {
  // The tau2-proportional jitter suits a marginal variance (Matern); for the
  // non-stationary kernels tau2 is an innovation variance and can be in the
  // thousands, where a proportional jitter would add visible white noise.
  double jitter = (gp_kernel_type == 0) ? std::max(1e-6, tau2 * 1e-4) : 1e-6;
  const uword max_attempts = 12; // 1e-4 * 10^12 saturates long before this

  for (uword attempt = 0; attempt < max_attempts; attempt++) {
    cov = gpKernelMatrix(batch_coordinates, gp_kernel_type, tau2, length_scale, jitter, gp_level_var, gp_slope_var);
    if (arma::chol(chol_factor, cov, "lower")) {
      jitter_used = jitter;
      return;
    }
    jitter *= 10.0;
  }

  // Every escalation attempt failed (only possible with a pathological
  // batch_coordinates input, e.g. hundreds of exactly-duplicated
  // timestamps) - fall back to the final, most-regularised attempt's
  // covariance and accept whatever chol() manages rather than leaving
  // chol_factor stale/uninitialised; a covariance this heavily jittered is
  // already so close to jitter * I that chol() succeeding is not actually
  // in doubt in practice.
  jitter_used = jitter / 10.0;
  cov = gpKernelMatrix(batch_coordinates, gp_kernel_type, tau2, length_scale, jitter_used, gp_level_var, gp_slope_var);
  if(!arma::chol(chol_factor, cov, "lower")) {
    Rcpp::stop("buildWellConditionedGPChol: the GP covariance is not positive definite even with heavy jitter (check batch_coordinates for duplicates or non-finite values)");
  }
};

// Metropolis-Hastings update for the GP marginal variance (tau2) and
// length scale, proposed jointly as a symmetric random walk on their logs
// (keeps both strictly positive), together with a matching update to
// eta_logit via a NON-CENTRED/WHITENED reparameterisation used for this step
// only (the rest of the sampler stays in the ordinary "centred" eta_logit
// representation - see updateGPWeights()).
//
// Why: proposing new hyperparameters while eta_logit stays rigidly fixed
// (this function's previous approach, and the textbook-obvious one) directly
// couples the acceptance ratio to how "surprised" the CURRENT eta_logit is
// under the new covariance - the classic Neal's-funnel pathology of jointly
// modelling a hierarchical variance/length-scale parameter and the latent
// values it governs in their natural, entangled form (Neal, 2003, "Slice
// sampling," Annals of Statistics, Section 8.1; Papaspiliopoulos, Roberts &
// Skold, 2007, "A general framework for the parametrization of hierarchical
// models," Statistical Science; Betancourt & Girolami, 2015, "Hamiltonian
// Monte Carlo for Hierarchical Models"). Betancourt (2020, "Robust Gaussian
// Process Modeling," Stan case study) demonstrates the same pathology for a
// GP's length-scale specifically, and its standard fix: work instead with
// the ancillary, hyperparameter-FREE quantity z = L_current^-1 (eta - beta)
// (a triangular solve, not an inversion), propose new hyperparameters, then
// re-map the SAME z through the PROPOSED covariance's Cholesky factor to get
// the eta a well-behaved joint move implies. z's own N(0, I) prior density
// is identical before and after (z itself never changed, only what it maps
// to), so it cancels exactly and never needs to be evaluated at all - the
// acceptance ratio is left with only the (data) likelihood difference
// between the current and implied eta, plus the ordinary priors on
// tau2/length_scale themselves. This is also why gpHyperparameterLogKernel()
// - which evaluated a GP prior density under two different covariance
// matrices directly, needing their log-determinants - no longer exists:
// centring the comparison on the data likelihood instead removes the need
// for it, and for gp_cov_inv, entirely.
double sampler::gpTau2LogPrior(double tau2) const {
  if (gp_tau_pc_rate > 0.0) {
    // tau ~ Exp(rate)  =>  density of tau2 = rate * exp(-rate * tau) / (2 tau)
    double tau = std::sqrt(tau2);
    return std::log(gp_tau_pc_rate) - gp_tau_pc_rate * tau - std::log(2.0 * tau);
  }
  return invGammaLogLikelihood(tau2, gp_tau2_prior_shape, gp_tau2_prior_rate);
}

void sampler::gpHyperparameterMetropolis() {

  mat count_bk = computeBatchClassCounts();
  vec N_b_d = conv_to<vec>::from(N_b_weights);

  double log_tau2_current = std::log(gp_tau2),
    log_length_scale_current = std::log(gp_length_scale);

  double log_tau2_proposed = log_tau2_current + randn() * gp_hyperparameter_proposal_window,
    log_length_scale_proposed = log_length_scale_current;
  if (gp_kernel_type == 0) {
    log_length_scale_proposed += randn() * gp_hyperparameter_proposal_window;
  }

  double tau2_proposed = std::exp(log_tau2_proposed),
    length_scale_proposed = std::exp(log_length_scale_proposed);

  // buildWellConditionedGPChol() re-derives whatever jitter this particular
  // (tau2, length_scale) pair actually needs (see its own documentation) -
  // simply tracking the previous jitter, as an earlier version of this
  // function did, is not sufficient on its own, since escalation is
  // driven by the *matrix's* conditioning, which depends on length_scale
  // and batch_coordinates too, not tau2 alone.
  mat gp_cov_proposed, gp_chol_proposed;
  double jitter_proposed = 0.0;
  buildWellConditionedGPChol(tau2_proposed, length_scale_proposed, gp_cov_proposed, gp_chol_proposed, jitter_proposed);

  mat L_current = arma::trimatl(gp_chol);
  mat L_proposed = arma::trimatl(gp_chol_proposed);
  mat eta_implied(B, K);
  for (uword k = 0; k < K; k++) {
    vec z_k = arma::solve(L_current, eta_logit.col(k) - gp_beta(k));
    eta_implied.col(k) = gp_beta(k) + L_proposed * z_k;
  }

  double log_lik_current = softmaxLogLik(eta_logit, count_bk, N_b_d);
  double log_lik_implied = softmaxLogLik(eta_implied, count_bk, N_b_d);

  // Both tau2 and length_scale now have Inverse-Gamma priors expressed
  // directly in their own (original, not log-) scale, so sampling either
  // via a symmetric walk on its log needs the usual explicit
  // change-of-variables Jacobian (+log(proposed value)) in the acceptance
  // ratio - length_scale's prior switched from a log-normal (which built
  // the Jacobian into the density term itself, needing none added
  // separately - see the earlier version of this function) to Inverse-
  // Gamma specifically for its far-faster-decaying right tail; see the
  // header for why that tail behaviour is what actually matters here.
  double proposed_score = log_lik_implied
    + gpTau2LogPrior(tau2_proposed)
    + invGammaLogLikelihood(length_scale_proposed, gp_length_scale_prior_shape, gp_length_scale_prior_rate)
    + log_tau2_proposed + log_length_scale_proposed;

  double current_score = log_lik_current
    + gpTau2LogPrior(gp_tau2)
    + invGammaLogLikelihood(gp_length_scale, gp_length_scale_prior_shape, gp_length_scale_prior_rate)
    + log_tau2_current + log_length_scale_current;

  double u = randu();
  double acceptance_prob = mhAcceptProb(proposed_score - current_score);

  if(u < acceptance_prob) {
    gp_tau2 = tau2_proposed;
    gp_length_scale = length_scale_proposed;
    gp_jitter = jitter_proposed;
    gp_cov = gp_cov_proposed;
    gp_chol = gp_chol_proposed;
    eta_logit = eta_implied; // eta moves together with the hyperparameters - the whole point
    updateSimplexFromLogits(); // w_batch must reflect the now-changed eta_logit
    gp_hyperparameter_count++;
  }
};

void sampler::calcBIC() {
  BIC = 2 * observed_likelihood
    - (n_param_cluster * K_occ + n_param_batch * B + structuralExtraBICParams()) * std::log(N);
}
