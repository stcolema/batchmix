# batchmix 3.0.0

## Starting values from the labelled items (20261214)

* New `batchmixControl()` setting `initialise_from_labels`, `TRUE` by default, for types MVN, MVT and
  MVN_LKJ. Each chain now starts the class means and covariances near the labelled items' moments instead
  of at draws from the prior. Before, the first sweep reallocated every unlabelled item from prior-drawn
  parameters, so `initial_labels` for unlabelled items had no effect on the start, and chains could settle in
  a local mode far worse than the main one that updating one item at a time cannot leave. In a semi-synthetic
  two-class example (120 labelled, 2,100 unlabelled items) all four chains settled in such a mode, with
  prevalence 0.84 against a true 0.10 and an observed log-likelihood about 1,200 below the main mode, and
  passed R-hat and ESS checks. The centres are each class's sample mean and its sample covariance shrunk
  towards the pooled within-class covariance (pseudo-count P + 1). Each chain draws its own start around them,
  with spread set by the class's number of labelled items capped at 50, so chains start apart and a class with
  few labels, as under very unbalanced labels, is not started as if its moments were known. Means are set only
  if every class has a labelled item. Starting values passed by the user take precedence, fits without
  labelled items are unchanged, and the fit records which were set as `initialised_from_labels` (absent if neither). Fixed-seed
  output of semi-supervised fits changes; `batchmixControl(initialise_from_labels = FALSE)` reproduces
  earlier fits.

## Labelled items chosen by class (20261213)

* New argument `labels_inform_weights` for `runBatchMix()`, `fitBatchMix()` and
  `batchSemiSupervisedMixtureModel()`, all types. By default (`TRUE`) labelled items count towards the class
  proportions, global or batch-specific, which is right when they are a random subset of their batch. When
  they were chosen because of their class, such as control samples added to every batch, their share of a
  batch says nothing about the class mix of the other items, and counting them pulls the proportions
  towards their class. With `FALSE` they enter only through `p(x | class)`: the proportions are updated from
  the unlabelled items' allocations and describe those items, and the observed log-likelihood drops the
  labelled items' log-weight terms. A batch with no unlabelled items has its proportions from the prior
  alone. With no labelled items the two settings give identical fits. `continueChain()` keeps the setting;
  `predictNewBatch()` needs no change, since the new batch has no labelled items. `pointwiseLogLik()` follows the
  same rule for labelled items, so its row sums still equal the recorded observed log-likelihood.

## Fixed reference for the empirical-Bayes prior (20261213)

* New argument `prior_reference = list(location, covariance)` for `runBatchMix()`, `fitBatchMix()` and
  `batchSemiSupervisedMixtureModel()`, MVN and MVT only. The cluster-mean prior centre, the inverse-Wishart
  scale and the batch-shift scale `delta^2` are normally derived from `colMeans(X)` and `cov(X)`; with this
  argument they are derived, by the same formulas, from the reference instead, so the prior no longer
  depends on the data. It exists for simulation-based calibration, which needs data simulated under a fixed
  prior to be fitted under that same prior. Fits without it are unchanged. `continueChain()` keeps the
  reference; `predictNewBatch()` refuses fits made with it, because it re-derives `delta^2` from the
  training data.

## Batch-shift scale and offset mixing (20261209)

Predictions for a new batch were too wide and their point estimates poorly located. There were two causes.

* **Slow mixing of a non-identified offset.** The likelihood depends on `mu_k + m_b` only, so a common
  translation of the class means against the batch shifts is located by the priors alone. The one-at-a-time
  updates explore it very slowly: on three simulated datasets, an effective sample size of 2 to 5 in 500 saved
  draws for a class mean and a shift, and 2 to 79 for `lambda_2`. `batchmixControl(translate_locations = TRUE)`,
  now the default, adds an exact Gibbs draw of that translation each sweep (Liu & Sabatti, 2000, Biometrika
  87(2)); with it the same effective sample sizes were 300 to 580. It leaves the posterior unchanged and has
  nothing to tune, but it changes fixed-seed output: `translate_locations = FALSE` reproduces earlier fits
  exactly (the golden fixtures check this). Fits made before this change continue (`continueChain()`) without
  the move. Expect more spread across draws in the class means, the batch shifts and `batch_corrected_data`
  taken one at a time: each moves with the translation, and earlier fits under-explored it. `mu_k + m_b` and
  the allocations are unaffected.
* **A prior floor on the shift scale.** The default `lambda_2 ~ InvGamma(3, 1)` gives `P(lambda < 0.2)` of
  about 5e-9. It is also scaled by `delta^2`, the marginal variance of `X`, which includes the separation
  between classes. So it rules out batch effects that are small relative to the data's spread.
  `runBatchMix(shift_sd_prior_scale = s)` (opt-in; MVN-based types only) replaces it with
  `lambda ~ half-normal(0, s)`. With this prior `lambda` is drawn with the shifts integrated out and the shifts
  are then drawn exactly; updating them one at a time collapsed `lambda_2` towards zero (to 1e-155 in one fit).
  `predictNewBatch(X_new = )` draws the new batch's shift exactly too. An earlier version used a random-walk
  window that the fit never adapted under this prior, and missed the shift by 3.6 to 26 units in two test
  settings.
* In a simulation (`inst/experiments/structured_priors_width_20261209_1243.R`), the model was fitted to seven
  batches and the class locations in the eighth predicted, over 40 datasets per setting. Without batch
  covariates in the model:
  * The translation move lowered the RMSE of those predictions from 1.27 to 1.02 when batch shifts were
    exchangeable, and from 1.72 to 1.41 when they followed unmodelled batch-level structure (paired SE about
    0.1). Coverage of 90% intervals was 0.96 and 0.93.
  * Adding the half-normal prior (scale 0.5) on top changed RMSE little and narrowed the intervals (width 4.3 to
    3.7, and 5.2 to 4.9), with coverage 0.87 and 0.89 against nominal 0.90 (SE about 0.03). Scales 0.25 and 1
    gave similar results. With seven training batches the scale matters little; with two or three it will
    matter more. This is why the prior is opt-in.
  * See `structured_priors_review_20261209_1256.md` for the full review and
    `structured_priors_audit_20261209_2002.md` for the independent audit that followed.
* The Geweke drivers take the new options. `geweke_sep.cpp` had gone stale (it used the removed `mu_0` and
  did not build); it builds again.

## Batch covariates and class hierarchy: tried and moved out (20261209)

* **Batch covariates (`batch_info`)** were added as a regression for the prior centre of each batch's shift,
  then moved to the `claude/batch-covariates` branch as experimental. They helped when the covariates really
  drove the shifts (in the simulation above, RMSE 0.28 against 1.41 without them in the same setting). But under
  misspecification 90% coverage fell to 0.76 to 0.85, and a covariate confounded with class composition can
  absorb within-class biology, which no code change can fix. The design is also rank-deficient by construction,
  and independent covariate scales let the prior batch-effect variance grow with each covariate added.
* **A class-hierarchy prior on the class means** (`class_hierarchy`, with `hierarchy_share_scales`) was added
  and then removed. In the audit's simulation the true tree changed RMSE by -0.011 (SE 0.038) and a wrong tree
  by +0.315 (SE 0.084), relative to no hierarchy. That test had little headroom, so it is weak evidence against
  the idea, but there was no evidence for it.
* See `structured_priors_audit_20261209_2002.md` for both.

## Numerics and memory review (20261208)

* **Result size:** a fit no longer stores `cov_comb` (P x P*K*B per saved draw; it dominated the result once
  P*K*B exceeded N) and stores `latent_data` only when some entry is imputed, censored or binary (otherwise it
  duplicated `X`). The cluster-by-batch covariance is the cluster covariance with its diagonal multiplied by the
  batch scale, and is rebuilt on demand from `covariance` and `batch_scale` (identical to the old stored values;
  `pointwiseLogLik()`, the predictive checks and `processMCMCChain()` use it). `cov_comb_est` is unchanged. Code
  that read `fit$cov_comb` or `fit$latent_data` of a complete-data MVN/MVT fit must compute them instead.
* **Hangs and silent corruption removed:** the Polya-gamma and truncated-normal rejection samplers now stop with
  an error for non-finite inputs and cap their loops (they could loop forever); a NaN Metropolis log-ratio is now
  rejected (`min(1, exp(NaN))` accepted it); a numerically singular covariance proposal is rejected rather than
  aborting the fit; an item whose components all have a non-finite log-likelihood is reported instead of being
  silently labelled 0; the MVT degrees-of-freedom proposal rejects degenerate draws.
* **Input checks:** constant or numerically collinear columns of `X` now give a clear error (they previously
  aborted with an `iwishrnd` message), and `MVN_MIXED` rejects infinite entries.
* **Speed:** `minVI()` caps `max.k` at the largest number of clusters occupied in any draw when `cls.draw` is
  given (the N/4 default made the unsupervised point estimate roughly O(N^3)); `createSimilarityMat()` makes no
  per-pair temporaries; `processMCMCChain()` takes draw-wise medians in C++.
* Golden fixtures were regenerated for the removed fields only; every other element is bit-identical.

## Vignettes

* All four vignettes are rewritten around a realistic simulated design each, with learning aims up front, the
  simulation code in an appendix, inline numbers taken from the fit, and colour-blind-safe (Okabe-Ito) figures.
  * `batchmix_workflow` follows the Bayesian workflow end to end: prior predictive check, convergence (and
    continuing chains that have not converged), what the data identify (batch-shift contrasts, not levels),
    posterior predictive checks by batch, calibration of allocation probabilities, prior sensitivity, and
    comparison with the global weight prior using `loo`.
  * `batch_weight_priors` compares the three weight priors on data whose class prevalence drifts over time,
    reports that the Gaussian-process prior has not converged at the run length used, and checks the weights with
    a predictive check on an observable proportion.
  * `covariance_models` covers choosing the number of clusters (overfitted mixture, BICM, `loo`), heavy tails
    (`MVT` against `MVN`) and correlations (`MVN_LKJ`), and shows that only within-batch covariances are
    identified: the batch-free correlations and the spread of the batch-corrected data depend on the prior on
    the batch scales.
  * `probit_missing_censored` uses binary calls, a detection limit and missing entries together, reports
    correlations with posterior intervals, and shows the bias from treating censored values as observed.
* The table of names shared with `mdir` has moved from `batchmix_workflow` to the README.

## New

* Documentation for `pp_mu_prior_sd`: a simulation over 2 to 4 true clusters and `K_max` of 5, 8 and 12
  (`inst/experiments/partial_pooling_overfit_20261207_0600.R`) found that surplus components stay mostly empty at
  the default 10 and at 5, and that values of 2.5 or below stop emptying them. The default is unchanged. Under
  `"gp"` the same number is also the sd of the Matern intercepts and of the `rw1`/`rw2` level and slope.
* Kernel comparison (`inst/experiments/gp_kernel_paired_20261207_0700.R`; known labels, sampled hyperparameters,
  interpolation only): `matern32` had lower error in the proportions than `rw1` in all six scenario cells (4% to
  42%, paired SEs below 0.001). The default kernel stays `"rw1"` because forecasting beyond the data and fits with
  fixed hyperparameters were not compared; the vignette no longer claims `rw1` suits epidemics better.
* `kappa`, the prior precision multiplier of the cluster means (`mu_k | cov_k ~ N(xi, cov_k / kappa)`), is now an
  argument of `fitBatchMix()`/`runBatchMix()` and `simulatePriorPredictive()` (default 0.01, as before). It is recorded
  on the fit only when non-default.
* `pointwiseLogLik()` now supports `type = "MVN_MIXED"`, so `loo` and `waic` work there. Binary and censored entries
  contribute the conditional probability of the region they define under the latent normal (a normal probability for
  one entry, `mvtnorm::pmvnorm()` for two or more; `mvtnorm` moves to Suggests). Checked by identities (the outcome
  probabilities sum to one, agreement with the normal density when nothing is binary or censored); not checked against
  an independent implementation of the sampler's likelihood.
* `batchmixControl(gp_sampler = "pg")`, and the new default `"auto"` (Pólya-gamma when `K_max = 2`, ESS otherwise),
  updates the K = 2 GP logit difference exactly given Pólya-gamma auxiliary variables (Polson, Scott and Windle,
  2013). Median minimum bulk ESS of the batch proportions (epidemic truth, 12 batches, labels known, 6000 draws):
  324, 522 and 613 against 54, 42 and 11 for ESS with `matern32`, `rw1`, `rw2`
  (`inst/experiments/gp_pg_mixing_20261207_0800.R`). Checked by the Pólya-gamma moments, an exact two-batch posterior
  and SBC; SBC gave the same rank patterns as ESS on identical data, including some small p-values at 100 items per
  batch that fresh data did not reproduce for the hyperparameters. GP fits with `K_max = 2` change at a fixed seed.
* `gp_sd_prior = "pc"` (with `gp_sd_upper`) in `fitBatchMix()`/`runBatchMix()` puts a penalised-complexity prior
  (Simpson et al., 2017), an exponential prior on the GP standard deviation with its base model at zero, in place of
  the default Inverse-Gamma prior on the variance. With no batch effect and 80 items per batch it roughly halved the
  RMSE of the `rw1` proportions in simulation (0.040 to 0.019; `inst/experiments/gp_pc_prior_recovery_20261207_0430.R`)
  and gave similar results to the default when the batch effect was real. SBC showed no clear miscalibration. The
  Inverse-Gamma prior remains the default.
* `batchmixControl(gp_sampler)` (default `"ess"`) updates the Gaussian-process batch-weight logits by elliptical slice
  sampling (Murray, Adams and MacKay, 2010) instead of the block random walk, and is now the default (`gp_sampler = "rw"` restores the old update; a GP fit made before this change continues with the random walk). Fixed-seed output of GP fits therefore changes, and the GP golden fixtures were regenerated. On a
  benchmark with labels held fixed (`inst/experiments/gp_ess_benchmark_v3_20261206_2231.R`, 18 settings, 3 seeds)
  ESS had the higher median effective sample size per second in 17 settings, by a median factor of about 3 for the
  Matern and `rw1` kernels and 1.5 for `rw2`. It has no step size, so `eta_proposal_window` is not tuned or used. For `rw1`/`rw2` the diffuse level and slope are updated separately from the rest of the process (`inst/experiments/gp_split_level_mixing_20261207_0300.R`: `rw1` minimum bulk ESS of the batch proportions 6 to 37, `rw2` unchanged); simulation-based calibration passes for both kernels (`gp_sbc3_20261207_0320.R`).

## Fixes

* `plotLikelihoods()` gains `burn`, which drops the burn-in iterations so the y-axis shows the variation that
  matters for judging mixing (`+ xlim()` hid them but kept their range).
* `collectAcceptanceRates()` (and so `plotAcceptanceRates()`) reported a `gp_hyperparameter` rate of 0 for every
  fit with batch-specific weights. It now reports the rate only when the Gaussian-process hyperparameters were
  sampled.

## Fixes from a second adversarial review: prediction and continuation

See `inst/experiments/adversarial_review_20261205_1540.md` (H1-H3, M1, M2, M4-M8, L1-L12).
Regression tests are in `tests/testthat/test-review-20261205.R`.

* **`continueChain()` and `continueChains()` could continue a different model, or
  freeze it.**
  * `MVN_LKJ`: only the covariance was restored, while the correlation matrix and
    standard deviations that the sampler actually moves kept their prior draws. In one
    example the continued covariance never changed in 300 saved draws (acceptance 0). A
    supplied `initial_class_covariance` is now decomposed into both.
  * `MVN_MIXED`: `column_type`, `censor_code` and `eta` were not passed on, so binary
    columns were refitted as Gaussian, censored bounds as exact values, and `eta` reset
    to 1. The fit now stores `column_type` and `censor_code`, and the `MVN_MIXED`
    sampler now accepts initial values (it silently ignored `initial_class_means` and
    the other `initial_*` arguments before).
  * When the last draw left component 0 empty, the labels were renumbered while the
    parameters kept their order, so labels and parameters no longer matched; a gap
    elsewhere stopped the run. Labels are now passed as component indices.
  * `lambda_2` stopped being sampled: the fit records `m_scale = 0.01` when `lambda_2`
    is sampled, and `continueChain()` read that back as a fixed value. This affected
    every continuation with the default `m_scale = NULL`.
  * Resuming at the last `rho` with the original `theta` changed the prior mean of the
    batch scale (0.5 became 0.74 in one example); `theta` now moves with `rho`.
  * The tuned covariance window was replaced by the original one, and the `MVN_LKJ`
    correlation and standard-deviation windows by the defaults. The batch-weight logits
    and their hyperparameters, the interaction term and `lambda_2` restarted from their
    initial values. All now resume from the last saved draw.
  * `K_max = 1` or `P = 1` failed. Every trace, including `pp_mu`, `pp_tau2`, `gp_beta`
    and `latent_data`, is now joined along its draw axis, and every acceptance rate is
    averaged over the two segments.
* **`predictNewBatch(X_new = ...)` proposed the new batch's scale with the reciprocal of
  the tuned window.** The window came back from C++ on its internal scale and was
  inverted before being passed straight back to C++. With 300 items per training batch
  the new batch's scale often never moved within a composition draw. Fits without a
  tuned window had the opposite error.
* **`predictNewBatch()` drew the new batch's scale above 1 on `MVN_MIXED` binary
  columns**, where the model fixes it at 1. `column_type` and `censor_code` are now taken
  from the fit when not supplied.

* **`calcBICM()` now computes the BICM of Raftery et al. (2007).** It returned the BIC
  at the best retained draw, attributed to that paper, but their BICM is
  `2 * l_max - d * log(N)` with `l_max` and `d` estimated from the mean and variance of
  the retained log-likelihoods (`l_max = mean + var`, `d = 2 * var`; their eq. 18). They
  warn that the largest sampled log-likelihood can fall well short of `l_max`. The
  log-likelihood is now the label-marginalised `observed_likelihood` trace rather than
  the complete-data likelihood inside `BIC`, and the effective number of parameters is
  estimated rather than counted. The value is returned with attributes `l_max` and
  `d_eff`. Values differ from earlier versions; re-run any model comparison.
* **`plotPredictiveCheck(censor_code = )` compared a truncated sample with untruncated
  replicates.** Censored cells were dropped from the data but not from the replicates;
  with data simulated from the replicating model and left-censored at -0.5, the mean
  check gave a p-value of 0. Both sides are now censored at common limits (the largest
  left bound and smallest right bound in the column), which is exact for every censored
  cell, and missing cells are dropped from both.
* **`relabelChain()` could swap a labelled class with another component**, although its
  documentation said such components were never moved: the assignment ran over all
  components, and the overlap of unlabelled items could outweigh the labelled ones.
  Fits now record `fixed`, and components holding a labelled item are held in place;
  the assignment is solved over the others. `processMCMCChain()` and `calcAllocProb()`
  use this. Fits from earlier versions have no `fixed`, so for them nothing changes.
* **`runBatchMix()`, `fitBatchMix()` and `simulatePriorPredictive()` now default to
  `alpha = 1 / K_max`**, as `batchSemiSupervisedMixtureModel()` already did. Their
  default was `alpha = 1`, which reached the sampler; it matters under
  `batch_weight_prior = "global"`, including every single-batch fit. With 3 true
  clusters and `K_max = 8` about 7.3 components stayed occupied under `alpha = 1`
  against 4.1 under `1 / K_max`. `1 / K_max` is the finite approximation to a Dirichlet
  process with concentration 1 (Ishwaran & Zarepour, 2002) and the prior mean that
  Malsiner-Walli, Fruhwirth-Schnatter & Grun (2016) use for sparse finite mixtures; see
  `?runBatchMix`. Single-batch fits that relied on the old default will differ.

* **Burn-in.** `assessConvergence()`, `calcBICM()`, `as_draws()` and `pointwiseLogLik()`
  now default to half the chain or the adaptation period `n_burn` of an auto-tuned chain,
  whichever is longer; draws taken while the proposals were adapting do not come from one
  fixed Markov kernel. They, and `simulatePosteriorPredictive()`, also dropped
  `ceiling(burn / thin)` saved draws where `processMCMCChain()` drops `floor(burn / thin)`
  (the sampler saves draw j at iteration j * thin), so with a burn-in that is not a
  multiple of `thin` the diagnostics and the point estimates used different draws. All
  now drop `floor(burn / thin)`.
* `simulatePosteriorPredictive()` gave "subscript out of bounds" when the burn-in left no
  draws, and with exactly one retained draw it sampled from draws 1 to that draw's index.
* The folded (tail) Rhat used the median of the split chains, which drops the middle
  draw when the chain length is odd; it now folds about the median of all draws before
  splitting, as `posterior` does. The reported Rhat changes only for odd chain lengths.
  For split chains shorter than 6 draws the ESS still differs from `posterior` (the
  number of draws here, half of it there).
* `predictFromMultipleChains()` averaged allocation probabilities over chains that were
  each relabelled to their own last draw, so unanchored components could be mixed
  between chains. Chains are now aligned to the first before pooling the samples,
  weights and allocation probabilities. For unsupervised fits `allocation_probability`
  was a matrix of zeros; it is now absent.
* `processMCMCChain()` left `latent_data` untrimmed, and `relabelChain()` did not permute
  `pp_mu`, `pp_tau2`, `gp_beta` and `eta_logit` with the other cluster-indexed draws.
* An explicit `gp_length_scale = 1` with `gp_kernel = "matern32"` was replaced by the mode
  of the calibrated prior, because 1 was the "not supplied" default. The default is now
  `NULL`, and a given value is used as it is.
* `initial_batch_scale` at or below 1 (outside the support of the batch scale), and more
  distinct `initial_labels` than `K_max`, now stop with a clear message instead of failing
  inside the sampler. All eleven proposal windows are now checked to be positive (five
  were), in `batchmixControl()` and in the sampler entry point.
* Tests: the censoring check of `plotPredictiveCheck()` now inspects the function's
  output; the agreement test with `posterior` compares the bulk and tail Rhat separately
  and includes odd and very short chains; burn-ins that are not a multiple of `thin` are
  tested.

## Internal clean-up before the driver refactor

* Removed unused code: the C++ helpers `rBeta()`, `metropolisAcceptanceStep()`,
  `acceptProposal()`, `sampleMean()`, `calcSampleCov()` and `squaredExponentialKernel()`;
  the pivot-parameterised `multinomialLogitLogLik()` and `multinomialLogitGPLogKernel()`,
  which comments cited as the live GP kernel although `updateGPWeights()` has used a
  softmax likelihood since the reference class was dropped; the diagnostic
  `diagRSigmaOnlyChain2()`; unused or shadowed class members; and an `"MSN"` branch
  of `collectAcceptanceRates()` for a model type that no longer exists. None was
  exported. Output is unchanged: every golden fixture is bit-identical.
* `getSampledBatchShift()`, `getSampledBatchScale()` and `getSampledClusterMeans()`
  share one implementation. Their `name` column was built by sorting the pasted indices
  numerically, which put names out of column order once there were 10 or more features
  and gave duplicate names when both indices reached 10 (batch 1, feature 11 and batch
  11, feature 1 were both `"111"`). The `Dimension`, `Batch` and `Cluster` columns, which
  the plotting functions use, were always right. Names are unchanged below 10; from 10
  the indices are separated by `"_"`.
* The BIC is computed once, in the base sampler, from per-component and per-batch
  parameter counts that each model sets in its constructor. Four near-identical
  `calcBIC()` methods and the members that shadowed the counts are gone; the values
  are unchanged.
* The batch-scale update of `MVN` and `MVT` rejects a proposal whose covariance fails to
  invert, as `MVN_LKJ` and `MVN_MIXED` already did, instead of stopping the chain with
  an error.
* A C++ unit test of `sampleMPrior()` looped forever when `test-cpp.R` ran in a fresh R
  session: it drew random numbers without loading R's RNG state, which is all zeros
  until first use, so `randn()` never left its rejection loop. Earlier test files had
  always seeded the RNG first. The test now loads the state with `Rcpp::RNGScope`.
* The four MCMC drivers (`sampleSemisupervisedMVN()`, `...MVT()`, `...MVNSeparationStrategy()`
  and `...MVNMixed()`) run one templated chain (`src/semisupervisedChain.h`); each keeps
  only its own sampler, the covariance proposal windows it adapts and the draws only it
  records. The settings common to all four reach C++ as one named list, read by name,
  rather than as 22 positional arguments repeated in each signature. Draws are
  bit-identical. The elements of the returned fit are now in the same order for every
  model type, so `names(fit)` lists them in a different order than before; nothing in the
  package indexes the fit by position. The golden tests compare fits element by element,
  by name.
* The four new-batch predictors (`predictNewBatchMVN()` and its MVT, LKJ and MIXED
  counterparts) likewise share one composition sampler (`src/predictionChain.h`). Each
  keeps its own sampler and, for MVT and MVN_MIXED, one step per posterior draw (fixing
  the degrees of freedom, or pinning a binary column's batch scale at 1). The inputs
  common to all four are passed as one named list. Predictions are bit-identical.
* The `MVN_LKJ` sampler (`mvnSamplerSeparationStrategy`) derives from the `MVN` sampler
  instead of copying it. It had duplicated the constructor and 18 methods (the batch
  updates, the cluster-mean update, the likelihood, the missing-data step and the prior
  draws), which differed from the `MVN` versions only in comments and in calling the
  cluster-mean prior's location `mu_0` rather than `xi`. It now keeps only what differs:
  the R and sigma moves, their prior draw and the decomposition of a supplied
  covariance. `MVN` runs these through one hook in the shared Metropolis sweep. The
  log-normal prior on sigma is now held in `log_sigma_prior_mean` and
  `log_sigma_prior_sd`, previously `beta` and `xi`; the header described `xi` as a
  variance, but the code used it as a standard deviation. Draws are bit-identical,
  including for `eta` other than 1.
* `MVN_MIXED` (`mvnSamplerMixed`) no longer overrides seven of the LKJ sampler's methods
  (the prior draws of sigma and the batch scale, the decomposition of a supplied
  covariance, the sigma and batch-scale moves, the batch-scale kernel and the update of
  its concentration) with copies that skip binary columns. The shared methods skip
  the columns marked in a per-column mask, `unit_scale_cols`, which only `MVN_MIXED`
  sets; `MVN_MIXED` keeps only its latent-data step. Draws are bit-identical for every
  model type, including `MVN_MIXED` fits with no binary column or several. One
  behaviour changes: the initial prior draw of an `MVN_MIXED` covariance now retries a
  draw that cannot be inverted numerically, as `MVN_LKJ` already did, instead of
  stopping the chain with an error.
* A test checks that a binary column's marginal standard deviation and batch scale stay
  at 1 through every update, including for supplied covariances and empty clusters.
* New golden fixtures (`tests/testthat/test-golden-extended.R`) pin, for every model
  type, GP and global weights, sampled GP hyperparameters, the interaction term, fixed
  `lambda_2` and `rho`, missing entries, no auto-tuning, continuation and prediction of a
  new batch.

## Fixes from an adversarial review of the samplers and priors

* **`MVN_MIXED` with a binary column barely updated the batch scale of the continuous
  columns.** A binary column has its batch scale pinned at `S_loc`, where the
  Inverse-Gamma prior density is undefined, and the kernel summed that prior over every
  column, so it was NaN. On a three-batch example with true variance inflations 1, 2.5
  and 4 the acceptance rate of the scale update was 1-17% and the posterior means were
  1.01, 1.08 and 1.00; with the prior summed over continuous columns only they are 81-90%
  and 1.26, 3.84 and 4.52 (the same data without the binary column give 1.26, 4.02 and
  4.83). Fits that included a binary column should be re-run.
* `predictNewBatch(X_new = ...)` used the empirical-Bayes scale of the batch-shift prior
  (`delta_2`) of the training data pooled with the new batch inside the composition
  sampler, but that of the training data alone for its initial draw and in the fit. It
  now uses the training value throughout and returns it as `shift_prior_delta_2`.
* `generateBatchData(type = "MVT")` and `generateBatchDataMVT()` drew one chi-square
  variate per feature, giving independent univariate t margins. They now draw one per item,
  so that features share the scale mixture of a multivariate t.
* `rStickBreakingPrior()` returned weights summing to `1 - (alpha / (1 + alpha))^K` on
  average (about 0.875 for `alpha = 1`, `K = 3`); the last break now takes the remaining
  stick, as in the truncated stick-breaking prior. It only seeds initial labels.
* `calcAllocProb()` returned `NULL` for an unknown `method`; it now stops. The unused and
  incorrect C++ helper `rLogNormal()` (it returned the logarithm of a normal draw) is removed.
* Verification added alongside: a Geweke successive-conditional comparison
  (`inst/experiments/geweke/`) of the whole sweep for MVN, MVT, MVN_LKJ and MVN_MIXED,
  with the interaction term, sampled `lambda_2`/`rho` and imputed entries, and of the
  partial-pooling and Gaussian-process weight updates, found no discrepancy other than
  the first item above (see the README there for the resolution of each run).

## Breaking changes to defaults and results (read first)

* **Partial pooling is now the default.** `batch_weight_prior` defaults to
  `"partial_pooling"` (was `"global"`; a single batch still resolves to
  `"global"`), and `sample_s_scale` defaults to `TRUE` (was `FALSE`), so the
  concentration of the batch-scale prior is estimated instead of fixed.
  `sample_s_scale`, `s_scale_shape` and `s_scale_rate` are now also exposed
  on `runBatchMix()` and `fitBatchMix()` (previously only on
  `batchSemiSupervisedMixtureModel()`). Restore the earlier model with
  `batch_weight_prior = "global", sample_s_scale = FALSE`. Consequences: (i)
  `alpha`/`concentration` are unused under partial pooling, but surplus
  components are still largely emptied because the partial-pooling weight
  prior is diffuse (`pp_mu_prior_sd = 10` on the logit scale: pairwise logit
  differences have standard deviation about 14, that of a Dirichlet with
  concentration about 0.1): with 3 true clusters and `K_max = 8`, about 3.8
  components stayed occupied, against 4.1 under the global prior with
  Dirichlet(1/`K_max`) and 7.3 under Dirichlet(1). Sharpening
  `pp_mu_prior_sd` to 2.5 gave 4.8 and to 1 gave 7.9 (see
  `inst/experiments/overfitted_weight_priors.R`). This is empirical, not a
  theorem, and from one setting. (ii) The same diffuseness makes weights
  close to degenerate a priori, determined by the data. (iii) **The weight
  prior is now exchangeable over clusters.** Batch weights are the softmax of
  `K` logits with the same prior for every class (population mean
  constrained to sum to zero, class variances `tau2_k`), instead of `K - 1`
  log-ratios against the last class as reference; the reference
  parameterisation made the last cluster the dominant one with prior
  probability 0.008 (against 0.14 for each other cluster at `K_max = 8`). The
  common per-batch shift that softmax cannot see is updated by its own exact
  Gibbs step. This applies to `"gp"` too (`K` independent GPs with sum-to-zero
  intercepts). Outputs change shape and name accordingly: `eta_alr` is now
  `eta_logit` (`B x K x iterations`), and `pp_mu`, `pp_tau2` and `gp_beta` have
  `K` rows. Every fit's fixed-seed output changes.
* **The GP batch-weight prior is no longer stationary.** `batch_weight_prior =
  "gp"` now defaults to `gp_kernel = "rw1"`, a Wiener process (random walk) with a
  diffuse level; `"rw2"` (integrated Wiener process, a second-order random
  walk with a diffuse level and slope) and `"matern32"` (the previous
  stationary Matern-3/2 kernel) are available. `"rw1"` is the default
  because on a simulated seroprevalence-like series with two abrupt jumps
  (`vignette("batch_weight_priors")`) it had the lowest or equal-lowest error
  in three MCMC runs (mean absolute error in the batch proportion 0.12-0.14,
  against 0.14-0.18 for `"rw2"`, 0.15-0.16 for `"matern32"` and 0.16-0.18
  for partial pooling); one dataset, small differences, and a smooth truth
  could reverse the order of `"rw1"` and `"rw2"`. A stationary prior pulls every batch towards a fixed long-run
  mean with constant variance and reverts forecasts to it, which is wrong
  for epidemic-type weights such as seroprevalence over several waves. The
  non-stationary kernels have no length scale (`gp_length_scale` is ignored,
  and with `sample_gp_hyperparameters = TRUE` only `gp_tau2` is estimated),
  carry the level inside the covariance (so `gp_beta` stays 0), rescale
  `batch_coordinates` to [0, 1] (the origin and scale are stored in the fit),
  and `predictNewBatch()` rejects a new batch earlier than the earliest fitted
  batch. The block update now proposes prior-shaped increments (`L z`, with
  `L` the Cholesky factor of the kernel) instead of isotropic ones, which the
  smooth kernels need: with isotropic steps the integrated Wiener prior was
  accepted about 4% of the time and a prior-only chain was visibly
  under-dispersed. The `gp_tau2` prior is inverse-gamma with shape 2 and a
  kernel-specific scale (mean 4, 20 and 1500 for `"matern32"`, `"rw1"` and
  `"rw2"`), and `gp_tau2 = NULL` is now the default (start at that prior's
  mode). The scale matters: with the stationary prior's mean of 4 an
  integrated Wiener process could barely bend, and on a simulated
  seroprevalence-like series with two jumps it returned an almost flat curve. Fits from earlier versions continue as `"matern32"`.
  New `gpKernelMatrix()` exposes the kernels. This is not a spatial model:
  `batch_coordinates` is still one-dimensional.
* `simulatePriorPredictive()` follows the default model: batch-specific
  weights under partial pooling (`w_batch` in `params`), `rho` drawn from its
  hyperprior when `sample_s_scale = TRUE`, and `m_scale = NULL` (the default)
  draws the batch-shift scale from its InvGamma(3, 1) hyperprior instead of
  fixing it at 0.01, matching the fitting functions.
* The startup message now lists these changes and points to the vignettes,
  which were updated throughout (see the items below).

* **`rankNormalizedRhat()` (and so `assessConvergence()`, `fitBatchMix()`'s
  convergence report) now agrees with `posterior`.** Three departures from
  Vehtari et al. (2021) are corrected: (i) the rank-normalisation used
  `(r - 3/8) / (S - 1/4)` where Blom's formula has `S + 1/4`; (ii) the tail ESS
  was the ESS of the folded series, not the smaller ESS of the 5% and 95%
  quantile indicators, and is now `NA` if either indicator is constant; (iii)
  the ESS estimator omitted the final-term correction and the lower bound on
  the autocorrelation time that Stan uses. On the same draws, the new values
  match `posterior::rhat()`, `ess_bulk()` and `ess_tail()` to 1e-6 on white,
  autocorrelated, heavy-tailed, non-mixing, odd-length and discrete series
  (`tests/testthat/test-convergence-diagnostics.R`); the old ones differed
  (on one short run of 60 draws: bulk ESS 7 against 9, tail ESS 27 against 43).
  Rhat and ESS from earlier versions are therefore not comparable with these,
  and a chain judged converged by the old values may not be by the new.
  Reported `Rhat`/ESS in saved reports from earlier versions should be recomputed.

## Breaking (soft - old code still works, with a deprecation warning)

* **`simulatePriorPredictive(K = )` is now `K_max`**, as in the fitting functions and in `mdir`. The old name still
  works, with a warning.
* **`fitBatchMix()` is now the package's main entry point**, replacing
  `runMCMCChains()` as the recommended way to fit a model: it runs several
  chains (fitting only one chain is not extra rigour, it is how
  non-convergence is detected at all), auto-tunes every Metropolis-Hastings
  proposal window by default, and reports rank-normalized split-Rhat/ESS and
  the best chain by BIC automatically. `runMCMCChains()` is now a thin
  deprecated alias for `fitBatchMix()` (forwards every argument unchanged,
  warns once per call) and will be removed in a future release.
* **The iteration-count argument has been renamed `R` -> `n_iter`** on every
  entry point (`runBatchMix()`, `batchSemiSupervisedMixtureModel()`,
  `fitBatchMix()`, `continueChain()`, `continueChains()`), matching common R
  MCMC convention (`nimble::runMCMC(niter = )`, `rjags`' `n.iter`) and
  avoiding the collision with `R`-as-in-"the R language" and with the
  correlation matrix `R` used elsewhere in this package's own `type =
  "MVN_LKJ"`/`"MVN_MIXED"` documentation. The old `R` argument still works
  this release (with a warning) when passed positionally in its original
  slot, or when every other argument in the same call is also named; mixing
  a named `R` with later positional arguments is not supported (there is no
  way to bind two names to the same argument slot - update such calls to use
  `n_iter` or name every argument).
* A message is now printed on `library(batchmix)` summarising the two
  changes above; silence it with
  `suppressPackageStartupMessages(library(batchmix))`.
* The dense, unordered parameter lists of `runBatchMix()`,
  `batchSemiSupervisedMixtureModel()` and `fitBatchMix()` have been
  regrouped (problem specification / MCMC control / proposal windows / prior
  hyperparameters / initial values / optional structural extensions), with
  matching section comments in the source. This is a pure reordering of
  already-named-only arguments - nothing that was ever called positionally
  moved position - but it does change `formals()`/autocomplete order.
* **`runBatchMix()` is now the single documented owner of every shared
  argument's description.** `batchSemiSupervisedMixtureModel()` and
  `fitBatchMix()` previously each carried their own copy (of varying
  completeness) of the same argument docs; they now inherit them from
  `runBatchMix()` (`@inheritParams`) instead of repeating them, so there is
  exactly one place to read about e.g. `mu_proposal_window`, and it cannot
  drift out of sync between the three. `batchSemiSupervisedMixtureModel()`'s
  docs now say plainly that it is the low-level engine underlying the other
  two (despite its name, it already handled the unsupervised case
  identically) and that most users should call `fitBatchMix()`/
  `runBatchMix()` instead.
* **Every Metropolis-Hastings proposal window, plus `auto_tune`/`n_burn`,
  is now bundled into a single `control = batchmixControl(...)` argument**
  on `runBatchMix()`, `fitBatchMix()` and
  `batchSemiSupervisedMixtureModel()` (Stan/`glmer`-style), replacing 11
  individual, rarely-touched arguments that previously sat among the main
  argument list. Prior/model-structure hyperparameters that are rarely
  touched for a different reason - because they change what is fitted, not
  how hard the sampler works to fit it (`rho`, `theta`, `m_scale`, `eta`,
  `a_gamma`/`b_gamma`, `batch_weight_prior` and its GP/partial-pooling
  hyperparameters) - deliberately stay as ordinary named arguments rather
  than joining `control`. The 11 individual arguments still work this
  release (with a warning) as deprecated aliases, merged into `control`;
  if both are supplied, `control` wins (also with a warning). See
  `?batchmixControl`.

## New features

* **`posterior::as_draws()` and its relatives for fits** (`as_draws_array()`,
  `_df()`, `_matrix()`, `_list()`, `_rvars()`), for the output of
  `runBatchMix()`, `batchSemiSupervisedMixtureModel()`, `fitBatchMix()` and
  `processMCMCChains()`. This makes `posterior::summarise_draws()`,
  `subset_draws()`, `resample_draws()` and `bayesplot` available. Cluster-indexed
  parameters are not label-switching invariant, so the variables are the
  log-likelihoods and BIC, the number of occupied clusters, the batch shifts and
  scales (batches are observed), the batch-effect and Gaussian-process
  hyperparameters when they are sampled, and, on request, the sorted mixture
  weights (`weights = TRUE`) and the allocations (`allocations = TRUE`). The burn
  in follows `assessConvergence()`, so `posterior`'s Rhat and ESS agree with it.
  `posterior` is a suggested package; `Depends: R (>= 3.6.0)` is added for the
  delayed method registration.

* **Parallel chains: `n_cores` in `fitBatchMix()` and `continueChains()`.** Off by default (one core, or
  `options(batchmix.cores)`), so existing calls run exactly as before, draw for draw. With
  `n_cores > 1` each chain gets its own L'Ecuyer-CMRG random-number stream, drawn from the user's
  generator, so the result follows `set.seed()` and does not depend on the number of cores, nor on
  whether workers are forked (Unix-alikes) or sockets (Windows; `options(batchmix.parallel_type)`
  forces either); the user's generator kind and state are restored. A parallel run differs from the
  serial run for the same seed, because serial chains share one stream. At most two cores are used
  while `R CMD check` runs (`_R_CHECK_LIMIT_CORES_`), as `data.table` does, and never more than the
  chains or the machine allow. A failing chain is reported by number. `parallel` (a base package)
  is added to `Imports`; `n_chains` is now checked to be a positive integer.

* **`pointwiseLogLik()`: the log-likelihood of each item at each draw, for `loo` and `waic`.**
  It returns the draws x items matrix (with `chain_id` for `loo::relative_eff()`) of
  `log sum_k w_bk f(x_n | mu_kb, Sigma_kb)`: the cluster allocation is summed out, so the value
  does not depend on the labelling, and the batch shift, batch scale, batch-specific weights and
  interaction are applied. It is recomputed from the stored draws, so it needs `X` and `batch_vec`
  (and `fixed` for a semi-supervised fit) but no refit. Supported for `MVN`, `MVN_LKJ` and `MVT`,
  with `NA` entries integrated out; `MVN_MIXED` is refused because its binary and censored columns
  need probit integrals. Items with an observed label contribute the joint density of data and
  label. The row sums equal the observed-data log-likelihood the sampler records at each draw, for
  every batch weight prior, with interaction, and for the t and LKJ types (tested). Leave-one-out
  here leaves one item out, so it does not assess prediction for an unseen batch
  (`predictNewBatch()` does that); `loo` is a suggested package.

* **Fitted models now print and summarise like a model object, not a raw
  list** (`runBatchMix()`/`batchSemiSupervisedMixtureModel()`/
  `continueChain()`/`processMCMCChain()` return an object of class
  `batchmix_fit`; `fitBatchMix()`/`continueChains()`/`processMCMCChains()`
  return a `batchmix_fit_list`). `print()` gives a short mclust/stanfit-style
  report (density type, dimensions, MCMC settings, mean acceptance rates and
  any attached convergence diagnostics) instead of dumping every sampled
  array to the console; `summary()` gives more detail (BIC, log-likelihoods,
  per-parameter-family acceptance rates). `assessConvergence()`'s return
  value (class `batchmix_convergence`) gets the same treatment, and its
  `format()` method is now the single place the Rhat/ESS/best-chain report
  text lives - `fitBatchMix()`'s automatic post-fit message uses it too, so
  the wording can no longer drift between the two. These are purely
  additive: every object is still a plain list/list-of-lists underneath, so
  existing `$`/`[[`-based code is unaffected.
* **Prior and posterior predictive checks**
  (`simulatePriorPredictive()`/`simulatePosteriorPredictive()`/
  `plotPredictiveCheck()`): the standard Bayesian-workflow bracket around a
  fit (BDA3 Ch. 6; Gelman et al. 2020, "Bayesian Workflow") - simulate
  datasets from the prior before fitting to sanity-check the (empirical-
  Bayes) hyperparameters, and from the fitted posterior afterwards to check
  the fit reproduces the observed data's features, including per-batch
  statistics specifically targeting whether the batch correction worked.
  Not yet supported for `type = "MVN_MIXED"` (documented as a scope
  boundary, not a silent gap).
* **Rank-normalized, folded, split-Rhat and bulk/tail ESS**
  (`rankNormalizedRhat()`), the diagnostic that superseded classical
  Gelman-Rubin R-hat (Vehtari, Gelman, Simpson, Carpenter & Burkner, 2021,
  *Bayesian Analysis* 16(2)), computed automatically by `fitBatchMix()`
  whenever `n_chains >= 2`, on the permutation-invariant complete-data
  log-likelihood trace (raw cluster parameters are not label-switching
  invariant). `assessConvergence()`/`getBestChain()` expose this
  programmatically; the best chain (by post-burn-in mean BIC) is attached
  as `attr(., "best_chain")` and propagated through
  `processMCMCChains()`/`continueChains()` non-breakingly (via attributes,
  not a return-shape change).
* **`generateInitialLabels()` seeds unsupervised fits from a k-means
  partition of the data by default** (when `X` is available and no items
  are fixed), instead of a random draw from the stick-breaking prior. A
  random draw is completely uninformed by the data; for well-separated
  clusters this made it easy for a chain to start in (and then, since
  single-site Metropolis-Hastings essentially never crosses a low-density
  valley in a realistic run length, get permanently stuck in) a poor local
  optimum - diagnosed as the cause of a reported Rhat that got *worse*
  rather than better with a longer chain (different chains stuck in
  different, persistently-worse-fitting optima, not label-switching: no
  column-swap was observed in any chain's cluster-mean trace, and the
  auto-tuned proposal windows were unremarkable). This does not fully
  eliminate the risk (k-means itself is not guaranteed to find the best
  partition) - `fitBatchMix()`'s Rhat warning now says so explicitly and
  suggests more chains rather than only a longer run.
* **`plotBatchCorrection(..., show_raw = FALSE)`**: the raw-vs-corrected
  comparison plot can now show just the corrected panel.
* **Missing entries in `X` (`NA`/`NaN`) are now supported by every sampler
  type**, not only `type = "MVN_MIXED"`: `MVN`, `MVT` and `MVN_LKJ` each
  gained an `updateLatentData()` Gibbs step generalising the construction
  `mvnSamplerMixed::updateLatentData()` already used (Albert & Chib, 1993;
  Dunson, 2000) - every missing entry of a row is redrawn from its full
  conditional given the row's other (observed or already-imputed) entries
  and the current cluster/batch parameters, via the precision matrix
  (`cov_comb_inv`) each sampler already maintains, once per MCMC sweep,
  before that sweep's allocation/parameter updates - never imputed once and
  held fixed. `MVT` additionally draws a transient per-item Gamma weight
  each sweep (the standard Gaussian-scale-mixture representation of the
  multivariate t; Liu & Rubin, 1995) so the imputation targets the correct
  Student-t - not Gaussian - full conditional; the weight is not retained
  state, so every other MVT update still targets the true marginal
  t-density on the completed row, exactly as when `X` has no missing data.
  This is correct under MCAR, and under MAR given the modelled cluster/
  batch structure and the other observed columns - not MNAR (e.g. values
  missing because they are unusually large/small), which no sampler here
  attempts to model. Every constructor's empirical-Bayes prior setup
  (previously raw `mean(X)`/`cov(X)`, undefined under `NA`) now uses a
  column-mean-imputed copy of `X` for that one-off calculation only (see
  `imputeColumnMeans()` in `src/genericFunctions.cpp`), matching what
  `mvnSamplerMixed` already did. The completed data is tracked separately
  from the user's own `X` (never modified) as a proper per-iteration trace,
  `mcmc_output$latent_data`, combined correctly across
  `continueChain()`/`continueChains()`. `simulatePriorPredictive()` also no
  longer rejects a missing-data `X` (it only ever needed `X`'s column
  mean/covariance, which are now computed the same NaN-tolerant way).
  `type = "MVN_MIXED"` remains the only type additionally modelling
  censored and binary/probit columns.

## Internal

* **Prior recovery for every update block, and an exact-posterior test.**
  `tests/testthat/test-prior-recovery.R` runs the samplers with the data
  likelihood switched off, so that each Metropolis or Gibbs kernel is left with
  its prior terms, Jacobians and proposal corrections, and compares the chain
  with the exact prior: the cluster mean and covariance (MVN and MVT), the batch
  shift and its variance hyperprior, the batch scale with and without a sampled
  concentration, the t degrees of freedom, the interaction term and its
  variance, the Gaussian-process hyperparameters (all three kernels), and the
  labels and weights against the Dirichlet-multinomial. Only the LKJ sampler had
  such chains before. `tests/testthat/test-exact-posterior.R` enumerates the
  label posterior of five items exactly for one feature, one batch and two
  clusters (closed-form Student-t cluster marginals, a Dirichlet-multinomial for
  the weights, Gauss quadrature over the batch shift and scale) and checks that
  the full sampler reproduces it. Deliberately planting a bug in each of
  fourteen places (wrong exponents and degrees of freedom, a dropped Jacobian,
  swapped forward and reverse proposal densities, a dropped log-determinant,
  a wrong weight prior) was caught by these tests every time; the exact test
  alone missed a doubled batch-shift prior precision, because with one batch the
  shift is nearly confounded with the diffuse cluster means and the label
  posterior hardly depends on its variance, which the prior test does catch.
  To make the MVT sampler testable its likelihood helpers are now virtual and
  `dfLogKernel()` is split into `dfLogLikelihood()` and `dfLogPrior()`; results
  are unchanged.
* **The namespace lists its exports explicitly.** `exportPattern()` is gone: it
  exported every function whose name starts with a letter, so the Rcpp
  samplers, validators and density helpers were all public. The exported
  functions are those that carry `@export`, plus `batchSemiSupervisedMixtureModel()`
  and `gpKernelMatrix()`. No longer exported: `sampleSemisupervisedMVN()`,
  `sampleSemisupervisedMVT()`, `sampleSemisupervisedMVNMixed()`,
  `sampleSemisupervisedMVNSeparationStrategy()`, the `predictNewBatch*()`
  engines (`predictNewBatch()` itself stays), `VI.lb()`,
  `squaredExponentialKernel()`, `maternKernel32()`, `robbinsMonroUpdate()`,
  `robbinsMonroUpdateReciprocal()`, `prepareInitialParameters()`,
  `sampleLKJCorrelationMatrix()`, `lkjLogLikelihood()`, `gammaLogLikelihood()`,
  `invGammaLogLikelihood()`, `wishartLogLikelihood()`, `invWishartLogLikelihood()`,
  `logJacobianZToR()`, `buildCorrelationCholeskyFromZ()`,
  `choleskyToPartialCorrelations()`, `multinomialLogitLogLik()`,
  `multinomialLogitGPLogKernel()`, `generateGroupIDsInSimulator()`,
  `checkDataGenerationInputs()`, `checkProposalWindows()`, and seven test hooks
  that carried `@export` (`batchCorrectedPosteriorMean()`,
  `interactionLogLikDelta()`, `minVIGreedyRefine()`, `gpWeightChain()`,
  `partialPoolingWeightChain()`, `priorOnlyLKJChain()`,
  `diagRSigmaOnlyChain2()`). Reach them with `batchmix:::` if needed.
* Collapsed the diamond/virtual-multiple-inheritance C++ class hierarchy
  (`sampler`/`semisupervisedSampler` and the `*Predictive` wrapper classes)
  into a single inheritance chain per sampler family, verified
  behaviour-preserving via bit-exact golden-master tests. Deduplicated the
  four near-identical MCMC driver loops into one shared templated function
  (`runSemisupervisedSampler()` in `src/runSampler.h`).
* Fixed systemic roxygen2 documentation bugs found while auditing every
  vignette against the current API: 108 tag lines in `genericFunctions.cpp`
  missing the `@` prefix roxygen requires, a multi-name `@param` list in
  `runBatchMix()` silently truncated by a line wrap, and doc-comments
  written on the (dead, from roxygen2's perspective) `.h` declaration
  instead of the `.cpp` `// [[Rcpp::export]]` definition.



## New features

* **Batch x cluster interaction term** in the mean (`include_interaction`
  argument to `batchSemiSupervisedMixtureModel()`/`runBatchMix()`): a
  partial-pooling `gamma_{k,b} ~ N(0, tau2_interaction)` term, confined to
  the sum-to-zero subspace (every row and column of `gamma[p, , ]` sums to
  zero) so it is identifiable against the existing cluster mean/batch shift
  main effects rather than confounded with them (the classical two-way
  ANOVA main-effect/interaction problem). Available for every sampler type.
* **Batch-specific mixture weights** (`batch_weight_prior` argument, one of
  `"global"`, `"partial_pooling"`, `"gp"`): each batch can now have its own
  mixture weight vector instead of every batch sharing one. `"global"`
  reproduces the original behaviour exactly. `"partial_pooling"` gives each
  batch an independent, exchangeable additive-log-ratio weight shrunk
  towards a common conjugate Gibbs-sampled mean/variance
  (`eta_{b,j} ~ N(mu_j, tau2_j)`) - for batches whose proportions differ but
  have no known order or spatial/temporal structure. `"gp"` instead links
  the free ALR coordinates across batches with a Gaussian process prior
  over an ordered/spatial `batch_coordinates` covariate - for batches
  collected over time or space whose cluster proportions are expected to
  vary smoothly. GP hyperparameters (`gp_tau2`, `gp_length_scale`) can be
  fixed or sampled (`sample_gp_hyperparameters`).
* **Auto-tuning of Metropolis-Hastings proposal windows**
  (`auto_tune`/`n_burn` arguments, `auto_tune = TRUE` by default): every
  proposal window is adapted via Robbins-Monro diminishing adaptation
  during burn-in and then frozen, rather than requiring hand-tuned windows.
  Final tuned windows are returned in the output (`final_*_proposal_window`
  fields) and reused by `continueChain()`/`continueChains()`.
* The LKJ/separation-strategy sampler (`type = "MVN_LKJ"`: LKJ prior on the
  cluster correlation matrix, log-normal marginal scales, decoupling
  correlation and scale beliefs) and the mixed continuous/binary/missing/
  censored-data sampler (`type = "MVN_MIXED"`) are now available from the
  main `batchSemiSupervisedMixtureModel()`/`runBatchMix()` API, including
  the semi-supervised (`fixed`) path, rather than only via low-level direct
  constructor calls.
* **`simulatePriorPredictive()`/`simulatePosteriorPredictive()` now support
  `type = "MVN_MIXED"`.** Every column simulates the same shared latent
  Gaussian draw as `"MVN_LKJ"`; binary/probit-linked columns
  (`column_type == 1`) are then thresholded at 0 (Albert & Chib, 1993),
  matching `sigma`/`S` being fixed at 1 for those columns in the real
  sampler. Every replicate is fully observed (no `NA`/censoring) - the
  model's own assumption is that missing/censored cells are draws from
  exactly the same distribution as every other cell, so simulating them
  like any other cell is the model-consistent replicate.
  `plotPredictiveCheck()` gained a `censor_code` argument that instead
  excludes the real data's censored cells from the comparison (a recorded
  censoring bound is not the true value to compare a free replicate draw
  against), and now warns if asked for a `style = "density"` check on an
  apparently-binary column (`style = "statistic"` with `statistic = mean`,
  the proportion of 1s, is the appropriate check there).
* **`predictNewBatch()`**: posterior-predictive quantities for a batch not
  seen during fitting, for every model `type` and every `batch_weight_prior`.
  With no new data, draws the new batch's own class weight and location
  shift/scale straight from their fitted priors - under `batch_weight_prior
  = "gp"` this is a genuine Gaussian process prediction at a new
  `new_batch_coordinate` (e.g. a future collection time), and under
  `"partial_pooling"` a draw from the estimated population distribution of
  batch weights (the standard "predict a new group" logic for a
  hierarchical model). With the new batch's own data supplied (`X_new`),
  additionally classifies it by composition sampling: for each retained
  posterior draw, the new batch's shift/scale/weight and item allocations
  are drawn from their conditional posterior given that draw's (fixed)
  cluster parameters and `X_new`'s own likelihood, reusing the training
  sampler's own Metropolis/Gibbs updates restricted to the one new batch -
  a proper posterior predictive by composition (Rubin, 1987), not a
  plug-in point estimate. See `?predictNewBatch` for the full statistical
  design.
* **Partial pooling for the batch-scale prior's concentration**
  (`sample_s_scale` argument to `batchSemiSupervisedMixtureModel()`/
  `runBatchMix()`). The batch shift prior already had a genuine
  partial-pooling hyperparameter (`lambda_2`, via `sample_m_scale`); the
  batch scale prior `S_b ~ S_loc + InvGamma(rho, theta)` previously fixed
  both `rho` and `theta` as user-supplied constants, never re-estimated
  from the batches actually fitted. An additive/multiplicative shift-scale
  decomposition is only identifiable up to one free hyperparameter per
  batch effect (a uniform rescaling of every batch's `S_b` is exactly
  compensated by the inverse rescaling of the cluster covariance), so only
  the InvGamma's concentration `rho` - never its mean - can be freely
  estimated; `theta` is kept in lock-step (`theta = s_scale_prior_mean *
  (rho - 1)`) so the prior's mean stays fixed at its original,
  user-supplied value while `rho` alone adapts to how similar or different
  the fitted batches' own scales turn out to be. Off by default
  (`sample_s_scale = FALSE` reproduces the previous fixed-prior behaviour
  exactly); when `TRUE`, `rho` is updated by a symmetric log-random-walk
  Metropolis step (`s_scale_shape`/`s_scale_rate` set its own Gamma prior,
  `s_scale_proposal_window` its auto-tuned proposal window - see
  `?batchmixControl`). `predictNewBatch()`'s composition sampling for a new
  batch's scale now conditions on each posterior draw's own `rho` when the
  original fit used `sample_s_scale = TRUE`.

## Bug fixes

* Fixed every `sampleSemisupervised*()` C++ driver building its return value
  with a single `Rcpp::List::create(Named(...) = ..., ...)` call of 39-42
  arguments - `List::create()`'s generated overloads only go up to 20
  arguments in Rcpp versions before its May 2024 move to a genuine C++11
  variadic template (first released as Rcpp 1.0.13), so this failed to
  compile against any such Rcpp - including the package's own declared
  minimum, `Rcpp (>= 1.0.5)`. Replaced with incremental `out["key"] <-
  value` assignment, which has no such limit on any Rcpp version.
* Fixed `fitBatchMix()` rejecting every argument forwarded through its own
  documented `...` (e.g. `include_interaction = TRUE`,
  `r_proposal_window = 0.05`) with an "unused argument" error - the
  internal check backing the `R` -> `n_iter` shim was written for
  `runBatchMix()`/`batchSemiSupervisedMixtureModel()`, whose `...` accepts
  only the deprecated `R`, and was reused as-is for `fitBatchMix()`, whose
  `...` has a much wider, documented contract.
* Fixed a Metropolis-Hastings sign error in the batch scale
  (`batchScaleMetropolis()`) and marginal-scale (`sigmaMHStep()`) updates
  across every sampler variant: the forward and reverse proposal densities
  for the asymmetric Gamma random-walk proposal were assigned to the wrong
  side of the acceptance ratio, silently biasing the sampled batch
  scale/marginal-scale values (verified by simulation against a known
  Gamma(5, 2) target: the bug recovered a posterior mean of ~1.4 instead of
  the true 2.5). `mvtSampler::clusterDFMetropolis()` already had the
  correct orientation and was used as the reference to fix the rest.
* Fixed auto-tuning moving the cluster-covariance (Wishart df), batch-scale,
  marginal-scale (`sigma`) and t degrees-of-freedom proposal windows in the
  wrong direction. The R layer hands C++ the reciprocal of these windows
  (larger = tighter proposal), but the Robbins-Monro update treated them as
  step sizes, so high acceptance widened the acceptance-driving window
  instead of loosening the proposal. They now use
  `robbinsMonroUpdateReciprocal()`; the covariance df is also floored at
  `P`, below which the Wishart proposal is invalid. Acceptance rates feeding
  adaptation are now averaged over occupied clusters only.
* Fixed `MVN_LKJ`/`MVN_MIXED` marginal-scale (`sigma`) prior: the Gamma
  random walk on `sigma` was scored against the log-normal density without
  its `1 / sigma` Jacobian, so the chain targeted `LogNormal(beta + xi^2,
  xi)` (median ~2.3 at the defaults) instead of `LogNormal(beta, xi)`
  (median ~0.85).
* Fixed `r_log_det` being left at zero until the first accepted correlation
  proposal, so the first `rMHStep()` decisions scored the LKJ prior term
  `(eta - 1) * log det(R)` incorrectly for every `eta != 1`.
* Fixed empty-cluster forced prior draws being counted as Metropolis
  acceptances (`cov`/`mu`/`r`/`sigma`/`t_df` counters), which inflated both
  the reported `*_acceptance_rate` values and the adaptation signal. Also
  fixed the `MVN_LKJ`/`MVN_MIXED` empty-cluster draw order: `mu` is now drawn
  after `R`/`sigma` so that `(mu, Sigma)` follows the joint prior.
* **Changed what `batch_corrected_data`/`inferred_dataset` are.** They were
  `(x - mu_k - m_b) / sqrt(S_b) + mu_k`, which is not the inverse of the
  fitted batch model: the model inflates only the diagonal of the cluster
  covariance (`Sigma_kb = Sigma_k + diag((S_b - 1) * diag(Sigma_k))`), so
  dividing the residual by `sqrt(S_b)` on both sides restored the marginal
  variances but shrank between-feature correlations by `1 / sqrt(S_p S_q)`.
  They are now the posterior mean of each item's batch-free signal,
  `mu_k + Sigma_k Sigma_kb^-1 (x - mu_k - m_b)` (with the interaction term
  subtracted along with `m_b` when in use; exact for MVN, and for MVT
  because the latent scale cancels), computed by the new internal
  `batchCorrectedPosteriorMean()`. This is a denoising estimate: within-
  cluster deviations are shrunk towards `mu_k`, so the corrected data are
  less variable than the true batch-free data. Also corrected the
  `probit_missing_censored` vignette, which stated the congruence form
  `Delta_b Sigma Delta_b` rather than the diagonal inflation the code uses.
* **`salso` is no longer a dependency.** It needed a Rust toolchain to build
  from source, which is a barrier on clusters and managed laptops without
  admin rights. `predictFromMultipleChains()` now uses `minVI(method =
  "greedy")` on the posterior similarity matrix: the best of the
  `avg`/`comp`/`draws` candidates refined by greedy single-item relocation
  under the same Jensen lower bound to the expected Variation of Information
  (new `minVIGreedyRefine()`, in C++). On simulated planted-partition
  problems it matched `salso`'s exact expected VI. The trade-off: `minVI()`
  works from the `N x N` similarity matrix (`8 N^2` bytes), so it is not
  suitable for tens of thousands of items, where `salso`'s PSM-free search
  would be. `nCores` is now ignored. The covariance-models vignette now uses
  `minVI()` (VI loss) in place of `salso(loss = "binder")`. Also fixed
  `VI.lb()` rejecting a clustering that carries attributes (as `minVI()`'s
  output does).
* **New `calcBICM()`, and BICM reported by `summary()` and
  `assessConvergence()` (`chain_bicm`).** The stored per-iteration `BIC`
  plugs the log-likelihood at a single posterior draw into the BIC formula;
  a draw sits below the maximum-likelihood fit, so this over-penalises
  complexity and is noisy. BICM (Raftery et al., 2007) used the best
  post-burn-in draw instead (corrected later: see the second review above). The per-iteration `BIC` is kept as a trace, and
  chain selection is unchanged. BICM shares the missing-data caveat
  documented at `?calcBICM`: the working (imputed/latent) likelihood is not
  the observed-data likelihood.
* Efficiency: the cluster-mean random walk is now shaped by each cluster's
  covariance (`mu' = mu + w chol(Sigma_k) z`; `mu_proposal_window` is now in
  units of the cluster's spread); the partial-pooling batch-weight update
  proposes each batch's entry separately rather than as one B-dimensional
  block (`eta_acceptance_rate` is now a per-move rate); and the interaction
  update scores the change in log-likelihood incrementally instead of
  re-evaluating every item's full quadratic form twice per feature. The
  GP-correlated weight update keeps its block proposal, since its prior
  correlates the batches. Each change is checked against the exact target
  distribution in `test-mcmc-kernel-fixes.R`.
* Robustness: a label draw can no longer index out of range when the
  cumulative allocation probabilities round below 1; `sample_s_scale = TRUE`
  with `rho <= 2` now errors instead of silently leaving `rho` frozen at its
  initial value; dead empirical-Bayes code and the constructors' console
  output were removed.
* Numeric output changes for a fixed seed: every golden fixture whose run has
  an empty cluster or uses `MVN_LKJ`/`MVN_MIXED` is regenerated (see
  `tests/testthat/test-mcmc-kernel-fixes.R` for the prior-recovery tests).
* Fixed numerically catastrophic conditioning of the GP covariance matrix
  underlying `correlated_weights` for realistic length-scale choices (a
  fixed jitter of 1e-6 gave a condition number of ~1.7e7 in one verified
  case, corrupting every downstream calculation using its inverse); the
  jitter now scales with the GP marginal variance.
* Fixed `clusterMeanMetropolis()`/`batchShiftMetorpolis()` silently
  dropping the interaction term's contribution to `mean_sum` whenever the
  cluster mean or batch shift was updated with `include_interaction = TRUE`.
* Fixed `updateBatchCorrectedData()` only ever subtracting the batch shift
  `m_b` and never the interaction term `gamma_{k,b}`, so "batch-corrected"
  data for any (cluster, batch) cell with a real interaction effect still
  carried a leftover batch-specific offset the size of that interaction.
* Fixed `continueChain()`/`continueChains()` silently reverting a
  continued chain to `batch_weight_prior = "global"` and
  `include_interaction = FALSE` regardless of what the original chain
  used, and never forwarding the associated hyperparameters
  (`batch_coordinates`, `a_gamma`/`b_gamma`, `pp_tau2_shape`/`pp_tau2_rate`/
  `pp_mu_prior_sd`, etc.) - a continuation was silently changing what model
  was being fitted, not just resuming it. Also fixed the new weight-prior
  and interaction trace fields (`w_batch`, `eta_alr`, `gp_tau2`,
  `gp_length_scale`, `pp_mu`, `pp_tau2`, `gamma`, and their acceptance
  rates) not being combined with the original chain's samples when
  `keep_old_samples = TRUE`, so they were silently truncated back down to
  only the newly-sampled segment - including for the default
  `batch_weight_prior = "global"` case, where `w_batch`/`eta_alr` are still
  returned (just constant across batches) and so still need combining.
* Fixed `sampleMScalePosterior()` (the conjugate Gibbs update for the
  batch-shift variance hyperparameter `lambda_2`) computing the InvGamma
  posterior rate as `sum(m^2) / (4 * delta_2)` instead of the correct
  `sum(m^2) / (2 * delta_2)` - an erroneous extra factor of 0.5, live every
  sweep by default (`sample_m_scale = TRUE`), that systematically shrunk
  `lambda_2` and so over-shrunk every batch shift `m_b` toward zero more
  than the model's own prior warranted. Present identically in
  `mvnSamplerSeparationStrategy` (and hence `mvnSamplerMixed`, which
  inherits it).
* Fixed `sampleMPrior()` drawing the prior for the batch shift `m` as
  `N(mean, precision)` instead of `N(mean, 1/precision)`
  (`batch_shift_prior_precision` is a precision, so its standard deviation
  is the inverse square root, not the precision itself) - with typical
  hyperparameters this drew the initial `m` roughly three orders of
  magnitude too diffuse. Only affects `sampleFromPriors()`'s one-off initial
  draw (the ongoing Metropolis-Hastings step already used the correct
  density), so burn-in started from a badly-scaled point rather than the
  stationary posterior itself being affected. Present identically in
  `mvnSamplerSeparationStrategy`.
* Fixed `mvnSamplerSeparationStrategy`/`mvnSamplerMixed`'s `sigmaMHStep()`
  for a persistently empty cluster (`N_k(k) == 0`): despite the comment
  ("sample from the prior distribution"), it actually proposed an
  uncorrected, force-accepted random walk off the cluster's current
  (possibly stale) marginal scale `sigma`, rather than a fresh draw from the
  LogNormal(beta, xi) prior - an unbounded drift for any component with no
  members, inconsistent with the (correct) empty-cluster handling already
  used for `mu`/covariance elsewhere in the same file.
* Fixed the semi-supervised observed-data log-likelihood (and hence BIC)
  marginalising over every component even for items with a known (`fixed`)
  label, instead of using the joint density at the known label directly -
  this systematically inflated `observed_likelihood`/`BIC` for any
  semi-supervised fit, biasing `getBestChain()`'s BIC-based chain selection
  and any BIC comparison across models with different `fixed` vectors.
* Fixed `calcBIC()` (every sampler variant) not counting the extra free
  parameters contributed by the opt-in cluster x batch interaction term
  (`include_interaction = TRUE`) or a batch-specific weight prior
  (`batch_weight_prior = "partial_pooling"`/`"gp"`), biasing BIC comparisons
  in favour of the richer model whenever either feature is used (both
  contribute exactly 0 extra parameters in the default configuration, so
  ordinary fits are unaffected).
* Fixed `processMCMCChain()` computing every cluster-indexed point estimate
  (`mean_est`, `cov_est`, `mean_sum_est`, `cov_comb_est`, `weights`,
  `t_df_est`, `gamma_est`, `w_batch_est`, `allocation_probability`) by
  averaging/taking the median of the raw per-iteration arrays directly by
  component index, with no correction for label switching - only valid when
  every component happens to be permanently anchored by a fixed
  (semi-supervised) item, silently wrong otherwise (any unsupervised fit, or
  any semi-supervised fit with `K_max` above the number of labelled
  classes). Added `relabelChain()` (Equivalence Classes Representatives via
  the Hungarian algorithm on each iteration's overlap with a reference
  labelling, `clue::solve_LSAP`) and call it, after burn-in and before any
  point estimate, from both `processMCMCChain()` and `calcAllocProb()`.
* Fixed `processMCMCChain()` withholding `allocation_probability`/`prob`/
  `pred` entirely for a fully unsupervised fit (only ever computing them for
  a semi-supervised one) - once `relabelChain()` (above) makes an
  unsupervised fit's relabelled `alloc` just as well-defined as a
  semi-supervised one's, there is no reason a point-estimate predicted
  label shouldn't be available for an unsupervised fit too (e.g. for
  comparing recovered clusters against a known ground truth on simulated
  data, as `vignette("covariance_models")` does).
* Fixed `processMCMCChain()`'s `mean_sum_est`/`cov_comb_est` extracting the
  wrong (cluster, batch) column block whenever `K_max > 1` and `B > 1`:
  `mean_sum`/`cov_comb` are stored with the cluster index varying slowest
  (column/block position `(k - 1) * B + b`), but the extraction pulled
  contiguous blocks as if the batch index varied slowest, silently mixing up
  which cluster's estimate got paired with which batch's.
* Fixed `processMCMCChain()`/`calcAllocProb()` applying no burn-in at all
  (dropping every sample instead of none) whenever the effective burn-in
  was 0 (e.g. any `0 < burn < thin`): the fix for the earlier `seq(1, 0) ==
  c(1, 0)` bug (see above in this same pass) introduced `-seq_len(0) ==
  -integer(0)`, and indexing with an empty vector in R - negated or not -
  selects nothing, not everything (`(1:5)[-integer(0)]` is `integer(0)`, not
  `1:5`); every burn-in trim in both functions now guards this case
  explicitly.
* Fixed `processMCMCChain()`'s `batch_corrected_data`/`alloc` trimming
  silently collapsing to one fewer dimension than every other trimmed
  quantity (breaking `point_estimate_method = "mean"` outright, and
  returning the wrong shape/un-averaged values for `"median"`) whenever
  `P == 1` or `K == 1` respectively, from a missing `drop = FALSE`.
* Fixed `minVI(..., max.k = <value>)` throwing `object 'k_inds' not found`
  for every method except `"draws"` - `k_inds` was only ever assigned inside
  the `is.null(max.k)` branch.
* Fixed `prepareInitialParameters()` requiring *both* dimensions of an
  initial means/batch-shift/batch-scale matrix to be wrong before rejecting
  it (`&` where `|` was meant), so e.g. a matrix with the right number of
  columns but wrong number of rows silently passed validation.
* Fixed `generateBatchData()`/`generateBatchDataMVT()`/
  `generateBatchDataVaryingRepresentation()` (and the hand-written simulator
  in `vignette("batch_weight_priors")`) applying `batch_scale` as a
  standard-deviation multiplier (`Var = sd^2 * batch_scale^2`) when the
  fitted model applies it linearly to the variance (`Var = sd^2 *
  batch_scale`) - simulating with a given `batch_scale` and fitting the
  model back to it recovered a `scale_est` roughly the square of the value
  used to generate the data, not the value itself.
* Fixed `simulatePriorPredictive()`'s batch-shift draw using the stale,
  pre-fix `1 / (delta_2 * lambda_2)` scale instead of the corrected
  `sqrt(delta_2 * lambda_2)` (see the `sampleMPrior()` fix above) - this R
  mirror of the C++ prior was not updated when the C++ itself was fixed,
  so the prior predictive check's simulated batch shifts were roughly two
  orders of magnitude too diffuse.
* Fixed `simulatePriorPredictive()`/`simulatePosteriorPredictive()`
  erroring or silently misbehaving for two ordinary configurations:
  `diag(cov_comb) <- ...` failed outright whenever `P == 1` (a univariate
  dataset - `cov[, , k]` collapses to a bare scalar, not a 1x1 matrix, for
  which `diag<-` doesn't work), and `simulatePosteriorPredictive()`'s
  `mean_sum`/`cov_comb` extraction collapsed to the wrong shape whenever
  `K_max * B == 1` (a single cluster and a single batch), from the same
  class of missing-`drop = FALSE` indexing gotcha fixed elsewhere in this
  pass.
* Fixed a crash reported against `type = "MVN_LKJ"` (and, by inheritance,
  `"MVN_MIXED"`): `inv_sympd(): matrix is singular or not positive
  definite`, and, once that was fixed, `Mat::operator(): index out of
  bounds`. Root-caused via a gdb backtrace on a real crashing run: a
  random-walk proposal for the correlation matrix `R`, reparameterised via
  a Cholesky/partial-correlation transform, is guaranteed PD in exact
  arithmetic for any candidate - but not kept away from the boundary of the
  PD cone, and a proposal legitimately close to that boundary can be PD in
  exact arithmetic yet numerically singular in floating point (confirmed:
  eigenvalues down to ~1.4e-4, smallest nominally -1.3e-16 after
  symmetrising - a real, if rare, floating-point edge case, not a coding
  error in the reparameterisation itself). Two compounding bugs followed:
  (1) every `inv_sympd(proposed_cov)`-style call across
  `rMHStep()`/`sigmaMHStep()`/`batchScaleMetropolis()`/`sampleCovPrior()` in
  both `mvnSamplerSeparationStrategy.cpp` and `mvnSamplerMixed.cpp` used the
  throwing form uncaught, crashing on a numerically-degenerate proposal
  instead of simply rejecting it (the textbook-correct treatment of a
  proposal whose target density is numerically undefined); (2)
  `rMHStep()`'s regular branch called the non-throwing, output-parameter
  form of `arma::chol()` but never checked its boolean return value - on
  failure that form leaves the output matrix empty (0x0) rather than P x P,
  and the very next line indexed it assuming P x P. Every such call site is
  now guarded: a numerically-degenerate Metropolis-Hastings proposal is
  treated as an automatic reject (matching the `next`/`continue` pattern
  already used elsewhere in this file for degenerate individual-parameter
  proposals), and a numerically-degenerate *prior* draw (in
  `sampleCovPrior()`, and the empty-cluster branches of `rMHStep()`/
  `sigmaMHStep()`) is redrawn (a negligible-measure rejection of the
  pathological tail, not a bias on the prior) rather than either crashing
  or silently accepting a broken matrix.
* Fixed `relabelChain()` (and hence `processMCMCChain()`/`calcAllocProb()`)
  crashing on real (as opposed to this function's own synthetic test
  fixtures) MCMC output, via `R CMD check --run-donttest` on
  `plotBatchCorrection()`'s own example. Two compounding bugs: (1)
  `mcmc_output$samples` is 0-indexed (0..K_max-1) - the raw C++ sampler's
  own convention - but `relabelChain()` was written and tested assuming
  1-indexed labels, so `perm[samples[t, ]]` silently dropped any item
  whose label was 0 (R indexing with 0 selects nothing, rather than
  erroring), corrupting `samples`' length; (2) `mcmc_output$t_df`, read via
  `$` (which does partial matching), silently matched
  `t_df_proposal_window` for a non-MVT fit instead of returning `NULL` -
  there is no field literally named `t_df` on an MVN/MVN_LKJ/MVN_MIXED fit
  - so `has_t_df` was wrongly `TRUE` and every downstream `t_df` access
  then operated on a bare scalar instead of an (n_saved x K) matrix. Fixed
  by working in 1-indexed space internally (converting at the function's
  boundary) and switching every `mcmc_output$field` read in this function
  to `mcmc_output[["field"]]` (exact match only, returns `NULL` rather than
  guessing when a field is genuinely absent) respectively. The three
  synthetic test fixtures for this function were also corrected to use
  0-indexed labels, matching real sampler output, since the original
  (1-indexed) fixtures were self-consistent but not representative and is
  exactly what let both bugs through in the first place.

## Other changes

* `R CMD check` is now clean (0 errors, 0 warnings, 0 notes on every check
  not requiring pandoc, which was unavailable in the environment this was
  verified in - vignette rendering itself was checked separately, by
  running each vignette's extracted R code directly): added the missing
  `fitBatchMix()`-own-formals documentation for
  `auto_tune`/`n_burn`/`mu_proposal_window`/`cov_proposal_window`/
  `m_proposal_window`/`S_proposal_window`/`t_df_proposal_window`
  (`@inheritParams` does not resolve a comma-grouped `@param` tag from
  another function); declared the ggplot2/tidyr non-standard-evaluation
  column names (`.data`, `Acceptance_rate`, `Chain`, `Iteration`,
  `Parameter`, `iteration`, `value`) via `utils::globalVariables()`, the
  standard fix for "no visible binding for global variable" NOTEs on
  NSE-heavy plotting code; added `.Rbuildignore` entries for `.claude`,
  `.Rhistory`, `figure`, `vignettes/figure` and `Rplots.pdf`, and removed
  the (untracked, regenerable) stray copies of the latter two that had
  accumulated locally.
* Removed `src/RESHUFFLE/`, an earlier, uncommitted, non-compiling
  architecture experiment superseded by the above.
* **Four vignettes**, each a self-contained worked example following the
  same loop (simulate against a known ground truth, fit several chains,
  check MCMC diagnostics via `print()`/`summary()`, and verify recovery),
  replacing what were six more narrowly-scoped and partly-overlapping
  documents:
    - `vignettes/batchmix_workflow.Rmd` ("Getting started"): the full
      loop end to end on `type = "MVN"`, including the prior/posterior
      predictive check bracket (`simulatePriorPredictive()`/
      `simulatePosteriorPredictive()`).
    - `vignettes/covariance_models.Rmd`: comparing `"MVN"`, `"MVT"` and
      `"MVN_LKJ"` - cluster-count comparison via BIC, MVT's robustness to
      heavy-tailed data, and LKJ correlation recovery.
    - `vignettes/batch_weight_priors.Rmd`: `"global"`, `"partial_pooling"`
      and `"gp"` batch-weight priors on a simulated six-batch scenario with
      a smooth assay drift and a genuine step change in per-batch class
      proportion.
    - `vignettes/probit_missing_censored.Rmd`: `type = "MVN_MIXED"` for
      binary/probit columns and censored entries.
* Added `tests/testthat/test-new-features.R`, regression tests for each of
  the bugs above and for the new features' basic recovery properties.
