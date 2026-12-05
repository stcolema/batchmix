# Adversarial review of batchmix 3.0.0, second pass

Date 2026-12-05. Branch `develop` at `f96c2b4`. Reviewers: Claude (four independent reviewers covering the core sampler, the density-specific samplers and prediction, the R layer, and the code structure), at the request of Stephen Coleman. Confidence levels are the reviewers', checked by the coordinating reviewer where marked "re-checked".

## Scope and method

The review read the C++ samplers, drivers and prediction code, and every R file except `RcppExports.R`. It re-derived each kernel by hand and checked suspect behaviour numerically against a build made from a `git archive` copy. The reproduction scripts were kept outside the repository and are not preserved.

The first review (`adversarial_review_20261026_1721.md`) was read first. Its fixes were not re-reported, and none was found to be wrong. That review did not exercise `continueChain()` or `predictNewBatch(X_new = ...)`, and most of the serious defects below are in those two paths.

Test suite at `f96c2b4`, R 4.3.3: 1773 passed and 0 failed in CRAN mode. The 11 tests skipped there were re-run with `NOT_CRAN=true` and the optional packages installed: 1067 passed and 0 failed across those four files.

## Repository state

All of the remote branch tips (`main`, `no_salso`, `separation-strategy`, `batch-specific-weights`) have byte-identical trees in `develop`'s history. No committed content has been lost.

`develop` shares no ancestor with `main` because the history was rewritten. The commits from 2022-06 to 2022-10 survive as individual commits only on `main`.

`main`, which is GitHub's default branch, is the pre-3.0.0 code.

## Confirmed defects

### High

| # | Where | Defect | Evidence | Confidence |
|---|---|---|---|---|
| H1 | `src/sampleSemisupervisedMVNSeparationStrategy.cpp:140-142` | When a starting covariance is supplied, only `cov` is overwritten. `R`, `sigma` and `Sigma_mat` keep their prior draws, and `r_log_det` comes from the prior `R`. The MH moves for `R` and `sigma` then build proposals from the prior draws but score the current state at the supplied `cov`, so the state is inconsistent. | A continued MVN_LKJ chain had 1 distinct value of `cov[1,1]` in 300 saved draws, with `r` and `sigma` acceptance both 0; the original chain had acceptance 0.22-0.27. The frozen trace looks converged. Re-checked by reading. | High |
| H2 | `R/continueChain.R:208-241` | The fit does not store `column_type`, `censor_code` or `eta`, and `continueChain()` does not pass them on. The MVN_MIXED driver also takes no initial values. | A continued MVN_MIXED fit had a binary column's latent values in {0, 1}, i.e. modelled as Gaussian; its batch scale ranged 1.15-5.4 instead of being pinned at 1; `eta` went from 3 to 1. With `keep_old_samples = TRUE`, the draws of two different models are joined. | High |
| H3 | `R/continueChain.R:148` with `R/batchSemiSupervisedMixtureModel.R:216-222` | The last draw's labels are passed back as the starting labels. If component 0 is empty, the labels are recoded to 0..K'-1 but the parameters stay in their original order. If component 0 is occupied but a later component is empty, the run stops with "not all contiguous integers". | Unsupervised MVN with `K_max = 6`, 10 seeds: 4 runs errored, 5 recoded silently, 1 was correct. Most over-fitted fits are affected. Re-checked by reading. | High |

### Medium

| # | Where | Defect | Evidence | Confidence |
|---|---|---|---|---|
| M1 | `R/predictNewBatch.R:559-563` | The C++ code returns `final_S_proposal_window` on its internal scale. R inverts it and passes it straight back to C++, so the new batch's scale is proposed with the reciprocal of the tuned window. The `else` branch makes the opposite error: it passes the user-scale value without inverting it. | Training batches of 400 items: in 8 of 20 composition draws the new batch's S never moved. With the window corrected, its spread across draws fell from about 2.5 to about 0.7. Re-checked by reading. | High |
| M2 | `R/predictNewBatch.R:325`; `src/predictNewBatchMVNMixed.cpp:135` | The new batch's S is drawn from the prior for every column, binary columns included, and never updated. This breaks the documented constraint S = 1 on probit columns: P(y = 1) becomes Φ((μ+m)/√S). | New-batch S on a binary column ranged 1.24-2.14, against exactly 1 in the fit. | High |
| M3 | `R/runBatchMix.R:314`, `R/fitBatchMix.R:116`, `simulatePriorPredictive()`; `NEWS.md:47-55` | The main entry points default to `alpha = 1`, so the global weight prior is Dirichlet(1). NEWS describes the previous global default as Dirichlet(1/K_max), but that is only the default of the low-level `batchSemiSupervisedMixtureModel()`. `main`'s `runBatchMix()` also used `alpha = 1`. Every B = 1 fit uses the global prior. | The package's own `overfitted_weight_priors.R` shows 7.3 of 8 components occupied under Dirichlet(1), against 4.1 under Dirichlet(1/K_max). Re-checked against both branches. | High |
| M4 | `R/continueChain.R:183` | `rho` restarts at its last draw while `theta` keeps its original value, so the batch-scale prior mean theta/(rho-1) changes on continuation. | 0.5 became 0.738. | High |
| M5 | `R/continueChain.R:106, 119, 195-206` | The tuned covariance window is replaced by the original one, and the LKJ `r`/`sigma` windows are not passed at all. Weights, `eta_logit`, `pp_*`, `gamma`, `gp_beta` and `lambda_2` restart from prior or initial values, so the joined trace has a jump. `means[, , last]` drops a dimension, so `K_max = 1` or `P = 1` errors. | Error reproduced for `K_max = 1`; the rest by reading. | High (state), Medium (impact) |
| M6 | `R/plotPredictiveCheck.R:82, 128` | Censored and NA cells are removed from the observed statistic but not from the replicated statistic. | Data simulated from the true model, left-censored at -0.5, gave a posterior predictive p-value of 0. | High |
| M7 | `R/relabelChain.R:99` (docs at lines 30-36) | The Hungarian assignment runs over all K components, so a component anchored by fixed items can be permuted. The documentation says anchored components are never moved. | A fixed item's label changed 0 → 1 after relabelling. | High (mechanism), Medium (frequency) |
| M8 | `R/convergenceDiagnostics.R` (`calcBICM`) | The function returns the best-draw BIC, max_t (2 l_t − ν_t log N), and attributes it to Raftery et al. (2007). Their BICM is 2 l̂_max − d̂ log n, with the moment estimators l̂_max = l̄ + s_l² and d̂ = 2 s_l² (their eq. 18; the estimators on p. 14). They also note that the largest observed log-likelihood "can be quite large[ly]" below l_max when there are many parameters. So the package's values are not BICM as published and are not comparable with it. | Re-checked against the paper's text (see References). | High |

### Low

| # | Where | Defect |
|---|---|---|
| L1 | `R/convergenceDiagnostics.R:279-281` | `assessConvergence()` uses `floor(n_iter/2)` as burn-in and ignores the chain's `n_burn`. With `n_burn > n_iter/2`, the diagnostics include draws taken while the proposals were still adapting. |
| L2 | `convergenceDiagnostics.R:227, 282`, `asDraws.R:19`, `predictiveChecks.R:418` | `ceiling((burn+thin)/thin)` drops ceiling(burn/thin) draws, whereas `processMCMCChain()` drops floor(burn/thin). They differ by one when burn is not a multiple of thin, so the diagnostics and the point estimates use different draws. Re-checked. |
| L3 | `predictiveChecks.R:419` | `seq(first, n_saved)` counts down when `first > n_saved`, giving "subscript out of bounds" instead of the intended message. |
| L4 | `convergenceDiagnostics.R:76` | The tail-Rhat fold uses the median of the split halves, not of all draws. It disagrees with `posterior` for odd chain lengths: 0.19 at n = 11, 3e-5 at n = 1001. |
| L5 | `predictFromMultipleChains.R:172-209` | For unsupervised fits `allocation_probability` is all zeros. For semi-supervised fits each chain is aligned to its own last draw, then averaged across chains, so unanchored components can be mixed between chains. |
| L6 | `processMCMCChain.R` | `latent_data` keeps its burn-in. `pp_mu`, `pp_tau2`, `gp_beta` and `eta_logit` are not relabelled along with `w_batch`. |
| L7 | `src/sampler.cpp:470` | An explicit `gp_length_scale = 1` with `"matern32"` is silently replaced by the calibrated prior mode (5.57), because 1.0 is used as the "not supplied" sentinel. |
| L8 | `R/prepareInitialParameters.R`; `src/mvnSampler.cpp:~505` | `initial_batch_scale <= 1` is not rejected; it crashes in `randg()` with an opaque message. |
| L9 | `R/batchSemiSupervisedMixtureModel.R:92, 215-222` | No check that the number of distinct initial labels is at most `K_max`; the result is an index-out-of-bounds error. |
| L10 | `checkProposalWindows()` | Validates 5 of the 11 windows. |
| L11 | `tests/testthat/test-predictive-checks.R:142-155` | The censoring test recomputes the masking itself and never inspects the function's output, so it could not catch M6. |
| L12 | `tests/testthat/test-convergence-diagnostics.R:114` | Compares only `max(bulk, tail)` with `posterior`, which hides L4. No test uses a burn-in that is not a multiple of thin, so L2 is never exercised. |

### Nits

* The docs give the mode of the matern32 `gp_tau2` prior, InvGamma(2, 4), as 1; it is 4/3. They also say "starts it at", but with the default `sample_gp_hyperparameters = FALSE` the value is held fixed.
* The comment at `genericFunctions.h:442-447` says the 1/n^0.6 step "guarantees the total amount of adaptation is finite". That is false: the series diverges. Validity actually comes from freezing adaptation at `n_burn`, which the code does.
* `createSimilarityMat.cpp:26`: `N - 1` underflows for N = 0.
* `sampler.cpp:213-222`: `max_comp_prob` is stale for fixed items. It is currently unused for them.
* First review's Observation 4: the overstatement that rescaling S is "exactly compensated" also appears in `vignettes/covariance_models.Rmd`.
* clang `-Winconsistent-missing-override` fires 8 times: `mvtSampler.h:187` and 7 times in `mvnSamplerMixed.h`.

## Plausible, not verified

* In `.ppMuTau2PosteriorMean` and `.gpBetaPosteriorMean`, prediction conditions on plug-in hyperparameters and row-centred logits rather than on posterior draws. New-batch weights may be slightly under-dispersed.
* With missing entries (MVN, MVT, LKJ), the likelihood and BIC are computed on the imputed data. That caveat is stated only for MVN_MIXED.
* For MVN_MIXED, the empirical-Bayes `mu_0` and `delta_2` use raw 0/1 values and censoring bounds, which are not on the latent scale. The diffuse κ makes this nearly harmless.
* `calcBICM()` decides whether a chain is "already burned" differently from `.batchmixRetainedDraws()`, so chains processed with burn < thin are burned twice.
* `arma::randg` under RcppArmadillo's `ARMA_RNG_ALT` seeds a fresh `mt19937_64` from a single R uniform on each call. It is reproducible, but not R's `rgamma`. No practical bias is expected.

## Checked and found correct (new in this pass)

* `pointwiseLogLik()` marginalises over the labels, which is the right quantity for loo/WAIC. It handles NA coordinates exactly and is invariant under relabelling. Its row sums reproduce the sampler's observed-data log-likelihood to 1e-8.
* `relabelChain()` applies each permutation consistently to every parameter array.
* Parallel chains get one L'Ecuyer stream each, and the user's RNG state is restored.
* Rank-normalised Rhat and bulk/tail ESS agree with `posterior` 1.5.0 except for L4.
* The GP whitened joint hyperparameter move was confirmed by a prior-only chain: quantiles matched InvGamma(2, 4) and the length-scale prior to within about 2%.
* The prior predictive matches the C++ priors, including the sum-to-zero partial-pooling mean.
* All four drivers update in the order impute → weights → MH → allocation, and stop adaptation at `n_burn`.
* `minVI()` and `VI.lb()` match the Wade and Ghahramani (2018) lower bound.

## Structure

The C++ hierarchy is `sampler` ← `mvnSampler` ← `mvtSampler`, and `sampler` ← `mvnSamplerSeparationStrategy` ← `mvnSamplerMixed`. There is no virtual inheritance and there are no pointers.

Measured duplication:

| Code | Shared |
|---|---|
| The four `sampleSemisupervised*.cpp` drivers, pairwise | 73-90% |
| The four `predictNewBatch*.cpp` files, pairwise | 93-97% |
| The 22 methods with the same name in `mvnSampler` and `mvnSamplerSeparationStrategy` | 380 of 386 lines |

The MVN and LKJ classes have already drifted apart. LKJ guards against a failed `inv_sympd` in `batchScaleMetropolis`; `mvnSampler` does not.

Recommendations, in order:

1. **Store the resolved model specification on the fit and continue with `do.call(engine, modifyList(spec, warm_start))`.** This removes H2, M4 and M5 at the source. With a C++ hook that sets the starting covariance through `R` and `sigma` (H1) and contiguous relabelling of the warm start (H3), it covers the whole continuation path. No API change. Recommended.
2. **Delete the dead code, about 300 lines.** This covers `diagRSigmaOnlyChain2`, the unused functions in `genericFunctions`, the pivot-era `multinomialLogit*` functions (comments wrongly cite them as the live kernel), the unused members, and the `"MSN"` branch. Zero risk. Recommended.
3. **Add `override`, delete the shadowed `n_param_*` members and the duplicate `mvtSampler::calcBIC`, and make `calcBIC` non-pure in `sampler`.** Recommended.
4. **Replace the four drivers with one templated driver, and the four `predictNewBatch*` files with one templated predictor**, keeping the four exports as thin wrappers. About −1000 / +270 lines. Add golden fixtures for interaction, GP weights, warm start and prediction first, because the RNG call order must not change. Recommended after steps 1-3.
5. **Make LKJ derive from an MVN core.** About −500 lines; it closes the drift. Do it only after step 4 and with wider golden coverage. Medium confidence.
6. **Replace MVN_MIXED's copy-and-modify overrides with a column mask.** Conditional on step 5 and on the MVN_MIXED golden fixture passing unchanged.
7. **Merge the three `getSampled*` functions into one internal helper.** This also fixes a latent naming bug for B or P ≥ 10 (`sort(as.numeric(interaction(...)))`). Optional.

Leave alone:

* splitting `sampler` into strategy objects;
* `mvtSampler : mvnSampler`;
* a runtime factory;
* the R entry-point layering, which is mid-way through a deprecation cycle;
* `priorOnlyChains.cpp`;
* header hygiene, unless those files are touched anyway.

## Suggested order of work

1. Fix M1 and M2. They are one-line changes in prediction, with a regression test each.
2. Fix continuation (H1-H3, M4, M5) through structural recommendation 1, with tests for continuing MVN_LKJ, MVN_MIXED and over-fitted fits.
3. Decide on M3: either change the default to 1/K_max, or correct NEWS and the docs. Either changes results, or the record of past results, for B = 1 fits. M3 is the author's call.
4. Decide on M8: either implement Raftery's moment-based BICM, or rename the current statistic (for example "best-draw BIC") and drop the attribution.
5. Fix M6 and M7, then the Low items and the tests that cannot fail.
6. Make structural recommendations 2-4.

## References checked

* Raftery, A. E., Newton, M. A., Satagopan, J. M. and Krivitsky, P. N. (2007). Estimating the integrated likelihood via posterior simulation using the harmonic mean identity. In *Bayesian Statistics 8*, 1-45. OUP. Eq. (18) and the moment estimators on p. 14 were read in the PDF at sites.stat.washington.edu/raftery/Research/PDF/newton2007.pdf.
* Wade, S. and Ghahramani, Z. (2018). Bayesian cluster analysis: point estimation and credible balls. *Bayesian Analysis* 13(2), 559-626. Cited for the VI lower bound, which was checked against the code. The paper was not re-read for this pass.
* Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner, P.-C. (2021). Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC. *Bayesian Analysis* 16(2), 667-718. Agreement was checked numerically against the `posterior` package, not against the paper's text.
