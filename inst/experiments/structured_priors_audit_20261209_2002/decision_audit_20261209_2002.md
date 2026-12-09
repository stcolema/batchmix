# Keep, trim or drop? An independent audit of the structured-priors extension to `batchmix`

Branch `ccr-79f6fe3a-vu0xty`, commits c8387ad and 866c66a, base 702951d. Audit date 2026-12-09.
Scratch work: `/tmp/claude-0/s/685317286829/scratchpad/audit/decision/` (`recompute.R`, `oracle_exp2.R`,
`rerun.R`, their outputs, and `own_assessment_before_review.md`, which I wrote before opening the self-review).
I edited nothing in the repository.

Confidence levels are my probability that a claim is true as stated. "Verified" for a reference means I found
the paper with the stated venue in this session. It does not mean I read the full text.

## 1. Verdict

| Piece | Recommendation | Confidence |
|---|---|---|
| (d) translation move | **Keep and make it the default** in 3.0.0. Keep a switch to turn it off. | 0.80 |
| (e) half-normal shift-SD prior with collapsed update | **Keep as opt-in, marked experimental**. Do not make it the default until the Geweke signal (M9) is resolved and a few-batch check is done. Consider it for the default in a later major version. | 0.70 |
| (a) `batch_info` | **Keep as opt-in, marked experimental**, with rank and extrapolation warnings. Its scope is new-batch prediction. Revisit after the decisive experiments in section 6. | 0.60 |
| (b) `class_hierarchy` | **Move out of the main package** to a branch or an experimental add-on, pending evidence. **Drop `hierarchy_share_scales`.** | 0.70 for the hierarchy, 0.80 for scale sharing |
| (c) `generateStructuredBatchData()` | **Keep**, reduced to the batch-covariate part if (b) leaves. Document that it simulates from the model's own assumptions. | 0.60 |
| (f) fixes (truncated-normal tail, stale Geweke driver) | **Keep**, as a separate commit. | 0.90 |

## 2. What the evidence is

There are four empirical studies. All are simulations from `generateStructuredBatchData()` and none uses real data.

1. `structured_priors_20261209_0658`, experiment 1: a held-out batch with and without `batch_info`. 2 truths x 2
   arms x 40 datasets. **Default sampler only.**
2. The same file, experiment 2: a rare class with no hierarchy, the true hierarchy or a wrong one. 3 arms x 40 datasets.
   Default sampler only.
3. `structured_priors_width_20261209_1243` (a rerun of `_1211`): 5 sampler/prior arms x with/without `batch_info` x
   2 truths x 40 datasets. This is the only study that varies (d) and (e).
4. `structured_priors_ess_20261209_1255`: effective sample size (ESS) for 3 datasets x 3 arms.

There are also correctness checks: the prior-recovery tests in `tests/testthat/test-structured-priors.R` and the
Geweke runs. The Geweke results are reported only in prose. No output files are stored, so I could not recompute them.

Feature by feature, the designs are: (a) one design (eight batches, one fixed held-out covariate configuration),
reused in studies 1 and 3; (b) one design (study 2); (b)'s scale sharing, none; (c) no evaluation as such; (d) one
prediction design plus 3 ESS datasets; (e) the same prediction design, three scales. So each feature has at most
one design (confidence 0.95).

### 2.1 Do the files support the numbers in NEWS and the self-review?

I recomputed everything from the CSVs (`recompute_out.txt`). Most numbers match. The exceptions:

* **ESS of `lambda_2`.** NEWS says the ESS was "2 to 15 in 500 saved draws, and as low as 4 for `lambda_2`". The stored
  ESS results give 1.8 to 5.0 for `mu_11` and `m_11`, and 2.0, 58.6 and 78.9 for `log lambda_2`. The value 15 and the
  value 4 for `lambda_2` do not appear in any stored file. The self-review's H2 repeats "4 for `lambda_2`", yet two
  sentences later it gives the correct range of 2 to 79, so it contradicts itself. This is minor, but it is a
  factual error (confidence 0.85; a run that was not saved could have produced 4 and 15).
* **"4 to 6 times wider than needed".** The default-arm width was 5.93 (and 6.22 in study 1) against 1.32 under the
  half-normal prior. That is a factor of 4.5 to 4.7, and against the translation move alone (4.70) it is 3.6. "About
  4.5 times" is supported; "up to 6" is not shown in any stored file (confidence 0.8).
* **"Scales 0.25 and 1 gave nearly the same results."** This is true of RMSE (within 0.03). It is less true of coverage:
  with informative covariates withheld, coverage was 0.856 at scale 0.25 against 0.914 at scale 1. The self-review
  states this; NEWS does not.
* **Self-review: the default arm moved by "up to 1.65 (SD 0.67)" on a rerun.** That is the null-truth cell only. In
  the signal cell it moved by up to 2.20 (SD 0.74). The understatement goes against the review's own point.
* **Everything else checks out**: the RMSE drop of 0.25 to 0.62 from the translation move (paired SE 0.09 to 0.12);
  RMSE 0.54 to 0.28 and width 4.7 to 1.3 under the half-normal prior with covariates; coverage 0.956; shift SD 0.22
  against 0.20; null coverage 0.85 and 0.87 (SE 0.03 to 0.034); experiment 2's -0.011 (SE 0.038) and +0.315 (SE 0.084).

### 2.2 Was the default arm a fair baseline? No (confidence 0.9)

This matters for interpreting study 1.

* The same data fitted with a different MCMC seed (study 1 against the default, no-covariate arm of study 3, which
  differ only by `set.seed(seed + 1e5)` before the fit) changes the per-dataset RMSE with an SD of **1.11**. The
  mean RMSE of that arm is 1.3. Per-dataset default-arm results are therefore mostly Monte Carlo noise.
* The 1211 to 1243 rerun changed the per-dataset RMSE of the default arm with covariates by SD 0.70, against 0.10
  for the translation arm and 0.05 to 0.07 for the half-normal arms.
* The ESS of `mu_11` and `m_11` under the default sampler was about 2 in 500 saved draws.

So the study 1 estimate of `batch_info`'s effect (-0.70 RMSE with signal, +0.17 under the null) is right in sign
but inflated by noise. The fair comparison uses study 3 with the sampler held fixed:

| Sampler held fixed | Truth | ΔRMSE (with − without `batch_info`) | ΔCoverage | ΔWidth |
|---|---|---|---|---|
| translation | covariates | **−0.87 (SE 0.08)** | +0.07 (0.02) | −0.53 (0.12) |
| translation | none | +0.05 (0.03) | −0.01 (0.02) | +0.56 (0.05) |
| translation + HN(0.5) | covariates | **−1.15 (SE 0.10)** | +0.07 (0.04) | −3.60 (0.20) |
| translation + HN(0.5) | none | +0.07 (0.04) | −0.02 (0.03) | +0.32 (0.06) |

The benefit in a well-specified case is large. The cost under the null is small in RMSE and slightly wider
intervals (confidence 0.85, *for this design*).

### 2.3 Design weaknesses (each confidence 0.85 or more unless stated)

* **The simulations are well specified by construction.** Data come from exactly the model's regression (Gaussian
  linear covariate effects, Gaussian residual shifts) and exactly its lineage structure. That makes this a
  best-case test: there is no nonlinearity, no covariate interaction, no class-specific batch effect, no drift and
  no heavy tails.
* **The initial values are oracle.** Study 1 and study 3 pass `initial_labels = sim$labels[tr]`, the true labels,
  for the unlabelled items. Allocation uncertainty during burn-in is removed. Neither the code comments nor the
  self-review mention it.
* **One prediction configuration.** The held-out batch is always batch 8 (operator b, machine m1, buffer age 7),
  every factor level is seen and the numeric covariate is interpolated. Unseen levels and extrapolation (M7) are
  never exercised.
* **The covariate design is near-saturated.** It has six columns of rank 4 on seven batches. This plausibly
  explains the null under-coverage, but it was also never varied. There is no 2- to 3-batch design and no
  confounded design.
* **Experiment 2 could not show a recall benefit.** I recomputed the oracle Bayes classifier: the same simulated
  datasets, the true means, shifts and weights, and the posterior mode. Its recall of the rare class is **0.23**
  (`oracle_exp2_out.txt`); the model achieved 0.17 to 0.19 in every arm. There were at most about 0.05 of headroom.
  The recall comparison is uninformative by design, not evidence against the hierarchy (confidence 0.8). The RMSE
  comparison is informative. Its 95% interval for the true hierarchy's benefit is (−0.085, +0.063) on a baseline of
  0.49, so benefits larger than about 17% are ruled out *in this design*.
* **The "wrong hierarchy" arm is a gross error.** It moves a whole class to the other lineage, with lineages
  separated by `node_sd = 3`. Realistic annotation errors, such as a mis-nested sub-lineage, may hurt less. The
  harm estimate is an upper-end scenario (confidence 0.6).
* **Multiplicity.** About 16 cells x 3 metrics in study 3, plus a post-hoc choice of Geweke statistic. The main
  effects (translation in the signal-with-covariates cell, the half-normal width effect, `batch_info` under signal)
  have z of 6 to 20 and survive any correction. The null-coverage shortfalls (z of about 1 to 1.5 each, with
  correlated cells) and the null RMSE costs (z of about 1.7) would not survive a Bonferroni correction.
  The *pattern* matters more: in all six half-normal cells with no real structure, coverage is below 0.90, and
  against the translation move alone the paired coverage difference is −0.09 (SE 0.025) and −0.11 (SE 0.033).
* **Power.** With n = 40 and paired SDs of 0.15 to 0.7, the minimum detectable RMSE effect is roughly 0.07 to 0.3.
  That is adequate for the large effects and inadequate for anything subtle (for example, `batch_info`'s null
  cost, or the scale sensitivity of the half-normal prior).
* **No real data at all**, although the maintainers already hold one dataset with exactly the `batch_info`
  structure (Stockholm: weeks nested in four assay runs; see `stockholm_serology.R`).
* **No timing.** Computational cost is asserted (M8), not measured.

## 3. Piece by piece

### (d) Translation move

*Benefit.*
* The ESS of non-identified quantities rose from about 2 to about 500 in 3 of 3 datasets. The identified sum
  `mu + m` stayed at 300 to 500, as theory predicts.
* New-batch RMSE improved by 0.25 to 0.62 in all four cells (z of 2.8 to 8.5).
* Theory: a Gibbs draw along the orbit of the translation group, whose Haar measure is Lebesgue measure, so no
  Jacobian is needed. This is a textbook case of Liu & Sabatti (2000) (verified). I checked the conditional in
  `translateLocations()`: the precision is `B tau I + sum_k kappa_k Sigma_k^-1` and the mean is consistent. It
  conditions on `classPriorMean()` and `m_prior_mean`, so it stays valid with `batch_info` and the hierarchy. The
  LKJ/mixed kernels use the same N(centre, Sigma/kappa) class-mean prior, so it is valid there too. Binary columns
  pin only their scale, not their shift, so the move does not break that constraint (confidence 0.85).

*Cost.* About 60 lines of C++, one P x P Cholesky factorisation per sweep, and no tuning parameters. The only cost
of making it the default is that fits are no longer bit-identical to 2.x. But 3.0.0 already breaks the result
structure (`cov_comb` and `latent_data` were removed), so the reason given in NEWS for leaving it off ("only so that
existing analyses reproduce exactly") is weak. A user who needs bit-identical output can set
`translate_locations = FALSE`.

*Risk to users.* None of note: the posterior is unchanged. Leaving it off is the risk. Every default fit
currently reports `lambda_2`, new-batch predictions and batch-corrected data (which subtract `m_b`) from a
chain that has not mixed over a direction that changes them.

*Validation gap.* No Geweke run is reported for the translation move under the default inverse-gamma prior, or
for MVT. The prior-only test covers it only together with the half-normal prior. This is cheap to close before the
switch.

### (e) Half-normal prior on the shift SD, with the partially collapsed update

*Benefit.* It is large only where the true residual shifts are small relative to δ (the data's marginal SD, which
includes class separation). In that case, against the translation move alone, RMSE fell by 0.26 (SE 0.04) and width
by 3.4 (SE 0.16), with coverage 0.96. Elsewhere RMSE was unchanged, intervals were 0.3 to 0.85 narrower, and
coverage dropped from 0.93 to 0.96 (over-coverage) to 0.85 to 0.91 (slight under-coverage). The argument against
the inverse-gamma floor is standard (Gelman 2006, verified). The prior's mode at zero is in the spirit of
penalised-complexity priors (Simpson et al. 2017, verified; they favour an exponential prior on the SD, which,
like the half-normal, has positive density at zero).

*Cost.*
* About 160 lines of new numerical code: an eigenbasis per batch, a slice sampler, and a collapsed regression step
  of size PJ x PJ.
* It is not available for MVT.
* Two funnels have already appeared and been fixed (H3). The interaction and hierarchy variance components remain
  centred and untested near zero.
* The Geweke harness cannot resolve errors below |z| of about 4.5, and the structured configuration shows a
  sign-consistent `log lambda_2` signal: 8 of 8 runs negative, sign-test p ≈ 0.008 two-sided, with the statistic
  chosen post hoc.
* It changes the posterior, so it is a modelling choice and its scale is a new prior assumption.

*Risk.* Mild under-coverage when batch effects are large. More importantly, the scale has an untested effect with
2 to 3 batches, which is common in cytometry: few runs, many cells. Over-confident new-batch intervals are the
failure mode a user would least easily detect.

*Verdict.* Keep it as an opt-in, documented as experimental. Make it a candidate for the default once M9 is
resolved and a few-batch sensitivity check exists. The evidence is too narrow to make it the default now
(confidence 0.7).

### (a) `batch_info`

*Benefit.* It helps where its target applies: predicting a batch from its covariates, with the shifts truly driven
by them (ΔRMSE −0.87 to −1.15, interval width cut by up to 3.6). The cost without structure is small: RMSE +0.05 to
+0.10 and slightly wider intervals.

*Where it does not matter.* The man page itself says that with many cells per batch the prior centre moves the
fitted shifts little. Cytometry batches have thousands of cells, so classification and batch correction of
*observed* batches will barely change (confidence 0.75, by argument; not tested). The value is concentrated in two
places: `predictNewBatch()` without data, and batches whose composition makes the shift poorly identified (for
example, a batch with essentially one class). Neither has been tested with data that depart from the model.

*Cost.*
* About 270 lines of R and about 160 of C++, plus a collapsed variant under (e).
* Interacts with all four covariance types and with prediction, continuation, the prior predictive and the BIC trace.
* Risks: confounding with biology, which the model cannot detect (M6); silent linear extrapolation (M7); rank
  deficiency with few batches and no warning (M5); and users reading `batch_info_scale` as "which covariate drives
  the batch effect" when J is close to B.

*Verdict.* Keep as opt-in, marked experimental. Before release, add the rank warning and the out-of-range warning,
and document plainly that it is a prediction tool. Settle keep or drop with the experiments in section 6
(confidence 0.6; the main uncertainty is how often users predict batches without data).

### (b) `class_hierarchy` (and `hierarchy_share_scales`)

*Benefit.* None detected in the one design that should favour it (ΔRMSE −0.011, 95% CI −0.085 to +0.063). The
recall test had no power (section 2.3).

There is also a structural reason to expect little gain in classification. A lineage prior pulls a rare class's
mean *towards its siblings*. That is exactly the direction in which it is confused with them, so better-estimated
means need not translate into better separation (confidence 0.6; an argument, not a result).

*Harm.* A wrong hierarchy raised RMSE by +0.315 (SE 0.084) and was worse in 29 of 40 datasets. With these numbers,
the expected change in loss is negative only if the user's probability that the hierarchy is wrong is below
0.011 / (0.011 + 0.315), or about 3.3%. Even allowing that the "wrong" arm is a gross error, the asymmetry is
unfavourable (confidence 0.7).

*Cost.* This is the largest share of the new C++, about 250 lines for the hierarchy and 150 for scale sharing. It
touches every class-mean kernel in all four covariance types. It requires labelled items in every class under a
node. Scale sharing has a heavy-tailed prior predictive (log SDs from −10.7 to 11.3, M4), and the test was changed
to accommodate that rather than the prior. Scale sharing has no experiment of any kind.

*Verdict.* Move it out of the main package, to a branch or an "experimental" add-on, until a real-data benefit is
shown. Drop scale sharing outright (confidence 0.7 / 0.8). If the maintainers keep it, it must at least be marked
experimental, with the wrong-hierarchy result stated in the documentation.

### (c) Simulator

It is useful for users' own simulation studies and for tests, and it costs little (178 lines). Its risk is
circular validation: every result in this extension comes from data generated by the model's own assumptions. Keep
it, but say so in its documentation and add misspecification options (nonlinear covariate effects, class-specific
shifts, t-distributed residuals). If (b) leaves the package, remove the hierarchy branch (confidence 0.6).

### (f) Fixes

* The `rTruncNormPositive()` change returns the excess over the bound, which avoids cancellation (correct by
  algebra; confidence 0.85).
* The `geweke_sep.cpp` repair restores a validation tool.

Both are independent of everything else. Keep them, ideally cherry-picked into a separate commit so they do not
ride on the fate of (a) and (b). Add a skip-on-CRAN test that compiles the Geweke drivers (L6) (confidence 0.9).

## 4. Decision-theoretic framing

Plausible user losses, in rough order of how often they apply in cytometry:

1. **Misclassification of cells in observed batches** (0-1 loss or log score). It is affected by none of (a), (b),
   (d), (e) to first order: the identified sums `mu + m` mix well and are informed by thousands of cells. (b) could
   in principle matter for rare populations; there is no evidence that it does.
2. **Batch-corrected data** (squared error of corrected values, used for downstream clustering or thresholding).
   This depends on `m_b`, which carries the non-identified offset. Under the default sampler the corrected data
   wander as a block. That is harmless for relative comparisons and harmful for absolute thresholds and for
   Monte Carlo summaries. (d) reduces this loss at no modelling cost.
3. **Calibrated prediction for a new batch** (interval score or log predictive density). Here (d) helps always,
   (e) helps a lot when batch effects are small relative to class separation and slightly under-covers otherwise,
   and (a) helps a lot when the covariates explain the shifts and the new batch's covariates lie within the
   training range.

Scenarios:

* **A typical user** (a few to tens of batches, many cells, no covariates, classification and correction as the
  goal). (d) reduces expected loss; (e), (a) and (b) are neutral to slightly negative, because the extra options
  invite mis-specification.
* **A user planning acquisitions who predicts a run before measuring it** (the instrument and lot are known, the
  data are not). (a) together with (d), and probably (e), is a large gain if the covariates are causal and
  in range. It is a loss with over-confident intervals if the covariates are confounded with sample type or
  extrapolated.
* **A user with a known lineage tree and rare populations.** (b) has an unproven gain and a demonstrated loss if
  the tree is wrong. The loss is invisible to the user, because the model fits whichever tree it is given.
* **A user with 2 to 3 batches.** (e)'s scale becomes the answer, and (a) is unidentified. Neither should be
  recommended there without evidence.

**Option value.** Shipping (a) and (e) as "experimental" keeps the upside for the prediction use case. It also
signals that the API may change and that the evidence is simulation-only. Moving (b) to a branch keeps the work
without committing the package to maintaining it across four covariance types. The cost of reinstating it later is
lower than the cost of supporting and then deprecating a public argument.

## 5. Where I agree and disagree with the self-review

I wrote my assessment first (`own_assessment_before_review.md`). The self-review is careful and mostly honest. It
reports the null result for the hierarchy, the under-coverage, the funnels and the unresolved Geweke signal. Its
scope is correctness, though, not keep or drop, and in places it is too generous or too harsh.

**Too generous:**

1. It never asks whether (b), and scale sharing in particular, earns its maintenance cost. It reports M2 and M4 and
   then recommends documentation and tighter defaults rather than removal. On its own evidence (no gain, clear
   harm when wrong, an implausible prior predictive, no experiment for scale sharing), the right conclusion is to
   take them out of the release.
2. It does not note the **oracle initial labels** or the **single held-out covariate configuration** (seen level,
   interpolated numeric) in the prediction experiments. Both make the `batch_info` and width results best cases.
3. It does not re-estimate `batch_info`'s effect with a fair sampler, and it does not warn that study 1's
   `batch_info` result is contaminated by the default arm's Monte Carlo noise (SD 1.1 across seeds on the same data).
4. H2 and NEWS quote ESS values ("2 to 15", "4 for `lambda_2`") that the stored results do not contain, and NEWS
   says "4 to 6 times wider" where the files show about 4.5.
5. It treats the Geweke harness's overdispersion as a reason to discount the 8-of-8 sign pattern. That pattern has
   a sign-test p of about 0.008, and it appears only in the structured half-normal configuration. "Low confidence
   that it is real" understates it. I would say it is unresolved and of moderate concern, and it blocks making (e)
   the default.
6. It recommends making the translation move the default, which I endorse, but the shipped NEWS keeps it off for a
   reason that a major version bump makes weak.

**Too harsh, or incomplete in the other direction:**

1. It describes the hierarchy's recall as small "where I expected it to be largest". In fact the experiment had
   almost no headroom (oracle recall 0.23 against 0.17 to 0.19). The recall result says nothing either way. Only
   the RMSE result counts against (b).
2. It understates the rerun instability of the default arm (it quotes the null cell only), and with it the strength
   of its own case for (d).
3. It treats the null under-coverage under the half-normal prior as a possible fault. A coverage of 0.85 to 0.87 for
   a fixed true SD, with 7 batches and a near-saturated covariate design, is within what a correctly computed
   Bayesian interval can give for one fixed truth. It is a reason for caution, not evidence of a defect
   (confidence 0.6).

## 6. The cheapest decisive experiments

Each is chosen so that its outcome would change a recommendation. Pre-register the metric and the threshold.

**For (a) `batch_info`:**

1. **Stockholm serology, already in hand.** Use batch = week, with `batch_info` = assay run (four levels). Hold out
   each week in turn (leave-one-batch-out), predict its control and donor distribution from the run alone, and
   score the interval score and log predictive density against the same model without `batch_info`. Use (d) on in
   both arms. Cost: about 21 fits per arm. Keep (a) if it improves the log predictive density in most held-out
   weeks without loss of coverage. The class signal is strong here, which helps isolate the shift.
2. **Misspecification and confounding grid, by simulation**, reusing the study 3 code with (d) on in every arm.
   Factors: B ∈ {3, 5, 10}; covariate effect linear, nonlinear (quadratic in buffer age) or class-specific; the
   held-out batch with a seen level, an unseen level or an extrapolated numeric value; and a confounded design in
   which one operator processes batches enriched for one class (class weights varying by operator). Random initial
   labels. Metric: interval score for the new-batch location, plus classification accuracy and shift RMSE in the
   observed batches. About 3 x 3 x 3 x 2 cells x 20 reps; with P = 3, roughly 1 to 2 core-hours. Drop (a) or
   restrict it if confounding or B ≤ 5 produce interval-score losses comparable to the gains in the
   well-specified case.
3. **Real cytometry.** `HDCytoData::Bodenmiller_BCR_XL` (verified: Weber & Soneson 2019; 16 samples from 8 patients
   x 2 conditions, with `patient_id`, `group_id` and `population_id` per cell). Use batch = sample and covariates
   patient and condition. Condition is biological, so this doubles as a confounded-covariate test: stimulation
   shifts cell-state markers in a population-specific way. Use cell-type markers only for the clean test and add
   the state markers for the confounded one. Hold out one sample and predict it. The batch structure there is
   samples, not technical runs; a dataset with true technical batch metadata and gated labels would be better. I
   could not verify one with both: FlowRepository FR-FCM-Z247 (the CytoNorm example) has 3 batches with control
   samples but, as far as I could check, no gated labels.

**For (b) `class_hierarchy`:**

4. **A rare-class design with headroom, by simulation.** Choose separations so that the oracle recall of the rare
   class is 0.6 to 0.9. Vary the number of labelled rare items (0 to 2, 3 to 5, 10) and the class weight (0.5%, 2%).
   Arms: none, true, a mildly wrong hierarchy (a misplaced sub-lineage), and a grossly wrong one. Metrics: the log
   score of allocations for unlabelled rare-class items, recall at a fixed false-positive rate, and location RMSE.
   Calibrate the design with the oracle classifier before any MCMC (seconds). Keep (b) only if the true hierarchy
   gives a gain at least as large as the mild-error loss somewhere plausible.
5. **Real lineages.** Samusik_01 or Samusik_all in HDCytoData (verified: 24 manually gated populations; the
   number of samples in Samusik_all is unverified), or Bodenmiller_BCR_XL. Both have a natural, uncontroversial
   lineage tree. Subsample a population to 0.5 to 2% and mask most of its labels. Compare none, true and perturbed
   trees on the rare population's log score. This decides whether (b) does anything on real, non-Gaussian
   populations.

**For (d) and (e), before changing defaults:**

6. Geweke runs of the translation move under the inverse-gamma prior (MVN and MVT), using ESS-based standard errors.
7. Runs of 10^7 sweeps of the half-normal prior with only the covariate, and with only the hierarchy, to locate M9.
8. A posterior SBC of the half-normal prior with B = 3 and a between-batch SD near zero (Talts et al. 2018, verified).

## 7. Computational and maintenance notes

* About 2,400 lines of R, C++ and tests were added (the rest of the 5,700 are experiments, results and man pages).
  A rough split of the roughly 1,160 added C++ lines:
  * hierarchy about 250 and scale sharing about 150;
  * batch covariates about 160;
  * the collapsed update about 160;
  * the translation move about 60;
  * the prior-only driver about 200.

  Confidence 0.6; I apportioned these by function boundaries.
* Removing (b) and scale sharing would take out about a third of the new C++ and every change to the class-mean
  kernels in `mvtSampler.cpp` and `mvnSamplerSeparationStrategy.cpp`.
* Exclusions to keep track of: the half-normal prior is not available for MVT; scale sharing is LKJ/mixed only;
  the hierarchy needs labelled items under every node; the BIC trace ignores the new hyperparameters.
* Runtime: the translation move is negligible. The collapsed covariate step is O((PJ)^3) per sweep and has not been
  measured (M8). Measure it at P = 30 to 50 before calling (a) together with (e) usable on full cytometry panels.

## 8. References

* Liu, J. S. & Sabatti, C. (2000). Generalised Gibbs sampler and multigrid Monte Carlo for Bayesian computation.
  *Biometrika* 87(2), 353-369. **Verified.** It supports the validity of group-orbit Gibbs moves.
* Gelman, A. (2006). Prior distributions for variance parameters in hierarchical models. *Bayesian Analysis* 1(3),
  515-534. **Verified.** It argues against inverse-gamma priors on group-level variances and for half-t priors,
  especially with few groups.
* van Dyk, D. A. & Jiao, X. (2015). Metropolis-Hastings within partially collapsed Gibbs samplers. *JCGS* 24(2),
  301-327. **Verified.** It warns that MH steps inside partially collapsed samplers can break stationarity, and it
  gives the conditions under which they do not.
* Geweke, J. (2004). Getting it right: joint distribution tests of posterior simulators. *JASA* 99(467), 799-804.
  **Verified.**
* Talts, S. et al. (2018). Validating Bayesian inference algorithms with simulation-based calibration.
  arXiv:1804.06788. **Verified.**
* Simpson, D. et al. (2017). Penalising model component complexity: a principled, practical approach to
  constructing priors. *Statistical Science* 32(1), 1-28. **Verified.**
* Papaspiliopoulos, O., Roberts, G. O. & Sköld, M. (2007). A general framework for the parametrization of
  hierarchical models. *Statistical Science* 22(1), 59-73. **Verified** (cited by the self-review).
* Weber, L. M. & Soneson, C. (2019). HDCytoData: collection of high-dimensional cytometry benchmark datasets in
  Bioconductor object formats. *F1000Research* 8, 1459. **Verified**, including the Bodenmiller_BCR_XL fields
  `patient_id`, `group_id` and `population_id` and its 16 samples, and Samusik_all's 24 manually gated populations.
* Van Gassen, S. et al. (2020). CytoNorm: a normalization algorithm for cytometry data. *Cytometry A* 97(3),
  268-278. **Verified.** That FR-FCM-Z247 is its example data (3 batches) comes from the package documentation as
  reported by a search; I did not open the repository.
* van Dyk & Park (2008, *JASA* 103(482)) and Yu & Meng (2011, *JCGS* 20(3)) are cited by the self-review. **I did
  not verify them in this session.**
