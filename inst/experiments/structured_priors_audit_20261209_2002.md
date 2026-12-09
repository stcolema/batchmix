# Audit of the structured-priors extension: synthesis of four independent reviews

Commits audited: c8387ad and 866c66a on `ccr-79f6fe3a-vu0xty`, against base 702951d. Four reviewers worked
independently, each with one remit: code correctness, MCMC and computation, statistical modelling, and the
decision to keep or drop. Each wrote its own findings before reading the earlier self-review
(`structured_priors_review_20261209_1256.md`), then said where it disagreed. Their full reports, and the probe
scripts and outputs behind them, are in `structured_priors_audit_20261209_2002/`. I re-checked the claims that
drive the recommendations against the code and the stored results; those marked "re-checked" below I reproduced
myself.

## Recommendation

Do not pursue the extension as one package. Split it, because its pieces have very different evidence behind
them.

| Piece | Recommendation | Agreement among reviewers |
|---|---|---|
| Translation move | Keep and make it the default; it fixes a problem every fit has | 4 of 4 |
| Half-normal prior on the shift SD | Keep as opt-in once the prediction bug (C1) is fixed; candidate default later | 4 of 4 on direction; scale and form open |
| Fixes (truncated-normal tail, Geweke drivers) | Keep, as a separate commit | 4 of 4 |
| `batch_info` | Experimental opt-in at most, behind the fixes below; or park on a branch until the decisive experiments are done | 3 of 4 lean experimental; none recommend it as a method yet |
| `class_hierarchy` | Move out of the package (branch or add-on) | 2 of 2 that judged it |
| `hierarchy_share_scales` | Drop | 2 of 2 that judged it |
| `generateStructuredBatchData()` | Keep only if `batch_info` stays; document that it simulates the model's own assumptions | 1 of 1 |

The two pieces worth keeping answer problems that predate the extension and affect every user. The two large
new features (covariates and hierarchy) have only been tested on data simulated from the model itself. There,
the hierarchy showed no benefit and the covariates helped only when they truly drove the shifts. The covariates
also raise a causal risk that no amount of code can fix.

## What every reviewer agreed on

* **The sampler algebra is right.** No kernel fails to leave the target invariant: the collapsed shift step, both
  `tau_g` steps, the translation move (still exact with covariates and hierarchy, and for every covariance type),
  the node-effect, `kappa_h` and `omega` conditionals, and the cache refreshes. One reviewer checked the collapsed
  block against a grid of the exact posterior in five configurations (|z| at most 2.3). Another showed that fits
  without the new options are bit-identical to the base commit across types and options.
* **The default sweep does not explore the offset between class means and shifts.** The stored results show an
  effective sample size of 1.8 to 5.0 per 500 draws for a class mean and a shift (re-checked). On the same
  datasets, rerunning with a different order of random draws moved the default arm's per-dataset RMSE by up to
  2.20 (SD 0.74) (re-checked). The default arm of every experiment is therefore mostly Monte Carlo noise, and
  every comparison against it is unfair to the default.
* **The inverse-gamma prior on the shift scale is the wrong shape**, and the half-normal prior is better.

## Findings, ranked

### Critical or high

**C1. `predictNewBatch(X_new = ...)` is wrong under the half-normal prior (code; re-checked; confidence
high).** I introduced this. Under the half-normal prior the shift window is not adapted, because the fit draws
shifts exactly. Prediction with new data still uses the random walk, at the starting window of 0.09 data units.
In the reviewer's probe the data were on a scale of 20 and the true new-batch shift was (30, -30):
* the default prior gave (31.5, -33.2);
* the half-normal prior gave (9.1, 6.7), with the chain barely moving.

My width experiment never ran this path, and the test only checks that the draws are finite. Fix: in predict
mode, draw the new shift exactly from its Gaussian conditional, which `shiftLikelihoodTerms()` already supplies.

**C2. Correction removes biology that differs between batches, and `batch_info` cannot protect it (statistics;
probe re-read; confidence high).** This is a property of the base model's shared shift, not something the
extension creates. The extension makes it easier to miss. Suppose disease status is associated with batch, and
class 1 carries a true within-class disease effect of +1.5. Then:
* the corrected data keep only 0.77 of it;
* they introduce about -0.27 in the two classes that have no effect;
* this holds with no covariates, with operator, and with operator plus disease.

Putting disease in `batch_info` declares it a batch effect. In causal-diagram terms (Hernán and Robins style),
the technical shift is identified only by design (balanced allocation, bridge or control samples), or by a
biological variable protected in the model, as ComBat's design matrix does. The fitted `tau_g` measures
association, not "which covariates drive batch effects", as my documentation claims. The base model's
batch-by-class interaction does not help, since it would absorb that biology entirely.

**H1. The evidence is the well-specified case only (statistics, decision; confidence high).**
* The simulator uses the sampler's own coding, with Gaussian, linear, additive effects common to all classes,
  at the prior's scale.
* The hierarchy experiment's dispersion equals the prior mean of `kappa_h`.
* The width experiments start from the true labels, and the held-out batch always has the same covariate
  levels.

Under misspecification in the statistics reviewer's probe (20 datasets per scenario), `batch_info` still lowered
RMSE where covariates drove the shifts. But 90% coverage fell to 0.76 when the effect hit one class only, 0.82
under multiplicative effects and 0.85 under a saturating effect. One outlying training batch tripled every
predictive width.

**H2. `delta^2` is a poor scale (statistics; confidence high).** It is one number for all features: the mean
marginal variance of unstandardised data, which includes the class separation and the batch effects themselves.
The shift and covariate priors therefore mean different things on different panels and for different markers.
The hierarchy uses per-feature variances, which is inconsistent. This is also the deeper cause of the "prior
floor" I attributed to the inverse-gamma shape alone.

### Medium

* **M1. `batch_info` row alignment (code; re-checked by reading `R/batchInfo.R:33-35`).** Any non-automatic
  row names are used as batch keys. A data frame reordered by ordinary subsetting keeps its old row positions as
  names, so covariates can be silently attached to the wrong batches.
* **M2. Identification of the covariate regression (statistics; confidence high).** The design has rank at most
  B - 1. The package's own experiment fits 6 columns of rank 4 against 7 batches. A lot unique to each batch
  saturates the design and confounds it exactly with the residual. Independent `tau_g` priors make the prior
  batch-effect variance grow with each covariate added. A joint variance-split prior would avoid that (Fuglstad
  et al., 2020; verified by the reviewer).
* **M3. The class hierarchy is weak by construction, and a wrong tree hurts (statistics, decision).**
  * It has one `kappa_h` in units of each class's covariance. Its default implies that sibling classes sit a
    median of 1.7 within-class SDs apart.
  * The true tree gave -0.011 RMSE (SE 0.038), the wrong tree +0.315 (SE 0.084). On these numbers it pays only
    if the user is more than about 97% sure of the tree.
  * The rare-class experiment had little headroom (oracle recall about 0.23), so it could not have shown a
    benefit either. The test was weak, not decisive against the idea.
  * The scale-sharing prior is too diffuse: SD about 1.7 on log sigma, against 1.0 for the default it replaces.
* **M4. Hierarchy scales are updated in centred form only (MCMC; confidence medium).** `omega` mixes worst of
  all the hyperparameters, with an autocorrelation time of about 60 to 110 sweeps against about 10 for the rest.
  This is the funnel shape that non-centring addresses.
* **M5. Cost (code and MCMC; measured).** The collapsed covariate step and the node-effect step build and factor
  dense PJ-by-PJ matrices every sweep. At P = 80 with 7 design columns, covariates double the cost of a sweep
  (85 against 43 ms); with everything on it is 132 ms. At P = 300 the half-normal path is about 2.4 times slower.
* **M6. The validation cannot see the failures that mattered (all four).**
  * Prior-only chains hold `lambda` fixed in the inverse-gamma configurations and reduce the collapsed algebra
    to trivial cases.
  * The Geweke harness has a single small configuration and no `omega` summary.
  * The LKJ scale sharing has no Geweke coverage, and nothing tests C1 or M1.
* **M7. Exchangeability of a new batch is untested (statistics).** Instruments drift and are recalibrated. The
  shift model has no time structure, and there are no leave-one-batch-out or leave-future-out checks.

### Low

* The translation move shifts class means and shifts but not the hierarchy's node effects. It is still exact,
  and a reviewer measured ESS 800 of 800 with the hierarchy on, but a joint move would be cleaner.
* The partially collapsed ordering is valid but fragile: a future update that reads the shifts, inserted in the
  wrong place, would silently break it.
* The code calls its `tau_g` steps ASIS, but in the collapsed path they are separated by other draws. It is valid
  alternation, but Yu & Meng's efficiency guarantee does not apply.
* The slice and truncated-normal samplers fall back silently when their loop caps are hit.
* Further input-handling and test gaps:
  * covariates dropped as constant at fit time are ignored silently at prediction;
  * `simulatePriorPredictive()` does not validate `shift_sd_prior_scale`;
  * `isTRUE()` silently coerces flags;
  * the simulator can leave a node with no labelled classes;
  * a code comment about MVT is wrong;
  * the shift acceptance reads 1 under the half-normal prior.

## Where the reviewers disagreed, and how I resolved it

* **The "unresolved Geweke signal in `log lambda_2`" (my M9).** The decision reviewer took the 8-of-8 sign
  pattern as worth worrying about. The code and MCMC reviewers ran the configuration again: four runs (z -0.7,
  -0.4, +2.1, +2.0), and three more with a new multi-chain driver whose standard errors come from 800
  independent chains (z +1.5, -1.0, +1.6). The MCMC reviewer also showed that `run_geweke.R` leaves the
  reference quantile's Monte Carlo variance out of its standard errors, and that I picked the statistic from
  about 85 after looking. **Resolved: not an error (confidence fairly high).** My own explanation, "long
  excursions", was also wrong; the cause is the standard-error construction.
* **How severe confounding is.** I ranked it medium and framed it as composition. The statistics reviewer ranks
  it first and locates the harm in within-class biology. I agree with the statistics reviewer: it is the one
  problem that cannot be fixed in code.
* **Whether the hierarchy was tested fairly.** The decision reviewer notes the experiment could not show a
  benefit; the statistics reviewer notes the generator favoured it. Both are true. The experiment was weak in
  both directions, and the case for keeping the hierarchy rests on no evidence either way. Given its size and the
  measured harm when the tree is wrong, that is a reason to move it out.

## Errors in my earlier work that the audit exposed

* **Effective sample sizes.** "2 to 15 per 500 draws, and as low as 4 for `lambda_2`" (NEWS, self-review H2)
  came from an unsaved diagnostic. The stored results show 1.8 to 5.0 for the class means and shifts, and 2.0,
  59 and 79 for `lambda_2`. NEWS is corrected in this commit.
* **Interval width.** "4 to 6 times wider" (NEWS) should be about 4.5 times; corrected.
* **Rerun instability.** I quoted the largest change on rerun as 1.65 from the no-signal cell; the signal cell
  gives 2.20.
* **What the tests verified.** I described the R design coding as verified by the prior-recovery tests. Those
  tests do not exercise alignment or prediction, which is how M1 and C1 slipped through.
* **Overclaims.** I called the width problem "fixed"; it is fixed only in the well-specified design. "ASIS"
  and "fixes it exactly" overclaim, as above.
* **Missed findings.** I missed C1, C2 as framed, H2's role, M1, and the hierarchy's weak construction.

## If any of it is pursued

**Before shipping the kept pieces:**
1. Fix C1, then make the translation move the default and note it in NEWS.
2. Fix the Geweke standard errors (between-chain, or with the quantile's variance included).
3. Run a Geweke check of the translation move under the inverse-gamma prior and for MVT.

**Before `batch_info` could be presented as a method:**
1. Fix M1, and add warnings for design rank and out-of-range covariates.
2. Use a per-feature within-class scale instead of `delta^2`.
3. Add a protected-covariate slot, an overlap check between covariates and classes, and documentation of what
   correction removes.
4. Use a joint variance-split prior, or at least a Student-t residual on the shifts.

**The decisive experiments, cheapest first:**
1. **Posterior SBC.** K = 3 (two under one node), B = 5, P = 2, N = 100, about 1,000 replicates. Include an arm
   with a true shift SD near zero, and one arm with translation off, which should fail and so shows the test has
   power. Rank statistics follow Modrák et al. (2023), verified by the reviewer.
2. **A simulation grid for `batch_info`:**
   * B of 3, 5 and 10;
   * nonlinear and class-dependent effects;
   * unseen levels and extrapolated covariate values;
   * an operator confounded with class mix;
   * random starting labels;
   * the translation move on in every arm.
3. **Leave-one-batch-out on the Stockholm serology data.** Assay run as the covariate, scored on interval
   calibration and log predictive density.
4. **A real lineage test for the hierarchy only if it is revived.** HDCytoData `Samusik_01`, with 24 gated
   populations, verified by the decision reviewer. Use a rare-class design with real headroom, scored on the
   log score of allocations, comparing true, mildly wrong and grossly wrong trees.

**A simplification worth more than any of the above:** given labels and scales, every location parameter is
jointly Gaussian: class means, shifts, covariate effects, node effects and the interaction. One exact block draw
would replace the random-walk class-mean update and the translation move, remove the offset-mixing problem at
its root, and make most of the collapsed choreography unnecessary (MCMC reviewer; confidence medium that it is
cheap enough at moderate P). If the extension is dropped, this is still the change I would make to the base
sampler.

## Note on references

The reviewers verified, among others: Liu & Sabatti (2000); van Dyk & Park (2008); van Dyk & Jiao (2015);
Yu & Meng (2011); Geweke (2004); Papaspiliopoulos, Roberts & Sköld (2007); Talts et al. (2018); Modrák et al.
(2023); Fuglstad et al. (2020); Nygaard et al. (2016); Johnson, Li & Rabinovic (2007); Weber & Soneson (2019);
Van Gassen et al. (2020). Each report lists what it could not verify: Gelman (2005), Gelman & Hill (2007) and
Hernán & Robins (2020) were cited from memory, and Broderick, Giordano & Meager exists only as an arXiv preprint.
