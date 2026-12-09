# Adversarial review: batch covariates, class hierarchy and the width of new-batch predictions

Work reviewed: commit c8387ad (`batch_info`, `class_hierarchy`, scale sharing, the simulator) and the commit that
adds this file (translation move, half-normal shift-scale prior, collapsed updates). Evidence key: **V** means a
running probe or experiment checked it; **I** means inspection only. Confidence is how sure I am that the finding
is real and correctly described, not how severe it is.

## Conclusion

The wide predictions for a new batch were not caused by `batch_info`. They have two older causes, and both affect
every fit, with or without the new options.

1. **The sampler mixes slowly over a direction the data do not identify.** The likelihood depends only on
   `mu_k + m_b`, so a common translation of the class means against the batch shifts is located by the priors
   alone. The one-at-a-time updates explore that direction very slowly. The translation move fixes this exactly:
   it changes no prior or posterior, needs no tuning, and should become the default.
2. **The default prior on the shift scale has a floor.** `lambda_2 ~ InvGamma(3, 1)` with shift variance
   `delta^2 * lambda_2` puts probability about 5e-9 on `lambda < 0.2`. Because `delta^2` includes the separation
   between classes, small batch effects are ruled out a priori. The half-normal prior removes the floor. It is a
   modelling choice, not a free fix: it changes the posterior, and its scale is a prior assumption. In the one
   design tested, scales 0.25, 0.5 and 1 gave nearly the same answers (smaller scales gave slightly narrower
   intervals). That sensitivity check
   is narrow (seven training batches) and does not cover designs with two or three batches, where the scale will
   matter.

Answer to "can this be regularised without over-tuning": partly. The translation move is free and has no tuning
parameters. Removing the floor needs a prior with its mode at zero, and any such prior has a scale. I set 0.5 in
advance to match `batch_info_scale`, and checked 0.25 and 1 rather than searching for the best value. That is as
close to tuning-free as a variance-component prior gets. With few batches the data cannot estimate the shift
scale, and no choice of prior avoids that.

On correctness, the collapsed update passes an exact high-power Geweke test of the block alone, and the
prior-recovery tests pass. The full-sampler Geweke runs show one unresolved signal: a small, sign-consistent
discrepancy in `log lambda_2` when the half-normal prior is combined with covariates and a hierarchy. Its size
is about 0.002 prior standard deviations of `log lambda_2`, and it may well be an artefact of the harness's underestimated
standard errors (see "Geweke results"). Two real failures turned up only when fitting simulated data: two funnels under the
half-normal prior, which the prior-only tests could not detect. Both are fixed by integrating the shifts out of the
updates that caused them. That such failures could reach a data fit before any test caught them is itself a
finding (M1).

## Results of the width fix (V)

`structured_priors_width_20261209_1243.R`: eight batches of 100 items, P = 3, K = 3. The model is fitted to
batches 1 to 7, and the class locations in batch 8 are predicted from its covariates alone. There are 40 datasets
per cell, and the same datasets appear in every arm. Reported are the RMSE of the posterior median, the coverage
and width of the central 90% interval, and the posterior median of the shift SD. The true residual shift SD is
0.20 with signal and 1.03 without.

| covariates in truth | `batch_info` | arm | RMSE | coverage | width | shift SD |
|---|---|---|---|---|---|---|
| yes | used | default | 1.16 | 0.99 | 5.93 | 1.50 |
| | | translate | 0.54 | 1.00 | 4.70 | 1.10 |
| | | translate + HN(0.5) | 0.28 | 0.96 | 1.32 | 0.22 |
| | | translate + HN(0.25) / HN(1) | 0.28 / 0.29 | 0.94 / 0.95 | 1.30 / 1.32 | 0.22 / 0.23 |
| yes | not used | default | 1.72 | 0.85 | 5.68 | 1.68 |
| | | translate | 1.41 | 0.93 | 5.23 | 1.48 |
| | | translate + HN(0.5) | 1.43 | 0.89 | 4.92 | 1.39 |
| no | used | default | 1.43 | 0.95 | 5.89 | 1.55 |
| | | translate | 1.07 | 0.96 | 4.87 | 1.20 |
| | | translate + HN(0.5) | 1.10 | 0.85 | 4.02 | 0.94 |
| no | not used | default | 1.27 | 0.93 | 4.85 | 1.42 |
| | | translate | 1.02 | 0.96 | 4.32 | 1.22 |
| | | translate + HN(0.5) | 1.03 | 0.87 | 3.70 | 1.04 |

No fit failed (one of 800 failed in the first run, `structured_priors_width_20261209_1211`, which led to H3(b)).

Readings, each with its uncertainty:

* **The translation move lowers RMSE in every cell**, by 0.25 to 0.62 (paired SE 0.09 to 0.12). The default
  arm's numbers are dominated by Monte Carlo error. On the same 40 datasets, changing only the order of random
  draws (the refactor of the covariate update) moved the default arm's per-dataset RMSE by up to 1.65 (SD of the
  change 0.67). The translation arm moved by up to 0.25 (SD 0.11). This is direct evidence for H2.
* **The half-normal prior helps a great deal only where the covariates explain the shifts.** Against the
  translation move alone, the RMSE change is -0.26 (SE 0.04) and the width change -3.4 (SE 0.16), with coverage
  0.96. In the other three cells, RMSE is unchanged (differences of +0.01 to +0.03, SE 0.01 to 0.02) and the
  intervals are 0.3 to 0.85 narrower.
* **Coverage under the half-normal prior is slightly low without real covariate structure**: 0.85 (SE 0.03)
  with `batch_info` and 0.87 (SE 0.03) without, against nominal 0.90. The translation move alone over-covers
  (0.96). A plausible mechanism with `batch_info` is that six covariate columns of rank 4, fitted to seven batches
  of pure noise, absorb part of the residual variance (posterior shift SD 0.94 against a true 1.03), and the
  fitted covariate effects do not carry over to the new batch. This is a conjecture; I have not tested it
  separately. See M5.
* **The scale of the half-normal prior hardly matters here.** Scales 0.25, 0.5 and 1 differ by at most 0.03 in
  RMSE, 0.06 in coverage and 0.5 in width in every cell. The ordering is consistent but small: the smallest scale
  gives the narrowest intervals in every cell, and the lowest coverage in two of them (0.86 against 0.91 for scale
  1 when informative covariates are withheld). That is in a design with seven training
  batches and well-specified Gaussian shifts (M3).

## Findings

### High

**H1. Prior floor on the shift scale (pre-existing; V; confidence high).** This is the computation above. In the
width experiment's default arm, with informative covariates, the posterior shift SD was about 1.5 against a true
0.2, and intervals were about 6 units wide. The default is
unchanged, so existing fits keep this behaviour. Recommendation: document it in the workflow vignette and consider
making the half-normal prior the default at the next major version. That will change every fit's posterior, so it
needs a NEWS entry and regenerated fixtures.

**H2. Slow mixing of the non-identified offset (pre-existing; V; confidence high).** Before the fix, the effective
sample sizes for individual class means and shifts were 2 to 15 per 500 saved draws, and 4 for `lambda_2`. Sums
`mu_k + m_b` mixed well. Every quantity that depends on the level of the shifts is affected: `lambda_2`, the
predictions for new batches, and batch-corrected data, which subtract `m_b`. The translation move fixes this, but
it is off by default. On three datasets (`structured_priors_ess_20261209_1255.R`; 500 saved draws), the
ESS of `mu_11` and `m_11` rose from 2 to 5 under the default to 370 to 580 with the move, and that of
`log lambda_2` from 2 to 79 to 300 to 500. The ESS of the identified sum `mu_11 + m_11` was 300 to 500 in every arm.

**H3. Funnels under the half-normal prior (introduced and fixed in this work; V; confidence high that these two
are fixed, medium that none remain).** Two separate failures occurred:
(a) With a slice update of `lambda` given the shifts, `lambda_2` fell to about 1e-155, and shift proposals were
then never accepted. The conditional of `lambda` behaves like `lambda^-(PB-1)` when the shifts agree with their
prior mean.
(b) With `batch_info`, the covariate effects were updated given the shifts. Effects, shifts and `lambda_2`
locked together until `lambda_2` was 4e-17 and the effects' posterior precision was about 1e16, at which point
the Cholesky factorisation failed.
Both are fixed by partially collapsed Gibbs steps (van Dyk & Park, 2008; van Dyk & Jiao, 2015). In each sweep,
`alpha`, the centred `tau_g` step and `lambda` are drawn with the shifts integrated out, then the shifts are drawn
exactly, and only then does the non-centred `tau_g` step run. Validity argument: the steps before the shift draw
form an MCMC kernel that leaves the shift-marginal posterior invariant. The shifts are then drawn from their exact
full conditional, so the joint posterior is invariant. No step between those two reads the shifts. This is the
condition van Dyk & Jiao give for MH and slice steps inside a partially collapsed sampler.
Residual risk: the batch-by-class interaction (`gamma`, `tau_interaction`) and the hierarchy's `omega` and
`kappa_h` are still updated in centred form only. Structurally they are the same kind of variance component, and
they could funnel in the same way. I have not tested this with data in which they are near zero.

### Medium

**M1. The tests cannot catch this class of failure (V; confidence high).** Prior-only chains remove the
likelihood, so funnels caused by the likelihood interacting with a hierarchical prior never appear. Both H3
failures passed every prior-recovery test. The Geweke harness keeps the likelihood, but its batch-means standard
errors from 40 batches are overdispersed: |z| up to about 4.5 appears in every configuration, including baselines
older than this work. It cannot resolve errors smaller than that, and its small data sets (N = 10) would not have
produced funnel (a) or (b) either. Recommendation: posterior simulation-based calibration (Talts et al., 2018) on a
small design with between-batch variation near zero; batch-means standard errors with more batches, or
ESS-based standard errors, in the Geweke driver; and one data-fit smoke test per option that checks
`lambda_2 > 1e-8` and finite traces.

**M2. The class hierarchy gave no measurable gain, and a wrong hierarchy hurts (V; confidence medium).** In
`structured_priors_20261209_0658` experiment 2 (a rare class with about 18 items, two lineages, 40 datasets), the
RMSE difference for the rare class was -0.011 with the true hierarchy (SE 0.038) and +0.315 with a wrong one
(SE 0.084). Recall of the rare class was 0.19, 0.18 and 0.17 for none, true and wrong. This is one design with
well-separated lineages and a known root scale. It does not show that the hierarchy never helps. It does show that
its benefit is small where I expected it to be largest, and that a mis-specified hierarchy does more harm than a
correct one does good. The documentation should say this.

**M3. The insensitivity to the half-normal scale is local (V for the design tested, I beyond it; confidence
medium).** It was shown for seven training batches, P = 3 and well-specified Gaussian shifts. With two or three
batches the posterior of the shift scale is mostly prior (Gelman, 2006), and the predictive width for a
new batch will follow the chosen scale. Without real batch structure, coverage of the nominal 90% intervals was
0.85 to 0.87 (SE about 0.03; 0.89 with informative covariates not given to the model). That is slightly under nominal; the SE comes from the 40 datasets, because the three classes in a dataset
share one shift. Under-coverage would be consistent with the
half-normal prior pulling the scale down slightly when the true SD equals the data's spread.

**M4. The scale-sharing priors in MVN_LKJ / MVN_MIXED are heavy-tailed (V; confidence high).** Prior-only draws
of the log marginal SDs reached -10.7 and 11.3, standard deviations of e^-10 to e^11 relative to the data. The
likely cause (I have not isolated it) is the half-normal(1) priors on the lineage scale and the within-lineage
spread, stacked on the root prior. The prior-recovery test needed a scale-free statistic to avoid numerically singular
covariances. I changed the test, not the prior, and that should be stated plainly: the prior predictive is
implausible there. Recommendation: tighter defaults (for example, half-normal(0.5)), checked with
`simulatePriorPredictive()`.

**M5. Rank of the covariate design (I; confidence high).** Factors enter as centred indicators for every level.
With few batches, the number of columns J approaches or exceeds the number of batches: J = 6 against B = 7 in the
experiment, with rank 4. Only the prior then identifies the effects, and the per-covariate scales `tau_g` trade
off against the residual shift scale. There is no warning. Recommendation: warn when rank(Z) is at least B - 1, and
report the effective number of covariate directions.

**M6. Covariates confounded with biology (I; confidence high).** If an operator processed only certain sample
types, the operator effect and the class composition are confounded, and the model will attribute some biology to
the batch. Only the documentation addresses this. The model cannot detect it, and the design matrix gives no
warning when a covariate level coincides with a set of classes.

**M7. Prediction for a new batch outside the covariate range (I; confidence high).** A numeric covariate for a
new batch outside the training range is extrapolated linearly with no warning. An unseen factor level is handled
correctly: its effect is drawn from the fitted prior.

**M8. Cost of the collapsed covariate step (I; confidence medium).** Each sweep builds and factorises a
PJ-by-PJ matrix. With P = 3 and J = 6 that is trivial. At P = 50 and J = 20 it is a 1000-by-1000 Cholesky
factorisation per sweep, a few tenths of a second (not measured). The non-collapsed path factorises only J-by-J.
Recommendation: measure it, and if needed use the Kronecker structure. W_b differs per batch, so the matrix does
not factor exactly, but a per-batch eigenbasis shared across features may make it cheaper.

**M9. An unresolved Geweke signal in `log lambda_2` (V; confidence low that it is a real error).** This is the
structured half-normal configuration described under "Geweke results". The block is exact on its own, so a real
error would have to come from an interaction with another update. Its size, about 0.002 prior SDs, would not
matter for any analysis. But a small interaction bug can produce a small Geweke signal, so it should not be
ignored. Recommendation: ESS-based standard errors in `run_geweke.R`, then 10^7-sweep runs with only the
covariate and only the hierarchy, to locate it.

### Low

* **L1.** The half-normal prior is not available for `type = "MVT"`. The collapsed step's likelihood terms
  (`shiftLikelihoodTerms()`) assume Gaussian items; for MVT they would need weighting by each item's latent scale,
  which is not implemented (I). R refuses the combination with an error (V).
* **L2.** The BIC trace does not count the new hyperparameters (I). The NEWS already says to compare models with
  `calcBICM()`, but the trace is still output.
* **L3.** Under the half-normal prior the shift "acceptance rate" reads 1, because the shifts are drawn exactly
  (V). It is correct but could be misread as a sign of a broken proposal. Document it, or report NA.
* **L4.** The hierarchy's node scale uses each feature's total variance, which includes the separation between
  classes (I). For differences between lineages that is arguably the right scale, but it is the same choice that
  caused H1 for the shifts and deserves the same scrutiny.
* **L5.** `rTruncNormPositive()` lost precision far in the tail: the old code returned `mean + sd * z`, which
  cancels (V by inspection and algebra; fixed). It was used only by the non-centred `tau_g` step. It did not cause
  H3(b), which persisted after the fix.
* **L6.** `geweke_sep.cpp` had gone stale. It used the removed `mu_0`, so the MVN_LKJ / MVN_MIXED Geweke check
  had not been runnable since that change (V; fixed). Nothing in CI builds the experiment drivers, so this will
  happen again. Recommendation: add a skip-on-CRAN test that compiles them.
* **L7.** Process: source files were edited in place, with git as the version record. New scripts, results and
  reviews carry timestamps. This departs from the stated preference for versioned copies of every file. For
  package sources, versioned copies would break the build, so I judged git history the right record, but I am
  noting the departure rather than leaving it unstated.

## Checked and found correct (I unless marked)

* The algebra of the centred and non-centred `tau_g` updates, including the truncated-normal non-centred
  conditional under the half-normal prior (V by Geweke and prior recovery).
* The collapsed marginal for `lambda` (per-coordinate form in the eigenbasis of `H_b`; stable as `tau` grows) and
  the collapsed covariate-effect precision `sum_b (z_b z_b') (x) W_b`, with
  `W_b = Q diag(tau e / (e + tau)) Q'`. As `tau` goes to infinity, `W_b` tends to `H_b`, so it stays bounded and
  the effects cannot lock to the shifts.
* The translation move's conditional: Q and h as coded, Lebesgue measure on the translation group, so no Jacobian
  (Liu & Sabatti, 2000). It also holds with `batch_info` and the hierarchy, because the move conditions on
  `classPriorMean()` and on `m_prior_mean`.
* The hierarchy's Kronecker precision for the node effects, the Gamma update of `kappa_h` and the slice update of
  `omega`. Every kernel that uses the class prior goes through `classPriorMean()` / `classKappa()`.
* The R design coding, including unseen levels at prediction, and `simulatePriorPredictive()` against the C++
  priors (V by prior-recovery tests).

## Geweke results for this commit (V)

Here z is the standardised difference between the successive-conditional and marginal-conditional
estimates (a mean, or the proportion below a prior quantile). Standard errors come from 40 batch means in
`run_geweke.R` and 400 in `run_geweke_block.R`.

* **The collapsed block alone** (`run_geweke_block.R`: `lambda`, both `tau_g`, a two-column `alpha` and the
  shifts, with a fixed, anisotropic Gaussian pseudo-likelihood; four runs of 4 x 10^6 sweeps): no discrepancy.
  About 150 z-scores, the largest |z| 2.7, and no sign pattern. This checks the collapsed formulas and their
  code, including the eigenbasis and the Kronecker indexing, to high precision.
* **The full sampler, with the half-normal prior, translation move, a batch covariate and a class hierarchy**
  (`run_geweke.R ... 0.5 TRUE TRUE`; eight runs, four of 5 x 10^5 and four of 10^6 sweeps; one run without the
  translation move): **unresolved.** Most statistics agree, as in the older baselines (largest |z| of a mean 3.4,
  for `mu00` in one run, with `node00` at 2.5 in the same run; largest quantile |z| 4.4, for `m00` in the run
  without the translation move, where the offset mixes slowly). For `log lambda_2`, however, the proportion below
  the prior's 75% quantile has z below zero in all eight runs: -1.6, -3.6, -4.1, -0.5, -2.3, -0.2, -1.3, -0.7.
  Naively pooled, that is z = -5.1. The size of the implied difference is tiny, about 0.002 prior standard
  deviations of `log lambda_2`. I chose the 75% column after seeing the data, and the standard errors are
  underestimated. In four runs without covariates or hierarchy at the same length, a single run swung from
  z = -4.0 at the 5% quantile to +2.7 at the 95%, the sign of long excursions that 40 batch means do not
  capture. Those four runs showed no consistent sign (-0.1, 0.9, 1.6, 0.8 at the 75% quantile). The evidence is
  therefore weak to moderate that something outside the block introduces a very small error under the
  half-normal prior with covariates and a hierarchy. It is not strong enough to call a bug. The block is exact
  given the other parameters, so any error would have to come from an interaction with another update, and
  none of their statistics shows a matching shift. Next step: ESS-based standard errors in the harness and
  longer runs of the structured configuration.
* **The inverse-gamma path with covariates and hierarchy** (one run, after the refactor of the covariate update):
  largest |z| of a mean 2.1. The quantile z-scores of `coef00` reach 3.5, but the pre-refactor runs reached
  -3.1 on the same statistic with the opposite sign.

## References

* Gelman, A. (2006). Prior distributions for variance parameters in hierarchical models. *Bayesian Analysis*
  1(3), 515-534.
* Geweke, J. (2004). Getting it right: joint distribution tests of posterior simulators. *JASA* 99(467),
  799-804.
* Liu, J. S. & Sabatti, C. (2000). Generalised Gibbs sampler and multigrid Monte Carlo for Bayesian computation.
  *Biometrika* 87(2), 353-369.
* Papaspiliopoulos, O., Roberts, G. O. & Skold, M. (2007). A general framework for the parametrization of
  hierarchical models. *Statistical Science* 22(1), 59-73.
* Talts, S., Betancourt, M., Simpson, D., Vehtari, A. & Gelman, A. (2018). Validating Bayesian inference
  algorithms with simulation-based calibration. arXiv:1804.06788.
* van Dyk, D. A. & Jiao, X. (2015). Metropolis-Hastings within partially collapsed Gibbs samplers. *JCGS* 24(2),
  301-327.
* van Dyk, D. A. & Park, T. (2008). Partially collapsed Gibbs samplers: theory and methods. *JASA* 103(482),
  790-796.
* Yu, Y. & Meng, X.-L. (2011). To center or not to center: that is not the question. An
  ancillarity-sufficiency interweaving strategy (ASIS) for boosting MCMC efficiency. *JCGS* 20(3), 531-570.

Verification of the references: I confirmed Liu & Sabatti (2000) and van Dyk & Jiao (2015) through a literature
search in this session. I did not retrieve van Dyk & Park (2008) directly. Its existence and venue are confirmed
by the follow-up papers that cite it (Park & van Dyk, 2009, JCGS; van Dyk & Jiao, 2015), but the page numbers come
from memory. The volume, issue and page details of the others also come from memory and should be checked before
anything is published.
