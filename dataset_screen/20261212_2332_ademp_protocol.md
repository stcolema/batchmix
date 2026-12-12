# Simulation protocol for the batchmix rerun (ADEMP)

Draft, 12 December 2026; this version fixes the seed formula in §7. Target: Statistics in Medicine. Software: batchmix 3.x, pinned to a git tag before any run.

AI drafted this protocol. Statistics in Medicine requires the paper to describe any AI use, and the authors must write the manuscript's first draft themselves. Use this as a planning document; do not paste it into the manuscript.

The protocol follows Morris, White & Crowther (Stat Med 2019; 38:2074–2102). Fix it, and record its git SHA, before running anything beyond the pilot in §6. If a change is needed after that, write it down with a date and a reason.

---

## 1. Aims

All four studies share these aims.

- **A1 — Classification.** Does modelling class and batch jointly classify unlabelled items better than (a) ComBat followed by a mixture model, (b) a mixture with no batch term, and (c) off-the-shelf classifiers? Does the answer depend on how batch and class are related?
- **A2 — Class proportions.** Are the overall and per-batch class proportions estimated without bias, and do their 95% credible intervals reach nominal coverage? A2 is the analogue of seroprevalence and the main addition over v2.
- **A3 — Batch effects.** Are the identified contrasts in batch shift and batch scale recovered?
- **A4 — Corrected data.** How close are the corrected data to the true batch-free data, compared with ComBat's output?
- **A5 — Misspecification.** What happens under heavy tails, log-Poisson data, P = 15 and labels missing not at random, and where does the method fail?
- **A6 — Computation.** How long do fits take, and how often do they fail to converge?

**Primary comparison.** The paired difference in Brier score between batchmix-MVT and ComBat → MVT mixture in each scenario of Study 1. Everything else is secondary.

## 2. Studies

| Study | Purpose | Data-generating mechanism | Replicates |
|---|---|---|---|
| S1 | Main simulation (v2 §3) | Parametric, 9 scenarios (§3.1) | n_sim by the rule in §6 |
| S2 | Real classes, simulated batches (v2 §4) | Lyons et al. sorted blood cells (E-MTAB-145), first 4 PCs, batch effects added | n_sim (was 10 folds in v2) |
| S3 | Pseudo-ELISA (v2 §5.2) | Generated from the batchmix 3.x fit to Stockholm; labels missing not at random | n_sim |
| S4 | Semi-synthetic Stockholm | Real optical densities (ODs) resampled at known weekly prevalence (`inst/experiments/stockholm_semisynthetic.R`, revised) | n_sim |

S3 and S4 both address A2. S4 is more realistic, because its error distributions are real. S3 checks calibration when the model is nearly correctly specified. If you need to cut one, cut S3 (see §10).

## 3. Data-generating mechanisms

### 3.1 S1 scenarios

Data come from the package generators (`generateBatchData`, `generateBatchDataMVT`, `generateBatchDataLogPoisson`, `generateBatchDataVaryingRepresentation`). Each generator returns the batch-free data, which A4 needs.

Batch scale S_b multiplies the class variance, as in the fitted model. v2 supplement eq. 28 instead adds noise with variance S_b. Check which form the v2 code actually used and say which v3 uses.

The base case is N = 750, P = 2, K = 2, B = 5. Every feature has class-mean gap Δμ = 3 and class SD σ = 1.6. Batches have equal sizes (w_b = 1/5), batch shifts m_b = (−1)^b × 0.75 and batch scales S_b ∈ {1.3, 1.7}. Class and batch parameters are permuted independently within each feature. Labels are observed completely at random with probability 0.25, so about 125 items are labelled.

| ID | Scenario | Change from base |
|---|---|---|
| D1 | Base | none |
| D2 | Batch-free | m_b = 0, S_b = 1 |
| D3 | Varying batch effects | m_b ∈ {−1.5, −0.5, 0, 0.5, 1.5}; S_b ∈ {1.0, 1.25, 1.5, 1.75, 2.25} |
| D4 | Varying class representation | π_b for class 1 = (0.75, 0.60, 0.50, 0.30, 0.15) across batches |
| D5 | Varying batch size | w = (1/2, 1/4, 1/8, 1/16, 1/16) |
| D6 | MVT generated | class df = (4, 7) |
| D7 | Log-Poisson generated | Poisson class and batch counts, log-transformed, N(0, 1) noise (supp. eqs 36–40) |
| D8 | High-dimensional | P = 15, smaller per-feature Δμ (§10, item 2) |
| D9 | Hardest | D7 + D4 + D8 combined |
| D10 (optional) | Confounded | One batch contains only class 2 (§10, item 7) |

**D2 sits on a boundary.** The model requires S_b ≥ 1, and D2 sets every batch to exactly 1. That is deliberate: it shows what the default priors do when there is no batch effect. The default shift-scale prior, λ² ~ InvGamma(3, 1), puts almost no mass near zero (package documentation), so expect some spurious shift. §4.3 adds a prespecified sensitivity analysis for this.

### 3.2 S2: gene expression with simulated batches

- **Data.** 242 samples in 6 classes: CD14 84, CD16 24, CD19 17, CD4 24, CD8 25, PBMC 68. Use the first 4 PCs, centred and scaled.
- **Batches.** B = 4. Batch labels come from v2 supplement §5.1 (class and batch independent; w ~ Dirichlet(10)) or §5.2 (class-dependent matrix, eq. 45).
- **Batch effects.** Supplement eqs 47–50 add noise: m_{b,p} ~ N(0, 0.1²), log S_{b,p} ~ N(−0.5, 0.3²), and X = Y + ε with ε ~ N(m_b, S_b).
- **Labels.** Each replicate redraws the batch labels, the batch effects and which 80% of labels are hidden.
- **Interpretation.** The shifts are small next to the class separation, so S2 mainly tests "does no harm". Report it as such.

### 3.3 S3: pseudo-ELISA

1. Refit the Stockholm data with batchmix 3.x (MVT, defaults), using the convergence rule in §4.4.
2. Take the posterior means from the pooled chains as true values: class parameters, batch shifts and scales, per-batch class weights π_b (which 3.x now estimates directly) and batch sizes w.
3. Generate data from supplement eqs 63–65.
4. Hide labels with the mechanism in eqs 66–67 (p = 1/3, with extreme positives more likely to be labelled). This keeps the labels missing not at random.

Because the true values come from the fitted model, S3 tests calibration under near-correct specification, not robustness. The Discussion must not call it "correctly specified": the labels are still missing not at random.

### 3.4 S4: semi-synthetic Stockholm

Start from `stockholm_semisynthetic.R`, with three changes:

1. Combine all chains under §4.4; the current script uses `getBestChain`.
2. Record 95% credible intervals for each week's prevalence.
3. Run the comparators in §4.

The design stays as it is:
- The 20 donor weeks from the published estimates, with n_per_week donors each (default 30).
- Negatives are resampled from the historical controls of the same assay run, so negatives carry real run-to-run differences.
- Positives are resampled from the COVID-positive pool, either all of it (`pos_quantile` = 1) or its weaker half (0.5).
- 40 positive and 80 negative anchors are labelled.

Run both values of `pos_quantile` as two mechanisms.

**Known limitation.** Positives carry no assay-run effect, because positive controls exist in only 2 runs. State this in the paper; do not invent a run effect for them.

## 4. Methods

### 4.1 Fitted methods

| ID | Method | Detail |
|---|---|---|
| M1 | batchmix-MVN | 3.x defaults: partial-pooling batch weights, translation move, λ² ~ InvGamma(3, 1) sampled, batch-scale concentration sampled, automatic proposal tuning |
| M2 | batchmix-MVT | As M1 with `type = "MVT"`; df prior Gamma(2, 0.1) shifted by 2 (package defaults; check the main text's ε = 20 typo) |
| M3, M4 | Mixture, no batch term (MVN, MVT) | batchmix with one batch (B = 1), which makes the weights global |
| M5, M6 | ComBat → mixture (MVN, MVT) | `sva::ComBat`, parametric priors, no covariates (class is unknown for unlabelled items), run on all items; then M3 or M4 |
| M7 | Logistic regression | `glm` (multinomial `nnet::multinom` in S2), labelled items only |
| M8 | ComBat → logistic regression | as M5, then M7 |
| M9 | Support vector machine | `kernlab::ksvm`, RBF kernel, defaults, `prob.model = TRUE` |
| M10 | Random forest | `randomForest`, defaults (500 trees); probability = vote share |
| M11 | batchmix-MVT, global weights | Ablation: `batch_weight_prior = "global"`. D4, D9, S3 and S4 only |

**M11 separates two effects.** M1/M2 and M3/M4 differ in two ways: the batch terms and the batch-specific weights. M11 lets the paper say which one drives any gain where class and batch are dependent.

### 4.2 MCMC settings

These are provisional; the pilot in §6 confirms them.
- 4 chains, n_iter = 20,000, thin = 20.
- The first half is burn-in and adaptation, leaving 500 draws per chain.
- Initial labels from `generateInitialLabels`. K_max = K. Labelled items stay fixed, which also prevents label switching.

### 4.3 Prespecified sensitivity analyses

Run these in D1 and D2 only:
- M1 with a half-normal prior on λ (`shift_sd_prior_scale = 0.5`). This option is not available for MVT.
- Performance recomputed after excluding replicates that failed to converge (see §4.4).

### 4.4 Convergence rule

Apply the same rule to every MCMC method.

1. Compute rank-normalised split-R̂ and bulk and tail ESS (Vehtari et al., Bayesian Analysis 2021) on two quantities: the observed-data log-likelihood (`assessConvergence(statistic = "observed_likelihood")`) and the per-draw estimand for A2.
2. **Converged** if max R̂ ≤ 1.01 and min bulk ESS ≥ 400. Combine all 4 chains.
3. Otherwise, repeatedly drop the chain with the lowest mean observed log-likelihood and recompute, while at least 2 chains remain. If a subset passes, label the replicate **partial** and use that subset. This is the reproducible version of what v2 did by eye. It favours the dominant mode by design, so say so.
4. Otherwise label the replicate **failed**, combine all 4 chains anyway, and keep the replicate in the primary analysis. Section 4.3 gives the sensitivity analysis without failed replicates.
5. Report the counts of converged, partial and failed replicates for each scenario and method.

No replicate is dropped silently.

## 5. Estimands and performance measures

### 5.1 Estimands

| ID | Estimand | Truth in each replicate | Methods |
|---|---|---|---|
| E1 | Brier score over unlabelled items: BS_n = Σ_j (p̂_nj − 1[j = c_n])², averaged | per-item true class | all |
| E2 | F1 for the minority class (macro-F1 in S2), argmax allocation | true classes | all |
| E3 | θ = realised share of class 2 among unlabelled items (seropositive share among donors in S3 and S4) | computed from true labels | all; intervals for M1–M6 and M11 |
| E4 | θ_b = the same share within each batch (week in S4) | as E3, per batch | as E3; D4, D9, S3, S4 |
| E5 | Batch contrasts m_{b,p} − m_{1,p} and log(S_{b,p}/S_{1,p}), b = 2…B | generator values | M1, M2; MVN-generated scenarios (D1–D5, D8) |
| E6 | Corrected data compared with the batch-free data: residual within-class batch η², within-class correlation, within-class SD ratio | batch-free data from the generator | M1–M6 |

**Why E3 changed.** v2 scored "the proportion of the smaller class in the dataset", including labelled items. E3 drops the labelled items, because their classes are known and diluting with them flatters every method. Report v2's version in the supplement for continuity.

**How E3 and E4 are estimated:**
- **Bayesian methods.** Take the posterior of θ from the class allocations in each saved draw. The estimate is the posterior mean; the interval is the equal-tailed 95% interval.
- **ComBat → mixture (M5/M6).** Same, but the intervals ignore uncertainty from the correction step. Comparing their coverage with M1/M2 is the empirical counterpart of Li et al. (Biostatistics 2023).
- **Classifiers (M7–M10).** Mean predicted probability, with no interval. Do not use classify-and-count, which is biased whenever the classifier errs.

**What E6 measures.** It checks the corrected-data definition directly. The 3.x corrected data are a posterior mean that shrinks towards the class mean, and the SD ratio shows how much. ComBat aligns batches to the grand mean, so absolute errors are not comparable across methods. The three E6 measures do not depend on location or scale.

### 5.2 Performance measures and Monte Carlo SEs

Formulas follow Morris et al. (2019), Table 6. n is the number of replicates.

| Measure | Applied to | MCSE |
|---|---|---|
| Mean performance | E1, E2, E6 | SD / √n |
| Paired difference against the primary comparator | E1, E2 | SD of the paired differences / √n |
| Bias, mean of (θ̂ − θ) | E3, E4, E5 | SD of (θ̂ − θ) / √n |
| Empirical SE and RMSE | E3, E4, E5 | Morris et al. Table 6 |
| 95% interval coverage | E3, E4, E5 | √(p(1 − p)/n) |
| Mean interval width | E3, E4, E5 | SD / √n |
| Failure rate (§4.4) | all MCMC | √(p(1 − p)/n) |
| Median wall time | all | report the interquartile range; no MCSE |

E4 and E5 have several components (batches and features). Report their average plus the worst batch, since averages can hide one badly estimated batch.

## 6. Pilot and number of replicates

**Pilot.**
- Run 20 replicates per scenario per study, with seeds that the main run never uses.
- Measure: wall time per fit, bulk ESS at the settings in §4.2, the SD of the primary paired Brier difference (s_d), and the SD of θ̂ − θ.
- If median bulk ESS is below 400, raise n_iter and repeat the pilot before going further.

**Rule for n_sim, applied to every scenario of a study:**
- Floor: 250. This gives a coverage MCSE of 1.4 percentage points at 95%.
- Brier: enough replicates that the MCSE of the primary paired difference is at most 0.002, a fifth of a meaningful difference of 0.01 (§10, item 4). That is n ≥ (s_d / 0.002)².
- Cap: 500. If the cap binds, report the MCSE actually achieved.

**Compute estimate.** Six MCMC methods × 4 chains per replicate. Times come from supplement Fig. 11 and are about 12 s per chain at P = 2 and 40 s at P = 15. That gives about 300 s per replicate at P = 2 and 1,000 s at P = 15. With n_sim = 250 the total is about 7 × 21 + 2 × 70 ≈ 290 CPU-hours for S1. S2–S4 add little, because N and P are small. I hold this estimate with low-to-moderate confidence: 3.x timings are unmeasured, and the pilot replaces it.

## 7. Reproducibility

- **Versions.** Pin batchmix to a tag and record its SHA in every result file. Freeze R and all packages with an `renv` lockfile: sva, kernlab, randomForest, nnet, data.table.
- **Seeds.** seed = 10⁷ × study + 10⁴ × scenario + replicate; each method adds a fixed offset. Pilot seeds use replicates 9001–9020. (The 20261212_2321 version used 10⁶ and 10³, which made pilot seeds collide with other scenarios' main-run seeds.)
- **Outputs.** One script per study, one job per replicate. Each job saves one long-format results file (one row per replicate × method × estimand component), not the fitted chains. Keep the chains of one replicate per scenario for the convergence figures.
- **Archive.** Deposit code and per-replicate results on Zenodo, which meets Statistics in Medicine's data and code policy. Before writing the data availability statement, check the licences of the Stockholm and Seattle data and E-MTAB-145.

## 8. Analysis and reporting

- **Main text, one table per study.** For each scenario and method: mean Brier (MCSE), paired difference against the primary comparator (MCSE), and E3 bias, coverage and width.
- **Main text, figures.** Dot-and-interval plots of mean ± 2 MCSE by scenario; nested-loop plots are unnecessary with 9 scenarios. Paired-difference plots for E1.
- **Supplement.** E2, E4–E6, timings, convergence counts, the v2-style E3, and the sensitivity analyses in §4.3.
- **No tests.** No significance tests between methods. Report the paired difference and its MCSE.
- **Wording.** Describe every scenario where batchmix is worse than a comparator. Drop "consistently matches or outperforms".

## 9. Real-data reruns

These are not part of ADEMP. They use the same pinned version and convergence rule.

- **Stockholm.** MVT, defaults (main analysis). Prior sensitivity replaces v2's 9-combination grid, since λ and the batch-scale concentration are now sampled: default; fixed `m_scale` ∈ {0.01, 0.1}; `sample_s_scale = FALSE`. Report weekly prevalence with pooled intervals. Add per-batch posterior predictive checks (`simulatePosteriorPredictive`). Repeat the Patient 4 check on the 3.x corrected data.
- **Seattle.** Moves to the supplement as a failure case, with a posterior predictive check showing the misfit.
- **Gene expression.** Becomes S2 and is no longer a separate analysis.

## 10. Open decisions (needed before the pilot)

1. **Base class split.** The main text says 0.75/0.25; supplement §4.1.1 says 0.70/0.30. Use whatever the v2 code used.
2. **D8 class-mean gap.** The supplement says only that it was "reduced". Recover the value from the v2 code. Failing that, I propose Δμ = 3√2/√15 ≈ 1.10 per feature, which keeps the Bayes separation equal to the base case.
3. **Log-Poisson rates for D7 and D9.** Not reported in the supplement. Recover them from the v2 code.
4. **Smallest meaningful Brier difference.** 0.01 is proposed; it sets n_sim.
5. **Castro Dopico's estimators in S4.** Include SVM-LDA and their Bayesian learner only if their code runs unchanged on the resampled data. Otherwise compare only against M5–M10.
6. **S3 and S4.** Run both (recommended; cheap) or drop S3.
7. **D10, the confounded scenario.** It tests the identifiability claim in the revised §2: a batch whose classes appear nowhere else leaves its shift fixed only by the prior. A referee may ask "when does it break?", and D8 and D9 answer only part of that. It costs one more P = 2 scenario.

## Changes from v2, for the cover letter

- batchmix 3.x defaults instead of the v2 model.
- 4 chains combined under a prespecified rule, replacing Geweke filtering and picking a single chain.
- The number of replicates follows from a Monte Carlo SE target; every measure reports its MCSE.
- New estimands: proportion bias, coverage and width (E3, E4), batch contrasts (E5), and corrected-data quality (E6).
- S2 uses replicated batch draws instead of 10 folds.
- S4 is new, M11 is a new ablation, and D10 is optional.

## References

- Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38:2074–2102.
- Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. Bayesian Anal. 2021;16:667–718.
- Li T, Zhang Y, Patil P, Johnson WE. Overcoming the impacts of two-step batch effect correction on gene expression estimation and inference. Biostatistics. 2023;24:635–652.
- Lyons PA et al. Transcription profiling of human separated leukocyte subsets in SLE and vasculitis. ArrayExpress E-MTAB-145 (2010).

All three journal references were checked this session against PubMed Central, PubMed or Project Euclid. Morris et al. has DOI 10.1002/sim.8086; Vehtari et al. has DOI 10.1214/20-BA1221 and was corrected on 22 June 2021.
