# Minimum additions for a Statistics in Medicine submission

Basis: bioRxiv v2 (29 Nov 2022), main text and supplement, read in full; batchmix 3.0.0 on this branch. I could not read the SiM author guidelines (Wiley returned 403), so nothing below is about format, length or journal-specific statements.

## Conclusion

The paper needs four substantive changes and one round of clean-up. It does not need new datasets, new comparators or the latent model.

1. **Reconcile the paper with the package.** The paper describes a model and a corrected-data formula that batchmix 3.0.0 no longer fits by default.
2. **Replace manual chain selection** with a prespecified multi-chain rule.
3. **Add Monte Carlo standard errors and ADEMP reporting** to the simulation, and drop the "consistently matches or outperforms" claim.
4. **Make seroprevalence an estimand with measured interval coverage.** It is the paper's headline clinical output, and the paper never assesses how its intervals perform.

Items 1–3 can be done in one rerun.

## Corrections to my earlier gap list

My first list was based on the v1 scripts in BatchClassifierPaper, and three of its claims were wrong for v2:

- **Replicates.** v2 has 100 datasets for each of 9 scenarios, not 10.
- **Comparators.** v2 already compares against ComBat (followed by MVN, MVT or LR) and against the same mixture without batch correction.
- **Scoring.** v2 reports the Brier score, F1 and bias in the minority-class proportion. That is adequate. A calibration plot would be a nice extra, not a requirement.

## 1. Paper–package mismatch (blocking; high confidence)

| | v2 paper | batchmix 3.0.0 default |
|---|---|---|
| Class weights | one global π | `batch_weight_prior = "partial_pooling"` when B > 1 |
| Common level of μ_k and m_b | random-walk MH only | `translate_locations = TRUE` (Liu–Sabatti move) |
| λ (shift scale) | fixed at one of 3 values | sampled (`m_scale = NULL`) |
| Concentration of the S_b prior | fixed (α, β) | sampled (`sample_s_scale = TRUE`) |
| Proposal tuning | by hand, several runs | Robbins–Monro during burn-in |
| Corrected data | Y = (X − m_b − μ_k)/√S_b + μ_k | μ_k + Σ_k (Σ_k ⊕ S_b)⁻¹ (X − μ_k − m_b) |

**The v2 corrected-data formula does not do what the text implies.** ⊕ multiplies only the diagonal (eq. 5). Dividing the residual by √S_b therefore restores the batch-free marginal variances, but not the covariances: they become Σ_pq / √(S_p S_q). The supplement also contradicts the main text here: eq. 13 and Algorithm 5 divide by S_b, eq. 11 by √S_b.

The 3.0.0 definition is the conditional mean of the batch-free value under X = Y + ε, with ε ~ N(m_b, diag((S_b − 1)σ_pp)). It is coherent but shrinks towards the class mean. On MTBLS79 PCs 1, 4 and 5 the shrinkage was 15–20%. Under either definition the paper must say three things:

- what the corrected data are;
- that they are a posterior summary, so their spread understates the spread of the batch-free data;
- that they depend on the inferred class, so testing class differences on them is circular. Nygaard et al. (2016), already ref. 32, makes this point.

**Options:**
- **(A) Rerun everything with 3.0.0 and rewrite §2 and the supplement.** I recommend this. The simulation needs about 9 × 100 × 2 densities × 4 chains fits. At the 10–25 s per fit in supplement Fig. 11, that is roughly 40–100 CPU-hours. My estimate is moderately confident, because 3.0.0 timings are unmeasured.
- **(B) Pin the paper to the release that produced it and say that later defaults differ.** This costs less, but a reader who installs the current package gets a different model and different corrected data.

Partial pooling also matters for the ELISA analyses. The batches run across 2020 while prevalence rises, but the v2 model assumes one π for every batch. When classes overlap, a batch with more positives looks like a batch shifted upwards, so m_b can absorb part of a real prevalence difference. Batch-specific weights let the model represent that difference directly. I am moderately confident in this argument: it is reasoned, and neither the direction nor the size of the bias in v2 has been measured.

## 2. Convergence and chain selection (blocking; high confidence that referees raise it)

**Current practice:**
- Simulations discard chains with Geweke p < 0.05 and report the one with the highest median complete log-likelihood.
- Real data rely on choosing chains by eye from trace plots.
- Supplement Fig. 12 shows chain 2 still climbing until about iteration 30,000 in all nine hyperparameter settings, so the 20,000-iteration burn-in was too short for it.

**Problems:**
- Manual selection cannot be reproduced.
- The highest-likelihood chain is a mode, not a posterior summary.
- One chain cannot show multimodality.

**Replacement:**
- Prespecify rank-normalised split-R̂ < 1.01 and bulk ESS > 400 (Vehtari et al., Bayesian Analysis 2021) on label-invariant quantities: the complete log-likelihood, μ_k + m_b and allocation probabilities.
- Pool the chains that pass.
- Where chains settle in different modes, state the rule used to keep them; MTBLS79 used "within a fixed log-likelihood margin of the best".
- Report how many chains and datasets fail, by scenario.
- Replace the "example chain" intervals in main Fig. 8C and the supplement's Table 1 with pooled intervals.

## 3. Simulation reporting (blocking; high confidence)

- **Report per the ADEMP framework** (Morris, White & Crowther, Stat Med 2019, the journal's own reference): aims, data-generating mechanisms, estimands, methods and performance measures, stated before results.
- **Add a table** of mean Brier and F1 per scenario, with paired differences against batchmix and their Monte Carlo SEs. The current boxplots show spread across datasets but not the precision of the comparisons.
- **Fix the overclaim.** Abstract and Discussion say batchmix "consistently matches or outperforms" the alternatives, but supplement Fig. 11 shows it below ComBat and no-correction in the High-dimensional and Hardest scenarios. Say so.

## 4. Seroprevalence as an estimand (strongly recommended; high confidence on value, moderate on design)

The paper argues that its higher seroprevalence estimates are plausible because simulations show little or slightly negative bias. That argument is about point estimates only.

The pseudo-ELISA study (§5.2) already generates 100 datasets with known batch-level class proportions. For each fit, add the bias, 95% credible-interval coverage and interval width of overall and per-batch prevalence. Compare these with ComBat + LR, and with the published estimators where they can be run.

Two statements about this study need correcting:
- "Our model was correctly specified" (Discussion) is false. The generator uses batch-specific π_b (eq. 61), while the v2 fit has a global π. Its labels are also missing not at random: the probability of being labelled depends on X and c (eqs. 66–67). That is a fair robustness test, but it should be described as one.
- In eq. 61, column 3 reads (0.91, 0.90), which sums to 1.81.

## Second tier (do if time allows)

- **Identifiability (moderate confidence that a referee insists).**
  - Replace "only μ_k + m_b … identifiable" with the exact statement. If the bipartite class–batch design is connected, the location parameters are identified up to one common P-vector c, the direction the translation move samples. A batch whose classes appear in no other batch adds further non-identified directions, which only the prior resolves. This is the confounded-design case.
  - Scale is identified up to a per-feature constant, partly bounded by S_loc = 1. S_loc = 1 also keeps Σ_k ⊕ S_b positive definite, since it adds a non-negative diagonal; the paper says this (line 112).
  - Redner (1981) concerns the maximum-likelihood estimator converging to the equivalence class, not posterior behaviour or mixing. Keep it, but do not lean on it for the MCMC argument.
  - With the translation move, the advice to set λ ≤ 0.1 "to encourage convergence" is no longer needed.
- **High dimension (high confidence the current sentence must change).**
  - The Discussion says the limitation in higher dimensions is "computational rather than theoretical". The P = 15 scenario loses F1 at a fixed N of 750. That is not the regime Chandra, Canale & Dunson (JMLR 2023) cover (P → ∞, n fixed), so their result motivates the follow-on paper but does not explain P = 15.
  - Check R̂ in that scenario to separate poor mixing of the Wishart random-walk proposals for a 15 × 15 Σ_k from a statistical loss. Then state what was found and point to future work.
- **Seattle analysis (§5.3).** The authors say they distrust the fit: the controls are unrepresentative and the model is misspecified. Either move it to the supplement as a documented failure case with a posterior predictive check showing the misfit, or drop it. Editorial judgement; moderate confidence.
- **Posterior predictive checks.** The Stockholm check ("data generated from our converged model appears very similar") is visual. Add per-batch PPCs with `predictiveChecks()`. This is cheap.

## Clean-up (low cost; each confirmed against the PDF)

- **Iterations:** the abstract says 15,000; §3.2 says 25,000.
- **Shift prior:** main eq. 8 is N(0, (λδ)²); supplement eq. 6 is N(0, λδ²); Algorithm 2 draws from N(0, δ²).
- **Degrees-of-freedom prior:**
  - Main text: ε = 20, ζ = 0.1. Gamma(20, 0.1) has mean 200 and would force near-Gaussian tails, contrary to the "uninformative" description.
  - Supplement and the package (`psi = 2.0`, `chi = 0.1`): ε = 2.
  - The package also shifts df by `t_loc = 2`, which the paper does not mention.
  - The main-text value is almost certainly a typo. Confirm against the code that produced the results.
- **Corrected-data formula:** √S_b in eq. 11 against S_b in supplement eq. 13 and Algorithm 5 (see §1).
- **Algorithm 5:** the inner loop runs over n where it should run over p.
- **Supplement §4:** says "six different scenarios" while there are nine; §4.2 "Additional results" is an empty heading.
- **Pseudo-ELISA eq. 52 vs text:** c = 1 is called seronegative, but μ_1 = (−0.63, −0.75) is the higher (seropositive-looking) mean. Check which label is which.
- **Typos:** "correciton" (Fig. 6), "uniformative", "exmple", "accpetance", "Iteratve".
- **Funding:** "WT2200788" has seven digits. Check against the grant letter (low confidence that it is wrong).

## Not needed for this submission

- New datasets. MTBLS79 is a usable PCA + batchmix example with replicate-based checks, but it is optional.
- More comparators. ComBat is the right baseline for low-dimensional data.
- GP batch weights, MVN_MIXED, LKJ, the interaction term, `predictNewBatch` and the latent model (follow-on paper).

## Suggested order

1. Tag the release.
2. Write the ADEMP protocol and the convergence rule.
3. Rerun the simulation, pseudo-ELISA and real-data scripts against the tag.
4. Rewrite §2, §3 and the Discussion.
5. Clean up.
6. Get co-author sign-off. The model changes affect every author's sections.

## References used here

- Verified this session or present in the preprint's own reference list: Chandra, Canale & Dunson (JMLR 24(144), 2023); Nygaard, Rødland & Hovig (Biostatistics 17(1):29–39, 2016); Redner (Ann Stat 9(1):225–228, 1981); Liu & Sabatti (2000, cited in the package documentation).
- From memory, not verified this session; check before citing: Morris, White & Crowther, "Using simulation studies to evaluate statistical methods", Stat Med 38(11):2074–2102 (2019); Vehtari, Gelman, Simpson, Carpenter & Bürkner, "Rank-normalization, folding, and localization", Bayesian Analysis 16(2):667–718 (2021).
