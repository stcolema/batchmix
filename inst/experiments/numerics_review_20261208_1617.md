# Numerics, overflow/underflow and memory review (own findings, pre-adversarial)

Commit reviewed: 401d945 (`develop`). No code was changed by this review.
Evidence key: **V** = verified by a running probe; **I** = by inspection only.

## Findings

### N1. `rpg1` never terminates for non-finite z (V) -- severity: medium, confidence: high
`src/genericFunctions.cpp:716-731`: `while(true)` loops with no cap. `rpgDraws(5L, 1L, Inf)` and `NaN` hang.
Reachable only if `eta_logit` (hence the PG difference d) becomes non-finite, see N3.
Fix: return early / `Rcpp::stop` if `!std::isfinite(z)`; add an iteration cap.

### N2. `rTruncNormRightTailStd` never terminates for alpha = Inf/NaN (V, copied probe) -- severity: medium, confidence: high
`src/genericFunctions.cpp:116,169`: uncapped `while(!accepted)`. Called from
`mvnSamplerMixed::updateLatentData()` (`src/mvnSamplerMixed.cpp:192-214`) with
`cond_sd = sqrt(1/cov_comb_inv(p,p,kb))`. A non-finite or zero precision diagonal gives
cond_sd = 0/NaN and hence alpha = Inf/NaN. Finite alpha up to 1e8 terminates.
Fix: guard on `std::isfinite(cond_sd) && cond_sd > 0`; cap iterations and fall back to the exponential-envelope mode.

### N3. NaN-scored proposals are accepted (V) -- severity: medium, confidence: high on mechanism, low on reachability
Thirteen sites use `std::min(1.0, std::exp(score_diff))`; `std::min(1.0, exp(NaN))` returns 1.0.
Sites: sampler.cpp 840, 938, 1131; mvtSampler.cpp 392, 451; mvnSampler.cpp 278, 576, 628, 725, 791, 859;
mvnSamplerSeparationStrategy.cpp 449, 670.
A proposal with a NaN log-density (for example an overflowed tau2 giving Inf logits) is accepted with probability 1 and
corrupts the state. Normal operation makes this improbable.
Fix: `std::isfinite(d) ? std::min(1.0, std::exp(d)) : 0.0`, via one shared helper.

### N4. Throwing `inv_sympd` / `chol` in covariance updates (I) -- severity: medium, confidence: medium
`mvnSampler.cpp` (~291, 299, 670, 678, 690, 698): a near-singular Wishart/iWishart draw throws and aborts the fit.
`sampler.cpp:723` (PG precision) and `:748` (split-level `chol(P)`) use the throwing form.
`buildWellConditionedGPChol` fallback (`sampler.cpp:1029`) ignores the return value.
Fix: use the `bool` forms with rejection or jitter.

### N5. `latent_data` saved for all model types (V) -- severity: medium (memory), confidence: high
`semisupervisedChain.h`: zero-filled N x P x n_saved cubes allocated up front. For MVN/MVT without missing or censored data,
`latent_data` equals the data matrix: a pure duplicate. Measured at N=3000, P=10, K=6, B=5: 1000 saved draws give a 652 MB
result (batch_corrected_data 229, latent_data 229, alloc 137) and 1.41 GB peak RSS (~2.2x result). Extrapolation (not
measured): N=1e5, P=20, 1000 draws ~16 GB per N x P cube.
Fix: save `latent_data` only for MIXED or when missing/censored values exist; consider thinning or accumulating the others.

### N6. PG cost O(N_b) per batch per sweep (V) -- severity: low, confidence: high
Measured ~0.2-0.4 us per unit of N_b. At most a ~1.4-2x slowdown for K=2 relative to the item loop. "auto" routes all K=2 fits
through PG. Fix: document, or switch to the PG normal approximation for large h.

### N7. Stale `max_comp_prob` for fixed items (I) -- severity: low (cosmetic), confidence: high
`sampler.cpp` ~180-240: the exp-normalise can produce NaN for fixed items, but the vector is unused there. Tidy.

### N8. `updateSimplexFromLogits` floors weights at 1e-300 (I) -- severity: low
Rows no longer sum to exactly 1; effect ~1e-300 per entry unless logits are extreme.

## Examined and cleared
- softmax log-likelihood (log-sum-exp stable) (I)
- PG precision via explicit L^-1: cond(Sigma) up to 9.7e9 (rw2, B=60), absolute error ~1e-10 (V); untested for B > 60
- `pmvnorm` for orthants down to ~1e-16 in 2-d and 3-d, matches a tight setting (V)
- `rTruncNorm` right-tail branch alpha 5..1e8 (V); inverse-CDF clamp at 1e-12 negligible (I)
- `rpg1` for finite z in [1e-12, 1e6]: means match 1/(2z) (V)

## Not inspected by me
`mvtSampler.cpp` df likelihood (`lgamma`, line 76), `pdfs.cpp`, `minVIGreedy.cpp`, `createSimilarityMat.cpp`, R diagnostics
(`rankNormalizedRhat`, `calcBICM`, `calcAllocProb`, `predictFromMultipleChains`), Armadillo `solve` with `trimatl` cost,
`mclapply` memory duplication across chains.
