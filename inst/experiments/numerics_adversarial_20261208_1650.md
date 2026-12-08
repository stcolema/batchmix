# Adversarial review of numerics_review_20261208_1617.md (independent agent)

Evidence: E = ran a probe, I = inspection. Probes were run by the reviewing agent against the installed package; repo unmodified.

| # | Verdict | Severity (confidence) | Evidence |
|---|---|---|---|
| N1 rpg1 hang | mechanism confirmed, severity overstated: hangs only for \|z\| >= ~1e300, Inf, NaN | low (high) | E+I |
| N2 right-tail truncnorm | overstated; citation wrong (line 116 is the LKJ loop, already capped; real loop is :169). cond_var = 1/diag(inv_sympd) is finite and positive; NaN alpha skips the branch | low (high) | I |
| N3 NaN accepted | mechanism real; no data-driven route found for MVN/MVT (Inf treated as missing); route exists via MVN_MIXED (M3) and df proposal (M8) | low (med) | I |
| N4 throwing chol/inv_sympd | confirmed; real trigger is rank-deficient/collinear X (M1), not prior Wishart draws (2000 draws each at P=5,20,50: no failures) | medium (high) | E |
| N5 latent_data duplicate | confirmed, understated (see M2) | medium (high) | E |
| N6 PG cost | overstated: ~0.25 us per unit N_b; ~25 ms/sweep at N=1e5, small vs item loop except tiny P | low/none (high) | E |
| N7 stale max_comp_prob | cosmetic | none-low | I |
| N8 1e-300 floor | harmless | none | I |

Cleared list stands. Armadillo solve on triangular input is not cubic here; matrices are B x B.

## New findings
- M1 (medium-high, E): duplicate or near-collinear columns (x1 + 1e-7 noise) abort MVN/MVT with an opaque iwishrnd error (mvnSampler.cpp:169, 669, 684). Fix: R-side rank check or ridge on prior scale.
- M2 (high at scale, E): `cov_comb` saved every draw (semisupervisedChain.h:290), P x (PKB) x n_saved. At N=500,P=20,K=10,B=10,100 draws: 30.5 of 57 MB. At P=50,K=20,B=20 ~8 GB per 1000 draws. Derivable from covariance and batch_scale.
- M3 (low-medium, E): MVN_MIXED checks isnan, not is_finite (mvnSamplerMixed.cpp:185); one Inf gives non-finite likelihood silently.
- M4 (high at scale, E): unsupervised point estimate builds an N x N PSM and runs greedy minVI with default max.k = N/4; ~N^2.8 (N=2000: 113 s; max.k=10: 20 s). N x N = 80 GB at N=1e5.
- M5 (medium-low): createSimilarityMat allocates two temporaries per pair; N==0 wraps unsigned.
- M6 (medium, E): processMCMCChain uses apply(..., median) on large cubes; at N=5000,P=20,K=10, 200 draws, post-processing 6.6 s vs 8.9 s sampling.
- M7 (medium, I): forked parallel chains multiply peak memory by n_cores x 2-3x result size.
- M8 (low, I): mvtSampler.cpp:378-396 df proposal can give randg = 0, log(0) NaN, accepted via N3.
- M9 (low, I): pdfs.cpp by-value args, explicit inverse, log_det(...).real() on non-PD.
- M10 (low, I): all -Inf comp_prob gives NaN and silently label 0 (sampler.cpp:218-219).
- R diagnostics: all exp() max-shifted; no issues.
