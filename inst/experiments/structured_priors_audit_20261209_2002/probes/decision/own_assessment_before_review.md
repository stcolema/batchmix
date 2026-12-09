# Own assessment written before reading the self-review (2026-12-09)

(d) translation move: strongest evidence. ESS of mu11/m11 2-5 -> ~500 in 3 datasets; identified loc11 unchanged (~350-400).
  Posterior-invariant by construction (Liu & Sabatti group move, translation group, unit Jacobian). New-batch RMSE -0.25..-0.62 (SE 0.09-0.12).
  Default arm is MC-noise dominated: same data, different MCMC seed => per-dataset RMSE differs with sd 1.1 (0658 vs 1243 no-info default),
  and default+info rerun sd 0.70. Recommendation: make DEFAULT in 3.0.0 (major version). Gap: no reported Geweke for translate under IG prior or MVT.
(e) half-normal shift prior: big width reduction only where the IG floor bites (small residual shifts relative to delta). Null: coverage 0.85-0.90 (vs 0.93-0.96 translate).
  Collapsed sampler is new numerics; Geweke loglam2 75% quantile z negative in 8/8 structured runs (sign test p~0.008) unresolved.
  Recommend: opt-in, experimental flag until Geweke resolved; consider later default in a future major version. Moderate confidence.
(a) batch_info: with a fair sampler (translate or hn), signal setting RMSE -0.87 / -1.15 (SE 0.08-0.10); null cost +0.05..+0.10 RMSE, width +0.3..+0.6, coverage -0.01..-0.03.
  But design is oracle: data simulated from the exact regression, seen factor level, interpolating numeric covariate, true labels as initial values,
  4 covariate columns on 7 batches (near-saturated), one held-out batch config repeated 40 times. Untested: confounding with biology, few batches, misspecified (nonlinear / interaction / drift), unseen levels.
  Recommend opt-in, experimental. Moderate.
(b) class_hierarchy: no detectable benefit of the true hierarchy (-0.011, SE 0.038), clear harm of the wrong one (+0.315, SE 0.084; 29/40 worse). Recall headroom ~0: oracle Bayes recall 0.23 vs model 0.18 in all arms.
  Expected-loss break-even at P(wrong) ~3%. Largest code footprint across 4 covariance types incl. share_scales (untested by any experiment). Recommend: move out / separate branch, or drop. Moderate-high.
(c) simulator: keep but unexported/internal or in inst/ (it encodes exactly the model; risks circular validation). Low cost. Keep (maybe internal).
(f) fixes: keep, separate commit. High.
