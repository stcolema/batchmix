# batchmix

Downloads from CRAN in the past month:

[![](https://cranlogs.r-pkg.org/badges/batchmix)](https://cran.r-project.org/package=batchmix)

Semi-supervised and unsupervised Bayesian mixture models that simultaneously
infer the cluster/class structure and a batch correction. Densities available
are the multivariate normal (with an inverse-Wishart or an LKJ prior on the
cluster covariance), the multivariate t, and a mixed continuous/binary/censored
model with missing data. The sampler is implemented in C++. This package is
aimed at analysis of low-dimensional data generated across several batches. See
[Coleman et al. (2022)](https://doi.org/10.1101/2022.01.14.476352) for details
of the model.

Installation needs a C++ compiler (as for any package with compiled code) and
no other system tooling: there is no Rust dependency.

## Read this if you are updating from an earlier version

This release changes defaults and results, so analyses run with an earlier
version will not reproduce. The same notice is printed by `library(batchmix)`.

* **Partial pooling is on by default.** Batches get their own mixture weights,
  drawn exchangeably around an estimated population composition
  (`batch_weight_prior = "partial_pooling"`; `"global"` when there is a single
  batch), and the concentration of the batch-scale prior is estimated
  (`sample_s_scale = TRUE`). For the earlier fixed-hyperparameter model use
  `batch_weight_prior = "global", sample_s_scale = FALSE`. Under partial
  pooling `alpha`/`concentration` are unused. Surplus components are still
  largely emptied, because the default `pp_mu_prior_sd = 10` is diffuse enough
  to act like a sparse Dirichlet (3 true clusters, `K_max = 8`: about 3.8
  components occupied, against 4.1 under the global prior with Dirichlet(1/`K_max`)
  and 7.3 under Dirichlet(1)); sharpening it weakens this (4.8 at 2.5, 7.9 at
  1), so pair a sharper prior with a `K_max` near the expected number of
  clusters. This is an empirical result from one setting, not a guarantee
  (`?runBatchMix`). The weight prior is exchangeable over clusters: batch
  weights are a softmax of `K` logits with no reference class.
* **`batch_corrected_data` / `inferred_dataset`** are now the posterior mean of
  each item's batch-free signal, the exact inverse of the fitted batch model.
  They are shrunk towards the item's cluster mean (a denoised estimate), not a
  rescaled residual.
* **Sampler corrections change fixed-seed output.** Proposal-window
  auto-tuning previously moved the covariance, batch-scale, marginal-scale and
  degrees-of-freedom windows in the wrong direction; the `MVN_LKJ` /
  `MVN_MIXED` prior on the marginal standard deviations was mis-specified;
  `mu_proposal_window` is now in units of each cluster's spread. See
  `NEWS.md`.
* **Compare models with `calcBICM()`** (Raftery et al.'s 2007 BICM), not the
  per-iteration `BIC` trace, which uses a single posterior draw.
* **`salso` is no longer a dependency.** Unsupervised point estimates use
  `minVI()` on the posterior similarity matrix, which needs the `N x N` matrix
  in memory (`8 N^2` bytes); `nCores` is ignored.
* `fitBatchMix()` is the main entry point (`runMCMCChains()` is a deprecated
  alias) and the iteration count `R` is now `n_iter`.

## Where to start

The vignettes are the documentation of the workflow; please read them before
re-running an old analysis (`browseVignettes("batchmix")`):

| Vignette | What it covers |
|---|---|
| `batchmix_workflow` | **Start here.** A semi-supervised analysis with the full Bayesian workflow: prior predictive check, several chains, convergence, posterior predictive checks by batch, what the data identify, prior sensitivity and model comparison with `loo`. |
| `batch_weight_priors` | Class proportions that differ between batches: global, partially pooled and Gaussian-process priors on the weights, and pooling of the batch scales. |
| `covariance_models` | Choosing the number of clusters (overfitted mixtures, BICM, `loo`), heavy tails (`MVT`) and correlations (`MVN_LKJ`), and which covariances the data identify. |
| `probit_missing_censored` | Binary columns, values below a detection limit and missing entries (`MVN_MIXED`), and the bias from treating censored values as observed. |

A minimal analysis:

```r
library(batchmix)

# X: N x P matrix; batch_vec: batch label per row
fit <- fitBatchMix(X, n_chains = 4, n_iter = 5000, thin = 25,
                   batch_vec = batch_vec, type = "MVN", K_max = 3)

fit                                   # Rhat / ESS, best chain
best <- getBestChain(fit)
calcBICM(best)                        # for comparing models
est <- processMCMCChain(best, burn = 2500)
est$inferred_dataset                  # batch-corrected data
```

## Advice on using the package

* **Run several chains and check convergence.** `fitBatchMix()` reports
  rank-normalized split-Rhat and effective sample size on the complete-data
  log-likelihood (which is invariant to label switching). If Rhat is above about
  1.01, continue the chains with `continueChains()` or run more of them; do
  not read a point estimate off chains that disagree.
* **Proposal windows are tuned automatically.** Metropolis-Hastings proposal
  windows are adapted during burn-in (Robbins-Monro, targeting an acceptance
  rate of 0.234 for block updates and 0.44 for the degrees of freedom); the
  windows and `auto_tune`/`n_burn` live in `batchmixControl()`. Check the
  acceptance rates afterwards with `plotAcceptanceRates()`; rates between about
  0.1 and 0.5 are healthy. Empty clusters are drawn from their prior and are
  not counted as acceptances.
* **Look at the priors before fitting** with `simulatePriorPredictive()` (it
  simulates the default partial-pooling model) and at the fit afterwards with
  `simulatePosteriorPredictive()` / `plotPredictiveCheck()`.
* **Report what the data identify.** Only differences between batch shifts are
  identified, not their levels, and only the within-batch covariances
  (`cov_comb_est`), not the batch-free ones; see the `batchmix_workflow` and
  `covariance_models` vignettes.
* **Missing data are handled inside the sampler** (mark them `NA`), and
  `type = "MVN_MIXED"` adds probit-linked binary columns and censored entries.
  The likelihood behind `BIC`/`calcBICM()` includes the imputed/latent values, so
  do not compare those criteria between models that treat missing, censored or
  binary entries differently.
* **New batches.** `predictNewBatch()` draws the parameters and class
  probabilities of an unseen batch conditional on the fitted model.

## Naming shared with `mdir`

`batchmix` and `mdir` (multi-dataset integration, with Gaussian process views)
use the same names where they mean the same thing, so that code moves between
them:

| Concept | `batchmix` | `mdir` | Same? |
|---|---|---|---|
| Iterations, thinning | `n_iter`, `thin` | `n_iter`, `thin` | yes |
| Number of chains | `n_chains` | `n_chains` | yes |
| Maximum number of clusters | `K_max` | `K_max` | yes |
| Sampler settings | `control = batchmixControl()` | `control = mdirControl()` | same idea, different fields |
| Parallel chains | `n_cores` | `n_cores` | yes |
| Fit several chains | `fitBatchMix()` | `fitMDI()` | `fit*`: chains and diagnostics |
| Run one chain | `runBatchMix()` | `callMDI()` | no: `run*` here, `call*` there |
| Burn-in used for diagnostics when fitting | `convergence_burn` | `convergence_burn` | yes |
| Posterior draws | `as_draws()` | `as_draws()` | yes |
| Pointwise log-likelihood | `pointwiseLogLik(object, X, batch_vec, burn, fixed)` | `pointwiseLogLik(object, burn)` | name and use yes; arguments no (`mdir` needs `save_pointwise` when fitting; `batchmix` recomputes from the data) |
| Posterior predictive | `simulatePosteriorPredictive(fit, batch_vec, ...)` | `simulatePosteriorPredictive(fit, X, ...)` | name yes; arguments no |
| Plot a predictive check | `plotPredictiveCheck(X, replicates, column)` | `plotPredictiveCheck(X, predictive, view)` | no: `replicates`/`column` against `predictive`/`view` |

The earlier names (`K`, `burn` in `fitMDI()`, and so on) still work and give a
deprecation warning.
