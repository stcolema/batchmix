# Critical review of the Gaussian-process batch-weight prior

7 December 2026. Scope: `batch_weight_prior = "gp"` (kernels `matern32`, `rw1`, `rw2`), its
samplers, its hyperpriors, and the elliptical slice option (`gp_sampler = "ess"`).
Everything below was run on the merged `develop` after a clean rebuild.

## How to read this

Each finding gives the claim, the evidence, a confidence level, and what would change my mind.
"Labels known" means the class counts per batch were fixed at the truth, so only the weight prior
and its sampler are judged; label uncertainty makes every efficiency figure worse (finding 7).
All experiments use B = 8 to 30 batches and K = 2 or 3. Nothing here speaks to B in the hundreds.
Confidence is my own judgement, not a statistic.

## Findings, most important first

### 1. The default kernel, `rw1`, mixes too slowly to use at the default run length

Evidence (`gp_mixing_diagnosis_*`, `gp_level_sd_diagnosis_*`, `vignette_gp_labels_known_*`):

- With labels known and ESS updates, the minimum bulk ESS of the per-batch proportions over 6,000
  sweeps is about 5 for `rw1`, 3 to 6 for `rw2` and 54 for `matern32` (medians over 12 datasets).
- The hyperparameters are not the cause. Fixing them at their posterior medians gives 5.4 (`rw1`),
  2.9 (`rw2`) and 71 (`matern32`).
- The diffuse level inside the Wiener covariances is part of the cause. For `rw1`, shrinking the
  level standard deviation from 10 to 1 raises the ESS from 6.6 to 31. It does nothing for `rw2`
  (6 at every setting), and `rw1` still falls short of Matern.
- On the vignette's own 12-batch fit (four chains, 12,000 sweeps), labels known, the largest
  per-batch Rhat is 1.29 to 1.55 with the random walk and 1.08 to 1.13 with ESS.

Confidence: high that the problem is real in this regime; moderate that the level is one cause;
low on the remaining cause. My untested hypothesis is that the ellipse is a poor proposal when the
counts pin the logits much more tightly than the smooth prior does. Murray and Adams (2010b) make
the same point about strongly informative likelihoods.

### 2. The default variance hyperpriors exclude weak batch variation

`gp_hyperprior_floor_20261207_0140.R`, exact arithmetic. The default `tau2` priors are inverse-gamma
with shape 2. For `rw1`, `InvGamma(2, 20)` has a 5% quantile of 4.2, so with 95% prior probability
the logit changes by an sd of at least 2 (an odds ratio of about 7) over the study span; the median
is 3.5. `P(tau2 < 1)` is 4e-8. Matern (`InvGamma(2, 4)`) and `rw2` behave alike.

Consequence, from `gp_recovery_*` with a constant truth (no batch effect) and 80 items per batch:
the GPs have posterior-mean RMSE 0.028 (`matern32`), 0.041 (`rw1`) and 0.036 (`rw2`) against 0.013
for complete pooling, with 90% coverage of 0.88 to 0.94. The `rw1` posterior median of `tau2` (3.8
to 5.1) sits at the prior's lower tail. So the model hedges towards variation that is not there.
The cost is modest in absolute terms but is not what "partial pooling towards the global model"
promises.

The literature points the same way: Gelman (2006) argues against inverse-gamma priors on variance
parameters and for priors on the standard deviation; penalised-complexity priors (Simpson et al.
2017; Fuglstad et al. 2019) put the base model, no variation, at the centre. Precision matters: the
shape-2 inverse-gamma is proper and not Gelman's pathological `(epsilon, epsilon)` case; my claim is
only that it leaves almost no mass at weak variation.

Confidence: high on the arithmetic; moderate that this causes the null-case loss (I did not run
the counterfactual with a standard-deviation prior).

### 3. The default intercept sd of 10 is far from weakly informative on the weight scale

`gp_prior_predictive_*`. With the Matern GP and intercept sd 10, the prior probability that a
batch has a class with weight above 0.99 is 0.74 (K = 2) and 0.64 (K = 3); that it has a class
below 0.001 is 0.89 (K = 3) and 0.99 (K = 5). At sd 2.5 the K = 3 figures are 0.15 and 0.26.

Gelman et al. (2008) recommend a Cauchy prior with scale 10 for the intercept of a logistic
regression with standardised inputs. That is a different shape and a different parameter, so it
does not justify a normal sd of 10 on class log-weights. The package documentation presents this
prior as the mechanism that empties surplus components. That is a strong, fragile mechanism driven
by one number, not the Dirichlet-concentration mechanism that Rousseau and Mengersen (2011) analyse
for overfitted mixtures. I did not check whether their result extends to logistic-normal weights,
so I make no claim either way. For `rw1` and `rw2` the same number also sets the diffuse level and
slope variance inside the covariance, which feeds finding 1.

Confidence: high on the prior predictive; I have not tested the overfitted-mixture behaviour.

### 4. Calibration: no evidence of error in the implementation

`gp_sbc_*`, `gp_sbc2_*`. Simulation-based calibration (Cook et al. 2006; Talts et al. 2018) of the
whole GP block (hyperparameters, logit updates, shift and intercept Gibbs steps), with counts drawn
from the model. Version 1 (400 replicates, thin 50, random-walk window fixed at 0.2) flagged two
things. The Matern random walk showed a U-shaped rank histogram, which came from the fixed window.
The `rw2` variance rank chi-square gave p = 0.0007 to 0.005 for three of four cells, with mean rank
0.50. Version 2 (250 replicates, thin 200, random-walk window tuned per replicate) returned no
p-value below 0.0125 for the 8 identified logit differences (minimum 0.0128), and `tau2` and length
scale p-values of 0.02 to 0.95, none significant after a Bonferroni correction over the roughly 76 tests.
So both flags were autocorrelation, not bias.

Limits: SBC checks the code against the model it states, and is necessary, not sufficient (Talts et
al.). It says nothing about misspecification or label uncertainty, and 250 replicates with 100
draws has limited power against small biases.

An earlier "unexplained discrepancy" in the Matern prior was a real bug, since fixed: before the
refactor, `initialiseBatchWeightPrior()` treated an explicit `gp_length_scale = 1.0` as "unset" and
replaced it with the prior mode.

### 5. Is the GP useful? Yes against no pooling; the vignette's reason for the default kernel is not supported

`gp_recovery_*` (labels known, 100 datasets per cell, B = 12 irregular times):

- Against no pooling, GP RMSE is 17 to 21% lower on the epidemic curve (0.072 against 0.091 at 20
  items per batch; 0.039 against 0.047 at 80) and similarly on the smooth curve, with 90% coverage
  for Matern and `rw1` (0.89 to 0.93) and intervals 15 to 20% narrower.
- `matern32` had the lowest or equal-lowest RMSE of the GPs in every scenario, including the
  piecewise-linear epidemic curve. The vignette says `rw1` "suits an epidemic because it does not
  pull the proportions back to a long-run level". This design does not support that rationale.
- `rw2` covered 0.80 to 0.88 on the epidemic and smooth curves, but its ESS is about 3 to 6 of
  1,200 draws, so that under-coverage cannot be separated from Monte Carlo error.

Confidence: moderate. One design, truths of my choosing, and no paired standard errors on the RMSE
differences.

### 6. Sensitivity to the hyperpriors is small within the prior family

`gp_recovery_*_sensitivity.csv`. Power-scaling (Kallioinen et al. 2024) of the `tau2` and
length-scale priors by 0.5 and 2 shifts a batch's posterior-mean proportion by a median of at most
0.011 (typically below 0.005), with a Kish effective size of about 500 to 1,000. To first order this
is the posterior covariance of the proportion with the log prior, the local-robustness quantity of
Giordano, Broderick and Jordan (2018). Caveat from the power-scaling authors: no detected
sensitivity is not proof of none. It is local and within the family, and finding 2 shows the family
itself matters.

### 7. Label uncertainty roughly doubles the excess Rhat

`vignette_gp_labels_known_*`, three seeds, 12,000 sweeps, four chains. Largest per-batch Rhat,
labels unknown against known: random walk 1.70 to 2.08 against 1.29 to 1.55; ESS 1.15 to 1.68
against 1.08 to 1.13 (the same fit with fresh chain seeds gave 1.44 to 1.84 for the random walk
with labels unknown, so run-to-run spread is wide). Minimum ESS with ESS updates: median 11 (unknown) against 26 (known). The
sampler is the larger bottleneck (the random walk is worse than ESS whichever labels are known), but
a fix to the weight update alone will not bring a realistic fit to Rhat 1.01.

### 8. The hyperparameter update is correct but slow

I checked the whitened Metropolis acceptance ratio by derivation (the Gaussian draw `z` cancels;
only the likelihood and the hyperpriors remain). It is the standard non-centred move
(Papaspiliopoulos et al. 2007). The ESS of `tau2` is 22 (Matern), 10 (`rw1`) and 3 (`rw2`) of 6,000
sweeps. The helper acceptance rates (0.3 to 0.6) were not tuned, so they may not match a real fit.
Murray and Adams (2010b) note that whitened moves suit weak data and that surrogate-data moves suit
strong data; interweaving the two parameterisations (Yu and Meng 2011) is the usual remedy. Low
priority, since fixing the hyperparameters did not help finding 1.

## ESS against the random walk

Benchmark v3 (clean build, three seeds, 18 settings): ESS has the higher median ESS per second in
17 (median factor about 3 for Matern and `rw1`, 1.5 for `rw2`; only 2 of 18 settings reach 100 ESS
for both samplers). SBC finds no calibration cost. I see no evidence against making ESS the
default, subject to finding 1.

## Not tested

- Confounding of time-varying class prevalence with the batch shift and scale. The vignette's
  labelled controls help; I did not test how well the two are separated.
- Predicting a new batch (it uses the random walk at the stored window), and extrapolation beyond
  the observed times, where Wiener-type variances grow with distance.
- K greater than 3, or B beyond 30; one shared `(tau2, length scale)` across classes.
- The overfitted-mixture behaviour under different intercept sds (finding 3).
- Dependence of the target on the escalated jitter.

## Recommendations, in order

1. Take the level (and slope) out of the ellipse for `rw1`/`rw2` and update them exactly, as
   `gp_beta` is for Matern. Cheap, with expected gains of up to about 5 times from finding 1.
   Re-run `gp_mixing_diagnosis_*` to confirm. I will not claim more without that.
2. Offer a standard-deviation-scale hyperprior with its base model at zero (half-normal or
   penalised-complexity) and compare it on the constant-truth recovery study and on SBC.
3. Decouple the intercept sd that drives prior sparsity from the numbers that drive the sampler,
   lower it by default or document it plainly, and test the overfitted-mixture claim directly.
4. Reconsider which kernel is the default, and revise the vignette's rationale for `rw1`.
5. After 1, make ESS the default `gp_sampler`.
6. If mixing is still poor for K = 2, an exact joint update by Pólya-gamma augmentation is the
   next step (Polson et al. 2013). For K > 2, Linderman et al. (2015) use a stick-breaking
   construction, which changes the prior from exchangeable logits to an ordered one; I did not
   verify what Polson et al. say about the softmax case.

## References (searched and confirmed unless noted)

- Cook, Gelman and Rubin (2006). Validation of software for Bayesian models using posterior
  quantiles. *J Comput Graph Stat* 15(3):675-692.
- Fuglstad, Simpson, Lindgren and Rue (2019). Constructing priors that penalize the complexity of
  Gaussian random fields. *JASA* 114(525):445-452.
- Gelman (2006). Prior distributions for variance parameters in hierarchical models. *Bayesian
  Analysis* 1(3):515-534.
- Gelman, Jakulin, Pittau and Su (2008). A weakly informative default prior distribution for
  logistic and other regression models. *Ann Appl Stat* 2(4):1360-1383.
- Giordano, Broderick and Jordan (2018). Covariances, robustness, and variational Bayes. *JMLR*
  19(51):1-49.
- Kallioinen, Paananen, Burkner and Vehtari (2024). Detecting and diagnosing prior and likelihood
  sensitivity with power-scaling. *Stat Comput* 34:57.
- Linderman, Johnson and Adams (2015). Dependent multinomial models made easy: stick-breaking with
  the Polya-gamma augmentation. *NIPS 28*.
- Murray, Adams and MacKay (2010). Elliptical slice sampling. *AISTATS*, PMLR 9:541-548.
- Murray and Adams (2010b). Slice sampling covariance hyperparameters of latent Gaussian models.
  *NIPS 23*:1732-1740.
- Papaspiliopoulos, Roberts and Skold (2007). A general framework for the parametrization of
  hierarchical models. *Stat Sci* 22(1):59-73.
- Polson, Scott and Windle (2013). Bayesian inference for logistic models using Polya-Gamma latent
  variables. *JASA* 108(504):1339-1349.
- Rousseau and Mengersen (2011). Asymptotic behaviour of the posterior distribution in overfitted
  mixture models. *JRSS B* (abstract and summaries read, not the full theorem conditions).
- Talts, Betancourt, Simpson, Vehtari and Gelman (2018). Validating Bayesian inference algorithms
  with simulation-based calibration. arXiv:1804.06788.

Cited from memory or only partly confirmed:

- Simpson, Rue, Riebler, Martins and Sorbye (2017). Penalising model component complexity.
  *Stat Sci* (title and arXiv 1403.4630 seen in search results; volume and pages not confirmed).
- Yu and Meng (2011). The ancillarity-sufficiency interweaving strategy (ASIS), *J Comput Graph
  Stat* 20(3) (journal and year confirmed through the rejoinder; full title not confirmed).
- Ren, Du, Carin and Dunson (2011). Logistic stick-breaking process. *JMLR* 12:203-239 (confirmed;
  note the package header cites it for a construction that is a softmax of K independent GPs, not
  a stick-breaking process).
- Zhang (2004), *JASA* 99:250-261, on inconsistent estimation of Matern variance and range under
  infill asymptotics (confirmed). I did not use it as evidence here: B = 8 to 30 is nowhere near
  asymptotic, and I make no claim about hyperparameter identifiability from it.
- van der Vaart and van Zanten (2009), *Ann Stat* 37(5B):2655-2675, adaptive posterior rates with
  an inverse-gamma bandwidth (confirmed). Relevant to the length-scale prior family, not tested.
- Knoblauch, Jewson and Damoulas (2022), *JMLR* 23, generalised Bayesian inference (confirmed);
  not used. A misspecification-robust posterior would be a separate project.
