#' @title Run a batch mixture model (single chain)
#' @description \strong{The single canonical reference for every argument
#' shared across this package's model-fitting functions} -
#' \code{\link{fitBatchMix}} (the main, multi-chain entry point most users
#' should call) and \code{\link{batchSemiSupervisedMixtureModel}} (the
#' low-level engine underlying both, rarely called directly) document their
#' shared arguments by inheriting the descriptions below (\code{@@inheritParams
#' runBatchMix}) rather than repeating them, so there is exactly one place to
#' read about e.g. \code{control} - here. Runs a single MCMC chain
#' for a Bayesian mixture model which models both batch effects and
#' class/cluster structure (unsupervised if \code{fixed} is all 0 or not
#' given, semi-supervised otherwise). Every Metropolis-Hastings proposal
#' window (bundled into \code{control}, see \code{\link{batchmixControl}})
#' is auto-tuned by default (\code{control$auto_tune = TRUE}, via
#' Robbins-Monro diminishing adaptation over the first \code{control$n_burn}
#' iterations, frozen thereafter) - manually tuning proposal windows is not
#' required for typical use, and \code{control}'s fields are only starting
#' values for that adaptation, not fixed settings you need to get right
#' yourself.
#' @param X Data to cluster as a matrix with the items to cluster held in
#' rows. Missing entries (\code{NA}/\code{NaN}) are supported for every
#' \code{type}: each is modelled via proper per-sweep Gibbs data
#' augmentation (the missing entries of a row are redrawn from their full
#' conditional, given the other entries of that row and the current
#' cluster/batch parameters, every MCMC iteration - never imputed once and
#' held fixed, and never written back to \code{X} itself). This assumes the
#' missingness is at most Missing At Random given the modelled cluster/batch
#' structure and the other observed columns (MCAR is a special case) - not
#' Missing Not At Random (e.g. values missing because they are large/small),
#' which none of these sampler types attempt to model. The posterior draws
#' of the completed data are returned separately as
#' \code{mcmc_output$latent_data} (an N x P x saved-iterations array, stored
#' only when some entry is imputed, censored or binary, as otherwise it would
#' duplicate \code{X}); the original \code{X} you pass in is never modified. \code{type = "MVN_MIXED"}
#' additionally supports binary/probit columns and (non-missing) left/right
#' censored entries via \code{column_type}/\code{censor_code} - see the
#' 'probit_missing_censored' vignette.
#' @param n_iter The number of iterations in the sampler.
#' @param thin The factor by which the samples generated are thinned, e.g. if
#' ``thin=50`` only every 50th sample is kept.
#' @param batch_vec Labels identifying which batch each item being clustered is
#' from.
#' @param type Character indicating density type to use. One of 'MVN'
#' (multivariate normal distribution, Inverse-Wishart covariance prior),
#' 'MVT' (multivariate t distribution), 'MVN_LKJ' (multivariate normal with
#' an LKJ prior on the cluster correlation structure and log-normal marginal
#' scales, decoupling correlation and scale beliefs - see
#' \code{vignette("covariance_models", package = "batchmix")}), or
#' 'MVN_MIXED' (as 'MVN_LKJ', extended to support binary/probit columns and
#' missing/censored continuous entries - see
#' \code{vignette("probit_missing_censored", package = "batchmix")}, and the
#' \code{column_type}/\code{censor_code} arguments).
#' @param K_max The number of components to include (the upper bound on the
#' number of clusters in each sample). Defaults to the number of unique labels
#' in ``initial_labels`` if given, else \code{min(floor(N / 2), 50)}.
#' @param initial_labels Initial clustering. If not given, defaults to a
#' k-means partition of \code{X} for a fully unsupervised fit, or a random
#' draw from the stick-breaking prior otherwise - see
#' \code{\link{generateInitialLabels}}.
#' @param fixed Which items are fixed in their initial label. If not given,
#' defaults to a vector of 0 meaning the model is run unsupervised.
#' @param alpha The (symmetric) concentration parameter for the component
#' weights \code{w} under \code{batch_weight_prior = "global"}, used as
#' \code{rep(alpha, K_max)}; unused under partial pooling or the GP prior.
#' Defaults to \code{1 / K_max}, so that surplus components are emptied:
#' this is the finite approximation to a Dirichlet process with
#' concentration 1 (Ishwaran & Zarepour, 2002) and the prior mean of the
#' concentration that Malsiner-Walli, Fruhwirth-Schnatter & Grun (2016)
#' recommend for sparse finite mixtures. Rousseau & Mengersen (2011) show
#' that surplus components are emptied asymptotically when the
#' concentration is below half the dimension of a component's parameters,
#' which \code{alpha = 1} meets for \code{P > 1}, but Malsiner-Walli et al. found much
#' smaller values necessary in finite samples. Under \code{alpha = 1} with
#' 3 true clusters and \code{K_max = 8}, about 7.3 components stayed
#' occupied, against 4.1 under \code{1 / K_max} (see
#' \code{inst/experiments/overfitted_weight_priors.R} in the package's
#' GitHub repository). Also passed to \code{\link{generateInitialLabels}}'s
#' stick-breaking prior, when given, \emph{only} to draw a starting
#' clustering when \code{initial_labels} is not supplied (a concentration of
#' 1 is used there when \code{alpha} is \code{NULL}) - a different
#' (GEM/Dirichlet-process) prior to the one above,
#' but since it only chooses where the chain starts and not the model being
#' fit, this does not bias the posterior; see
#' \code{\link{generateInitialLabels}}.
#' @param control A \code{\link{batchmixControl}} object bundling every
#' Metropolis-Hastings proposal window and the auto-tuning schedule
#' (\code{auto_tune}/\code{n_burn}) - the sampler-tuning knobs that rarely
#' need attention, as opposed to the prior/model-structure hyperparameters
#' below (\code{rho}, \code{theta}, \code{eta}, ...), which stay as
#' ordinary named arguments since they change what is being fitted, not how
#' hard the sampler works to fit it. See \code{?batchmixControl} for every
#' field and its default.
#' @param auto_tune,n_burn,mu_proposal_window,cov_proposal_window,r_proposal_window,sigma_proposal_window,m_proposal_window,S_proposal_window,t_df_proposal_window,gamma_proposal_window,eta_proposal_window,gp_hyperparameter_proposal_window
#' \strong{Deprecated}: pass these inside \code{control =
#' batchmixControl(...)} instead (e.g. \code{control =
#' batchmixControl(auto_tune = FALSE)} rather than \code{auto_tune =
#' FALSE}). Still work this release (with a warning); see
#' \code{?batchmixControl} for what each one does. If both \code{control}
#' and one of these are supplied, \code{control} wins and the deprecated
#' argument is ignored (with a warning).
#' @param verbose Logical indicating if warnings about proposal windows should
#' be printed.
#' @param m_scale The scale hyperparameter for the batch shift prior
#' distribution. This defines the scale of the batch effect upon the mean and
#' should be in (0, 1]. If `NULL`, this quantity is sampled rather then fixed.
#' @param rho,theta Shape and scale of the InvGamma prior on each batch's
#' excess scale, \eqn{S_{b,p} - 1 \sim \mathrm{InvGamma}(\rho, \theta)}
#' (\eqn{S_{b,p} \ge 1} is the factor by which batch \eqn{b} inflates
#' feature \eqn{p}'s variance). When \code{sample_s_scale = TRUE} (the
#' default) \code{rho} is only the \emph{starting value} and, together with
#' \code{theta}, fixes the prior \emph{mean} of the excess scale,
#' \eqn{\theta / (\rho - 1)}, which is then held fixed while \eqn{\rho}
#' itself is estimated; when \code{FALSE} both are fixed as given.
#' @param sample_s_scale Logical, default \code{TRUE}: partially pool the batch
#' scales by estimating the concentration \eqn{\rho} of their common prior
#' (batches are exchangeable draws from an InvGamma whose tightness is learnt
#' from the data, so batches with little data are shrunk towards the others)
#' rather than fixing it. Only the concentration is identifiable, not the
#' mean: rescaling every \eqn{S_b} is compensated by rescaling the cluster
#' covariances, so the prior mean \eqn{\theta/(\rho - 1)} stays at its value
#' from the initial \code{rho}/\code{theta}. Requires \code{rho > 2}. Set to
#' \code{FALSE} for the previous behaviour (fixed \code{rho}, \code{theta}).
#' @param s_scale_shape,s_scale_rate Shape and rate of the Gamma prior on
#' \eqn{\rho - 2} when \code{sample_s_scale = TRUE} (default 2 and 1, a prior
#' mean of \eqn{\rho = 4}); ignored otherwise.
#' @param eta The LKJ concentration parameter for the cluster correlation
#' prior; only used if \code{type} is 'MVN_LKJ' or 'MVN_MIXED'. eta = 1 is
#' uniform over the space of correlation matrices, eta > 1 shrinks
#' correlations towards 0.
#' @param a_gamma,b_gamma Shape/rate of the InvGamma hyperprior on the
#' interaction shrinkage variance; ignored if \code{include_interaction} is
#' \code{FALSE}.
#' @param initial_class_means A $P x K$ matrix of initial values for the class
#' means. Defaults to draws from the prior distribution.
#' @param initial_class_covariance A $P x P x K$ array of initial values for
#' the class covariance matrices. Defaults to draws from the prior distribution.
#' @param initial_batch_shift A $P x B$ matrix of initial values for the batch
#' shift effect Defaults to draws from the prior distribution.
#' @param initial_batch_scale A $P x B$ matrix of initial values for the batch
#' scales, each greater than 1 (the support of the batch scale). Defaults to
#' draws from the prior distribution.
#' @param initial_class_df A $K$ vector of initial values for the class degrees
#' of freedom. Defaults to draws from the prior distribution.
#' @param include_interaction Logical; if \code{TRUE}, add a batch x cluster
#' interaction term to the mean, \eqn{\gamma_{k,b} \sim N(0,
#' \tau^2_{\mathrm{interaction}})}, with \eqn{\tau^2_{\mathrm{interaction}}
#' \sim \mathrm{InvGamma}(a_\gamma, b_\gamma)} (a partial-pooling shrinkage
#' prior, shrinking towards the purely-additive model when the data don't
#' support an interaction). Defaults to \code{FALSE} (the original,
#' purely-additive mean).
#' @param batch_info Optional batch-level covariates that inform which
#' batches are expected to have similar shifts: a data.frame with one row per
#' batch (e.g. operator, instrument, reagent lot, buffer age). Rows are
#' matched to batches by a \code{batch} column if there is one, else by row
#' names, else taken in the order of \code{sort(unique(batch_vec))}. Factor,
#' character and logical columns are categorical; numeric columns are
#' continuous (code a numeric identifier as a factor). With covariates, the
#' prior centre of batch \eqn{b}'s shift is a regression on them,
#' \deqn{m_{p,b} = \sum_j Z_{bj} \alpha_{pj} + e_{p,b},\quad
#' e_{p,b} \sim N(0, \delta^2 \lambda^2),}
#' where \eqn{Z} holds each factor's levels as centred indicators and each
#' numeric covariate centred and scaled to unit standard deviation over the
#' batches, \eqn{\alpha_{pj} \sim N(0, \delta^2 \tau_g^2)}, and each
#' covariate \eqn{g} has its own scale \eqn{\tau_g}, shared across features
#' (\eqn{\delta^2} is the mean marginal variance of \code{X}, as for the
#' shift prior). The residual \eqn{e_{p,b}} is kept, so batch effects need
#' not lie entirely in the span of the covariates. The covariate effects are
#' returned as \code{batch_info_coef} (\eqn{P \times J} per draw) and the
#' scales as \code{batch_info_scale}, a variance-component summary of which
#' covariates drive the batch effects. With many cells per batch this prior
#' moves the fitted shifts little; it matters most when a batch's
#' composition makes its shift hard to separate from the class means, and
#' for \code{predictNewBatch()}, where a new batch's covariates set the
#' centre of its predicted shift. Covariates confounded with biology (e.g.
#' one operator ran every case sample) cannot separate the two. Default
#' \code{NULL}: no covariates, the original exchangeable shift prior.
#' @param batch_info_scale The scale of the half-normal prior on each
#' covariate's \eqn{\tau_g}, in units of the data's mean marginal standard
#' deviation (default 0.5), or the fixed value of every \eqn{\tau_g} if
#' \code{sample_batch_info_scale = FALSE}.
#' @param sample_batch_info_scale Logical; if \code{TRUE} (the default) each
#' \eqn{\tau_g} is estimated, otherwise held at \code{batch_info_scale}.
#' @param class_hierarchy Optional known relationships between classes, so
#' that related classes (e.g. cell types of one lineage) share information
#' about their means: a \eqn{K_{max} \times J} 0/1 matrix with entry
#' \eqn{(k, j)} equal to 1 if class \eqn{k} descends from internal node
#' \eqn{j}. Include every ancestor of a class, so nested lineages are
#' allowed; a class with an all-zero row is unrelated to the others. Rows
#' are classes in the order of the sorted \code{initial_labels} (or matched
#' by row names equal to those labels). The prior on the class means becomes
#' \deqn{\mu_k \sim N(\xi + \textstyle\sum_j A_{kj} \nu_j, \Sigma_k / \kappa_k),
#' \quad \nu_{pj} \sim N(0, \omega^2 g_p),}
#' where \eqn{g_p} is the variance of feature \eqn{p}, \eqn{\omega} has a
#' half-normal prior, and \eqn{\kappa_k} is \code{kappa} for a class with no
#' ancestor (the original, diffuse prior) and a shared, estimated
#' \eqn{\kappa_h} for classes under a node. \eqn{\kappa_h} measures how far
#' classes sit from their lineage's location, in units of their own
#' covariance. Every class under a node must have labelled items
#' (\code{fixed}): unlabelled components can swap identity, which would make
#' their place in the tree meaningless. With many items per class the data
#' dominate each class mean and the hierarchy changes little; it matters for
#' rare or sparsely labelled classes. The node effects are returned as
#' \code{hierarchy_node} (\eqn{P \times J} per draw), with
#' \code{hierarchy_kappa} and \code{hierarchy_node_scale}. Default
#' \code{NULL}: no hierarchy.
#' @param hierarchy_kappa \code{NULL} (the default) to estimate \eqn{\kappa_h}
#' under a Gamma(\code{hierarchy_kappa_shape}, \code{hierarchy_kappa_rate})
#' prior (mean 1: a class mean about one within-class standard deviation from
#' its node), or a positive number to hold it fixed.
#' @param hierarchy_kappa_shape,hierarchy_kappa_rate Shape and rate of the
#' Gamma prior on \eqn{\kappa_h}.
#' @param hierarchy_node_scale The scale of the half-normal prior on
#' \eqn{\omega} (default 1, in units of each feature's standard deviation),
#' or its fixed value if \code{sample_hierarchy_node_scale = FALSE}.
#' @param sample_hierarchy_node_scale Logical; if \code{TRUE} (the default)
#' \eqn{\omega} is estimated, otherwise held at \code{hierarchy_node_scale}.
#' @param hierarchy_share_scales Logical, default \code{FALSE}. Only for
#' \code{type = "MVN_LKJ"} or \code{"MVN_MIXED"} with a
#' \code{class_hierarchy}: classes of a lineage also share their marginal
#' standard deviations, \eqn{\log\sigma_{kp} \sim N(a + \sum_j A_{kj}
#' \zeta_{pj}, s_h^2)} for a class under a node (a class with no ancestor
#' keeps the fixed \eqn{N(a, 1)} prior), with \eqn{\zeta_{pj} \sim N(0,
#' w^2)} and half-normal(0, 1) priors on \eqn{s_h} and \eqn{w}. For
#' \eqn{P > 1} a class's covariance has more free parameters than its mean,
#' so a rare class's covariance is usually the less well determined of the
#' two; this shares part of it. Returned as
#' \code{hierarchy_scale_node}, \code{hierarchy_scale_sd} and
#' \code{hierarchy_scale_node_sd}. The correlation matrices are not shared.
#' @param shift_sd_prior_scale \code{NULL} (the default) or a positive
#' number. The batch shifts have prior \eqn{m_{p,b} \sim N(c_{p,b}, \delta^2
#' \lambda^2)}, with \eqn{c_{p,b}} zero or the \code{batch_info} regression and
#' \eqn{\delta^2} the mean marginal variance of \code{X}. By default
#' \eqn{\lambda^2 \sim} InvGamma(3, 1). That prior has no mass near zero
#' (\eqn{P(\lambda < 0.2) \approx 5 \times 10^{-9}}), and \eqn{\delta^2}
#' includes the separation between classes, so it rules out batch effects
#' that are small relative to the spread of the data and, with few batches,
#' inflates the estimated shift scale and the width of predictions for new
#' batches. A number here replaces it with \eqn{\lambda \sim}
#' half-normal(0, \code{shift_sd_prior_scale}), which has its mode at zero;
#' Gelman (2006) makes the case against inverse-gamma priors on group-level
#' variances and for half-t priors on the standard deviation, of which the
#' half-normal is the limit. The scale is still a choice: 0.5, the same as
#' \code{batch_info_scale}, says a batch standard deviation larger than the
#' data's (\eqn{\lambda > 1}) has prior probability about 0.05. Needs
#' \code{m_scale = NULL}; not available for \code{type = "MVT"}. With this
#' prior, \eqn{\lambda} (and, with \code{batch_info}, the covariate effects)
#' are drawn with the shifts integrated out and the shifts are then drawn
#' exactly. This avoids the funnel between a small \eqn{\lambda} and the
#' shifts that traps one-at-a-time updates.
#' @param batch_weight_prior One of \code{"partial_pooling"},
#' \code{"global"} or \code{"gp"}, controlling whether/how mixture weights
#' vary by batch. The default, \code{NULL}, means \code{"partial_pooling"}
#' when there is more than one batch and \code{"global"} for a single batch
#' (where a between-batch variance cannot be estimated):
#' \itemize{
#'   \item \code{"partial_pooling"} (the default): each batch gets its own
#'   weight vector \eqn{w_b = \mathrm{softmax}(\eta_b)} on K exchangeable
#'   logits, \eqn{\eta_{bk} \sim N(\mu_k, \tau_k^2)} independently over
#'   batches and classes, around a shared, estimated population mean
#'   \eqn{\mu} (restricted to sum to zero) and class variances
#'   \eqn{\tau_k^2} - no assumed order, distance or covariance structure
#'   between batches, and no reference class, so the prior is the same for
#'   every cluster. (An earlier version fixed the last cluster's logit at 0,
#'   which made that cluster a priori far less likely to dominate than any
#'   other; that asymmetry is gone.) The population variance is learnt: it
#'   pulls batches with little data towards the common composition and lets
#'   well-observed batches differ. Under this prior the Dirichlet
#'   concentration \code{alpha}/\code{concentration} is \strong{not used}.
#'   Surplus components (\code{K_max} above the number of clusters) are
#'   nevertheless still largely emptied, because the default
#'   \code{pp_mu_prior_sd = 10} makes the logits very diffuse (a pairwise
#'   logit difference has standard deviation about 14, that of a
#'   Dirichlet with concentration about 0.1). In a simulation (4 batches of
#'   120 items, 2 to 4 true clusters, \code{K_max} of 5, 8 and 12, 20 datasets per
#'   cell; \code{inst/experiments/partial_pooling_overfit_20261207_0600.R}),
#'   the mean number of components holding at least 2\% of the items stayed
#'   near the true number for \code{pp_mu_prior_sd} of 5 and 10 (for 3 true
#'   clusters: 2.5 to 3.2, rising only slightly with \code{K_max}), rose to 2.9 to
#'   3.8 at 2.5 and to 4.3 to 6.8 at 1, well above the truth for the smaller
#'   values. The allocation ARI was low everywhere (0.2 to 0.4; the clusters
#'   overlap; this was not investigated further) and varied little with the
#'   prior sd, so it does not show whether the emptying costs or helps accuracy.
#'   This is an empirical finding, not the Rousseau-Mengersen guarantee (which
#'   is for a Dirichlet prior); it is from one simulation design, with
#'   Gaussian clusters, so check it on your data by varying \code{K_max}.
#'   \item \code{"global"}: a single mixture weight vector shared by every
#'   batch, with the symmetric Dirichlet(\code{alpha}) prior - the behaviour
#'   before partial pooling became the default. Appropriate when batches are
#'   known to contain the same mixture proportions.
#'   \item \code{"gp"}: each batch gets its own weight vector as above, but
#'   each class's logits are instead linked across batches by a Gaussian
#'   process prior over \code{batch_coordinates} - for batches collected
#'   over a genuine, known ordering in time or space, where nearby batches
#'   are expected to be more similar than distant ones. Requires more
#'   assumptions than \code{"partial_pooling"} (an ordering/distance and a
#'   length scale), so prefer \code{"partial_pooling"} unless that ordering
#'   is actually known and relevant.
#' }
#' @param batch_coordinates A numeric vector of 1-D coordinates for the
#' batches (e.g. collection order or time), recycled/matched to the sorted
#' unique values of \code{batch_vec}. Defaults to \code{NULL}, i.e. batch
#' order 0, 1, ..., B - 1. Only used if \code{batch_weight_prior} is
#' \code{"gp"}.
#' @param gp_tau2,gp_length_scale Parameters of the Gaussian process kernel
#' over \code{batch_coordinates}; only used if \code{batch_weight_prior} is
#' \code{"gp"}. \code{gp_tau2} is the marginal variance (\code{"matern32"})
#' or the innovation variance per unit of the rescaled [0, 1] coordinate
#' (\code{"rw1"}, \code{"rw2"}); \code{gp_length_scale} is used only by
#' \code{"matern32"}. \code{gp_tau2 = NULL} (the default) sets it to 1,
#' 20/3 and 500 for \code{"matern32"}, \code{"rw1"} and \code{"rw2"}: the
#' modes of the two random-walk priors and, for \code{"matern32"}, close to
#' the mode (4/3) of its InvGamma(2, 4) prior. \code{gp_length_scale = NULL}
#' (the default) sets it to the mode of its prior, which is calibrated to the
#' spacing of \code{batch_coordinates}; a value you give is used as it is.
#' With \code{sample_gp_hyperparameters = FALSE} (the default) both are
#' held at these values; otherwise the chain starts there. The two random-walk
#' priors are inverse-gamma with shape 2 and mean 20 and 1500: on the unit
#' time span they allow a change of about two logits over a fifth of it.
#' @param gp_kernel The Gaussian process kernel when \code{batch_weight_prior}
#' is \code{"gp"}. \code{"rw1"} (the default) is a Wiener process (a random
#' walk) with a diffuse level; \code{"rw2"} is an integrated Wiener process (a
#' second-order random walk, i.e. a cubic smoothing spline) with a diffuse
#' level and slope: smoother, but it extrapolates a linear trend and follows
#' abrupt changes (epidemic waves, vaccination steps) less well;
#' \code{"matern32"} is the stationary Matern-3/2 kernel.
#' The first two are non-stationary: the prior variance grows with the
#' coordinate, there is no mean the weights revert to, and forecasts widen
#' with distance from the data, which is appropriate for epidemic-type
#' weights (e.g. seroprevalence) that need not return to any long-run level.
#' For batches inside the observed span, a simulation with known labels
#' (\code{inst/experiments/gp_kernel_paired_20261207_0700.R}) found
#' \code{"matern32"} more accurate than \code{"rw1"} (4\% to 42\%
#' lower RMSE of the proportions); forecasting beyond the data was not tested.
#' Coordinates are rescaled to [0, 1] internally; a new batch in
#' \code{predictNewBatch()} may not precede the earliest batch.
#' @param sample_gp_hyperparameters Logical; if \code{TRUE}, \code{gp_tau2}
#' and \code{gp_length_scale} are themselves updated by Metropolis-Hastings
#' rather than held fixed at the values passed in; only used if
#' \code{batch_weight_prior} is \code{"gp"}.
#' @param gp_sd_prior Prior on the GP standard deviation when
#' \code{sample_gp_hyperparameters = TRUE}. \code{"inverse_gamma"} (the
#' default) is the Inverse-Gamma(2, rate) prior on the variance described above,
#' which puts almost no mass on weak batch variation (for \code{"rw1"}, 5\% of
#' the prior mass is below an sd of about 2 logits over the study span).
#' \code{"pc"} is the penalised-complexity prior of Simpson et al. (2017): an
#' exponential prior on the standard deviation with its base model, no
#' variation, at zero.
#' @param gp_sd_upper For \code{gp_sd_prior = "pc"}, the value \eqn{U} with
#' \eqn{P(\mathrm{sd} > U) = 0.05}. The default (3.4, 7.5, 65 for
#' \code{"matern32"}, \code{"rw1"}, \code{"rw2"}) is the 95\% quantile of the
#' default Inverse-Gamma prior, so the upper tail is unchanged. The scale
#' differs by kernel: the sd of the logit for \code{"matern32"}, the sd of the
#' change over the whole (rescaled) span for \code{"rw1"}, and the sd of the
#' change in slope for \code{"rw2"}.
#' @param pp_tau2_shape,pp_tau2_rate Shape/rate of the InvGamma hyperprior
#' on each class's population variance (how much pooling there is
#' across batches: small values of the resulting tau2 pull batches strongly
#' towards their shared mean, large values let them vary close to
#' independently); only used if \code{batch_weight_prior} is
#' \code{"partial_pooling"}.
#' @param pp_mu_prior_sd Prior standard deviation of each class's population
#' logit before the sum-to-zero constraint (the shared value batches are
#' pooled towards); pairwise logit differences then have standard deviation
#' about \code{1.4 * pp_mu_prior_sd}. It also governs how strongly surplus
#' components are emptied (see \code{batch_weight_prior}): values below about 5
#' stop emptying them. Only used if \code{batch_weight_prior} is
#' \code{"partial_pooling"} (or \code{"gp"}). Under \code{"gp"} this one
#' number is also the prior standard deviation of the Matern intercepts and of
#' the diffuse level and slope of the \code{"rw1"} and \code{"rw2"} kernels;
#' it is not a separate argument for each role.
#' @param kappa Prior precision multiplier of the cluster means: each class
#' mean has prior \eqn{N(\xi, \Sigma_k / \kappa)} given its covariance
#' \eqn{\Sigma_k}, where \eqn{\xi} is the data mean. Small values (the
#' default, 0.01, a prior sd ten times the cluster spread) are weakly
#' informative; large values pull every cluster mean towards \eqn{\xi}.
#' Must be positive.
#' @param column_type Only used if \code{type} is 'MVN_MIXED': a P-vector, 0
#' for a continuous column, 1 for a binary column observed via a probit
#' link. Defaults to all-continuous.
#' @param censor_code Only used if \code{type} is 'MVN_MIXED': an N x P
#' matrix, meaningful only for continuous columns: 0 = not censored,
#' 1 = left-censored (true value below the recorded X entry), 2 =
#' right-censored (true value above the recorded X entry). Defaults to no
#' censoring. Missing entries are indicated by \code{NA}/\code{NaN} in
#' \code{X} directly, for both continuous and binary columns.
#' @param ... Accepts only the deprecated \code{R} argument (renamed to
#' \code{n_iter}; still works, with a warning, for this release, when
#' passed positionally in its original slot or when every other argument is
#' also named - naming \code{R} while leaving later arguments positional is
#' not supported, since there is no way to bind two names to the same
#' argument slot). Anything else is an "unused argument" error.
#' @return A named list containing the sampled partitions, cluster and batch
#' parameters, model fit measures and some details on the model call.
#' @export
#' @examples
#'
#' # Data in a matrix format
#' X <- matrix(c(rnorm(100, 0, 1), rnorm(100, 3, 1)), ncol = 2, byrow = TRUE)
#'
#' # Initial labelling
#' labels <- c(
#'   rep(1, 10),
#'   sample(c(1, 2), size = 40, replace = TRUE),
#'   rep(2, 10),
#'   sample(c(1, 2), size = 40, replace = TRUE)
#' )
#'
#' fixed <- c(rep(1, 10), rep(0, 40), rep(1, 10), rep(0, 40))
#'
#' # Batch
#' batch_vec <- sample(seq(1, 5), replace = TRUE, size = 100)
#'
#' # Density choice
#' type <- "MVN"
#'
#' # Sampling parameters
#' n_iter <- 1000
#' thin <- 50
#'
#' # MCMC samples
#' mcmc_out <- runBatchMix(
#'   X,
#'   n_iter,
#'   thin,
#'   batch_vec,
#'   type,
#'   initial_labels = labels,
#'   fixed = fixed
#' )
#'
#' # Given an initial value for the parameters
#' initial_class_means <- matrix(c(1, 1, 3, 4), nrow = 2)
#' initial_class_covariance <- array(c(1, 0, 0, 1, 1, 0, 0, 1),
#'   dim = c(2, 2, 2)
#' )
#'
#' # We can use values from a previous chain
#' initial_batch_shift <- mcmc_out$batch_shift[, , n_iter / thin]
#' initial_batch_scale <- matrix(
#'   c(1.2, 1.3, 1.7, 1.1, 1.4, 1.3, 1.2, 1.2, 1.1, 2.0),
#'   nrow = 2
#' )
#'
#' mcmc_out <- runBatchMix(X,
#'   n_iter,
#'   thin,
#'   batch_vec,
#'   type,
#'   initial_labels = labels,
#'   fixed = fixed,
#'   initial_class_means = initial_class_means,
#'   initial_class_covariance = initial_class_covariance,
#'   initial_batch_shift = initial_batch_shift,
#'   initial_batch_scale = initial_batch_scale
#' )
#'
runBatchMix <- function(X,
                        n_iter,
                        thin,
                        batch_vec,
                        type,
                        # -- problem specification --
                        K_max = NULL,
                        initial_labels = NULL,
                        fixed = NULL,
                        alpha = NULL,
                        # -- MCMC control (auto-tuning is on by default - see Description) --
                        control = batchmixControl(),
                        auto_tune = TRUE,
                        n_burn = NULL,
                        # -- proposal windows (deprecated - use `control` instead; only
                        # matter if auto_tune = FALSE) --
                        mu_proposal_window = 0.5**2,
                        cov_proposal_window = 0.002,
                        r_proposal_window = 0.1,
                        sigma_proposal_window = 0.01,
                        m_proposal_window = 0.3**2,
                        S_proposal_window = 0.01,
                        t_df_proposal_window = 0.015,
                        gamma_proposal_window = 0.1,
                        eta_proposal_window = 0.1,
                        gp_hyperparameter_proposal_window = 0.1,
                        # -- prior hyperparameters --
                        m_scale = NULL,
                        rho = 3.0,
                        theta = 1.0,
                        sample_s_scale = TRUE,
                        s_scale_shape = 2.0,
                        s_scale_rate = 1.0,
                        eta = 1.0,
                        a_gamma = 2.0,
                        b_gamma = 1.0,
                        # -- initial values (warm starts; default to prior draws) --
                        initial_class_means = NULL,
                        initial_class_covariance = NULL,
                        initial_batch_shift = NULL,
                        initial_batch_scale = NULL,
                        initial_class_df = NULL,
                        # -- optional structural extensions --
                        include_interaction = FALSE,
                        batch_weight_prior = NULL,
                        batch_coordinates = NULL,
                        gp_tau2 = NULL,
                        gp_length_scale = NULL,
                        gp_kernel = "rw1",
                        sample_gp_hyperparameters = FALSE,
                        gp_sd_prior = c("inverse_gamma", "pc"),
                        gp_sd_upper = NULL,
                        pp_tau2_shape = 2.0,
                        pp_tau2_rate = 1.0,
                        pp_mu_prior_sd = 10.0,
                        kappa = 0.01,
                        batch_info = NULL,
                        batch_info_scale = 0.5,
                        sample_batch_info_scale = TRUE,
                        class_hierarchy = NULL,
                        hierarchy_kappa = NULL,
                        hierarchy_kappa_shape = 1.0,
                        hierarchy_kappa_rate = 1.0,
                        hierarchy_node_scale = 1.0,
                        sample_hierarchy_node_scale = TRUE,
                        hierarchy_share_scales = FALSE,
                        shift_sd_prior_scale = NULL,
                        # -- MVN_MIXED-only --
                        column_type = NULL,
                        censor_code = NULL,
                        verbose = TRUE,
                        ...) {
  n_iter <- .resolveDeprecatedNIter(
    missing(n_iter), if (missing(n_iter)) NULL else n_iter, list(...), "runBatchMix"
  )

  deprecated_control_args <- list()
  if (!missing(auto_tune)) deprecated_control_args$auto_tune <- auto_tune
  if (!missing(n_burn)) deprecated_control_args$n_burn <- n_burn
  if (!missing(mu_proposal_window)) deprecated_control_args$mu_proposal_window <- mu_proposal_window
  if (!missing(cov_proposal_window)) deprecated_control_args$cov_proposal_window <- cov_proposal_window
  if (!missing(r_proposal_window)) deprecated_control_args$r_proposal_window <- r_proposal_window
  if (!missing(sigma_proposal_window)) deprecated_control_args$sigma_proposal_window <- sigma_proposal_window
  if (!missing(m_proposal_window)) deprecated_control_args$m_proposal_window <- m_proposal_window
  if (!missing(S_proposal_window)) deprecated_control_args$S_proposal_window <- S_proposal_window
  if (!missing(t_df_proposal_window)) deprecated_control_args$t_df_proposal_window <- t_df_proposal_window
  if (!missing(gamma_proposal_window)) deprecated_control_args$gamma_proposal_window <- gamma_proposal_window
  if (!missing(eta_proposal_window)) deprecated_control_args$eta_proposal_window <- eta_proposal_window
  if (!missing(gp_hyperparameter_proposal_window)) {
    deprecated_control_args$gp_hyperparameter_proposal_window <- gp_hyperparameter_proposal_window
  }
  control <- .resolveControlArgs(missing(control), control, deprecated_control_args, "runBatchMix")

  unsupervised <- is.null(fixed)
  no_initial_partition_given <- is.null(initial_labels)
  if (!is.matrix(X)) {
    stop("X is not a matrix. Data should be in matrix format.")
  }

  semisupervised_with_no_initial_labels <- (!unsupervised) && no_initial_partition_given

  if (semisupervised_with_no_initial_labels) {
    .err <- paste0(
      "If running a semi-supervised model (fixed has any entries ",
      "equal to 1), then an initial labelling must be given."
    )
    stop(.err)
  }

  N <- nrow(X)
  if (unsupervised) {
    fixed <- rep(0, N)
  }

  no_k_passed <- is.null(K_max)
  if (no_k_passed) {
    if (no_initial_partition_given) {
      K_max <- min(floor(N / 2), 50)
    } else {
      K_max <- length(unique(initial_labels))
    }
  }

  if (no_initial_partition_given) {
    # The starting labels keep the stick-breaking concentration of 1 they
    # have always used unless alpha is given: a concentration of 1 / K_max
    # would start almost every unlabelled item in one component.
    initial_labels <- generateInitialLabels(if (is.null(alpha)) 1 else alpha, K_max, fixed, X = X)
  }

  mcmc_out <- batchSemiSupervisedMixtureModel(X,
    n_iter,
    thin,
    initial_labels,
    fixed,
    batch_vec,
    type,
    K_max = K_max,
    alpha = alpha,
    control = control,
    m_scale = m_scale,
    rho = rho,
    theta = theta,
    sample_s_scale = sample_s_scale,
    s_scale_shape = s_scale_shape,
    s_scale_rate = s_scale_rate,
    initial_class_means = initial_class_means,
    initial_class_covariance = initial_class_covariance,
    initial_batch_shift = initial_batch_shift,
    initial_batch_scale = initial_batch_scale,
    initial_class_df = initial_class_df,
    verbose = verbose,
    eta = eta,
    column_type = column_type,
    censor_code = censor_code,
    include_interaction = include_interaction,
    a_gamma = a_gamma,
    b_gamma = b_gamma,
    batch_weight_prior = batch_weight_prior,
    batch_coordinates = batch_coordinates,
    gp_tau2 = gp_tau2,
    gp_length_scale = gp_length_scale,
    gp_kernel = gp_kernel,
    sample_gp_hyperparameters = sample_gp_hyperparameters,
    gp_sd_prior = gp_sd_prior,
    gp_sd_upper = gp_sd_upper,
    pp_tau2_shape = pp_tau2_shape,
    pp_tau2_rate = pp_tau2_rate,
    pp_mu_prior_sd = pp_mu_prior_sd,
    kappa = kappa,
    batch_info = batch_info,
    batch_info_scale = batch_info_scale,
    sample_batch_info_scale = sample_batch_info_scale,
    class_hierarchy = class_hierarchy,
    hierarchy_kappa = hierarchy_kappa,
    hierarchy_kappa_shape = hierarchy_kappa_shape,
    hierarchy_kappa_rate = hierarchy_kappa_rate,
    hierarchy_node_scale = hierarchy_node_scale,
    sample_hierarchy_node_scale = sample_hierarchy_node_scale,
    hierarchy_share_scales = hierarchy_share_scales,
    shift_sd_prior_scale = shift_sd_prior_scale
  )

  mcmc_out
}
