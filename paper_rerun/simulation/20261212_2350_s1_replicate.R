# Study S1 (main simulation): generate and analyse one or more replicates of
# one scenario. Protocol: dataset_screen/20261212_2332_ademp_protocol.md.
# Changes from 20261212_2328: records BATCHMIX_SHA.
#
#   Rscript 20261212_2350_s1_replicate.R <scenario> <reps> <out_dir> \
#       [n_iter = 20000] [thin = 20] [n_chains = 4]
#
#   scenario  D1 ... D9
#   reps      a single replicate or a range, e.g. 9001-9020 (pilot) or 1-250
#   out_dir   one file per replicate, s1_<scenario>_rep<rep>.rds; an existing
#             file is skipped, never overwritten
#
# Each file holds two long tables:
#   results      one row per method x estimand component (estimate, truth,
#                95% interval where the method gives one)
#   diagnostics  one row per method (convergence status, R-hat, ESS, time)
#
# Values marked OPEN below are open decisions (protocol section 10) or
# assumptions to check against the v2 code. They are placeholders: the pilot
# can run on them, but the main run must not.

suppressPackageStartupMessages({
  library(batchmix)
  library(kernlab)
  library(randomForest)
})

# ---------------------------------------------------------------------------
# Scenarios (protocol section 3.1)
# ---------------------------------------------------------------------------

base <- list(
  N = 750, P = 2, K = 2, B = 5,
  generator = "gaussian", type = "MVN",
  group_means = c(-1.5, 1.5), # class-mean gap 3
  group_sd = c(1.6, 1.6),
  group_weights = c(0.75, 0.25), # OPEN (1): main text 0.75, supplement 0.70
  batch_shift = 0.75 * (-1)^(1:5),
  batch_scale = c(1.3, 1.7, 1.3, 1.7, 1.3), # OPEN: v2 gives only {1.3, 1.7}; v1 alternated
  batch_weights = rep(1 / 5, 5),
  frac_known = 0.25,
  group_dfs = NULL,
  group_rates = NULL, batch_rates = NULL
)

representation <- rbind(
  c(0.75, 0.60, 0.50, 0.30, 0.15),
  c(0.25, 0.40, 0.50, 0.70, 0.85)
)

log_poisson <- list(
  generator = "log_poisson",
  group_rates = c(3, 30), # OPEN (3): not reported in v2
  batch_rates = c(1, 2, 4, 6, 8) # OPEN (3): not reported in v2
)

scenarios <- list(
  D1 = list(),
  D2 = list(batch_shift = rep(0, 5), batch_scale = rep(1, 5)),
  D3 = list(batch_shift = c(-1.5, -0.5, 0, 0.5, 1.5), batch_scale = c(1, 1.25, 1.5, 1.75, 2.25)),
  D4 = list(group_weights = representation),
  D5 = list(batch_weights = c(1 / 2, 1 / 4, 1 / 8, 1 / 16, 1 / 16)),
  D6 = list(type = "MVT", group_dfs = c(4, 7)),
  D7 = log_poisson,
  D8 = list(P = 15, group_means = c(-0.55, 0.55)), # OPEN (2): gap 3 * sqrt(2 / 15)
  D9 = c(log_poisson, list(P = 15, group_weights = representation))
)

# Extra methods by scenario: M11 (global weights) where class and batch are
# dependent; the half-normal shift-scale sensitivity analysis in D1 and D2.
ablation_scenarios <- c("D4", "D9")
sensitivity_scenarios <- c("D1", "D2")

scenarioSpec <- function(id) {
  if (!id %in% names(scenarios)) stop("Unknown scenario ", id, call. = FALSE)
  modifyList(base, scenarios[[id]])
}

# Seeds: 10^7 * study + 10^4 * scenario + replicate (pilot replicates are
# 9001-9020, so the scenario term must exceed 10^4). Each method adds its own
# offset so any one fit can be reproduced on its own.
dataSeed <- function(id, rep) 1e7 * 1 + 1e4 * match(id, names(scenarios)) + rep

# ---------------------------------------------------------------------------
# Data generation
# ---------------------------------------------------------------------------

generate <- function(spec) {
  if (spec$generator == "log_poisson") {
    d <- generateBatchDataLogPoisson(
      N = spec$N, P = spec$P,
      group_rates = spec$group_rates, batch_rates = spec$batch_rates,
      group_weights = spec$group_weights, batch_weights = spec$batch_weights,
      frac_known = spec$frac_known
    )
  } else if (is.matrix(spec$group_weights)) {
    d <- generateBatchDataVaryingRepresentation(
      N = spec$N, P = spec$P,
      group_means = spec$group_means, group_std_dev = spec$group_sd,
      batch_shift = spec$batch_shift, batch_scale = spec$batch_scale,
      group_weights = spec$group_weights, batch_weights = spec$batch_weights,
      frac_known = spec$frac_known
    )
  } else {
    d <- generateBatchData(
      N = spec$N, P = spec$P,
      group_means = spec$group_means, group_std_devs = spec$group_sd,
      batch_shift = spec$batch_shift, batch_scale = spec$batch_scale,
      group_weights = spec$group_weights, batch_weights = spec$batch_weights,
      type = spec$type, group_dfs = spec$group_dfs,
      frac_known = spec$frac_known
    )
  }
  d$X <- unname(as.matrix(d$observed_data))
  d$Y <- unname(as.matrix(d$corrected_data))
  d
}

# The generators permute class and batch parameters within each feature and
# do not return the permutation, so recover the true shifts and scales from
# the identity X = mu_k + m_b + sqrt(S_b) * (Y - mu_k), which holds exactly
# for the Gaussian and t generators. Returns NULL if the reconstruction does
# not reproduce X, in which case E5 is not scored.
recoverBatchTruth <- function(d, spec) {
  if (spec$generator != "gaussian") return(NULL)
  X <- d$X; Y <- d$Y; k_id <- d$group_IDs; b_id <- d$batch_IDs
  P <- ncol(X); B <- spec$B; K <- spec$K
  m <- S <- matrix(NA_real_, P, B)
  perms <- if (K == 2) list(1:2, 2:1) else stop("K > 2 not handled")
  for (p in seq_len(P)) {
    slope <- intercept <- matrix(NA_real_, K, B)
    for (b in seq_len(B)) for (k in seq_len(K)) {
      i <- which(b_id == b & k_id == k)
      if (length(i) < 2) next
      f <- stats::lm.fit(cbind(1, Y[i, p]), X[i, p])$coefficients
      intercept[k, b] <- f[1]; slope[k, b] <- f[2]
    }
    root_s <- apply(slope, 2, stats::median, na.rm = TRUE)
    best <- Inf
    for (pi_k in perms) {
      mu <- spec$group_means[pi_k]
      m_kb <- intercept - outer(mu, 1 - root_s)
      spread <- max(apply(m_kb, 2, function(v) diff(range(v, na.rm = TRUE))), na.rm = TRUE)
      if (spread < best) {
        best <- spread; m[p, ] <- colMeans(m_kb, na.rm = TRUE); mu_p <- mu
      }
    }
    S[p, ] <- root_s^2
    fitted <- mu_p[k_id] + m[p, b_id] + root_s[b_id] * (Y[, p] - mu_p[k_id])
    if (max(abs(fitted - X[, p])) > 1e-6) return(NULL)
  }
  list(shift = m, scale = S)
}

# ---------------------------------------------------------------------------
# Estimands
# ---------------------------------------------------------------------------

brier <- function(prob, truth) {
  # prob: n x K matrix of class probabilities; truth: classes 1..K
  onehot <- outer(truth, seq_len(ncol(prob)), "==") * 1
  mean(rowSums((prob - onehot)^2))
}

f1Minority <- function(pred, truth, minority = 2L) {
  tp <- sum(pred == minority & truth == minority)
  fp <- sum(pred == minority & truth != minority)
  fn <- sum(pred != minority & truth == minority)
  if (tp == 0) return(0)
  2 * tp / (2 * tp + fp + fn)
}

# E6: residuals about the true class means, per feature
correctedDataQuality <- function(Z, Y, k_id, b_id) {
  res <- function(M) M - apply(M, 2, function(v) ave(v, k_id))
  rz <- res(Z); ry <- res(Y)
  eta2 <- mean(vapply(seq_len(ncol(rz)), function(p) {
    fitted <- ave(rz[, p], k_id, b_id)
    sum((fitted - mean(rz[, p]))^2) / sum((rz[, p] - mean(rz[, p]))^2)
  }, 0))
  c(
    eta2_batch = eta2,
    cor_truth = mean(vapply(seq_len(ncol(rz)), function(p) stats::cor(rz[, p], ry[, p]), 0)),
    sd_ratio = mean(apply(rz, 2, stats::sd) / apply(ry, 2, stats::sd))
  )
}

row <- function(estimand, estimate, truth = NA_real_, lower = NA_real_, upper = NA_real_, component = "") {
  data.frame(estimand, component, estimate, truth, lower, upper)
}

# Rows shared by every method: E1-E4 from class probabilities for the
# unlabelled items (and, for Bayesian methods, per-draw proportions).
classificationRows <- function(prob, d, unl, theta_draws = NULL, theta_b_draws = NULL) {
  truth <- d$group_IDs[unl]
  b_unl <- d$batch_IDs[unl]
  pred <- max.col(prob, ties.method = "first")
  out <- list(
    row("E1_brier", brier(prob, truth)),
    row("E2_f1", f1Minority(pred, truth))
  )
  ci <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  # E3: share of class 2 among unlabelled items
  if (is.null(theta_draws)) {
    out[[3]] <- row("E3_theta", mean(prob[, 2]), mean(truth == 2))
  } else {
    q <- ci(theta_draws)
    out[[3]] <- row("E3_theta", mean(theta_draws), mean(truth == 2), q[1], q[2])
  }
  # E4: the same within each batch
  for (b in sort(unique(b_unl))) {
    in_b <- b_unl == b
    t_b <- mean(truth[in_b] == 2)
    if (is.null(theta_b_draws)) {
      out[[length(out) + 1]] <- row("E4_theta_b", mean(prob[in_b, 2]), t_b, component = paste0("b", b))
    } else {
      x <- theta_b_draws[, as.character(b)]
      q <- ci(x)
      out[[length(out) + 1]] <- row("E4_theta_b", mean(x), t_b, q[1], q[2], component = paste0("b", b))
    }
  }
  do.call(rbind, out)
}

# ---------------------------------------------------------------------------
# Bayesian mixture fits and the convergence rule (protocol section 4.4)
# ---------------------------------------------------------------------------

traceStats <- function(traces) {
  all_draws <- unlist(traces)
  # A trace that never moves (e.g. perfectly separated classes) carries no
  # information about convergence; it is ignored rather than scored as NaN.
  if (stats::sd(all_draws) == 0) return(c(rhat = NA_real_, ess = NA_real_))
  r <- rankNormalizedRhat(traces)
  c(rhat = r$rhat, ess = r$ess_bulk)
}

applyConvergenceRule <- function(chains, keep, unl, rhat_max = 1.01, ess_min = 400) {
  ll <- lapply(chains, function(ch) ch$observed_likelihood[keep])
  th <- lapply(chains, function(ch) rowMeans(ch$samples[keep, unl, drop = FALSE] == 1))
  assess <- function(idx) {
    a <- traceStats(ll[idx]); b <- traceStats(th[idx])
    rh <- max(a["rhat"], b["rhat"], na.rm = TRUE)
    es <- min(a["ess"], b["ess"], na.rm = TRUE)
    list(pass = is.finite(rh) && rh <= rhat_max && es >= ess_min,
         rhat_ll = a[["rhat"]], ess_ll = a[["ess"]], rhat_theta = b[["rhat"]], ess_theta = b[["ess"]])
  }
  idx <- seq_along(chains)
  a <- assess(idx)
  status <- "converged"
  if (!a$pass) {
    status <- "failed"
    mean_ll <- vapply(ll, mean, 0)
    while (length(idx) > 2) {
      idx <- idx[-which.min(mean_ll[idx])]
      a_sub <- assess(idx)
      if (a_sub$pass) { status <- "partial"; a <- a_sub; break }
    }
    # Failed replicates pool all chains and stay in the primary analysis.
    if (status == "failed") idx <- seq_along(chains)
  }
  c(list(status = status, kept = idx), a[c("rhat_ll", "ess_ll", "rhat_theta", "ess_theta")])
}

fitMixture <- function(X, batch, d, type, seed, mcmc, extra = list()) {
  set.seed(seed)
  fixed <- d$fixed
  init <- generateInitialLabels(alpha = 1, K = 2, fixed = fixed, labels = d$group_IDs * fixed)
  t0 <- proc.time()
  chains <- do.call(fitBatchMix, c(list(
    X = X, n_chains = mcmc$n_chains, n_iter = mcmc$n_iter, thin = mcmc$thin,
    batch_vec = batch, type = type, initial_labels = init, fixed = fixed,
    K_max = 2, verbose = FALSE, n_cores = 1
  ), extra))
  elapsed <- (proc.time() - t0)[["elapsed"]]
  n_saved <- nrow(chains[[1]]$samples)
  keep <- seq(floor(n_saved / 2) + 1, n_saved) # n_burn defaults to n_iter / 2
  list(chains = chains, keep = keep, elapsed = elapsed)
}

summariseMixture <- function(fit, d, unl, batch_truth = NULL, corrected = TRUE) {
  conv <- applyConvergenceRule(fit$chains, fit$keep, unl)
  ch <- fit$chains[conv$kept]
  keep <- fit$keep
  prob <- Reduce(`+`, lapply(ch, function(c) apply(c$alloc[unl, , keep, drop = FALSE], 1:2, mean))) / length(ch)
  alloc_unl <- do.call(rbind, lapply(ch, function(c) c$samples[keep, unl, drop = FALSE]))
  theta <- rowMeans(alloc_unl == 1)
  b_unl <- d$batch_IDs[unl]
  theta_b <- sapply(split(seq_along(unl), b_unl), function(j) rowMeans(alloc_unl[, j, drop = FALSE] == 1))
  out <- classificationRows(prob, d, unl, theta, theta_b)

  # E5: batch contrasts against batch 1, where the truth is known
  B <- dim(ch[[1]]$batch_shift)[2]
  if (!is.null(batch_truth) && B > 1) {
    ci <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
    for (p in seq_len(nrow(batch_truth$shift))) for (b in 2:B) {
      dm <- unlist(lapply(ch, function(c) c$batch_shift[p, b, keep] - c$batch_shift[p, 1, keep]))
      ds <- unlist(lapply(ch, function(c) log(c$batch_scale[p, b, keep] / c$batch_scale[p, 1, keep])))
      tm <- batch_truth$shift[p, b] - batch_truth$shift[p, 1]
      ts <- log(batch_truth$scale[p, b] / batch_truth$scale[p, 1])
      q <- ci(dm); out <- rbind(out, row("E5_shift", mean(dm), tm, q[1], q[2], paste0("p", p, "_b", b)))
      q <- ci(ds); out <- rbind(out, row("E5_logscale", mean(ds), ts, q[1], q[2], paste0("p", p, "_b", b)))
    }
  }
  # E6: quality of batchmix's corrected data (posterior mean over kept draws)
  if (corrected && B > 1) {
    Z <- Reduce(`+`, lapply(ch, function(c) apply(c$batch_corrected_data[, , keep, drop = FALSE], 1:2, mean))) / length(ch)
    q6 <- correctedDataQuality(Z, d$Y, d$group_IDs, d$batch_IDs)
    out <- rbind(out, do.call(rbind, lapply(names(q6), function(n) row(paste0("E6_", n), q6[[n]]))))
  }
  diag <- data.frame(
    status = conv$status, n_kept = length(conv$kept),
    rhat_ll = conv$rhat_ll, ess_ll = conv$ess_ll,
    rhat_theta = conv$rhat_theta, ess_theta = conv$ess_theta,
    elapsed = fit$elapsed
  )
  list(results = out, diagnostics = diag)
}

# ---------------------------------------------------------------------------
# Comparators
# ---------------------------------------------------------------------------

combat <- function(X, batch) {
  # Parametric empirical Bayes, no covariates: class is unknown for the
  # unlabelled items, which is the point of the comparison.
  out <- NULL
  utils::capture.output(suppressMessages(
    out <- sva::ComBat(dat = t(X), batch = batch, mod = NULL, par.prior = TRUE, prior.plots = FALSE)
  ))
  t(out)
}

classifierProbs <- function(method, X, d, lab, unl, seed) {
  set.seed(seed)
  y <- factor(d$group_IDs[lab], levels = 1:2)
  Xl <- X[lab, , drop = FALSE]; Xu <- X[unl, , drop = FALSE]
  colnames(Xl) <- colnames(Xu) <- paste0("x", seq_len(ncol(X)))
  p2 <- switch(method,
    lr = {
      fit <- suppressWarnings(stats::glm(y ~ ., family = stats::binomial(), data = data.frame(y = y, Xl)))
      stats::predict(fit, newdata = data.frame(Xu), type = "response")
    },
    svm = {
      fit <- kernlab::ksvm(x = Xl, y = y, kernel = "rbfdot", prob.model = TRUE)
      kernlab::predict(fit, Xu, type = "probabilities")[, "2"]
    },
    rf = {
      fit <- randomForest::randomForest(x = Xl, y = y)
      stats::predict(fit, Xu, type = "prob")[, "2"]
    }
  )
  cbind(1 - p2, p2)
}

# ---------------------------------------------------------------------------
# One replicate
# ---------------------------------------------------------------------------

runReplicate <- function(id, rep, mcmc) {
  spec <- scenarioSpec(id)
  seed <- dataSeed(id, rep)
  set.seed(seed)
  d <- generate(spec)
  lab <- which(d$fixed == 1); unl <- which(d$fixed == 0)
  if (length(unique(d$group_IDs[lab])) < spec$K) stop("A class has no labelled items")
  truth <- recoverBatchTruth(d, spec)
  one_batch <- rep(1L, spec$N)
  X <- d$X
  Xc <- combat(X, d$batch_IDs)

  results <- list(); diagnostics <- list()
  record <- function(method, res, diag = data.frame(status = NA, n_kept = NA, rhat_ll = NA,
                                                     ess_ll = NA, rhat_theta = NA, ess_theta = NA,
                                                     elapsed = NA)) {
    results[[method]] <<- cbind(method = method, res)
    diagnostics[[method]] <<- cbind(method = method, diag, error = "")
  }
  safely <- function(method, expr) {
    tryCatch(expr, error = function(e) {
      diagnostics[[method]] <<- data.frame(method = method, status = "error", n_kept = NA,
        rhat_ll = NA, ess_ll = NA, rhat_theta = NA, ess_theta = NA, elapsed = NA,
        error = conditionMessage(e))
    })
  }

  mixtures <- list(
    M1_batchmix_mvn = list(X = X, batch = d$batch_IDs, type = "MVN"),
    M2_batchmix_mvt = list(X = X, batch = d$batch_IDs, type = "MVT"),
    M3_none_mvn = list(X = X, batch = one_batch, type = "MVN"),
    M4_none_mvt = list(X = X, batch = one_batch, type = "MVT"),
    M5_combat_mvn = list(X = Xc, batch = one_batch, type = "MVN"),
    M6_combat_mvt = list(X = Xc, batch = one_batch, type = "MVT")
  )
  if (id %in% ablation_scenarios) {
    mixtures$M11_batchmix_mvt_global <- list(X = X, batch = d$batch_IDs, type = "MVT",
                                             extra = list(batch_weight_prior = "global"))
  }
  if (id %in% sensitivity_scenarios) {
    mixtures$SA_batchmix_mvn_halfnormal <- list(X = X, batch = d$batch_IDs, type = "MVN",
                                                extra = list(shift_sd_prior_scale = 0.5))
  }
  for (j in seq_along(mixtures)) {
    m <- names(mixtures)[j]; a <- mixtures[[m]]
    safely(m, {
      fit <- fitMixture(a$X, a$batch, d, a$type, seed + 100 * j, mcmc, if (is.null(a$extra)) list() else a$extra)
      s <- summariseMixture(fit, d, unl, truth)
      record(m, s$results, s$diagnostics)
      rm(fit); gc(verbose = FALSE)
    })
  }

  classifiers <- list(M7_lr = list("lr", X), M8_combat_lr = list("lr", Xc),
                      M9_svm = list("svm", X), M10_rf = list("rf", X))
  for (j in seq_along(classifiers)) {
    m <- names(classifiers)[j]; a <- classifiers[[m]]
    safely(m, {
      t0 <- proc.time()
      prob <- classifierProbs(a[[1]], a[[2]], d, lab, unl, seed + 1000 + j)
      el <- (proc.time() - t0)[["elapsed"]]
      record(m, classificationRows(prob, d, unl),
             data.frame(status = NA, n_kept = NA, rhat_ll = NA, ess_ll = NA,
                        rhat_theta = NA, ess_theta = NA, elapsed = el))
    })
  }

  # E6 for the uncorrected data and ComBat's output (method-independent)
  for (v in list(list("data_uncorrected", X), list("data_combat", Xc))) {
    q6 <- correctedDataQuality(v[[2]], d$Y, d$group_IDs, d$batch_IDs)
    results[[v[[1]]]] <- cbind(method = v[[1]],
      do.call(rbind, lapply(names(q6), function(n) row(paste0("E6_", n), q6[[n]]))))
  }

  key <- data.frame(study = "S1", scenario = id, rep = rep)
  list(
    results = cbind(key, do.call(rbind, results), row.names = NULL),
    diagnostics = cbind(key, do.call(rbind, diagnostics), row.names = NULL),
    meta = list(
      seed = seed, spec = spec, mcmc = mcmc,
      n_labelled = length(lab), batch_truth_recovered = !is.null(truth),
      batchmix_version = as.character(utils::packageVersion("batchmix")),
      # Set BATCHMIX_SHA to the commit of the pinned tag; a local install
      # records no SHA of its own.
      batchmix_sha = if (nzchar(Sys.getenv("BATCHMIX_SHA"))) Sys.getenv("BATCHMIX_SHA") else
        utils::packageDescription("batchmix")$RemoteSha,
      sva_version = as.character(utils::packageVersion("sva")),
      r_version = R.version.string, finished = format(Sys.time(), tz = "UTC", usetz = TRUE)
    )
  )
}

# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 3) stop("Usage: Rscript 20261212_2350_s1_replicate.R <scenario> <reps> <out_dir> [n_iter] [thin] [n_chains]")
  id <- args[1]
  r <- as.integer(strsplit(args[2], "-", fixed = TRUE)[[1]])
  reps <- if (length(r) == 2) seq(r[1], r[2]) else r
  out_dir <- args[3]
  mcmc <- list(
    n_iter = if (length(args) >= 4) as.integer(args[4]) else 20000L,
    thin = if (length(args) >= 5) as.integer(args[5]) else 20L,
    n_chains = if (length(args) >= 6) as.integer(args[6]) else 4L
  )
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (rep in reps) {
    f <- file.path(out_dir, sprintf("s1_%s_rep%04d.rds", id, rep))
    if (file.exists(f)) { message("exists, skipping: ", f); next }
    t0 <- proc.time()
    res <- runReplicate(id, rep, mcmc)
    saveRDS(res, f)
    message(sprintf("%s rep %d: %.0f s", id, rep, (proc.time() - t0)[["elapsed"]]))
  }
}
