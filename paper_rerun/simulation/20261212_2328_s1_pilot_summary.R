# Summarise the S1 pilot (protocol section 6): timing, ESS, convergence,
# failures, and the number of replicates for the main run.
#
#   Rscript 20261212_2328_s1_pilot_summary.R <results_dir> <out_prefix> \
#       [brier_mcse_target = 0.002] [n_floor = 250] [n_cap = 500]
#
# Reads every s1_*_rep*.rds in results_dir. Writes
#   <out_prefix>_methods.csv    per scenario x method: time, ESS, R-hat, status
#   <out_prefix>_nsim.csv       per scenario: paired Brier SD, n needed
# and prints the study-wide n_sim and the projected CPU time.
#
# Pilot results set the design only. They are not reported as results.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 20261212_2328_s1_pilot_summary.R <results_dir> <out_prefix> [target] [floor] [cap]")
res_dir <- args[1]; prefix <- args[2]
target <- if (length(args) >= 3) as.numeric(args[3]) else 0.002
n_floor <- if (length(args) >= 4) as.integer(args[4]) else 250L
n_cap <- if (length(args) >= 5) as.integer(args[5]) else 500L
ess_min <- 400; rhat_max <- 1.01

files <- list.files(res_dir, pattern = "^s1_.*_rep[0-9]+\\.rds$", full.names = TRUE)
if (!length(files)) stop("No result files in ", res_dir)
runs <- lapply(files, readRDS)
results <- do.call(rbind, lapply(runs, `[[`, "results"))
diagnostics <- do.call(rbind, lapply(runs, `[[`, "diagnostics"))

for (f in c(prefix)) dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
outFile <- function(suffix) {
  f <- paste0(prefix, suffix)
  if (file.exists(f)) stop("Refusing to overwrite ", f, "; choose a new prefix")
  f
}

# --- per scenario x method --------------------------------------------------
q <- function(x, p) if (all(is.na(x))) NA_real_ else stats::quantile(x, p, na.rm = TRUE, names = FALSE)
by_cell <- split(diagnostics, list(diagnostics$scenario, diagnostics$method), drop = TRUE)
methods_tab <- do.call(rbind, lapply(by_cell, function(x) {
  data.frame(
    scenario = x$scenario[1], method = x$method[1], n_reps = nrow(x),
    time_median = q(x$elapsed, 0.5), time_q25 = q(x$elapsed, 0.25), time_q75 = q(x$elapsed, 0.75),
    ess_ll_median = q(x$ess_ll, 0.5), ess_theta_median = q(x$ess_theta, 0.5),
    rhat_max = suppressWarnings(max(c(x$rhat_ll, x$rhat_theta), na.rm = TRUE)),
    converged = sum(x$status %in% "converged"), partial = sum(x$status %in% "partial"),
    failed = sum(x$status %in% "failed"), errors = sum(x$status %in% "error")
  )
}))
methods_tab$rhat_max[!is.finite(methods_tab$rhat_max)] <- NA
methods_tab <- methods_tab[order(methods_tab$scenario, methods_tab$method), ]
write.csv(methods_tab, outFile("_methods.csv"), row.names = FALSE)

# --- primary paired difference and n_sim -------------------------------------
primary <- "M2_batchmix_mvt"; comparator <- "M6_combat_mvt"
br <- results[results$estimand == "E1_brier", c("scenario", "rep", "method", "estimate")]
th <- results[results$estimand == "E3_theta", c("scenario", "rep", "method", "estimate", "truth")]
nsim_tab <- do.call(rbind, lapply(split(br, br$scenario), function(x) {
  a <- x[x$method == primary, ]; b <- x[x$method == comparator, ]
  m <- merge(a, b, by = c("scenario", "rep"), suffixes = c("_p", "_c"))
  dd <- m$estimate_p - m$estimate_c
  t2 <- th[th$scenario == x$scenario[1] & th$method == primary, ]
  s_d <- stats::sd(dd)
  data.frame(
    scenario = x$scenario[1], n_pairs = length(dd),
    mean_diff = mean(dd), sd_diff = s_d,
    sd_theta_error = stats::sd(t2$estimate - t2$truth),
    n_needed = ceiling((s_d / target)^2)
  )
}))
write.csv(nsim_tab, outFile("_nsim.csv"), row.names = FALSE)

n_sim <- min(n_cap, max(n_floor, max(nsim_tab$n_needed, na.rm = TRUE)))
per_rep <- tapply(diagnostics$elapsed, list(diagnostics$scenario, diagnostics$rep), sum, na.rm = TRUE)
cpu_hours <- sum(apply(per_rep, 1, stats::median, na.rm = TRUE)) * n_sim / 3600

# --- report -------------------------------------------------------------------
cat(sprintf("Pilot: %d files, %d scenarios\n\n", length(files), length(unique(diagnostics$scenario))))
mcmc <- methods_tab[!is.na(methods_tab$ess_ll_median), ]
low_ess <- mcmc[pmin(mcmc$ess_ll_median, mcmc$ess_theta_median, na.rm = TRUE) < ess_min, ]
if (nrow(low_ess)) {
  cat("Median bulk ESS below", ess_min, "- raise n_iter and repeat the pilot:\n")
  print(low_ess[, c("scenario", "method", "ess_ll_median", "ess_theta_median")], row.names = FALSE)
  cat("\n")
}
bad <- methods_tab[methods_tab$failed + methods_tab$errors > 0, ]
if (nrow(bad)) {
  cat("Failed or errored fits:\n")
  print(bad[, c("scenario", "method", "partial", "failed", "errors")], row.names = FALSE)
  errs <- unique(diagnostics$error[diagnostics$status %in% "error"])
  if (length(errs)) cat("Error messages:\n", paste0("  ", errs, collapse = "\n"), "\n")
  cat("\n")
}
cat("Paired Brier difference,", primary, "minus", comparator, "\n")
print(nsim_tab, row.names = FALSE, digits = 3)
binding <- if (max(nsim_tab$n_needed, na.rm = TRUE) > n_cap) "cap" else if (max(nsim_tab$n_needed, na.rm = TRUE) < n_floor) "floor" else "MCSE target"
cat(sprintf("\nn_sim for the main run: %d (%s binds; target MCSE %.4f, floor %d, cap %d)\n",
            n_sim, binding, target, n_floor, n_cap))
if (binding == "cap") {
  cat(sprintf("Achieved MCSE at the cap, worst scenario: %.4f\n", max(nsim_tab$sd_diff, na.rm = TRUE) / sqrt(n_cap)))
}
cat(sprintf("Projected S1 compute: %.0f CPU-hours (median time per replicate x n_sim)\n", cpu_hours))
