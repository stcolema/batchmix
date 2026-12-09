# Effective sample sizes of quantities that depend on the non-identified offset
# (class mean mu_11, shift m_11, log lambda_2) and of one identified sum (mu_11 + m_11),
# for the default sampler, the translation move, and the translation move with the
# half-normal shift-scale prior. Three datasets from the width experiment's design
# (covariate signal, batch_info used); 6000 sweeps, thin 10, first 100 saved draws dropped.
# Run from this directory; results in the matching _results.txt.
suppressPackageStartupMessages(library(batchmix))
src <- readLines("structured_priors_width_20261209_1243.R")
eval(parse(text = src[grep("^suppressPackageStartupMessages", src):(grep("^one <- function", src) - 1)]))
ess <- function(x) coda::effectiveSize(coda::mcmc(x))
out <- NULL
for (rep in 1:3) for (arm in c("default", "translate", "hn0.5")) {
  set.seed(9100 + rep)
  bi <- data.frame(operator = factor(c("a","a","b","b","c","c","a","b")), machine = factor(c("m1","m2","m1","m2","m1","m2","m2","m1")), buffer_age = c(1,3,2,8,5,6,4,7))
  sim <- generateStructuredBatchData(n_per_batch = 100, P = 3, batch_info = bi, batch_info_effect_sd = c(operator = 1.5, machine = 0, buffer_age = 0.5),
    batch_shift_sd = 0.2, K = 3, root_class_sd = 3, frac_known = 0.2)
  tr <- sim$batch_vec <= 7; a <- arms[[arm]]
  set.seed(9100 + rep + 1e5)
  fit <- runBatchMix(sim$data[tr, ], n_iter = 6000, thin = 10, batch_vec = sim$batch_vec[tr], type = "MVN",
    initial_labels = sim$labels[tr], fixed = sim$fixed[tr], K_max = 3, batch_info = bi[1:7, ],
    shift_sd_prior_scale = a$hn, control = batchmixControl(translate_locations = a$tr), verbose = FALSE)
  keep <- -(1:100)
  out <- rbind(out, data.frame(rep, arm,
    lambda_2 = ess(log(fit$lambda_2[keep])),
    mu11 = ess(fit$means[1, 1, keep]),
    m11 = ess(fit$batch_shift[1, 1, keep]),
    loc11 = ess(fit$means[1, 1, keep] + fit$batch_shift[1, 1, keep]),
    n = length(fit$lambda_2[keep])))
}
print(out, digits = 3)
print(aggregate(cbind(lambda_2, mu11, m11, loc11) ~ arm, out, median), digits = 3)
