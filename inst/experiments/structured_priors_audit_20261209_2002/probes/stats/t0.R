suppressPackageStartupMessages(library(batchmix))
set.seed(1)
bi <- data.frame(operator = factor(c("a","a","b","b","c","c","a","b")), buffer_age=c(1,3,2,8,5,6,4,7))
sim <- generateStructuredBatchData(100, 3, batch_info=bi, batch_info_effect_sd=c(operator=1.5,buffer_age=.5), batch_shift_sd=.2, K=3, root_class_sd=3)
tr <- sim$batch_vec<=7
print(system.time(fit <- runBatchMix(sim$data[tr,], n_iter=3000, thin=10, batch_vec=sim$batch_vec[tr], type="MVN", initial_labels=sim$labels[tr], fixed=sim$fixed[tr], K_max=3, batch_info=bi[1:7,], shift_sd_prior_scale=.5, control=batchmixControl(translate_locations=TRUE), verbose=FALSE)))
print(names(fit))
pc <- processMCMCChain(fit, 1000); print(names(pc))
