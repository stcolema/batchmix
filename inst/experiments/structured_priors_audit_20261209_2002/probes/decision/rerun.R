E <- "/home/user/batchmix/inst/experiments/"
o <- read.csv(paste0(E,"structured_priors_width_20261209_1211_results.csv")); d <- read.csv(paste0(E,"structured_priors_width_20261209_1243_results.csv"))
m <- merge(o, d, by=c("rep","arm","use_info","signal"), suffixes=c(".old",".new")); m <- m[m$use_info,]
m$ch <- m$rmse.new-m$rmse.old
print(aggregate(ch ~ arm+signal, m, function(x) c(sd=sd(x), maxabs=max(abs(x)))), digits=3)
print(aggregate(ch ~ arm, m, function(x) c(sd=sd(x), maxabs=max(abs(x)))), digits=3)
cat("rows old:", nrow(o), " new:", nrow(d), "\n")
# break-even for hierarchy
cat("break-even P(wrong) for hierarchy: ", 0.0109/(0.0109+0.315), "\n")
# upper 95% bound of the true-hierarchy benefit
cat("true benefit 95% CI: ", -0.0109 + c(-1.96,1.96)*0.0377, "\n")
