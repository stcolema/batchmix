E <- "/home/user/batchmix/inst/experiments/"
se <- function(x) sd(x, na.rm=TRUE)/sqrt(sum(!is.na(x)))
f <- function(x) sprintf("%.3f (SE %.3f, n=%d)", mean(x,na.rm=TRUE), se(x), sum(!is.na(x)))
cat("=== Exp1 (0658) ===\n")
d1 <- read.csv(paste0(E,"structured_priors_20261209_0658_exp1.csv"))
for (s in c(TRUE,FALSE)) for (u in c(TRUE,FALSE)) { x <- d1[d1$signal==s & d1$use_info==u,]
 cat("signal",s,"info",u," rmse",f(x$rmse)," cov",f(x$coverage)," width",f(x$width),"\n")}
for (s in c(TRUE,FALSE)) { a <- d1[d1$signal==s & d1$use_info,]; b <- d1[d1$signal==s & !d1$use_info,]
 a<-a[order(a$rep),]; b<-b[order(b$rep),]; dd <- a$rmse-b$rmse
 cat("signal",s,"paired diff rmse", f(dd), " wins(info better)", sum(dd<0), "/", length(dd), " median", median(dd), " wilcox p", signif(wilcox.test(dd)$p.value,3),"\n")}
cat("\n=== Exp2 (0658) ===\n")
d2 <- read.csv(paste0(E,"structured_priors_20261209_0658_exp2.csv"))
for (a in c("none","true","wrong")) { x<-d2[d2$arm==a,]; cat(a," rmse",f(x$rmse)," recall",f(x$recall), " NA rmse", sum(is.na(x$rmse)),"\n")}
w <- reshape(d2[,c("arm","rep","rmse","recall")], idvar="rep", timevar="arm", direction="wide")
cat("true-none rmse", f(w$rmse.true-w$rmse.none), " wins", sum(w$rmse.true<w$rmse.none,na.rm=T),"\n")
cat("wrong-none rmse", f(w$rmse.wrong-w$rmse.none), " wins(wrong worse)", sum(w$rmse.wrong>w$rmse.none,na.rm=T), " quantiles", paste(round(quantile(w$rmse.wrong-w$rmse.none,c(.1,.5,.9),na.rm=T),3),collapse=" "),"\n")
cat("true-none recall", f(w$recall.true-w$recall.none), "\n")
cat("wrong-none recall", f(w$recall.wrong-w$recall.none), "\n")
cat("\n=== Width (1243) ===\n")
d <- read.csv(paste0(E,"structured_priors_width_20261209_1243_results.csv"))
d$cell <- paste(d$arm, ifelse(d$use_info,"info","noinfo"), ifelse(d$signal,"sig","null"))
for (cc in unique(d$cell)) { x<-d[d$cell==cc,]; cat(sprintf("%-22s rmse %s cov %s width %.2f shift_sd %.2f\n", cc, f(x$rmse), f(x$coverage), mean(x$width), mean(x$shift_sd)))}
cat("\n-- batch_info effect holding sampler fixed (info - noinfo), paired --\n")
for (arm in unique(d$arm)) for (s in c(TRUE,FALSE)) {
 a <- d[d$arm==arm & d$use_info & d$signal==s,]; b <- d[d$arm==arm & !d$use_info & d$signal==s,]
 a<-a[order(a$rep),]; b<-b[order(b$rep),]
 cat(sprintf("%-9s signal=%-5s d_rmse %s  d_cov %s  d_width %s\n", arm, s, f(a$rmse-b$rmse), f(a$coverage-b$coverage), f(a$width-b$width)))}
cat("\n-- hn0.5 vs translate (both translate on), paired --\n")
for (u in c(TRUE,FALSE)) for (s in c(TRUE,FALSE)) {
 a <- d[d$arm=="hn0.5" & d$use_info==u & d$signal==s,]; b <- d[d$arm=="translate" & d$use_info==u & d$signal==s,]
 a<-a[order(a$rep),]; b<-b[order(b$rep),]
 cat(sprintf("info=%-5s signal=%-5s d_rmse %s d_cov %s d_width %s\n", u, s, f(a$rmse-b$rmse), f(a$coverage-b$coverage), f(a$width-b$width)))}
cat("\n-- coverage per-dataset distribution for hn arms, null --\n")
for (cc in grep("^hn.*null|^hn.*noinfo sig", unique(d$cell), value=TRUE)) { x<-d[d$cell==cc,]; cat(cc, " cov<0.5 in", sum(x$coverage<0.5), "datasets; cov==1 in", sum(x$coverage==1), "; binomial CI-ish 95%:", round(mean(x$coverage)-1.96*se(x$coverage),3), round(mean(x$coverage)+1.96*se(x$coverage),3),"\n")}
cat("\n-- rerun stability: 1211 vs 1243, same seeds --\n")
o <- read.csv(paste0(E,"structured_priors_width_20261209_1211_results.csv"))
m <- merge(o, d, by=c("rep","arm","use_info","signal"), suffixes=c(".old",".new"))
m$same <- abs(m$rmse.old-m$rmse.new) < 1e-10
print(aggregate(same ~ arm + use_info, m, mean))
x <- m[m$arm=="default" & m$use_info,]
cat("default+info: rerun rmse change sd", round(sd(x$rmse.new-x$rmse.old),3), " mean abs", round(mean(abs(x$rmse.new-x$rmse.old)),3), "\n")
x <- m[m$arm=="translate" & m$use_info,]
cat("translate+info: rerun rmse change sd", round(sd(x$rmse.new-x$rmse.old),3), " mean abs", round(mean(abs(x$rmse.new-x$rmse.old)),3), "\n")
cat("\n-- exp1(0658) default vs width default (same seeds, design) --\n")
a <- d1[d1$use_info==FALSE,]; b<- d[d$arm=="default" & !d$use_info,]
mm <- merge(a,b,by=c("rep","signal")); cat("noinfo identical rmse?", mean(abs(mm$rmse.x-mm$rmse.y)<1e-10), " sd diff", round(sd(mm$rmse.x-mm$rmse.y),3),"\n")
