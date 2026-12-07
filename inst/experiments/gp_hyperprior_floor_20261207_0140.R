# How much prior mass do the package's default GP variance hyperpriors put on
# weak variation? tau2 ~ InvGamma(shape, rate); P(tau2 < q) = P(Gamma(shape, rate) > 1/q).
# For rw1 (Wiener, coordinates rescaled to [0, 1]) sqrt(tau2) is the sd of the
# change in a class logit over the whole study span.
pig <- function(q, a, b) pgamma(1/q, a, rate = b, lower.tail = FALSE)
cat("Matern  InvGamma(2,4):  P(tau2<0.25)=", signif(pig(.25,2,4),3), " P(tau2<1)=", signif(pig(1,2,4),3), " 5%/50% quantile:", signif(4/qgamma(.95,2),3), signif(4/qgamma(.5,2),3), "\n")
cat("rw1     InvGamma(2,20): P(tau2<1)=", signif(pig(1,2,20),3), " P(tau2<4)=", signif(pig(4,2,20),3), " 5%/50% quantile:", signif(20/qgamma(.95,2),3), signif(20/qgamma(.5,2),3), "\n")
cat("rw2     InvGamma(2,1500): P(tau2<100)=", signif(pig(100,2,1500),3), " 5%/50% quantile:", signif(1500/qgamma(.95,2),3), signif(1500/qgamma(.5,2),3), "\n")
cat("rw1 sd of the change in logit over the whole span (= sqrt(tau2)) at 5% / 50% prior quantiles:", signif(sqrt(20/qgamma(.95,2)),3), signif(sqrt(20/qgamma(.5,2)),3), "\n")
