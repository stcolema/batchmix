# Pre-flight checks on the data matrix. The empirical-Bayes prior scale is
# built from the data covariance; a rank-deficient or near-collinear X makes
# it numerically singular and the sampler otherwise aborts at the first
# inverse-Wishart draw with an uninformative message.
.checkDataMatrix <- function(X, type) {
  if (identical(type, "MVN_MIXED") && any(is.infinite(X))) {
    stop("X contains infinite values; MVN_MIXED needs finite values or NA (use `censor_code` for censoring).")
  }

  X_chk <- X
  X_chk[!is.finite(X_chk)] <- NA
  if (ncol(X_chk) < 2L && nrow(X_chk) < 2L) {
    return(invisible(TRUE))
  }

  col_sd <- apply(X_chk, 2, stats::sd, na.rm = TRUE)
  constant <- which(!is.na(col_sd) & col_sd == 0)
  if (length(constant) > 0L) {
    stop("Constant column(s) in X: ", paste(constant, collapse = ", "),
      ". The covariance prior is singular; drop them.")
  }

  if (ncol(X_chk) >= 2L) {
    R <- suppressWarnings(stats::cor(X_chk, use = "pairwise.complete.obs"))
    if (all(is.finite(R))) {
      ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
      if (min(ev) < 1e-9 * max(ev)) {
        stop("The columns of X are (numerically) collinear: the correlation matrix has ",
          "condition number ", format(max(ev) / max(min(ev), .Machine$double.xmin), digits = 3),
          ". Remove or combine redundant columns.")
      }
    }
  }
  invisible(TRUE)
}
