// include <RcppArmadillo.h>
# include <RcppArmadillo.h>

// [[Rcpp::depends(RcppArmadillo)]]

//' Elementwise median across the third (draw) dimension (internal)
//'
//' Replaces \code{apply(x, c(1, 2), median)}, which copies the whole array
//' (\code{aperm}) and calls R's \code{median} once per cell.
//' @param x A numeric 3D array (finite entries).
//' @return A matrix of the median of each (i, j) cell over the draws.
//' @keywords internal
// [[Rcpp::export]]
arma::mat medianOverDraws(const arma::cube& x) {
  arma::mat out(x.n_rows, x.n_cols);
  arma::vec v(x.n_slices);
  for (arma::uword j = 0; j < x.n_cols; j++) {
    for (arma::uword i = 0; i < x.n_rows; i++) {
      for (arma::uword s = 0; s < x.n_slices; s++) {
        v(s) = x(i, j, s);
      }
      out(i, j) = arma::median(v);
    }
  }
  return out;
}
