# include <RcppArmadillo.h>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace arma ;

//' @title Create Similarity Matrix
//' @description Constructs a similarity matrix of the pairwise coclustering 
//' rate.
//' @param allocations Matrix of sampled partitions. Columns correspond to 
//' items/samples being clustered, each row is a sampled partition.//' 
//' @return A symmetric n x n matrix (for n rows in cluster record) describing 
//' the fraction of iterations for which each pairwise combination of points are
//' assigned the same label.
//' @export
// [[Rcpp::export]]
arma::mat createSimilarityMat(const arma::umat& allocations){

  uword N = allocations.n_cols;           // Number of items clustered
  uword n_iter = allocations.n_rows;      // Number of MCMC samples taken
  mat out = ones < mat > (N, N);          // Output similarity matrix
  if (N < 2 || n_iter == 0) {
    return out;
  }

  // The matrix is symmetric with a unit diagonal, so only (i, j), i < j is
  // computed. Columns are contiguous (column-major), so compare through raw
  // pointers: no per-pair temporaries.
  const double inv_n_iter = 1.0 / (double) n_iter;
  for (uword i = 0; i < N - 1; i++){
    const uword* col_i = allocations.colptr(i);
    for (uword j = i + 1; j < N; j++){
      const uword* col_j = allocations.colptr(j);
      uword same = 0;
      for (uword r = 0; r < n_iter; r++) {
        same += (col_i[r] == col_j[r]);
      }
      const double entry = (double) same * inv_n_iter;
      out(i, j) = entry;
      out(j, i) = entry;
    }
  }
  return out;
}
