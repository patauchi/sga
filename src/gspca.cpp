// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "spd_geometry.h"
#include "kernels.h"
#include "neighbors.h"
#include "parallel.h"
#include <vector>
#include <cmath>

using namespace arma;
using namespace sga;

// -----------------------------------------------------------------------------
//  Neighbour resolution. Returns, for query row i, the indices of contributing
//  points and the corresponding distances.
//   - adaptive            : k-NN with k = bw (effective bandwidth = k-th NN dist).
//   - compact kernel       : radius query (radius = bw); weights are 0 beyond.
//   - non-compact + fixed  : all points (gaussian/exponential never vanish);
//     this matches the dense-oracle exactly. A finite `cutoff_sd` multiple can
//     bound the radius for scale, at a tiny weight-truncation cost.
// -----------------------------------------------------------------------------
static void neighbours_of(const KDTree2D& tree, const mat& coords, uword i,
                          double bw, Kernel kern, bool adaptive,
                          double cutoff_mult,
                          std::vector<uword>& idx, vec& dist) {
  double qx = coords(i, 0), qy = coords(i, 1);
  std::vector<uword> ids;
  if (adaptive) {
    ids = tree.knn(qx, qy, static_cast<std::size_t>(std::max(1.0, bw)));
  } else if (kernel_compact(kern)) {
    ids = tree.radius(qx, qy, bw);
  } else if (cutoff_mult > 0.0) {
    ids = tree.radius(qx, qy, cutoff_mult * bw);
  } else {
    ids.resize(coords.n_rows);
    for (uword j = 0; j < coords.n_rows; ++j) ids[j] = j;
  }
  idx = ids;
  dist.set_size(ids.size());
  for (std::size_t t = 0; t < ids.size(); ++t) {
    double dx = qx - coords(ids[t], 0), dy = qy - coords(ids[t], 1);
    dist[t] = std::sqrt(dx * dx + dy * dy);
  }
}

// weighted local covariance from a neighbour set, ridge-regularised, returned
// as vec(log Sigma) (length p*p).
static vec local_log_cov(const mat& Xs, const std::vector<uword>& idx,
                         const vec& w, double ridge, uword p) {
  uvec id = conv_to<uvec>::from(idx);
  mat Xn = Xs.rows(id);            // m x p
  double sw = accu(w);
  rowvec mu = (w.t() * Xn) / sw;   // weighted mean
  mat Xc = Xn.each_row() - mu;
  mat Wc = Xc.each_col() % sqrt(w);
  mat S = (Wc.t() * Wc) / sw;
  S.diag() += ridge;
  return vectorise(logm_sym(S));
}

// -----------------------------------------------------------------------------
//  GSPCA core (dense-coords variant). coords assumed on a regular grid for the
//  sign-propagation step. Chunking is internal: Stage 1 fills L, Stage 2 reads.
//
//  Returns a list: loadings (n*p*k array as a cube vectorised by R), var [n,k].
//  Sign propagation and discontinuity are computed here too.
// -----------------------------------------------------------------------------
// [[Rcpp::export(.gspca_cpp)]]
Rcpp::List gspca_cpp(const arma::mat& coords, const arma::mat& X, int k,
                     double bw_cov, double bw_smooth, double ridge,
                     std::string kernel, bool adaptive,
                     bool robust, double c_huber, int iter_huber, double tol,
                     int chunk, int threads, double cutoff_mult) {
  const uword n = X.n_rows, p = X.n_cols;
  Kernel kern = parse_kernel(kernel);

  // standardise X (centre + scale, like scale(): denominator n-1)
  mat Xs = X;
  {
    rowvec mu = mean(Xs, 0);
    rowvec sdv = stddev(Xs, 0, 0); // norm_type 0 => /(n-1)
    Xs.each_row() -= mu;
    Xs.each_row() /= sdv;
  }

  KDTree2D tree(coords);

#if SGA_HAS_OPENMP
  if (threads > 0) omp_set_num_threads(threads);
#else
  (void)threads;
#endif
  if (chunk <= 0) chunk = static_cast<int>(n);

  // ---- Stage 1: L[i,] = vec(log Sigma_i) using bw_cov ----------------------
  mat L(n, p * p, fill::zeros);
  for (uword base = 0; base < n; base += static_cast<uword>(chunk)) {
    uword hi = std::min<uword>(base + chunk, n);
    #if SGA_HAS_OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (long ii = static_cast<long>(base); ii < static_cast<long>(hi); ++ii) {
      uword i = static_cast<uword>(ii);
      std::vector<uword> idx; vec dist;
      neighbours_of(tree, coords, i, bw_cov, kern, adaptive, cutoff_mult, idx, dist);
      vec w = gw_weight(dist, bw_cov, kern, adaptive);
      L.row(i) = local_log_cov(Xs, idx, w, ridge, p).t();
    }
  }

  // ---- Stage 2 + spectral read-off using bw_smooth -------------------------
  cube loadings(p, k, n, fill::zeros);     // slice i = [p x k] loadings of loc i
  mat var_loc(n, k, fill::zeros);
  for (uword base = 0; base < n; base += static_cast<uword>(chunk)) {
    uword hi = std::min<uword>(base + chunk, n);
    #if SGA_HAS_OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (long ii = static_cast<long>(base); ii < static_cast<long>(hi); ++ii) {
      uword i = static_cast<uword>(ii);
      std::vector<uword> idx; vec dist;
      neighbours_of(tree, coords, i, bw_smooth, kern, adaptive, cutoff_mult, idx, dist);
      vec w = gw_weight(dist, bw_smooth, kern, adaptive);
      uvec id = conv_to<uvec>::from(idx);
      mat Lk = L.rows(id);
      vec mv = frechet_logmean(Lk, w, p, robust, c_huber, iter_huber, tol);
      mat hatSig = expm_sym(reshape(mv, p, p));
      vec eval; mat evec;
      eig_sym(eval, evec, symmatu(hatSig));
      // eig_sym returns ascending; take the k LARGEST (descending) like R's eigen
      for (int m = 0; m < k; ++m) {
        uword col = p - 1 - static_cast<uword>(m);
        loadings.slice(i).col(m) = evec.col(col);
        var_loc(i, m) = eval(col);
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("loadings") = loadings,   // p x k x n cube
    Rcpp::Named("var")      = var_loc,    // n x k
    Rcpp::Named("L")        = L           // n x p^2 (Stage-1 field; for diagnostics)
  );
}
