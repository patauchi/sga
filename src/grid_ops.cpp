// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <vector>
#include <cmath>

using namespace arma;

// Build a grid-id map from coordinates: gid(xx,yy) = point index (0-based) or -1.
// Returns the map plus per-point (ix, iy) grid coordinates (0-based).
static void build_grid(const mat& coords, imat& gid, ivec& ix, ivec& iy,
                       uword& nx, uword& ny) {
  uword n = coords.n_rows;
  vec ux = unique(coords.col(0));
  vec uy = unique(coords.col(1));
  nx = ux.n_elem; ny = uy.n_elem;
  gid.set_size(nx, ny); gid.fill(-1);
  ix.set_size(n); iy.set_size(n);
  for (uword i = 0; i < n; ++i) {
    uword a = static_cast<uword>(index_min(abs(ux - coords(i, 0))));
    uword b = static_cast<uword>(index_min(abs(uy - coords(i, 1))));
    ix[i] = static_cast<int>(a);
    iy[i] = static_cast<int>(b);
    gid(a, b) = static_cast<int>(i);
  }
}

// -----------------------------------------------------------------------------
//  2D raster-order sign propagation. For each component, align each eigenvector
//  sign with the already-processed left/below neighbour of largest |cos|.
//  loadings: p x k x n cube (modified in place, returned).
// -----------------------------------------------------------------------------
// [[Rcpp::export(.propagate_sign_cpp)]]
arma::cube propagate_sign_cpp(arma::cube loadings, const arma::mat& coords) {
  uword p = loadings.n_rows, k = loadings.n_cols;
  imat gid; ivec ix, iy; uword nx, ny;
  build_grid(coords, gid, ix, iy, nx, ny);

  for (uword m = 0; m < k; ++m) {
    for (uword yy = 0; yy < ny; ++yy) {
      for (uword xx = 0; xx < nx; ++xx) {
        int i = gid(xx, yy);
        if (i < 0) continue;
        vec v = loadings.slice(i).col(m);
        if (!v.is_finite()) continue;
        double best_cos = 0.0; bool have = false;
        if (xx > 0 && gid(xx - 1, yy) >= 0) {
          vec r = loadings.slice(gid(xx - 1, yy)).col(m);
          if (r.is_finite()) { double c = dot(v, r);
            if (!have || std::abs(c) > std::abs(best_cos)) { best_cos = c; have = true; } }
        }
        if (yy > 0 && gid(xx, yy - 1) >= 0) {
          vec r = loadings.slice(gid(xx, yy - 1)).col(m);
          if (r.is_finite()) { double c = dot(v, r);
            if (!have || std::abs(c) > std::abs(best_cos)) { best_cos = c; have = true; } }
        }
        if (have && best_cos < 0) loadings.slice(i).col(m) = -v;
      }
    }
  }
  (void)p;
  return loadings;
}

// -----------------------------------------------------------------------------
//  Spatial discontinuity field of component k_ref (1-based from R).
//  disc(s) = mean_{s'~s} ||P(s) - P(s')||_F / sqrt(2), rook neighbourhood,
//  P = phi phi^T (sign/rotation invariant), normalised to [0,1].
// -----------------------------------------------------------------------------
// [[Rcpp::export(.discontinuity_cpp)]]
arma::vec discontinuity_cpp(const arma::cube& loadings, const arma::mat& coords,
                            int k_ref) {
  uword n = loadings.n_slices;
  uword comp = static_cast<uword>(k_ref - 1);
  imat gid; ivec ix, iy; uword nx, ny;
  build_grid(coords, gid, ix, iy, nx, ny);

  // spectral projectors P_i = phi_i phi_i^T
  std::vector<mat> P(n);
  std::vector<char> ok(n, 0);
  for (uword i = 0; i < n; ++i) {
    vec v = loadings.slice(i).col(comp);
    if (v.is_finite()) { P[i] = v * v.t(); ok[i] = 1; }
  }

  const int dx[4] = {1, -1, 0, 0};
  const int dy[4] = {0, 0, 1, -1};
  vec disc(n); disc.fill(datum::nan);
  double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  for (uword i = 0; i < n; ++i) {
    if (!ok[i]) continue;
    double acc = 0.0; int cnt = 0;
    for (int d = 0; d < 4; ++d) {
      long jx = static_cast<long>(ix[i]) + dx[d];
      long jy = static_cast<long>(iy[i]) + dy[d];
      if (jx < 0 || jy < 0 || jx >= static_cast<long>(nx) || jy >= static_cast<long>(ny)) continue;
      int j = gid(jx, jy);
      if (j < 0 || !ok[j]) continue;
      acc += norm(P[i] - P[j], "fro") * inv_sqrt2;
      ++cnt;
    }
    if (cnt > 0) disc[i] = acc / cnt;
  }
  return disc;
}
