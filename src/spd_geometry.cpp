// [[Rcpp::depends(RcppArmadillo)]]
#include "spd_geometry.h"
#include <algorithm>

using namespace arma;

namespace sga {

mat logm_sym(const mat& S, double floor_val) {
  vec eval;
  mat evec;
  // symmetric eigendecomposition (matches R's eigen(symmetric = TRUE))
  eig_sym(eval, evec, symmatu(S));
  eval = arma::log(arma::clamp(eval, floor_val, datum::inf));
  return evec * diagmat(eval) * evec.t();
}

mat expm_sym(const mat& M) {
  vec eval;
  mat evec;
  eig_sym(eval, evec, symmatu(M));
  eval = arma::exp(eval);
  return evec * diagmat(eval) * evec.t();
}

// median of a vector (linear-ish via nth_element; copies the data)
static double vec_median(const vec& v) {
  if (v.n_elem == 0) return 0.0;
  std::vector<double> a(v.begin(), v.end());
  const std::size_t n = a.size();
  std::nth_element(a.begin(), a.begin() + n / 2, a.end());
  double hi = a[n / 2];
  if (n % 2 == 1) return hi;
  std::nth_element(a.begin(), a.begin() + n / 2 - 1, a.end());
  double lo = a[n / 2 - 1];
  return 0.5 * (lo + hi);
}

vec frechet_logmean(const mat& L, const vec& w, uword p,
                    bool robust, double c_huber, int iter_huber, double tol) {
  // keep only positive-weight rows
  uvec keep = find(w > 0.0);
  mat Lk = L.rows(keep);
  vec wk = w.elem(keep);

  // initial (weighted) log-Euclidean mean: colSums(wk * Lk) / sum(wk)
  vec mv = (Lk.t() * wk) / accu(wk);
  if (!robust) return mv;

  for (int it = 0; it < iter_huber; ++it) {
    // geodesic distance ||log Sigma_j - M||_F per row
    mat D = Lk.each_row() - mv.t();
    vec di = sqrt(sum(D % D, 1));
    double s = vec_median(di) + 1e-12;
    vec r = di / s;
    // Huber weight: 1 if r <= c, else c/r
    vec wh = ones<vec>(r.n_elem);
    uvec big = find(r > c_huber);
    wh.elem(big) = c_huber / r.elem(big);
    vec ww = wk % wh;
    vec mv_new = (Lk.t() * ww) / accu(ww);
    if (accu(abs(mv_new - mv)) < tol) { mv = mv_new; break; }
    mv = mv_new;
  }
  return mv;
}

} // namespace sga
