// [[Rcpp::depends(RcppArmadillo)]]
#include "kernels.h"
#include <algorithm>

using namespace arma;

namespace sga {

Kernel parse_kernel(const std::string& name) {
  if (name == "gaussian")    return Kernel::Gaussian;
  if (name == "exponential") return Kernel::Exponential;
  if (name == "bisquare")    return Kernel::Bisquare;
  if (name == "tricube")     return Kernel::Tricube;
  Rcpp::stop("unknown kernel: " + name);
}

bool kernel_compact(Kernel k) {
  return k == Kernel::Bisquare || k == Kernel::Tricube;
}

// effective distance bandwidth for an adaptive (neighbour-count) bw:
// distance to the bw-th nearest neighbour of this row.
static double adaptive_bandwidth(const vec& d, double bw) {
  arma::uword nb = static_cast<arma::uword>(std::max(1.0, bw));
  nb = std::min<arma::uword>(nb, d.n_elem);
  std::vector<double> a(d.begin(), d.end());
  std::nth_element(a.begin(), a.begin() + (nb - 1), a.end());
  return a[nb - 1];
}

vec gw_weight(const vec& d, double bw, Kernel kern, bool adaptive) {
  double h = adaptive ? adaptive_bandwidth(d, bw) : bw;
  if (h <= 0.0) h = datum::eps;
  vec u = d / h;
  vec w(d.n_elem, fill::zeros);
  switch (kern) {
    case Kernel::Gaussian:
      w = exp(-0.5 * u % u);
      break;
    case Kernel::Exponential:
      w = exp(-u);
      break;
    case Kernel::Bisquare:
      for (uword i = 0; i < u.n_elem; ++i)
        if (u[i] < 1.0) { double t = 1.0 - u[i] * u[i]; w[i] = t * t; }
      break;
    case Kernel::Tricube:
      for (uword i = 0; i < u.n_elem; ++i)
        if (u[i] < 1.0) { double t = 1.0 - u[i] * u[i] * u[i]; w[i] = t * t * t; }
      break;
  }
  return w;
}

} // namespace sga
