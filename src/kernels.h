#ifndef SGA_KERNELS_H
#define SGA_KERNELS_H

#include <RcppArmadillo.h>
#include <string>

namespace sga {

enum class Kernel { Gaussian, Exponential, Bisquare, Tricube };

Kernel parse_kernel(const std::string& name);

// Whether the kernel has compact support (weight == 0 beyond bandwidth).
bool kernel_compact(Kernel k);

// Spatial weights K(d / bw) for one row of distances `d`.
//   adaptive == false : bw is a distance bandwidth.
//   adaptive == true  : bw is a neighbour count; the effective bandwidth is the
//                       distance to the bw-th nearest neighbour (matches GWmodel).
arma::vec gw_weight(const arma::vec& d, double bw, Kernel kern, bool adaptive);

} // namespace sga

#endif
