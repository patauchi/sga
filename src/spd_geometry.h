#ifndef SGA_SPD_GEOMETRY_H
#define SGA_SPD_GEOMETRY_H

#include <RcppArmadillo.h>

namespace sga {

// Matrix log / exp by spectral decomposition (exact for SYMMETRIC matrices).
// log(S) = U diag(log lambda) U^T,  exp(M) = U diag(exp mu) U^T.
// Eigenvalues are clamped at `floor` to keep the log finite for near-singular S.
arma::mat logm_sym(const arma::mat& S, double floor_val = 1e-12);
arma::mat expm_sym(const arma::mat& M);

// Weighted (optionally Huber-robust) log-Euclidean Frechet mean of a set of
// SPD matrices given as the ROWS of `L` (each row = vec(log Sigma_j), length p*p).
//   w        : spatial weights (length = nrow(L)); rows with w==0 are ignored.
//   p        : matrix dimension (L has p*p columns).
//   robust   : if true, iterative Huber reweighting on the geodesic distance.
//   c_huber  : Huber tuning constant.
//   iter_huber, tol : reweighting iterations / convergence tolerance.
// Returns the mean in the tangent space (length p*p, = vec of the mean log).
arma::vec frechet_logmean(const arma::mat& L, const arma::vec& w, arma::uword p,
                          bool robust, double c_huber, int iter_huber,
                          double tol);

} // namespace sga

#endif
