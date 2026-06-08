// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "spd_geometry.h"

using namespace arma;

// [[Rcpp::export(.spd_logm_cpp)]]
arma::mat spd_logm_cpp(const arma::mat& S, double floor_val) {
  return sga::logm_sym(S, floor_val);
}

// [[Rcpp::export(.spd_expm_cpp)]]
arma::mat spd_expm_cpp(const arma::mat& M) {
  return sga::expm_sym(M);
}

// Frechet mean of SPD matrices supplied as a list, returned as an SPD matrix.
// [[Rcpp::export(.frechet_mean_cpp)]]
arma::mat frechet_mean_cpp(Rcpp::List mats, const arma::vec& w,
                           bool robust, double c_huber, int iter_huber,
                           double tol) {
  int m = mats.size();
  arma::mat first = Rcpp::as<arma::mat>(mats[0]);
  arma::uword p = first.n_rows;
  arma::mat L(m, p * p);
  for (int j = 0; j < m; ++j) {
    arma::mat Sj = Rcpp::as<arma::mat>(mats[j]);
    L.row(j) = arma::vectorise(sga::logm_sym(Sj)).t();
  }
  arma::vec mv = sga::frechet_logmean(L, w, p, robust, c_huber, iter_huber, tol);
  return sga::expm_sym(arma::reshape(mv, p, p));
}
