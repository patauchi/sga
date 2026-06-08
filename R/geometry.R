#' Matrix logarithm of a symmetric positive-definite matrix
#'
#' Computed by spectral decomposition (exact for symmetric matrices). Eigenvalues
#' are floored at `floor_val` so the logarithm stays finite for near-singular
#' inputs.
#'
#' @param S A symmetric positive-definite matrix.
#' @param floor_val Lower clamp applied to eigenvalues before taking logs.
#' @return The matrix logarithm `log(S)` (symmetric).
#' @export
spd_logm <- function(S, floor_val = 1e-12) {
  .spd_logm_cpp(as.matrix(S), floor_val)
}

#' Matrix exponential of a symmetric matrix
#'
#' Computed by spectral decomposition (exact for symmetric matrices).
#'
#' @param M A symmetric matrix.
#' @return The matrix exponential `exp(M)` (symmetric positive-definite).
#' @export
spd_expm <- function(M) {
  .spd_expm_cpp(as.matrix(M))
}

#' Weighted log-Euclidean Frechet mean of SPD matrices
#'
#' Smooths a set of SPD matrices on the SPD manifold via a (optionally
#' Huber-robust) weighted log-Euclidean Frechet mean:
#' `expm( sum_j wtilde_j * log(Sigma_j) )`.
#'
#' @param mats A list of SPD matrices, all of the same dimension.
#' @param w Numeric weights, one per matrix (length `length(mats)`).
#' @param robust Logical; if `TRUE`, iterative Huber reweighting on the geodesic
#'   distance. `FALSE` gives the plain weighted mean.
#' @param c_huber Huber tuning constant.
#' @param iter_huber Maximum Huber reweighting iterations.
#' @param tol Convergence tolerance for the reweighting loop.
#' @return The Frechet mean as an SPD matrix.
#' @export
frechet_mean <- function(mats, w, robust = FALSE, c_huber = 1.345,
                         iter_huber = 25L, tol = 1e-8) {
  stopifnot(is.list(mats), length(mats) == length(w))
  .frechet_mean_cpp(mats, as.numeric(w), isTRUE(robust),
                    c_huber, as.integer(iter_huber), tol)
}
