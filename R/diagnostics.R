#' Spatial discontinuity field of a component
#'
#' For component `k_ref`, the sign/rotation-invariant distance between spectral
#' projectors `P_k = phi_k phi_k^T` of rook-neighbour cells, normalised to
#' `[0, 1]`: `disc(s) = mean_{s'~s} ||P_k(s) - P_k(s')||_F / sqrt(2)`. Lower is
#' smoother.
#'
#' @param fit An `sga_fit` object (or an `n x p x k` loadings array).
#' @param coords An `n x 2` matrix of coordinates (required if `fit` is an array).
#' @param k_ref Component index (1-based).
#' @return A numeric vector of length `n` (NA at cells with missing neighbours).
#' @export
discontinuity_field <- function(fit, coords = NULL, k_ref = 1L) {
  if (inherits(fit, "sga_fit")) {
    loadings <- fit$loadings
    if (is.null(coords)) coords <- attr(fit, "coords")
  } else {
    loadings <- fit
  }
  if (is.null(coords)) stop("coords required.")
  cube <- aperm(loadings, c(2L, 3L, 1L))   # p x k x n
  as.numeric(.discontinuity_cpp(cube, as.matrix(coords), as.integer(k_ref)))
}

#' Sign-invariant subspace angular error against a known truth
#'
#' Per cell and component, `theta = arccos(|<phi_hat, phi_true>|)` in radians.
#'
#' @param loadings Estimated loadings array `n x p x k`.
#' @param true_phi True eigenvectors array `n x p x k`.
#' @param k Number of components to compare.
#' @return An `n x k` matrix of angular errors (radians).
#' @export
error_angular <- function(loadings, true_phi, k = dim(loadings)[3L]) {
  n <- dim(loadings)[1L]
  out <- matrix(NA_real_, n, k)
  for (m in seq_len(k)) for (i in seq_len(n)) {
    a <- loadings[i, , m]; b <- true_phi[i, , m]
    if (anyNA(a) || anyNA(b)) next
    out[i, m] <- acos(pmin(1, abs(sum(a * b))))
  }
  out
}

#' Squared error of local eigenvalues against a known truth
#'
#' @param var_hat Estimated `n x k` matrix of local eigenvalues.
#' @param true_lambda True `n x k` matrix of local eigenvalues.
#' @param k Number of components.
#' @return An `n x k` matrix of squared errors.
#' @export
error_eigenvalues <- function(var_hat, true_lambda, k = ncol(var_hat)) {
  (var_hat[, seq_len(k), drop = FALSE] -
     true_lambda[, seq_len(k), drop = FALSE])^2
}
