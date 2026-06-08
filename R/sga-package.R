#' sga: Spatial Geometric Analysis
#'
#' Geographically weighted multivariate analysis over the manifold of symmetric
#' positive-definite (SPD) covariance matrices. The foundational method,
#' Geometric Spatial PCA ([gspca()]), estimates a spatial field of local
#' covariances, smooths it on the SPD manifold via a geographically weighted,
#' robust log-Euclidean Frechet mean, and reads the spectral decomposition off
#' the smoothed field.
#'
#' @keywords internal
#' @useDynLib sga, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
