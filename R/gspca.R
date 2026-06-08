#' Geometric Spatial PCA (GSPCA)
#'
#' Principal component analysis for spatial data in which the components are
#' allowed to change smoothly from one location to another. Instead of one
#' global PCA, `gspca()` fits a *local* PCA at every location while keeping the
#' result spatially coherent.
#'
#' @details
#' The method proceeds in three steps:
#'
#' \enumerate{
#'   \item \strong{Local covariances.} Around each location a covariance matrix
#'     is estimated from nearby observations, weighted by a spatial kernel of
#'     bandwidth `bw_cov`. A small `ridge` is added so every covariance is
#'     strictly positive-definite.
#'   \item \strong{Spatial smoothing.} The field of local covariances is
#'     smoothed over space (bandwidth `bw_smooth`), averaging neighbouring
#'     covariances on their natural (curved) geometry rather than entry by
#'     entry. When `robust` is enabled, this average down-weights outlying
#'     locations.
#'   \item \strong{Components.} The local principal components are read off the
#'     smoothed covariance at each location. Their signs are aligned across the
#'     grid so neighbouring locations are comparable.
#' }
#'
#' Three parameters control the spatial scale: `bw_cov` sets how local each
#' covariance is, `bw_smooth` sets how strongly the field is smoothed, and
#' `ridge` keeps each covariance well-conditioned. `bw_cov` and `bw_smooth` are
#' independent; leaving `bw_smooth = NULL` reuses `bw_cov`.
#'
#' @param coords An `n x 2` matrix or data frame of point coordinates. The sign
#'   alignment and the discontinuity map assume the points lie on a regular grid.
#' @param X An `n x p` numeric matrix or data frame of variables (one row per
#'   location).
#' @param k Number of local components to extract.
#' @param bw_cov Bandwidth for the local covariances (step 1). If `NULL`, a
#'   sensible default is chosen from the spatial extent of `coords` (or a
#'   neighbour count when `adaptive = TRUE`).
#' @param bw_smooth Bandwidth for the spatial smoothing (step 2). If `NULL`, it
#'   reuses `bw_cov`.
#' @param ridge Small value added to the diagonal of each local covariance to
#'   keep it positive-definite.
#' @param kernel Spatial weighting kernel, one of `"bisquare"`, `"gaussian"`,
#'   `"exponential"` or `"tricube"`.
#' @param adaptive If `TRUE`, bandwidths are neighbour counts (the kernel adapts
#'   its radius to the local point density) rather than fixed distances.
#' @param robust Robust spatial smoothing (step 2). `FALSE` uses a plain
#'   weighted average; `TRUE` or `"huber"` down-weights outlying locations via
#'   Huber reweighting. (Other estimators such as `"mcd"`, `"tukey"` and `"mm"`
#'   are planned; only `"huber"` is available for now.)
#' @param matfun How matrix logarithms/exponentials are computed: `"eigen"`
#'   (spectral; the default, fast and exact for the symmetric matrices used
#'   here) or `"schur"` (a general fallback, currently not wired in).
#' @param c_huber Tuning constant for the Huber reweighting (used when `robust`
#'   is Huber); smaller values down-weight more aggressively.
#' @param iter_huber Maximum number of Huber reweighting iterations.
#' @param tol Convergence tolerance for the Huber reweighting.
#' @param chunk Number of locations processed per block. `NULL` processes them
#'   all at once; a smaller value caps memory use on large datasets without
#'   changing the result.
#' @param threads Number of parallel threads to use where available. `NULL`
#'   falls back to the `sga.threads` option.
#' @param cutoff_mult For the non-compact kernels (`"gaussian"`, `"exponential"`)
#'   with a fixed bandwidth, ignore neighbours farther than `cutoff_mult * bw`
#'   to save memory on large datasets. `0` (the default) keeps all points.
#' @param discontinuity If `TRUE`, also return a per-component map of how
#'   abruptly the components change between neighbouring locations (0 = smooth,
#'   1 = a sharp break).
#'
#' @return An object of class `sga_fit`, a list with:
#'   \describe{
#'     \item{`loadings`}{an `n x p x k` array of local loadings (component
#'       directions) per location.}
#'     \item{`var`}{an `n x k` matrix of local variances explained
#'       (eigenvalues) per location.}
#'     \item{`disc`}{(when `discontinuity = TRUE`) a named list with one
#'       discontinuity vector per component.}
#'     \item{`method`, `call`, `params`}{the method label, the matched call and
#'       the fitting parameters.}
#'   }
#'   Has `print()` and `summary()` methods.
#'
#' @seealso [discontinuity_field()] for the per-component discontinuity map,
#'   and [frechet_mean()] for the underlying covariance smoothing.
#'
#' @examples
#' # a small grid with a spatially varying signal
#' g <- expand.grid(x = 1:12, y = 1:12)
#' coords <- as.matrix(g)
#' n <- nrow(coords)
#' X <- matrix(rnorm(n * 3), n, 3)
#' X[, 1] <- X[, 1] + 2 * sin(coords[, 1] / 3)
#'
#' fit <- gspca(coords, X, k = 2, bw_cov = 3, robust = "huber")
#' fit
#' dim(fit$loadings)   # n x p x k
#' head(fit$var)       # local variance explained
#' @export
gspca <- function(coords, X, k = 2L,
                  bw_cov = NULL, bw_smooth = NULL, ridge = 1e-6,
                  kernel = c("bisquare", "gaussian", "exponential", "tricube"),
                  adaptive = FALSE,
                  robust = FALSE,
                  matfun = c("eigen", "schur"),
                  c_huber = 1.345, iter_huber = 25L, tol = 1e-8,
                  chunk = NULL, threads = NULL, cutoff_mult = 0,
                  discontinuity = TRUE) {
  kernel <- match.arg(kernel)
  matfun <- match.arg(matfun)
  if (!identical(matfun, "eigen")) {
    stop("matfun = 'schur' is not yet wired into the C++ core; use 'eigen'.",
         call. = FALSE)
  }
  coords <- as.matrix(coords)
  X <- as.matrix(X)
  if (nrow(coords) != nrow(X)) stop("coords and X must have the same nrow().")
  vars <- colnames(X); if (is.null(vars)) vars <- paste0("v", seq_len(ncol(X)))
  n <- nrow(X); p <- ncol(X)
  k <- as.integer(k)
  if (k > p) stop("k cannot exceed ncol(X).")

  robust_flag <- isTRUE(robust) || identical(robust, "huber")
  if (is.character(robust) && !identical(robust, "huber")) {
    stop("robust = '", robust, "' not implemented; use FALSE or 'huber'.",
         call. = FALSE)
  }

  if (is.null(bw_cov)) {
    bw_cov <- default_bw(coords, adaptive)
  }
  if (is.null(bw_smooth)) bw_smooth <- bw_cov
  if (is.null(threads)) threads <- getOption("sga.threads", 0L)
  if (is.null(chunk)) chunk <- 0L

  res <- .gspca_cpp(coords, X, k, bw_cov, bw_smooth, ridge,
                    kernel, isTRUE(adaptive), robust_flag,
                    c_huber, as.integer(iter_huber), tol,
                    as.integer(chunk), as.integer(threads), cutoff_mult)

  # sign propagation over the grid (C++), then reshape cube -> [n, p, k] array
  cube_signed <- .propagate_sign_cpp(res$loadings, coords)  # p x k x n
  loadings <- aperm(cube_signed, c(3L, 1L, 2L))             # n x p x k
  dimnames(loadings) <- list(NULL, vars, paste0("PC", seq_len(k)))

  out <- list(
    loadings = loadings,
    var = res$var,
    method = "GSPCA",
    call = match.call(),
    params = list(bw_cov = bw_cov, bw_smooth = bw_smooth, ridge = ridge,
                  kernel = kernel, adaptive = adaptive, robust = robust,
                  k = k, n = n, p = p)
  )
  colnames(out$var) <- paste0("PC", seq_len(k))

  if (isTRUE(discontinuity)) {
    disc <- vector("list", k)
    names(disc) <- paste0("PC", seq_len(k))
    for (m in seq_len(k)) {
      disc[[m]] <- as.numeric(.discontinuity_cpp(cube_signed, coords, m))
    }
    out$disc <- disc
  }
  class(out) <- "sga_fit"
  out
}

#' @export
print.sga_fit <- function(x, ...) {
  pm <- x$params
  cat("<sga_fit>", x$method, "\n")
  cat(sprintf("  n = %d locations, p = %d variables, k = %d components\n",
              pm$n, pm$p, pm$k))
  cat(sprintf("  kernel = %s, adaptive = %s, robust = %s\n",
              pm$kernel, pm$adaptive,
              if (isTRUE(pm$robust) || identical(pm$robust, "huber")) "huber" else "FALSE"))
  cat(sprintf("  bw_cov = %.4g, bw_smooth = %.4g, ridge = %.3g\n",
              pm$bw_cov, pm$bw_smooth, pm$ridge))
  invisible(x)
}

#' @export
summary.sga_fit <- function(object, ...) {
  cat("<sga_fit summary>", object$method, "\n")
  v <- object$var
  cat("Local eigenvalues (variance explained), by component:\n")
  print(round(apply(v, 2L, summary), 4L))
  if (!is.null(object$disc)) {
    cat("\nMean spatial discontinuity, by component:\n")
    md <- vapply(object$disc, function(d) mean(d, na.rm = TRUE), numeric(1))
    print(round(md, 4L))
  }
  invisible(object)
}
