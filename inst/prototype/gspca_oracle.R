# =============================================================================
#  gspca_oracle.R  —  Reference (pure-R) implementation of GSPCA.
#
#  This is the VALIDATION ORACLE for the C++ core in src/. It is the cleaned-up
#  descendant of `gwpca_frechet()` from the thesis prototype
#  (01_funciones_gwpca.R). The C++ implementation must reproduce these outputs
#  to ~1e-10 on small grids (see tests/testthat/test-gspca.R).
#
#  Construction (two stages + spectral read-off), per ARCHITECTURE.md sec. 2:
#    Stage 1 : local full-rank SPD covariances Sigma_i via a spatial kernel
#              (bandwidth bw_cov), ridge-regularised, mapped to the tangent
#              space  L_i = vec(logm_sym(Sigma_i)).
#    Stage 2 : geographically weighted (bandwidth bw_smooth), optionally robust
#              (Huber) log-Euclidean Frechet mean per location:
#                 hat_Sigma(s) = expm_sym( sum_j wtilde_j(s) * log Sigma_j ).
#    Read-off: eigen(hat_Sigma(s)); eigenvector signs propagated by 2D
#              continuity over the grid.
#
#  NO external package is required to run the oracle (kernels reimplemented
#  here) so the test suite does not depend on GWmodel.
# =============================================================================

# ---- matrix log / exp by spectral decomposition (exact for symmetric S) -----
.logm_sym <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% (log(pmax(e$values, 1e-12)) * t(e$vectors))
}
.expm_sym <- function(M) {
  e <- eigen(M, symmetric = TRUE)
  e$vectors %*% (exp(e$values) * t(e$vectors))
}

# ---- spatial kernels K(d/bw) (fixed) or K over k-NN (adaptive) --------------
# Returns weights for one row of the distance matrix. Matches the conventions
# used by GWmodel::gw.weight for the supported kernels.
.gw_weight <- function(d, bw, kernel = "bisquare", adaptive = FALSE) {
  if (adaptive) {
    # bw = number of neighbours; effective bandwidth = distance to bw-th NN
    ord <- sort(d)
    h <- ord[min(length(d), max(1L, as.integer(bw)))]
  } else {
    h <- bw
  }
  u <- d / h
  switch(kernel,
    gaussian    = exp(-0.5 * u^2),
    exponential = exp(-u),
    bisquare    = ifelse(u < 1, (1 - u^2)^2, 0),
    tricube     = ifelse(u < 1, (1 - u^3)^3, 0),
    stop("unknown kernel: ", kernel)
  )
}

# =============================================================================
#  GSPCA oracle.
#    coords   : [n, 2] coordinates (assumed on a regular grid for sign prop.)
#    X        : [n, p] data matrix
#    k        : number of components
#    bw_cov   : Stage-1 bandwidth (local covariance)
#    bw_smooth: Stage-2 bandwidth (SPD smoothing); NULL => bw_cov
#    ridge    : ridge added to each Sigma_i (SPD strictness)
#    kernel   : kernel name
#    adaptive : TRUE => bandwidths are neighbour counts
#    robust   : FALSE or "huber"
#    c_huber  : Huber tuning constant
#    iter_huber: max Huber reweighting iterations
#  Returns list(loadings [n,p,k], var [n,k], method).
# =============================================================================
gspca_oracle <- function(coords, X, k = 2L,
                         bw_cov, bw_smooth = NULL, ridge = 1e-6,
                         kernel = "bisquare", adaptive = FALSE,
                         robust = FALSE, c_huber = 1.345, iter_huber = 25L) {
  X <- as.matrix(X)
  vars <- colnames(X); if (is.null(vars)) vars <- paste0("v", seq_len(ncol(X)))
  colnames(X) <- vars
  n <- nrow(X); p <- ncol(X)
  if (is.null(bw_smooth)) bw_smooth <- bw_cov
  Xs <- scale(X)
  dMat <- as.matrix(dist(coords))

  # weight matrices (W1 for Stage 1, W2 for Stage 2)
  wrow <- function(bw) t(apply(dMat, 1L, .gw_weight, bw = bw,
                               kernel = kernel, adaptive = adaptive))
  W1 <- wrow(bw_cov)
  W2 <- wrow(bw_smooth)

  # ---- Stage 1: local SPD covariances -> rows of L = vec(log Sigma_i) -------
  L <- matrix(0, n, p * p)
  for (i in seq_len(n)) {
    wi <- W1[i, ]; sw <- sum(wi)
    mu <- colSums(wi * Xs) / sw
    Xc <- sweep(Xs, 2L, mu)
    S <- crossprod(Xc * sqrt(wi)) / sw + diag(ridge, p)
    L[i, ] <- as.vector(.logm_sym(S))
  }

  # ---- Stage 2: (robust) log-Euclidean Frechet mean per location -----------
  loadings <- array(NA_real_, dim = c(n, p, k),
                    dimnames = list(NULL, vars, paste0("PC", seq_len(k))))
  vars_loc <- matrix(NA_real_, n, k)
  use_huber <- identical(robust, "huber") ||
    (is.logical(robust) && length(robust) == 1L && isTRUE(robust))
  for (i in seq_len(n)) {
    wi <- W2[i, ]; keep <- which(wi > 0)
    Lk <- L[keep, , drop = FALSE]; wk <- wi[keep]
    mv <- colSums(wk * Lk) / sum(wk)
    if (use_huber) {
      for (it in seq_len(iter_huber)) {
        di <- sqrt(rowSums(sweep(Lk, 2L, mv)^2))
        s <- median(di) + 1e-12
        r <- di / s
        wh <- ifelse(r <= c_huber, 1, c_huber / r)
        ww <- wk * wh
        mv_new <- colSums(ww * Lk) / sum(ww)
        if (sum(abs(mv_new - mv)) < 1e-8) { mv <- mv_new; break }
        mv <- mv_new
      }
    }
    ei <- eigen(.expm_sym(matrix(mv, p, p)), symmetric = TRUE)
    loadings[i, , ] <- ei$vectors[, seq_len(k), drop = FALSE]
    vars_loc[i, ] <- ei$values[seq_len(k)]
  }

  # ---- sign propagation by 2D continuity over the grid ---------------------
  loadings <- .propagate_sign(loadings, coords, k)

  list(loadings = loadings, var = vars_loc, method = "GSPCA")
}

# 2D raster-order sign propagation: align each eigenvector's sign with the
# already-processed left/below neighbour of largest |cos| (avoids striping).
.propagate_sign <- function(loadings, coords, k) {
  ux <- sort(unique(coords[, 1L])); uy <- sort(unique(coords[, 2L]))
  ix <- match(coords[, 1L], ux);    iy <- match(coords[, 2L], uy)
  gid <- matrix(NA_integer_, length(ux), length(uy))
  gid[cbind(ix, iy)] <- seq_len(nrow(coords))
  for (m in seq_len(k)) {
    for (yy in seq_along(uy)) for (xx in seq_along(ux)) {
      i <- gid[xx, yy]; if (is.na(i)) next
      v <- loadings[i, , m]; if (anyNA(v)) next
      refs <- list()
      if (xx > 1 && !is.na(gid[xx - 1, yy])) refs <- c(refs, list(loadings[gid[xx - 1, yy], , m]))
      if (yy > 1 && !is.na(gid[xx, yy - 1])) refs <- c(refs, list(loadings[gid[xx, yy - 1], , m]))
      refs <- Filter(function(r) !anyNA(r), refs)
      if (length(refs)) {
        cs <- vapply(refs, function(r) sum(v * r), numeric(1))
        if (cs[which.max(abs(cs))] < 0) v <- -v
      }
      loadings[i, , m] <- v
    }
  }
  loadings
}

# ---- spatial discontinuity field of component k_ref ------------------------
# disc(s) = mean_{s'~s} ||P_k(s) - P_k(s')||_F / sqrt(2), rook neighbourhood,
# with P_k = phi_k phi_k^T (sign/rotation invariant), normalised to [0,1].
disc_field_oracle <- function(loadings, coords, k_ref = 1L) {
  n <- nrow(coords)
  phi <- loadings[, , k_ref, drop = TRUE]
  P <- lapply(seq_len(n), function(i) {
    v <- phi[i, ]; if (anyNA(v)) NULL else tcrossprod(v)
  })
  ux <- sort(unique(coords[, 1L])); uy <- sort(unique(coords[, 2L]))
  ix <- match(coords[, 1L], ux);    iy <- match(coords[, 2L], uy)
  gid <- matrix(NA_integer_, length(ux), length(uy)); gid[cbind(ix, iy)] <- seq_len(n)
  nb <- rbind(c(1L, 0L), c(-1L, 0L), c(0L, 1L), c(0L, -1L))
  disc <- numeric(n)
  for (i in seq_len(n)) {
    if (is.null(P[[i]])) { disc[i] <- NA_real_; next }
    acc <- 0; cnt <- 0L
    for (d in seq_len(nrow(nb))) {
      jx <- ix[i] + nb[d, 1L]; jy <- iy[i] + nb[d, 2L]
      if (jx < 1 || jy < 1 || jx > length(ux) || jy > length(uy)) next
      j <- gid[jx, jy]
      if (is.na(j) || is.null(P[[j]])) next
      acc <- acc + sqrt(sum((P[[i]] - P[[j]])^2)) / sqrt(2)
      cnt <- cnt + 1L
    }
    disc[i] <- if (cnt > 0L) acc / cnt else NA_real_
  }
  disc
}
