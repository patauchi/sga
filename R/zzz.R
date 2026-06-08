# ---- lifecycle hooks --------------------------------------------------------
.onLoad <- function(libname, pkgname) {
  op <- options()
  defaults <- list(
    sga.threads = 0L          # 0 => OpenMP default / serial when unavailable
  )
  toset <- !(names(defaults) %in% names(op))
  if (any(toset)) options(defaults[toset])
  invisible()
}

# ---- shared internal ----------------------------------------------

# Default spatial bandwidth, shared by every GS* method.
#   adaptive = FALSE : ~20% of the coordinate diagonal (a distance bandwidth).
#   adaptive = TRUE  : ~20% of n (a neighbour count, >= 1).
default_bw <- function(coords, adaptive) {
  if (adaptive) {
    max(1L, ceiling(0.2 * nrow(coords)))
  } else {
    rng <- apply(coords, 2L, range)
    0.2 * sqrt(sum((rng[2, ] - rng[1, ])^2))
  }
}
