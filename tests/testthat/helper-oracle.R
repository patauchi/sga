# Load the pure-R validation oracle shipped in inst/prototype/.
local({
  f <- system.file("prototype", "gspca_oracle.R", package = "sga")
  if (nzchar(f)) sys.source(f, envir = globalenv())
})

# Build a small regular grid + smooth-ish multivariate field for tests.
make_grid_data <- function(nx = 8, ny = 8, p = 3, seed = 1) {
  set.seed(seed)
  g <- expand.grid(x = seq_len(nx), y = seq_len(ny))
  coords <- as.matrix(g)
  n <- nrow(coords)
  # latent spatial factor drives correlated variables (so PCs are meaningful)
  f1 <- sin(coords[, 1] / nx * pi)
  f2 <- cos(coords[, 2] / ny * pi)
  X <- matrix(rnorm(n * p, sd = 0.3), n, p)
  X[, 1] <- X[, 1] + 2 * f1
  X[, 2] <- X[, 2] + 1.5 * f1 + f2
  if (p >= 3) X[, 3] <- X[, 3] + f2
  list(coords = coords, X = X, n = n, p = p)
}
