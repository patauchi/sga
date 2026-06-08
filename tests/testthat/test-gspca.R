# Projector distance between two loadings arrays (sign/rotation invariant).
proj_dist <- function(La, Lb, m) {
  n <- dim(La)[1]
  d <- numeric(n)
  for (i in seq_len(n)) {
    a <- La[i, , m]; b <- Lb[i, , m]
    Pa <- tcrossprod(a); Pb <- tcrossprod(b)
    d[i] <- norm(Pa - Pb, "F")
  }
  d
}

test_that("GSPCA (C++) matches the R oracle on a small grid (bisquare, robust)", {
  d <- make_grid_data(nx = 7, ny = 7, p = 3, seed = 3)
  bw <- 3.0
  fit <- gspca(d$coords, d$X, k = 2L, bw_cov = bw, bw_smooth = bw,
               kernel = "bisquare", robust = TRUE, cutoff_mult = 0,
               discontinuity = TRUE)
  orc <- gspca_oracle(d$coords, d$X, k = 2L, bw_cov = bw, bw_smooth = bw,
                      kernel = "bisquare", robust = "huber")

  # loadings agree as subspaces (projector distance ~ 0) for both PCs
  for (m in 1:2) expect_lt(max(proj_dist(fit$loadings, orc$loadings, m)), 1e-8)

  # local eigenvalues (variance explained) agree
  expect_equal(unname(fit$var), unname(orc$var), tolerance = 1e-8)

  # discontinuity field agrees with the oracle's
  disc_orc <- disc_field_oracle(orc$loadings, d$coords, k_ref = 1L)
  expect_equal(fit$disc$PC1, disc_orc, tolerance = 1e-8)
})

test_that("GSPCA (C++) matches the R oracle: gaussian kernel, non-robust", {
  d <- make_grid_data(nx = 6, ny = 6, p = 3, seed = 9)
  bw <- 2.5
  fit <- gspca(d$coords, d$X, k = 2L, bw_cov = bw, bw_smooth = bw,
               kernel = "gaussian", robust = FALSE, cutoff_mult = 0)
  orc <- gspca_oracle(d$coords, d$X, k = 2L, bw_cov = bw, bw_smooth = bw,
                      kernel = "gaussian", robust = FALSE)
  for (m in 1:2) expect_lt(max(proj_dist(fit$loadings, orc$loadings, m)), 1e-8)
  expect_equal(unname(fit$var), unname(orc$var), tolerance = 1e-8)
})

test_that("separate bw_cov and bw_smooth match the oracle", {
  d <- make_grid_data(nx = 7, ny = 6, p = 3, seed = 5)
  fit <- gspca(d$coords, d$X, k = 2L, bw_cov = 2.0, bw_smooth = 4.0,
               kernel = "bisquare", robust = TRUE)
  orc <- gspca_oracle(d$coords, d$X, k = 2L, bw_cov = 2.0, bw_smooth = 4.0,
                      kernel = "bisquare", robust = "huber")
  expect_equal(unname(fit$var), unname(orc$var), tolerance = 1e-8)
  for (m in 1:2) expect_lt(max(proj_dist(fit$loadings, orc$loadings, m)), 1e-8)
})

test_that("sign propagation yields locally continuous eigenvectors", {
  d <- make_grid_data(nx = 8, ny = 8, p = 3, seed = 2)
  fit <- gspca(d$coords, d$X, k = 1L, bw_cov = 3.0, robust = TRUE)
  # mean discontinuity should be well below the sign-flip ceiling (1)
  expect_lt(mean(fit$disc$PC1, na.rm = TRUE), 0.5)
})
