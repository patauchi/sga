test_that("chunked processing is identical to single-block processing", {
  d <- make_grid_data(nx = 9, ny = 9, p = 3, seed = 4)
  args <- list(coords = d$coords, X = d$X, k = 2L, bw_cov = 3.0,
               kernel = "bisquare", robust = TRUE)

  full   <- do.call(gspca, c(args, list(chunk = NULL)))
  chunk5 <- do.call(gspca, c(args, list(chunk = 5L)))
  chunk1 <- do.call(gspca, c(args, list(chunk = 1L)))

  # the maths must be bit-for-bit independent of the block schedule
  expect_equal(full$loadings, chunk5$loadings, tolerance = 1e-12)
  expect_equal(full$var,      chunk5$var,      tolerance = 1e-12)
  expect_equal(full$loadings, chunk1$loadings, tolerance = 1e-12)
  expect_equal(full$disc$PC1, chunk5$disc$PC1, tolerance = 1e-12)
})

test_that("compact-kernel neighbour cutoff matches the all-points result", {
  d <- make_grid_data(nx = 8, ny = 8, p = 3, seed = 6)
  # bisquare has compact support: radius query == all-points within bw
  fit_radius <- gspca(d$coords, d$X, k = 2L, bw_cov = 3.0, kernel = "bisquare",
                      robust = TRUE)
  orc <- gspca_oracle(d$coords, d$X, k = 2L, bw_cov = 3.0, kernel = "bisquare",
                      robust = "huber")
  expect_equal(unname(fit_radius$var), unname(orc$var), tolerance = 1e-8)
})
