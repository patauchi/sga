test_that("spd_logm/spd_expm are mutual inverses and match expm", {
  set.seed(42)
  A <- matrix(rnorm(16), 4, 4)
  S <- crossprod(A) + diag(4)          # SPD

  # round-trip
  expect_equal(spd_expm(spd_logm(S)), S, tolerance = 1e-10)

  # spectral logm matches the spectral identity directly
  e <- eigen(S, symmetric = TRUE)
  ref <- e$vectors %*% (log(e$values) * t(e$vectors))
  expect_equal(spd_logm(S), ref, tolerance = 1e-12)

  # match expm::logm (Schur) when available
  skip_if_not_installed("expm")
  expect_equal(spd_logm(S), expm::logm(S), tolerance = 1e-8)
  expect_equal(spd_expm(spd_logm(S)), expm::expm(spd_logm(S)), tolerance = 1e-8)
})

test_that("frechet_mean equals the closed-form log-Euclidean mean (non-robust)", {
  set.seed(7)
  mk <- function() { A <- matrix(rnorm(9), 3, 3); crossprod(A) + diag(3) }
  mats <- replicate(5, mk(), simplify = FALSE)
  w <- runif(5)

  got <- frechet_mean(mats, w, robust = FALSE)

  # reference: expm( sum_j wtilde_j log(Sigma_j) )
  logs <- lapply(mats, spd_logm)
  M <- Reduce(`+`, Map(function(L, wi) wi * L, logs, w / sum(w)))
  ref <- spd_expm(M)
  expect_equal(got, ref, tolerance = 1e-10)
})

test_that("frechet_mean robust downweights an outlier matrix", {
  set.seed(11)
  mk <- function(s = 1) { A <- matrix(rnorm(9), 3, 3); s * crossprod(A) + diag(3) }
  mats <- c(replicate(6, mk(), simplify = FALSE), list(mk(50)))  # last is outlier
  w <- rep(1, 7)
  robust <- frechet_mean(mats, w, robust = TRUE)
  plain  <- frechet_mean(mats, w, robust = FALSE)
  # robust mean should be closer to the inlier mean than the plain mean
  inlier <- frechet_mean(mats[1:6], rep(1, 6), robust = FALSE)
  d_rob <- norm(spd_logm(robust) - spd_logm(inlier), "F")
  d_pln <- norm(spd_logm(plain)  - spd_logm(inlier), "F")
  expect_lt(d_rob, d_pln)
})
