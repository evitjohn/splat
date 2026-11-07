test_that("pois_nnls matches glm(poisson, identity link) when the unconstrained solution is positive", {
  set.seed(1); n <- 2000
  A <- runif(n, 5, 60); isx <- rep(c(TRUE, FALSE), length.out = n)
  X <- cbind(A * isx, A * !isx); mu <- X %*% c(0.04, 0.52); y <- rpois(n, mu)
  f <- pois_nnls(X, y)
  g <- suppressWarnings(glm(y ~ 0 + X, family = poisson(link = "identity"), start = c(0.04, 0.52)))
  expect_equal(unname(f$coef), unname(coef(g)), tolerance = 1e-4)
})

test_that("pois_nnls clips a negative coefficient to zero", {
  set.seed(2); n <- 4000; A <- runif(n, 5, 60); w <- runif(n, 0, 20)
  y <- rpois(n, 0.5 * A - 0.1 * w)         # unconstrained solution has a negative w coefficient
  g <- suppressWarnings(glm(y ~ 0 + A + w, family = poisson(link = "identity"), start = c(0.5, -0.1)))
  expect_lt(coef(g)[2], 0)
  f <- pois_nnls(cbind(A, w), y)
  expect_equal(f$coef[2], 0)
  expect_gt(f$coef[1], 0.4)
})
