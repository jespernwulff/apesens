## test-utils.R
## Low-level helpers: residualization, standardization, binary detection.

test_that(".standardize gives unit-variance, zero-mean output", {
  v <- rnorm(500, mean = 3, sd = 7)
  z <- apesens:::.standardize(v)
  expect_equal(mean(z), 0, tolerance = 1e-12)
  expect_equal(mean(z^2), 1, tolerance = 1e-12)
})

test_that(".residualize on X gives output orthogonal to X", {
  set.seed(1)
  n <- 200
  X <- cbind(1, rnorm(n), rnorm(n))
  y <- 2 * X[, 2] - 3 * X[, 3] + rnorm(n)
  r <- apesens:::.residualize(y, X)
  expect_equal(as.numeric(crossprod(X, r)), rep(0, ncol(X)),
               tolerance = 1e-10)
})

test_that("Binary T detection works on edge cases", {
  expect_true(apesens:::.is_binary_T(c(0L, 1L, 1L, 0L, 1L)))
  expect_true(apesens:::.is_binary_T(c(0, 1, 1, 0, 1)))  ## numeric 0/1
  expect_false(apesens:::.is_binary_T(c(0.5, 0, 1, 0)))  ## not pure 0/1
  expect_false(apesens:::.is_binary_T(c(0, 0, 0, 0)))    ## only one value
  expect_false(apesens:::.is_binary_T(rnorm(100)))       ## continuous
})
