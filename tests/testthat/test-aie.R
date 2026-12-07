test_that("aie_glm_2way_cc returns the right structure on a probit fit", {
  set.seed(1)
  n <- 2000
  X1 <- rnorm(n)
  X2 <- rnorm(n)
  W  <- rnorm(n)
  eta <- -0.2 + 0.4 * X1 + 0.5 * X2 + 0.3 * X1 * X2 + 0.5 * W
  Y <- as.integer(eta + rnorm(n) > 0)
  df <- data.frame(Y = Y, X1 = X1, X2 = X2, W = W)
  fit <- glm(Y ~ X1 * X2 + W, family = binomial("probit"), data = df)
  out <- aie_glm_2way_cc(fit, "X1", "X2")
  expect_true(all(c("aie", "se", "t", "gradient", "h") %in% names(out)))
  expect_true(is.finite(out$aie))
  expect_true(out$se > 0)
  expect_true(is.finite(out$t))
  # AIE on this DGP should be positive (positive interaction coefficient).
  expect_gt(out$aie, 0)
})
