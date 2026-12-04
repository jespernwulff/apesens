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

test_that("apesens_aie() is removed and says what to use instead", {
  ## The benchmark-calibrated what-if range of versions 0.7.0 to 0.9.3 was
  ## removed in 1.0.0. The name stays and stops, whatever it is given.
  expect_error(apesens_aie(), "was removed in version 1.0.0")
  expect_error(apesens_aie(1, c("a", "b"), "w", k = 1,
                           mode = "structural_range"), "aie_glm_2way_cc")
  expect_error(apesens_aie(), "apesens_aie_sbi")
  ## its bootstrap, its envelope helper and its methods went with it
  ns <- asNamespace("apesens")
  for (nm in c("bootstrap_apesens_aie", "bootstrap_aie_envelope",
               "print.apesens_aie_result", "summary.apesens_aie_result",
               ".aie_closed_form_setup", ".aie_closed_form_cell")) {
    expect_false(exists(nm, envir = ns, inherits = FALSE), info = nm)
  }
  expect_false(any(c("bootstrap_apesens_aie", "bootstrap_aie_envelope") %in%
                     getNamespaceExports("apesens")))
})
