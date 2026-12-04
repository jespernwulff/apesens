## test-ape-formulas.R
## APE-formula correctness: continuous derivative vs binary discrete change.

test_that("ape_continuous returns beta_T * mean(phi(eta))", {
  set.seed(42)
  n <- 500
  T_ <- rnorm(n)
  X_design <- cbind(`(Intercept)` = 1, X1 = rnorm(n))
  U <- rnorm(n)
  beta_T <- 0.5; gamma <- c(`(Intercept)` = 0, X1 = 0.7); delta <- 0.3
  ape <- ape_continuous(beta_T, gamma, delta, T_, X_design, U)
  eta <- beta_T * T_ + X_design %*% gamma + delta * U
  expect_equal(ape, mean(beta_T * dnorm(eta)), tolerance = 1e-12)
})

test_that("ape_binary returns mean(Phi(beta+base) - Phi(base))", {
  set.seed(42)
  n <- 500
  T_ <- sample(0:1, n, replace = TRUE)
  X_design <- cbind(`(Intercept)` = 1, X1 = rnorm(n))
  U <- rnorm(n)
  beta_T <- 0.5; gamma <- c(`(Intercept)` = 0, X1 = 0.7); delta <- 0.3
  ape <- ape_binary(beta_T, gamma, delta, T_, X_design, U)
  base <- as.numeric(X_design %*% gamma) + delta * U
  expected <- mean(pnorm(beta_T + base) - pnorm(base))
  expect_equal(ape, expected, tolerance = 1e-12)
})

test_that("ape_delta_method_se auto-detects binary T and uses discrete change", {
  set.seed(1)
  n <- 1000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- sample(0:1, n, replace = TRUE)
  Y <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  fit <- fit_naive_probit(Y, T_, X_design)
  info <- ape_delta_method_se(fit, T_, X_design)
  expect_identical(info$treatment_type, "binary")

  ## Forcing continuous on the same binary data should give a different APE
  ## (the continuous formula multiplies by T values, not by 1).
  info_cont <- ape_delta_method_se(fit, T_, X_design,
                                    treatment_type = "continuous")
  expect_false(isTRUE(all.equal(info$ape, info_cont$ape)))
})
