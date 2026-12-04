## Regression test (v0.8.0): binary_structural_simulation()
## called directly on a USER fit whose treatment column is not named "T_".
## Pre-v0.8.0 the binary inversion hardcoded coef(naive_fit)[["T_"]] and
## errored with "subscript out of bounds" on such fits (every cell NA in
## a simulation block of the accompanying paper).

test_that("binary_structural_simulation works on a user fit with treatment named 'T'", {
  set.seed(123)
  n <- 1500
  X1 <- rnorm(n)
  U <- rnorm(n)
  T_ <- as.integer(0.5 * X1 + 0.5 * U + rnorm(n) > 0)
  Y <- as.integer(-0.2 + 0.5 * T_ + 0.5 * X1 + 0.5 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T = T_, X1 = X1)
  fit <- glm(Y ~ T + X1, family = binomial("probit"), data = df)
  res <- suppressWarnings(
    binary_structural_simulation(fit, treatment = "T", benchmark = "X1",
                                 cor_XU_grid = c(0, 0.2), k = 1,
                                 inversion_n_sim = 4000L))
  expect_true(is.data.frame(res))
  expect_true(any(res$status == "ok"))
  ok <- res[res$status == "ok", ]
  expect_true(all(is.finite(ok$ape)))
  ## implied APEs live on the probability scale
  expect_true(all(abs(ok$ape) < 1))
})
