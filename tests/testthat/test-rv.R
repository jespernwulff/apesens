## test-rv.R
## apesens_rv() — benchmark-free robustness value.

test_that("apesens_rv returns finite RV_q on a confounded DGP", {
  set.seed(50)
  n <- 2000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.5 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

  rv <- apesens_rv(fit, "T_")
  expect_s3_class(rv, "apesens_rv_result")
  expect_true(is.finite(rv$rv_q))
  expect_gt(rv$rv_q, 0)
  expect_lt(rv$rv_q, 1)
  expect_true(is.finite(rv$rv_qa))
  ## RV_qa should be <= RV_q (signif lost before point reaches zero)
  expect_lte(rv$rv_qa, rv$rv_q + 1e-6)
})

test_that("apesens_rv supports binary T (v0.6.1)", {
  set.seed(51)
  n <- 1000
  X1 <- rnorm(n)
  Tbin <- rbinom(n, 1, plogis(X1))
  Y <- rbinom(n, 1, plogis(0.5 * Tbin + 0.5 * X1))
  df <- data.frame(Y = Y, T_ = Tbin, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
  rv <- apesens_rv(fit, "T_", n_grid = 8)
  expect_s3_class(rv, "apesens_rv_result")
  expect_equal(rv$treatment_type, "binary")
  expect_true(is.finite(rv$rv_q) || is.na(rv$rv_q))
})

test_that("apesens_rv_sim runs on binary T and returns sensible output", {
  set.seed(60)
  n <- 1500
  X1 <- rnorm(n)
  T_lat <- 0.5 * X1 + rnorm(n)
  T_ <- as.integer(T_lat > 0)
  Y <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
  ## v0.9.0: deprecated; forwards to apesens_rv().
  expect_warning(rv <- apesens_rv_sim(fit, "T_", n_grid = 6,
                                      inversion_n_sim = 5000L), "deprecated")
  expect_s3_class(rv, "apesens_rv_result")
  expect_equal(rv$treatment_type, "binary")
  expect_equal(rv$method, "biprobit_fixed_r")
  expect_true(nrow(rv$grid) == 6L)
  expect_true(all(diff(rv$grid$ape) <= 0.001))
})

test_that("apesens_rv_sim errors on continuous T", {
  set.seed(61)
  n <- 500
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
  expect_error(suppressWarnings(apesens_rv_sim(fit, "T_")), "binary T only")
})

test_that("apesens_rv grid contains worst-case APE that decreases monotonically", {
  set.seed(52)
  n <- 2000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.4 * X1 + 0.4 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.5 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
  rv <- apesens_rv(fit, "T_", n_grid = 15)
  ## Worst-case APE should be monotonically non-increasing in r (with
  ## direction = +1, since naive ape is positive).
  expect_true(all(diff(rv$grid$ape) <= 1e-6))
})
