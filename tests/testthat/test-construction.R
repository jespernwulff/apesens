## test-construction.R
## Orthogonal basis construction: orthogonality, partial-R^2 targeting,
## and the v0.1.2 RNG-state regression bug fix.

test_that("build_orthogonal_basis gives mutually orthogonal unit-var vectors", {
  set.seed(1)
  n <- 400
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.3 * U + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  b <- build_orthogonal_basis(Y_tilde, T_, X_design, seed = 1L)

  expect_equal(mean(b$z_T), 0, tolerance = 1e-12)
  expect_equal(mean(b$z_T^2), 1, tolerance = 1e-12)
  expect_equal(mean(b$z_Y * b$z_T) / 1, 0, tolerance = 1e-12)
  expect_equal(mean(b$z_0 * b$z_T) / 1, 0, tolerance = 1e-12)
  expect_equal(mean(b$z_0 * b$z_Y) / 1, 0, tolerance = 1e-12)
})

test_that("construct_U has Var(U)=1 in sample, and targets partial R^2_T(U|X)=a", {
  set.seed(2)
  n <- 1000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.3 * U + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis <- build_orthogonal_basis(Y_tilde, T_, X_design, seed = 1L)

  a <- 0.25; b <- 0.10
  Uc <- construct_U(basis, a = a, b = b, s_T = 1L, s_Y = 1L)
  expect_equal(mean(Uc^2), 1, tolerance = 1e-10)

  ## Achieved R^2_T(U|X) should equal a (treatment side is exact by construction).
  var_T_X  <- var(apesens:::.residualize(T_, X_design))
  var_T_XU <- var(apesens:::.residualize(T_, cbind(X_design, Uc)))
  achieved_a <- 1 - var_T_XU / var_T_X
  expect_equal(achieved_a, a, tolerance = 1e-6)
})

test_that("build_orthogonal_basis does NOT pollute global RNG (v0.1.2 bug fix)", {
  set.seed(99)
  pre_draw <- rnorm(5)

  set.seed(99); rnorm(5)             ## same first draw as pre_draw
  n <- 100
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  Y_tilde <- pseudo_latent_outcome(fit_naive_probit(Y, T_, X_design), Y)

  ## Capture global RNG state BEFORE basis build
  state_before <- get(".Random.seed", envir = .GlobalEnv)
  invisible(build_orthogonal_basis(Y_tilde, T_, X_design, seed = 42L))
  state_after <- get(".Random.seed", envir = .GlobalEnv)
  expect_identical(state_before, state_after)
})
