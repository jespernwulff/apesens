## test-recovery.R
## Validation battery as regression tests. Fast versions (n = 2000) of the
## bigger development simulations.

test_that("Wooldridge sanity: APE stable at a=0 for continuous T", {
  set.seed(7)
  n <- 2000
  X1 <- rnorm(n); U <- rnorm(n)
  ## T independent of U given X (Wooldridge case)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.8 * U + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  ape_naive <- ape_delta_method_se(naive_fit, T_, X_design)$ape

  sens <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                            r2_T_grid = c(0),
                            r2_Y_ach_grid = c(0, 0.2, 0.4, 0.6),
                            signs = list(c(1L, 1L)))
  ## At a=0, APE should be approximately stable across b in the Wooldridge
  ## case. Spread should be small relative to the APE magnitude.
  ape_range <- diff(range(sens$ape))
  expect_lt(ape_range, 0.05 * abs(ape_naive) + 0.02)
})

test_that("DGP 2 recovery: APE within MC tolerance at true (R^2_T, R^2_Y, sign)", {
  set.seed(13)
  n <- 3000
  X1 <- rnorm(n); U <- rnorm(n)
  pi_X <- 0.5; pi_U <- 0.4
  T_ <- pi_X * X1 + pi_U * U + rnorm(n)
  beta_T <- 0.5
  gamma_vec <- c(`(Intercept)` = -0.2, X1 = 0.7)
  delta <- 0.8
  Y_latent <- beta_T * T_ + gamma_vec[["(Intercept)"]] +
              gamma_vec[["X1"]] * X1 + delta * U + rnorm(n)
  Y <- as.integer(Y_latent > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  naive_fit <- fit_naive_probit(Y, T_, X_design)

  ape_true <- ape_continuous(beta_T, gamma_vec, delta, T_, X_design, U)

  ## True sensitivity parameters from the actual DGP
  var_T_X  <- var(apesens:::.residualize(T_, X_design))
  var_T_XU <- var(apesens:::.residualize(T_, cbind(X_design, U)))
  R2_T_true <- 1 - var_T_XU / var_T_X
  var_U_TX <- var(apesens:::.residualize(U, cbind(X_design, T_)))
  R2_Y_true <- delta^2 * var_U_TX / (delta^2 * var_U_TX + 1)

  sens <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                            r2_T_grid = c(R2_T_true),
                            r2_Y_ach_grid = c(R2_Y_true),
                            signs = list(c(1L, 1L)))
  expect_equal(sens$ape[1], ape_true, tolerance = 0.05)  # within 5%
})

test_that("Structural-identity recovery (continuous T, X⊥U): APE within MC tolerance", {
  set.seed(20)
  n <- 5000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.7 * X1 + 0.7 * U + rnorm(n)
  beta_T <- 0.5; gamma <- 0.7; intercept <- -0.2
  Y_latent <- beta_T * T_ + intercept + gamma * X1 + gamma * U + rnorm(n)
  Y <- as.integer(Y_latent > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  naive_fit <- fit_naive_probit(Y, T_, X_design)

  ape_true <- ape_continuous(beta_T,
                              c(`(Intercept)` = intercept, X1 = gamma),
                              gamma, T_, X_design, U)

  tgt <- implied_structural_identity_targets("X1", Y, T_, X_design,
                                              naive_fit = naive_fit,
                                              cor_XU = 0)
  expect_identical(tgt$status, "ok")
  ## Tolerance: 0.20 absolute on gamma (within ~30% relative on truth 0.7).
  ## Tighter tolerance occasionally fails due to MC noise on the construction.
  expect_equal(tgt$gamma_struct, gamma, tolerance = 0.20)

  sw <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                          r2_T_grid = c(tgt$r2_T),
                          r2_Y_ach_grid = c(tgt$r2_Y),
                          signs = list(c(1L, 1L)))
  ## APE recovery: 15% absolute tolerance.
  expect_equal(sw$ape[1], ape_true, tolerance = 0.15)
})

test_that("Binary T structural simulation recovers true APE within ~10%", {
  set.seed(20260516)
  n <- 3000
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- as.integer(0.7 * X1 + 0.7 * U + rnorm(n) > 0)
  Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"),
              data = data.frame(Y = Y, T_ = T_, X1 = X1))

  ape_true <- ape_binary(0.5, c(`(Intercept)` = -0.2, X1 = 0.7), 0.7,
                          T_, X_design, U)

  res <- suppressWarnings(binary_structural_simulation(fit, "T_", "X1",
                                       cor_XU_grid = c(0),
                                       k = c(1),
                                       inversion_n_sim = 10000L))
  ape_recovered <- res$ape[res$s_T == 1 & res$s_Y == 1]
  expect_equal(ape_recovered, ape_true, tolerance = 0.10)
})
