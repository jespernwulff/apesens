## v0.8.3: grouped T-side root orientation (2026-11-06).

test_that(".multirho_recover takes the sign-aligned root for a single-member group", {
  ## pi_OLS = -1, rho = 1/2, Sigma = 1: roots -2/3 (aligned, = pi_OLS/(1+rho)) and 2.
  rec <- apesens:::.multirho_recover(pi_OLS = -1, gamma_naive = 0.1,
                                     Sigma_T = matrix(1, 1, 1), rho_vec = 0.5,
                                     var_T_resid = 2)
  expect_equal(rec$pi_U, -1 / 1.5, tolerance = 1e-12)
  ## positive loading: unchanged from pre-0.8.3 (nonnegative root)
  rec2 <- apesens:::.multirho_recover(pi_OLS = 1, gamma_naive = 0.1,
                                      Sigma_T = matrix(1, 1, 1), rho_vec = 0.5,
                                      var_T_resid = 2)
  expect_equal(rec2$pi_U, 1 / 1.5, tolerance = 1e-12)
  ## two-member bundle keeps the nonnegative root
  rec3 <- apesens:::.multirho_recover(pi_OLS = c(-0.5, 0.3), gamma_naive = c(0.1, 0.1),
                                      Sigma_T = diag(2), rho_vec = c(0.2, 0.2),
                                      var_T_resid = 2)
  expect_true(rec3$pi_U >= 0)
})

test_that("single-member group == single-variable inversion for either loading sign", {
  set.seed(87)
  n <- 20000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  n_compared <- 0L
  for (s in c(1, -1)) {
    T_vec <- s * 0.7 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n)
    Y <- as.integer(0.5 * T_vec + 0.4 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n) > 0)
    X_design <- cbind("(Intercept)" = 1, X1 = X1, X2 = X2)
    fit <- fit_naive_probit(Y, T_vec, X_design)
    for (rho in c(0, 0.3, -0.2)) {
      single <- implied_structural_identity_targets(
        "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = rho, k = 1,
        treatment_type = "continuous")
      grouped <- implied_structural_identity_targets_group(
        "g", "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = rho, k = 1,
        interpretation = "structural")
      expect_identical(grouped$status, single$status)
      if (identical(single$status, "ok")) {
        n_compared <- n_compared + 1L
        expect_equal(grouped$pi, single$pi, tolerance = 1e-6)
        expect_equal(grouped$r2_T, single$r2_T, tolerance = 1e-6)
        expect_equal(grouped$r2_Y, single$r2_Y, tolerance = 1e-6)
      }
    }
  }
  expect_true(n_compared >= 4L)
})
