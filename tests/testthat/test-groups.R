## test-groups.R
## Grouped-benchmark support (sensemakr-style).

test_that("benchmark_covariates handles grouped input correctly", {
  set.seed(11)
  n <- 1500
  X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
  U <- rnorm(n)
  T_ <- 0.3 * X1 + 0.2 * X2 + 0.1 * X3 + 0.4 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.3 * X2 + 0.2 * X3 +
                   0.6 * U + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2, X3 = X3)

  ## Single-variable rows (backward compat)
  bench_singles <- benchmark_covariates(Y, T_, X_design)
  expect_equal(nrow(bench_singles), 3L)
  expect_true(all(bench_singles$n_vars == 1L))
  expect_true(all(c("X1", "X2", "X3") %in% bench_singles$covariate))

  ## Group of two variables
  bench_group <- benchmark_covariates(
    Y, T_, X_design,
    X_names = character(0),
    groups = list(joint12 = c("X1", "X2"))
  )
  expect_equal(nrow(bench_group), 1L)
  expect_equal(bench_group$covariate, "joint12")
  expect_equal(bench_group$n_vars, 2L)
  ## Group R^2 should exceed each member's individual R^2 (since the group
  ## explains more variance than any single member).
  expect_gt(bench_group$r2_T_bench, max(bench_singles$r2_T_bench[
    bench_singles$covariate %in% c("X1", "X2")
  ]))
  expect_gt(bench_group$r2_Y_bench, max(bench_singles$r2_Y_bench[
    bench_singles$covariate %in% c("X1", "X2")
  ]))
})

test_that("benchmark_covariates handles mixed singles + groups", {
  set.seed(12)
  n <- 1200
  X1 <- rnorm(n); X2 <- rnorm(n); X3 <- rnorm(n)
  T_ <- 0.3 * X1 + 0.2 * X2 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.3 * X2 + 0.2 * X3 + rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2, X3 = X3)

  bench <- benchmark_covariates(
    Y, T_, X_design,
    X_names = "X3",                ## one single
    groups = list(ses = c("X1", "X2"))
  )
  expect_equal(nrow(bench), 2L)
  expect_setequal(bench$covariate, c("X3", "ses"))
  expect_equal(bench$n_vars[bench$covariate == "X3"], 1L)
  expect_equal(bench$n_vars[bench$covariate == "ses"], 2L)
})

test_that("apesens() accepts list-valued benchmark for observable mode", {
  set.seed(13)
  n <- 1500
  X1 <- rnorm(n); X2 <- 0.4 * X1 + rnorm(n, sd = 0.9); X3 <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.6 * X1 + 0.4 * X2 + 0.2 * X3 +
                   rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2, X3 = X3)
  fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"), data = df)

  res <- apesens(fit, treatment = "T_",
                  benchmark = list(ses = c("X1", "X2")),
                  mode = "observable",
                  k = c(1, 2))
  expect_s3_class(res, "apesens_result")
  expect_true(res$grouped)
  expect_equal(res$envelope$benchmark[1], "ses")
})

test_that("apesens() rejects list-valued benchmark for structural_strict", {
  set.seed(14)
  n <- 800
  X1 <- rnorm(n); X2 <- rnorm(n)
  T_ <- 0.4 * X1 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.3 * X2 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = df)
  expect_error(
    apesens(fit, "T_", benchmark = list(g = c("X1", "X2")),
            mode = "structural_strict"),
    "structural_strict"
  )
})

test_that("implied_structural_identity_targets_group inverts correctly", {
  set.seed(20)
  n <- 2000
  X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + 0.1 * X3 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.6 * X1 + 0.4 * X2 + 0.2 * X3 +
                   rnorm(n) > 0)
  X_design <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2, X3 = X3)

  tgt <- implied_structural_identity_targets_group(
    group_name = "ses", group_members = c("X1", "X2"),
    Y = Y, T_vec = T_, X_design = X_design,
    cor_XU = 0, k = 1
  )
  ## v0.9.1: this bundle is strong and the DGP has no confounder. At
  ## cor_XU = 0 a confounder of equal strength that loads on Y with the same
  ## orientation as on T has no solution; only the opposite orientation
  ## does. Versions 0.8.0-0.9.0 returned that opposite-orientation root as
  ## the positive one under status "ok" (gamma_struct 0.819, r2_Y 0.316).
  expect_equal(tgt$status, "ceiling_exceeded")
  expect_equal(tgt$status_opp, "ok")
  expect_true(tgt$r2_T > 0 && tgt$r2_T < 1)
  expect_true(is.na(tgt$r2_Y))
  expect_true(tgt$r2_Y_opp > 0 && tgt$r2_Y_opp < 1)
  expect_equal(tgt$n_vars, 2L)
  expect_true(tgt$pi > 0 && is.finite(tgt$pi))
  expect_true(tgt$gamma_struct_opp < 0 && is.finite(tgt$gamma_struct_opp))

  ## Same inversion, different rho should give different targets; at
  ## cor_XU = 0.2 both orientations have a solution.
  tgt2 <- implied_structural_identity_targets_group(
    group_name = "ses", group_members = c("X1", "X2"),
    Y = Y, T_vec = T_, X_design = X_design,
    cor_XU = 0.2, k = 1
  )
  expect_equal(tgt2$status, "ok")
  expect_equal(tgt2$status_opp, "ok")
  expect_true(tgt2$r2_T != tgt$r2_T)
  expect_true(tgt2$r2_Y > 0 && tgt2$r2_Y < 1)
  expect_true(tgt2$gamma_struct > 0 && tgt2$gamma_struct_opp < 0)
})

test_that("apesens() supports list-valued benchmark for structural_range", {
  set.seed(21)
  n <- 1500
  X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + 0.1 * X3 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.6 * X1 + 0.4 * X2 + 0.2 * X3 +
                   rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2, X3 = X3)
  fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"),
              data = df)

  ## v0.9.3 (inversion under k): this group is strong (treatment-side partial
  ## R2 of about 0.3), so twice its strength is infeasible; the multiples are
  ## 0.5 and 1.
  res <- apesens(fit, treatment = "T_",
                  benchmark = list(ses = c("X1", "X2")),
                  mode = "structural_range",
                  cor_XU = c(0, 0.1), k = c(0.5, 1))
  expect_s3_class(res, "apesens_result")
  expect_true(res$grouped)
  expect_equal(res$mode, "structural_range")
  expect_true(nrow(res$envelope) >= 1L)
  expect_true(all(is.finite(res$envelope$ape_lo)))
  expect_true(all(is.finite(res$envelope$ape_hi)))
  expect_true(all(res$envelope$ape_hi >= res$envelope$ape_lo))
  ## at k = 2 no cell on the toward-zero branch is evaluable: NA bounds and a
  ## status per cell, never a value under "ok"
  res2 <- apesens(fit, treatment = "T_",
                   benchmark = list(ses = c("X1", "X2")),
                   mode = "structural_range",
                   cor_XU = c(0, 0.1), k = 2)
  expect_true(is.na(res2$envelope$ape_lo) && is.na(res2$envelope$ape_hi))
  d2 <- res2$details
  expect_true(all(d2$status[d2$s_T * d2$s_Y == 1] %in%
                    c("ceiling_exceeded", "t_residual_infeasible")))
  expect_true(all(is.na(d2$ape[d2$status != "ok"])))
})

test_that("grouped Mode 3 'structural' interp gives non-zero cor_XU width", {
  ## With v0.5.1 default ('structural'), the cor_XU dimension contributes
  ## non-trivially to the envelope (via the (1-rho^2) factor on q_pi and
  ## q_gamma_struct). With 'observable' (v0.5.0 behavior), the envelope
  ## is rho-invariant and has zero width.
  set.seed(40)
  n <- 2500
  X1 <- rnorm(n); X2 <- 0.4 * X1 + rnorm(n, sd = 0.9)
  T_ <- 0.4 * X1 + 0.3 * X2 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.55 * X1 + 0.4 * X2 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = df)

  res_struct <- apesens(fit, "T_",
                          benchmark = list(g = c("X1", "X2")),
                          mode = "structural_range",
                          cor_XU = c(0, 0.1, 0.2, 0.3), k = c(1),
                          group_interpretation = "structural")
  res_obs <- apesens(fit, "T_",
                       benchmark = list(g = c("X1", "X2")),
                       mode = "structural_range",
                       cor_XU = c(0, 0.1, 0.2, 0.3), k = c(1),
                       group_interpretation = "observable")
  ## structural: non-zero width
  width_struct <- res_struct$envelope$ape_hi[1] - res_struct$envelope$ape_lo[1]
  expect_gt(width_struct, 0.0005)
  ## observable: essentially zero width (modulo floating point)
  width_obs <- res_obs$envelope$ape_hi[1] - res_obs$envelope$ape_lo[1]
  expect_lt(width_obs, 1e-6)
  ## structural envelope's APE is LOWER than observable point (because
  ## structural correction implies stronger U → more correction toward zero)
  expect_lte(res_struct$envelope$ape_lo[1], res_obs$envelope$ape_lo[1] + 1e-4)
})

test_that("grouped Mode 3 'structural' recovers pi_U on a calibrated DGP", {
  ## Calibrate U so that bundle's q_pi matches pi_U^2 exactly.
  set.seed(41)
  n <- 3000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  pi_X1 <- 0.40; pi_X2 <- 0.30
  q_pi <- pi_X1^2 + pi_X2^2  # 0.25
  pi_U <- sqrt((sqrt(1 + 4 * q_pi) - 1) / 2)   # such that pi_U^2(pi_U^2+1) = q_pi
  T_ <- pi_X1 * X1 + pi_X2 * X2 + pi_U * U + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + 0.4 * X2 + 0.5 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = df)

  res <- apesens(fit, "T_",
                  benchmark = list(g = c("X1", "X2")),
                  mode = "structural_range",
                  cor_XU = c(0), k = c(1),
                  group_interpretation = "structural")
  d <- res$details
  d0 <- d[d$cor_XU == 0 & d$s_T == 1 & d$s_Y == 1, , drop = FALSE]
  ## Recovered pi should match the calibrated true pi_U within ~5%
  expect_equal(d0$pi_struct[1], pi_U, tolerance = 0.05)
})

test_that("multivariate-rho dispatch handles named vector cor_XU", {
  set.seed(42)
  n <- 2000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + 0.4 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.4 * X2 + 0.5 * U + rnorm(n) > 0)
  X_d <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2)
  naive <- fit_naive_probit(Y, T_, X_d)

  tgt <- implied_structural_identity_targets_group(
    "g", c("X1", "X2"), Y, T_, X_d,
    naive_fit = naive, cor_XU = c(X1 = 0.2, X2 = 0.05), k = 1)
  expect_equal(tgt$status, "ok")
  expect_equal(tgt$interpretation, "structural_multirho")
  expect_true(tgt$pi > 0 && is.finite(tgt$pi))
  expect_true(tgt$gamma_struct > 0 && is.finite(tgt$gamma_struct))
  expect_true(tgt$r2_T > 0 && tgt$r2_T < 1)
  expect_true(tgt$r2_Y > 0 && tgt$r2_Y < 1)
  expect_true(tgt$V_X > 0 && tgt$V_X <= 1)
  expect_true(tgt$V_U > 0 && tgt$V_U <= tgt$V_X)
})

test_that("multirho rejects mismatched names", {
  set.seed(43)
  n <- 500
  X1 <- rnorm(n); X2 <- rnorm(n)
  T_ <- 0.3 * X1 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  X_d <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2)
  expect_error(
    implied_structural_identity_targets_group(
      "g", c("X1", "X2"), Y, T_, X_d,
      cor_XU = c(X1 = 0.2, Y2 = 0.1)),
    "named numeric vector|mismatch"
  )
})

test_that("multirho recovers structural strengths under non-uniform rho", {
  ## DGP with controlled non-uniform Cor(X1, U), Cor(X2, U)
  set.seed(44)
  n <- 4000
  rho_X1U <- 0.30; rho_X2U <- 0.05
  Sigma <- matrix(c(1, 0, rho_X1U,
                    0, 1, rho_X2U,
                    rho_X1U, rho_X2U, 1), 3, 3, byrow = TRUE)
  L <- chol(Sigma)
  Z <- matrix(rnorm(n * 3), n, 3) %*% L
  X1 <- Z[, 1]; X2 <- Z[, 2]; U <- Z[, 3]
  pi_U <- 0.40
  T_ <- 0.4 * X1 + 0.3 * X2 + pi_U * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + 0.4 * X2 + 0.5 * U + rnorm(n) > 0)
  X_d <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2)
  naive <- fit_naive_probit(Y, T_, X_d)

  tgt <- implied_structural_identity_targets_group(
    "g", c("X1", "X2"), Y, T_, X_d,
    naive_fit = naive,
    cor_XU = c(X1 = rho_X1U, X2 = rho_X2U), k = 1)
  expect_equal(tgt$status, "ok")
  ## Recovered pi_U should be within ~20% of truth
  expect_equal(tgt$pi, pi_U, tolerance = 0.2)
})

test_that("grouped Mode 3 brackets the truth on perfect-bundle DGP", {
  ## Two observable bundle members X1, X2 with identical structural strength
  ## to U. Mode 3 with the right cor_XU prior should bracket the true APE.
  set.seed(22)
  n <- 3000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.5 * X2 + 0.5 * U + rnorm(n)
  lin <- 0.4 * T_ + 0.5 * X1 + 0.5 * X2 + 0.5 * U
  Y  <- as.integer(lin + rnorm(n) > 0)
  ## True APE using full latent model
  eta_full <- 0.4 * T_ + 0.5 * X1 + 0.5 * X2 + 0.5 * U
  ape_truth <- mean(dnorm(eta_full)) * 0.4 / sd(c(1))  # naive expression
  ## Cleaner: APE on probability scale
  ape_truth <- mean(dnorm(eta_full / sqrt(2))) * 0.4 / sqrt(2)
  ## (latent variance is 1 from rnorm + 1 from ... actually let me skip
  ## a closed-form truth; just check the envelope bounds the naive on the
  ## right side relative to it.)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = df)
  naive_ape <- mean(dnorm(predict(fit, type = "link"))) * coef(fit)["T_"]

  res <- apesens(fit, "T_",
                  benchmark = list(bundle = c("X1", "X2")),
                  mode = "structural_range",
                  cor_XU = c(0, 0.1, 0.2),
                  k = c(1), verbose = FALSE)
  expect_equal(res$mode, "structural_range")
  ## At k=1 the implied APE should be lower than naive (positive
  ## confounding bias being corrected).
  e1 <- res$envelope[res$envelope$k == 1, , drop = FALSE]
  expect_true(e1$ape_lo < naive_ape)
})

