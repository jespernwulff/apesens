## Scale-invariance regression tests (v0.8.0).
##
## Guards against two defects found before version 0.8.0:
##   B1 — Mode 2/3 must be invariant to the benchmark's units.
##   B2 — Mode 2/3 must not assume Var(T | X, U) = 1.
##   B3 — grouped scalar-rho "structural" must agree with the
##        single-variable inversion on a single-member group.
##   B4 — .multirho_recover must be exact for correlated bundles.
## Every validation DGP before v0.8.0 satisfied the hidden unit-scale
## normalizations, which is why none of these had test coverage.

make_scale_dgp <- function(n = 4000, seed = 42, bench_sd = 1, t_err_sd = 1,
                           rho = 0.3) {
  set.seed(seed)
  Z <- rnorm(n); Xo <- rnorm(n)
  Xj <- bench_sd * Z
  U <- rho * Z + sqrt(1 - rho^2) * rnorm(n)
  T_ <- (0.7 / bench_sd) * Xj + 0.7 * U + t_err_sd * rnorm(n)
  Ys <- 0.5 * T_ + (0.7 / bench_sd) * Xj + 0.7 * U + 0.3 * Xo + rnorm(n)
  Y <- as.integer(Ys > 0)
  list(Y = Y, T_ = T_,
       X_design = cbind(`(Intercept)` = 1, Xj = Xj, Xo = Xo),
       rho = rho)
}

test_that("Mode 3 targets are invariant to the benchmark's units (B1)", {
  d1 <- make_scale_dgp(bench_sd = 1)
  nf1 <- fit_naive_probit(d1$Y, d1$T_, d1$X_design)
  ## Same data, benchmark column rescaled by 10 (pure units change).
  X2 <- d1$X_design
  X2[, "Xj"] <- 10 * X2[, "Xj"]
  nf2 <- fit_naive_probit(d1$Y, d1$T_, X2)
  t1 <- implied_structural_identity_targets("Xj", d1$Y, d1$T_, d1$X_design,
                                            naive_fit = nf1,
                                            cor_XU = 0.2, k = 1)
  t2 <- implied_structural_identity_targets("Xj", d1$Y, d1$T_, X2,
                                            naive_fit = nf2,
                                            cor_XU = 0.2, k = 1)
  expect_equal(t1$pi, t2$pi, tolerance = 1e-8)
  expect_equal(t1$gamma_struct, t2$gamma_struct, tolerance = 1e-6)
  expect_equal(t1$r2_T, t2$r2_T, tolerance = 1e-8)
  expect_equal(t1$r2_Y, t2$r2_Y, tolerance = 1e-6)
})

test_that("Mode 3 targets respect the observed Var(T | X) (B2)", {
  ## DGP with Var(T | X, U) = 4. The pre-v0.8.0 formulas assumed 1 and
  ## produced an r2_T target ~3x the truth here.
  d <- make_scale_dgp(n = 60000, seed = 7, t_err_sd = 2)
  nf <- fit_naive_probit(d$Y, d$T_, d$X_design)
  tg <- implied_structural_identity_targets("Xj", d$Y, d$T_, d$X_design,
                                            naive_fit = nf,
                                            cor_XU = d$rho, k = 1)
  vTX <- 0.49 * (1 - d$rho^2) + 4
  r2T_true <- 0.49 * (1 - d$rho^2) / vTX
  vUTX <- (1 - d$rho^2) * 4 / vTX
  r2Y_true <- 0.49 * vUTX / (0.49 * vUTX + 1)
  expect_equal(tg$r2_T, r2T_true, tolerance = 0.10 * r2T_true)
  expect_equal(tg$r2_Y, r2Y_true, tolerance = 0.15 * r2Y_true)
  expect_equal(abs(tg$gamma_struct), 0.7, tolerance = 0.08)
})

test_that("closed-form engine: benchmark rescale leaves the envelope identical", {
  d <- make_scale_dgp(seed = 11)
  X10 <- d$X_design
  X10[, "Xj"] <- 10 * X10[, "Xj"]
  nf1 <- fit_naive_probit(d$Y, d$T_, d$X_design)
  nf2 <- fit_naive_probit(d$Y, d$T_, X10)
  b1 <- benchmark_structural_range(d$Y, d$T_, d$X_design, nf1,
                                   benchmarks = "Xj",
                                   cor_XU_grid = c(0, 0.2), k = c(1, 2),
                                   signs = list(c(1L, 1L)),
                                   engine = "closed_form")
  b2 <- benchmark_structural_range(d$Y, d$T_, X10, nf2,
                                   benchmarks = "Xj",
                                   cor_XU_grid = c(0, 0.2), k = c(1, 2),
                                   signs = list(c(1L, 1L)),
                                   engine = "closed_form")
  expect_equal(b1$ape, b2$ape, tolerance = 1e-8)
})

test_that("closed-form engine: rescaling T scales the APE equivariantly", {
  d <- make_scale_dgp(seed = 13)
  nf1 <- fit_naive_probit(d$Y, d$T_, d$X_design)
  T5 <- 5 * d$T_
  nf5 <- fit_naive_probit(d$Y, T5, d$X_design)
  b1 <- benchmark_structural_range(d$Y, d$T_, d$X_design, nf1,
                                   benchmarks = "Xj", cor_XU_grid = 0.2,
                                   k = 1, signs = list(c(1L, 1L)),
                                   engine = "closed_form")
  b5 <- benchmark_structural_range(d$Y, T5, d$X_design, nf5,
                                   benchmarks = "Xj", cor_XU_grid = 0.2,
                                   k = 1, signs = list(c(1L, 1L)),
                                   engine = "closed_form")
  expect_equal(b1$ape, 5 * b5$ape, tolerance = 1e-8)
})

test_that("grouped scalar-rho structural == single-variable Mode 3 on a single-member group (B3)", {
  d <- make_scale_dgp(seed = 17)
  nf <- fit_naive_probit(d$Y, d$T_, d$X_design)
  tg_sv <- implied_structural_identity_targets("Xj", d$Y, d$T_, d$X_design,
                                               naive_fit = nf,
                                               cor_XU = 0.2, k = 1)
  tg_gr <- implied_structural_identity_targets_group(
    "g1", c("Xj"), d$Y, d$T_, d$X_design, naive_fit = nf,
    cor_XU = 0.2, k = 1, interpretation = "structural")
  expect_equal(tg_gr$pi, tg_sv$pi, tolerance = 1e-6)
  expect_equal(tg_gr$gamma_struct, abs(tg_sv$gamma_struct), tolerance = 1e-6)
  expect_equal(tg_gr$r2_T, tg_sv$r2_T, tolerance = 1e-6)
  expect_equal(tg_gr$r2_Y, tg_sv$r2_Y, tolerance = 1e-6)
})

test_that(".multirho_recover T-side is exact for correlated bundles (B4)", {
  SigT <- matrix(c(1, .5, .5, 1), 2, 2)
  rhov <- c(0.4, 0.1)
  pib <- c(0.5, 0.3)
  piU_true <- sqrt(as.numeric(t(pib) %*% SigT %*% pib))
  pi_OLS_pop <- as.numeric(pib + piU_true * solve(SigT, rhov))
  rec <- apesens:::.multirho_recover(pi_OLS = pi_OLS_pop,
                                     gamma_naive = c(0.2, 0.2),
                                     Sigma_T = SigT, rho_vec = rhov,
                                     s2_fixed = 1)
  expect_equal(rec$pi_U, piU_true, tolerance = 1e-9)
})

test_that(".multirho_recover Y-side recovers gamma_U under exact identity (B4)", {
  ## Population-style check with Sigma_T = I, moderate n.
  set.seed(881)
  n <- 80000
  X1 <- rnorm(n); X2 <- rnorm(n)
  rhov <- c(0.3, 0.1)
  U <- rhov[1] * X1 + rhov[2] * X2 + sqrt(1 - sum(rhov^2)) * rnorm(n)
  pib <- c(0.5, 0.4); piU <- sqrt(sum(pib^2))
  T_ <- pib[1] * X1 + pib[2] * X2 + piU * U + rnorm(n)
  gb <- c(0.6, 0.3); gU <- sqrt(sum(gb^2))   # identity in the Sigma_T space
  Y <- as.integer(0.4 * T_ + gb[1] * X1 + gb[2] * X2 + gU * U + rnorm(n) > 0)
  XD <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2)
  nf <- fit_naive_probit(Y, T_, XD)
  tg <- implied_structural_identity_targets_group(
    "g", c("X1", "X2"), Y, T_, XD, naive_fit = nf,
    cor_XU = stats::setNames(rhov, c("X1", "X2")), k = 1)
  expect_identical(tg$status, "ok")
  expect_equal(tg$pi, piU, tolerance = 0.04 * piU)
  expect_equal(tg$gamma_struct, gU, tolerance = 0.08 * gU)
})

test_that("engine='closed_form' and engine='construction' agree on the canonical DGP", {
  d <- make_scale_dgp(n = 6000, seed = 19)
  nf <- fit_naive_probit(d$Y, d$T_, d$X_design)
  bc <- benchmark_structural_range(d$Y, d$T_, d$X_design, nf,
                                   benchmarks = "Xj", cor_XU_grid = d$rho,
                                   k = 1, signs = list(c(1L, 1L)),
                                   engine = "construction")
  bf <- benchmark_structural_range(d$Y, d$T_, d$X_design, nf,
                                   benchmarks = "Xj", cor_XU_grid = d$rho,
                                   k = 1, signs = list(c(1L, 1L)),
                                   engine = "closed_form")
  expect_equal(bc$ape[1], bf$ape[1], tolerance = 0.15 * abs(bf$ape[1]))
  ## closed form reports the targets as achieved by definition
  expect_equal(bf$r2_T_ach[1], bf$r2_T_target[1], tolerance = 1e-12)
  expect_equal(bf$r2_Y_ach[1], bf$r2_Y_target[1], tolerance = 1e-12)
})

test_that("closed-form engine reduces to the naive APE at zero confounding", {
  d <- make_scale_dgp(n = 3000, seed = 23)
  nf <- fit_naive_probit(d$Y, d$T_, d$X_design)
  naive_ape <- ape_delta_method_se(nf, d$T_, d$X_design)$ape
  row <- apesens:::.eval_one_query_closed_form(0, 0, 1L, 1L,
                                               d$Y, d$T_, d$X_design,
                                               naive_fit = nf)
  expect_equal(row$ape, naive_ape, tolerance = 1e-10)
})
