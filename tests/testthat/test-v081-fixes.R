## test-v081-fixes.R — regression guards for the v0.8.1 fixes.
##
## (1) apesens_rv_sim promise-serialization footgun: with n_cores > 1 the
##     grid closure is shipped to PSOCK workers together with its
##     enclosing frame; before v0.8.1 the formals first touched inside
##     the closure (inversion_n_sim, sim_seed, signs) were still
##     UNFORCED promises at serialization time, so calling the function
##     with expression arguments referencing caller-local objects
##     crashed on the workers with "object '...' not found".
##     Found while building a simulation for the accompanying paper (2026-07-03).
## (2) benchmark_structural() is formally deprecated.

## v0.9.0: apesens_rv_sim() forwards to apesens_rv(); these guards now
## exercise the retained implementation, .apesens_rv_sim_legacy().
test_that("apesens_rv_sim (legacy) accepts expression args under n_cores > 1", {
  skip_on_cran()
  set.seed(881)
  n <- 600
  X1 <- rnorm(n)
  U  <- 0.5 * X1 + sqrt(1 - 0.25) * rnorm(n)
  T_ <- as.integer(0.6 * X1 + 0.6 * U + rnorm(n) > 0)
  Y  <- as.integer(-0.2 + 0.5 * T_ + 0.5 * X1 + 0.5 * U + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"))

  ## The pre-v0.8.1 failure mode: arguments supplied as expressions that
  ## only resolve in THIS environment. Workers must never re-evaluate
  ## them.
  local_cfg <- list(n_sim = 600L, seed = 7L, grid = 4L)
  expect_no_error({
    rv <- apesens:::.apesens_rv_sim_legacy(fit, "T_",
                         n_grid = local_cfg$grid,
                         inversion_n_sim = local_cfg$n_sim,
                         sim_seed = local_cfg$seed,
                         n_cores = 2L)
  })
  expect_true(is.finite(rv$rv_q) || is.na(rv$rv_q))
  expect_s3_class(rv, "apesens_rv_result")

  ## Serial run with identical (forced) arguments must agree exactly:
  rv_serial <- apesens:::.apesens_rv_sim_legacy(fit, "T_",
                              n_grid = local_cfg$grid,
                              inversion_n_sim = local_cfg$n_sim,
                              sim_seed = local_cfg$seed,
                              n_cores = 1L)
  expect_equal(rv$grid$ape, rv_serial$grid$ape, tolerance = 1e-12)
})

test_that("apesens_rv_sim (legacy) validates inversion_n_sim and signs", {
  set.seed(882)
  n <- 200
  X1 <- rnorm(n)
  T_ <- as.integer(0.5 * X1 + rnorm(n) > 0)
  Y  <- as.integer(0.4 * T_ + 0.4 * X1 + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"))
  expect_error(apesens:::.apesens_rv_sim_legacy(fit, "T_", inversion_n_sim = 10L),
               "inversion_n_sim")
  expect_error(apesens:::.apesens_rv_sim_legacy(fit, "T_", signs = list(c(2L, 1L))),
               "signs")
})

test_that("benchmark_structural() is deprecated", {
  set.seed(883)
  n <- 300
  X1 <- rnorm(n)
  T_ <- 0.6 * X1 + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + rnorm(n) > 0)
  fit <- fit_naive_probit(Y, T_, cbind(`(Intercept)` = 1, X1 = X1))
  expect_warning(
    try(benchmark_structural(Y, T_, cbind(`(Intercept)` = 1, X1 = X1),
                             fit, benchmarks = "X1", k = 1,
                             max_iter = 1), silent = TRUE),
    "deprecated")
})
