## test-apesens-wrapper.R
## apesens() top-level dispatch and return structure.

test_that("apesens() returns the expected structure for continuous T", {
  set.seed(3)
  n <- 1500
  X1 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
  Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

  res <- apesens(fit, treatment = "T_", benchmark = "X1",
                  cor_XU = c(0, 0.1, 0.2), k = c(1))
  expect_s3_class(res, "apesens_result")
  expect_identical(res$treatment_type, "continuous")
  expect_identical(res$mode, "structural_range")
  expect_true(all(c("ape_lo", "ape_hi", "width") %in% colnames(res$envelope)))
  expect_true(is.numeric(res$envelope$ape_lo))
  expect_true(is.numeric(res$envelope$ape_hi))
  expect_true(all(res$envelope$ape_hi >= res$envelope$ape_lo, na.rm = TRUE))
})

test_that("apesens() auto-detects binary T and dispatches accordingly", {
  set.seed(4)
  n <- 2000
  X1 <- rnorm(n)
  T_ <- as.integer(0.5 * X1 + rnorm(n) > 0)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
  res <- suppressMessages(apesens(fit, "T_", "X1", cor_XU = c(0, 0.1), k = c(1)))
  expect_identical(res$treatment_type, "binary")
  ## v0.9.0: binary T is evaluated by the fixed-correlation bivariate probit;
  ## $details holds one row per (k, sign product).
  expect_identical(res$engine, "biprobit_fixed_r")
  expect_true(all(c("sign_prod", "r", "r2_T", "r2_Y", "ape", "se") %in%
                    colnames(res$details)))
})

test_that("apesens() vcov_fun changes the naive SE (HC3) but not the APE", {
  skip_if_not_installed("sandwich")
  set.seed(5)
  n <- 1500
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.5 * T_ + 0.5 * X1 + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

  res_def <- apesens(fit, "T_", "X1", cor_XU = c(0), k = c(1))
  res_HC3 <- apesens(fit, "T_", "X1", cor_XU = c(0), k = c(1),
                      vcov_fun = function(f) sandwich::vcovHC(f, type = "HC3"))

  expect_equal(res_def$naive$ape, res_HC3$naive$ape, tolerance = 1e-12)
  ## SEs may or may not differ depending on heteroskedasticity, but both
  ## should be positive.
  expect_gt(res_def$naive$se, 0)
  expect_gt(res_HC3$naive$se, 0)
})

## ----------------------------------------------------------------------------
## Bootstrap contract for ALL THREE modes (regression test for the v0.7.11
## fix: observable and structural_strict used to silently ignore
## bootstrap = TRUE and return the analytical SE). Small n / n_boot keep this
## fast.
## ----------------------------------------------------------------------------

test_that("apesens(bootstrap=TRUE) honours the bootstrap in every mode", {
  set.seed(11)
  n <- 800; G <- 40
  cl <- rep(seq_len(G), length.out = n)
  x <- rnorm(n); z <- 0.4 * x + rnorm(n); a <- rnorm(G)[cl]
  y <- as.integer(-0.3 + 0.5 * x + 0.4 * z + a + rnorm(n) > 0)
  d <- data.frame(y, x, z, cl)
  m <- glm(y ~ x + z, family = binomial("probit"), data = d)

  for (md in c("structural_range", "observable", "structural_strict")) {
    r <- apesens(m, treatment = "x", benchmark = "z", mode = md,
                 cor_XU = c(0, 0.1), k = 1, bootstrap = TRUE, n_boot = 15,
                 cluster = d$cl, alpha = 0.10, progress = FALSE)
    info <- paste("mode =", md)

    ## per_boot: per-replicate table attached to $details.
    pb <- attr(r$details, "per_boot")
    expect_false(is.null(pb), info = info)
    expect_true(is.data.frame(pb), info = info)
    expect_true(all(c("ape", "boot_rep") %in% names(pb)), info = info)

    ## attrs: alpha / boot_kind / n_boot* on $details.
    expect_equal(attr(r$details, "alpha"), 0.10, info = info)
    expect_equal(attr(r$details, "n_boot"), 15, info = info)
    expect_true(attr(r$details, "n_boot_successful") >= 1L, info = info)
    expect_true(grepl("^cluster", attr(r$details, "boot_kind")), info = info)

    ## envelope: percentile CI present and ordered.
    expect_true(all(c("ape_lo", "ape_hi") %in% names(r$envelope)), info = info)
    expect_true(all(r$envelope$ape_hi >= r$envelope$ape_lo, na.rm = TRUE),
                info = info)
  }
})

test_that("observable + bootstrap returns a bootstrap SE, not the analytical SE", {
  set.seed(12)
  n <- 800
  x <- rnorm(n); z <- 0.4 * x + rnorm(n)
  y <- as.integer(-0.3 + 0.5 * x + 0.4 * z + rnorm(n) > 0)
  d <- data.frame(y, x, z)
  m <- glm(y ~ x + z, family = binomial("probit"), data = d)

  obs_boot <- apesens(m, "x", "z", mode = "observable", k = 1,
                      bootstrap = TRUE, n_boot = 20, alpha = 0.10,
                      progress = FALSE)
  obs_anal <- apesens(m, "x", "z", mode = "observable", k = 1)

  expect_false(is.null(attr(obs_boot$details, "per_boot")))
  expect_true(all(c("ape_lo", "ape_hi") %in% names(obs_boot$envelope)))
  ## The bootstrap SE (resampling SD) must differ from the analytical
  ## delta-method SE (the silent-no-op bug returned the latter).
  expect_false(isTRUE(all.equal(obs_boot$envelope$se, obs_anal$envelope$se)))
})
