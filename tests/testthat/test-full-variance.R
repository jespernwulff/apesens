## v0.9.3: full delta-method variance (population APE).
## Coefficient part + estimated residual treatment variance + sample average.

.fv_data <- function(n = 1200, seed = 3) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rexp(n) - 1
  T_ <- 0.4 * X1 + 0.3 * X2 + rnorm(n)
  Y <- as.integer(0.5 * T_ + 0.4 * X1 - 0.3 * X2 + rnorm(n) > 0)
  D <- as.integer(0.3 * X1 + rnorm(n) > 0)
  YD <- as.integer(-0.2 + 0.5 * D + 0.4 * X1 - 0.3 * X2 + rnorm(n) > 0)
  list(Y = Y, T_ = T_, D = D, YD = YD,
       Xd = cbind("(Intercept)" = 1, X1 = X1, X2 = X2))
}

test_that("both standard errors are returned and `se` follows options(apesens.se)", {
  d <- .fv_data()
  nf <- fit_naive_probit(d$Y, d$T_, d$Xd)
  sw <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = c(0, 0.2),
                          r2_Y_ach_grid = c(0, 0.3))
  expect_true(all(c("se_coef", "se_full") %in% names(sw)))
  expect_true(all(is.finite(sw$se_full)))
  expect_identical(sw$se, sw$se_full)                    # default: full
  expect_true(all(abs(sw$se_full / sw$se_coef - 1) < 0.1))
  old <- options(apesens.se = "coefficient")
  on.exit(options(old), add = TRUE)
  sw_c <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = c(0, 0.2),
                            r2_Y_ach_grid = c(0, 0.3))
  expect_identical(sw_c$se, sw_c$se_coef)
  expect_equal(sw_c$se_coef, sw$se_coef)
  expect_equal(sw_c$ape, sw$ape)
  options(apesens.se = "nonsense")
  expect_error(sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = 0.1,
                                 r2_Y_ach_grid = 0.1), "apesens.se")
})

test_that("se_coef is the delta method over the coefficients, as before", {
  d <- .fv_data()
  nf <- fit_naive_probit(d$Y, d$T_, d$Xd)
  a <- 0.15; b <- 0.25
  sw <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = a, r2_Y_ach_grid = b,
                          signs = list(c(1L, 1L)))
  cf <- coef(nf); eta <- predict(nf); phi <- dnorm(eta)
  w <- sd(lm.fit(d$Xd, d$T_)$residuals)
  s <- cf[["T_"]] - sqrt(a * b / (1 - a)) / w
  mm <- model.matrix(nf)
  g <- s * colMeans(-eta * phi * mm); g["T_"] <- g["T_"] + mean(phi)
  expect_equal(sw$se_coef, sqrt(drop(t(g) %*% vcov(nf) %*% g)), tolerance = 1e-10)
  expect_equal(sw$ape, s * mean(phi), tolerance = 1e-12)
})

test_that("with an HC0 covariance se_full is the SD of the summed influence values", {
  skip_if_not_installed("sandwich")
  d <- .fv_data()
  nf <- fit_naive_probit(d$Y, d$T_, d$Xd)
  hc0 <- function(f) sandwich::vcovHC(f, type = "HC0")
  n <- length(d$Y)
  cf <- coef(nf); eta <- predict(nf); phi <- dnorm(eta); M <- mean(phi)
  xi <- lm.fit(d$Xd, d$T_)$residuals; w <- sd(xi)
  IF <- sandwich::estfun(nf) %*% sandwich::bread(nf)
  mm <- model.matrix(nf)
  for (ab in list(c(0, 0), c(0.1, 0.2), c(0.3, 0.3))) {
    sw <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = ab[1],
                            r2_Y_ach_grid = ab[2], signs = list(c(1L, 1L)),
                            vcov_fun = hc0)
    kap <- sqrt(ab[1] * ab[2] / (1 - ab[1])); s <- cf[["T_"]] - kap / w
    g <- s * colMeans(-eta * phi * mm); g["T_"] <- g["T_"] + M
    tot <- drop(IF %*% g[colnames(IF)]) +
      kap * M / (2 * w^3) * (xi^2 - w^2) + s * (phi - M)
    expect_equal(sw$se_full, sqrt(mean(tot^2) / n), tolerance = 3 / n)
    expect_gt(sw$se_full, 0)
  }
  ## the naive APE is the coordinate (0, 0)
  nv <- ape_delta_method_se(nf, d$T_, d$Xd, vcov_fun = hc0)
  sw0 <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = 0, r2_Y_ach_grid = 0,
                           signs = list(c(1L, 1L)), vcov_fun = hc0)
  expect_equal(nv$se_full, sw0$se_full, tolerance = 1e-12)
  expect_equal(nv$se_coef, sw0$se_coef, tolerance = 1e-12)
  expect_identical(nv$se, nv$se_full)
})

test_that("an augmented fit keeps the coefficient-only standard error", {
  d <- .fv_data()
  set.seed(9); U <- rnorm(length(d$Y))
  af <- fit_augmented_probit(d$Y, d$T_, d$Xd, U)
  r <- ape_delta_method_se(af, d$T_, d$Xd, U = U)
  expect_true(is.na(r$se_full))
  expect_identical(r$se, r$se_coef)
})

test_that("binary treatment: the sample-average term, and its own option", {
  d <- .fv_data()
  nfb <- fit_naive_probit(d$YD, d$D, d$Xd)
  nv <- ape_delta_method_se(nfb, d$D, d$Xd)
  expect_identical(nv$treatment_type, "binary")
  expect_true(is.finite(nv$se_full) && nv$se_full > 0)
  expect_identical(nv$se, nv$se_full)
  fb <- glm(YD ~ D + X1 + X2, binomial("probit"),
            data.frame(YD = d$YD, D = d$D, X1 = d$Xd[, "X1"], X2 = d$Xd[, "X2"]))
  f1 <- binary_fixed_r(fb, "D", r2_T = 0.1, r2_Y = 0.2, sign_prod = 1L)
  fx <- apesens:::.fit_biprobit_fixed_r(d$YD, d$D, d$Xd, f1$r[1])
  expect_true(all(c("se_coef", "se_full") %in% names(fx)))
  expect_equal(f1$se[1], fx$se_full, tolerance = 1e-10)
  ## recompute: sum over observations of (g' H^-1 s_i + (Delta_i - theta) / n)^2
  expect_gt(fx$se_full, 0)
  expect_lt(abs(fx$se_full / fx$se_coef - 1), 0.1)
  ## the binary choice is separate from the continuous one
  old <- options(apesens.se_binary = "coefficient")
  on.exit(options(old), add = TRUE)
  f1c <- binary_fixed_r(fb, "D", r2_T = 0.1, r2_Y = 0.2, sign_prod = 1L)
  expect_equal(f1c$se[1], fx$se_coef, tolerance = 1e-10)
  expect_equal(f1c$ape, f1$ape)
  nf <- fit_naive_probit(d$Y, d$T_, d$Xd)
  nvc <- ape_delta_method_se(nf, d$T_, d$Xd)
  expect_identical(nvc$se, nvc$se_full)          # continuous still full
})

test_that("the sensitivity curve uses the same standard error as the closed form", {
  d <- .fv_data()
  df <- data.frame(Y = d$Y, T_ = d$T_, X1 = d$Xd[, "X1"], X2 = d$Xd[, "X2"])
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), df)
  nf <- fit_naive_probit(d$Y, d$T_, d$Xd)
  a <- c(0.05, 0.2); b <- c(0.1, 0.3)
  rr <- sqrt(a * b / (1 - a + a * b))
  for (opt in c("full", "coefficient")) {
    old <- options(apesens.se = opt)
    cv <- plot_sensitivity_curve(fit, "T_", r = c(0, rr), plot = FALSE)$curve
    for (i in 1:2) {
      sw <- sensitivity_sweep(d$Y, d$T_, d$Xd, nf, r2_T_grid = a[i],
                              r2_Y_ach_grid = b[i], signs = list(c(1L, 1L)))
      expect_equal(cv$se[match(rr[i], cv$r)], sw$se, tolerance = 1e-10)
      expect_equal(cv$ape[match(rr[i], cv$r)], sw$ape, tolerance = 1e-10)
    }
    options(old)
  }
})

test_that("structural-range details carry both standard errors", {
  d <- .fv_data()
  df <- data.frame(Y = d$Y, T_ = d$T_, X1 = d$Xd[, "X1"], X2 = d$Xd[, "X2"])
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), df)
  det <- apesens(fit, "T_", "X2", cor_XU = c(0, 0.2), k = 1, progress = FALSE)$details
  expect_true(all(c("se_coef", "se_full") %in% names(det)))
  expect_identical(det$se, det$se_full)
})
