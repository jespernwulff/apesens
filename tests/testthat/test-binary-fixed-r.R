## v0.9.0: binary-treatment evaluator (recursive bivariate probit at the
## correlation implied by the sensitivity coordinate; paper Prop.
## binary-closed-form).

.mk_bin <- function(seed, n, gU, pU, k = 1) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rbinom(n, 1, 0.3); U <- rnorm(n)
  T_ <- as.integer(-0.2 + 0.4 * X1 + 0.3 * X2 + pU * U + rnorm(n) > 0)
  idx <- -0.5 + 0.3 * X1 + 0.5 * X2
  Y <- as.integer(idx + 0.4 * T_ + gU * U + rnorm(n) > 0)
  S <- sqrt(1 + gU^2)
  list(d = data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2),
       truth = mean(pnorm((idx + 0.4) / S) - pnorm(idx / S)),
       a = pU^2 / (1 + pU^2),
       b = gU^2 / (1 + pU^2) / (1 + gU^2 / (1 + pU^2)))
}

test_that("bivariate normal CDF matches numerical integration", {
  f <- function(a, b, r) {
    integrate(function(x) dnorm(x) * pnorm((b - r * x) / sqrt(1 - r^2)),
              -Inf, a, rel.tol = 1e-12)$value
  }
  pts <- rbind(c(0.3, -0.4, 0.5), c(-1.2, 0.8, -0.7), c(1.5, 1.1, 0.95),
               c(-2.0, -1.5, 0.9), c(0.0, 0.0, -0.95))
  for (i in seq_len(nrow(pts))) {
    p <- pts[i, ]
    expect_equal(apesens:::.pbvn(p[1], p[2], p[3]), f(p[1], p[2], p[3]),
                 tolerance = 1e-7)
  }
})

test_that("r = 0 recovers the naive APE", {
  g <- .mk_bin(1, 1500, 0.4, 0.4)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  o <- binary_fixed_r(fit, "T_", r2_T = 0, r2_Y = 0, sign_prod = 1L)
  mm <- model.matrix(fit)
  nv <- ape_delta_method_se(fit, mm[, "T_"], mm[, -2], T_name = "T_")
  expect_equal(o$ape, nv$ape, tolerance = 1e-5)
  expect_equal(o$r, 0)
})

test_that("the true coordinate recovers the APE at k = 2 (the retired path did not)", {
  ## Strong confounder (the regime where binary_structural_simulation's k > 1
  ## rows overshot by a factor of two or more).
  g <- .mk_bin(2, 5000, 0.8, 0.8)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  o <- binary_fixed_r(fit, "T_", r2_T = g$a, r2_Y = g$b, sign_prod = 1L)
  nv <- binary_fixed_r(fit, "T_", 0, 0, sign_prod = 1L)$ape
  expect_lt(abs(o$ape - g$truth), 0.25 * abs(nv - g$truth))
  expect_lt(abs(o$ape - g$truth), 0.02)
  expect_true(o$ci_lo <= g$truth + 0.02 && o$ci_hi >= g$truth - 0.02)
})

test_that("apesens() on binary T: two sign products, inadmissible rows kept", {
  g <- .mk_bin(3, 1500, 0.5, 0.5)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  res <- apesens(fit, "T_", "X1", k = c(1, 50))
  expect_identical(res$engine, "biprobit_fixed_r")
  expect_identical(res$mode, "observable")
  expect_setequal(unique(res$details$sign_prod), c(-1L, 1L))
  expect_true(all(res$details$status[res$details$k == 50] == "inadmissible"))
  expect_true(all(is.na(res$details$ape[res$details$k == 50])))
  e1 <- res$envelope[res$envelope$k == 1, ]
  expect_lte(e1$ape_lo, e1$ape_hi)
  ## worst case toward zero is the branch whose sign product equals sign(APE)
  d1 <- res$details[res$details$k == 1, ]
  dirn <- sign(res$naive$ape)
  expect_equal(e1$ape_wc, d1$ape[d1$sign_prod == dirn])
  expect_message(apesens(fit, "T_", "X1", k = 1, cor_XU = 0.2), "cor_XU")
})

test_that("a one-member group equals the single benchmark", {
  g <- .mk_bin(4, 1200, 0.5, 0.5)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  a <- apesens(fit, "T_", "X1", k = 1:2)$details
  b <- apesens(fit, "T_", list(X1 = "X1"), k = 1:2)$details
  expect_equal(a$ape, b$ape)
  expect_equal(unname(latent_benchmark_r2(fit, "T_", "X1")),
               c(a$r2_T[1], a$r2_Y[1]))
})

test_that("the lower-level engine and benchmark table use the latent scale", {
  g <- .mk_bin(5, 1200, 0.5, 0.5)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  mm <- model.matrix(fit)
  Xd <- mm[, -2]; T_ <- mm[, "T_"]
  bt <- benchmark_covariates(g$d$Y, T_, Xd, X_names = "X1")
  lr <- latent_benchmark_r2(fit, "T_", "X1")
  expect_equal(bt$r2_T_bench, lr[["r2_T"]], tolerance = 1e-8)
  nf <- fit_naive_probit(g$d$Y, T_, Xd)
  sw <- sensitivity_sweep(g$d$Y, T_, Xd, nf, r2_T_grid = 0.1,
                          r2_Y_ach_grid = 0.1, signs = list(c(1L, 1L)))
  bf <- binary_fixed_r(fit, "T_", 0.1, 0.1, sign_prod = 1L)
  expect_equal(sw$ape, bf$ape, tolerance = 1e-8)
})

test_that("binary bootstrap and cluster-robust SEs run", {
  skip_on_cran()
  g <- .mk_bin(6, 800, 0.5, 0.5)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  bt <- apesens(fit, "T_", "X1", k = 1, bootstrap = TRUE, n_boot = 3,
                progress = FALSE)
  expect_true(all(c("ape_lo", "ape_hi") %in% names(bt$envelope)))
  cl <- rep(seq_len(80), each = 10)
  a <- binary_fixed_r(fit, "T_", 0.05, 0.05, sign_prod = 1L)
  b <- binary_fixed_r(fit, "T_", 0.05, 0.05, sign_prod = 1L, cluster = cl)
  expect_equal(a$ape, b$ape)
  expect_false(isTRUE(all.equal(a$se, b$se)))
})

test_that("the retired simulation path returns NA at k != 1 and warns", {
  g <- .mk_bin(7, 600, 0.5, 0.5)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), g$d)
  expect_warning(
    o <- binary_structural_simulation(fit, "T_", "X1", cor_XU_grid = 0,
                                      k = c(1, 2), inversion_n_sim = 2000L),
    "deprecated")
  expect_true(all(is.na(o$ape[o$k == 2])))
  expect_true(all(o$status[o$k == 2] == "retired_k_ne_1"))
  expect_true(all(is.finite(o$ape[o$k == 1])))
  o2 <- suppressWarnings(binary_structural_simulation(
    fit, "T_", "X1", cor_XU_grid = 0, k = 2, inversion_n_sim = 2000L,
    legacy_k = TRUE))
  expect_true(all(is.finite(o2$ape)))
})

test_that("binary functions reject continuous treatments", {
  set.seed(8)
  d <- data.frame(X1 = rnorm(300)); d$T_ <- d$X1 + rnorm(300)
  d$Y <- as.integer(0.3 * d$T_ + rnorm(300) > 0)
  fit <- glm(Y ~ T_ + X1, binomial("probit"), d)
  expect_error(binary_fixed_r(fit, "T_", 0.1, 0.1), "binary T only")
})
