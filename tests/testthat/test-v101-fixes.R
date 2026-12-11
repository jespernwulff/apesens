## Fixes after version 1.0.0: the fixed-correlation bivariate probit on
## regressors in raw units, multiples of a benchmark that reach a partial R2
## of one, and the corpus of the simulation-based AIE interval.

pr <- binomial("probit")

raw_units_sample <- function() {
  set.seed(7); n <- 190
  x1 <- rnorm(n, 130, 30); x2 <- rnorm(n, 23, 5); x3 <- rbinom(n, 1, 0.4)
  tb <- as.integer(-2 + 0.01 * x1 + 0.03 * x2 + 0.3 * x3 + rnorm(n) > 0)
  y <- as.integer(1 - 0.012 * x1 + 0.02 * x2 + 0.5 * tb + 0.2 * x3 +
                    rnorm(n) > 0)
  data.frame(y, tb, x1, x2, x3)
}

test_that("the fixed-correlation fit does not depend on the units of the regressors", {
  D <- raw_units_sample()
  ## the same data: x1 in other units, x2 in other units and shifted,
  ## and both standardized
  D2 <- transform(D, x1 = x1 * 1e4, x2 = x2 / 1e3 + 50)
  D3 <- transform(D, x1 = as.numeric(scale(x1)), x2 = as.numeric(scale(x2)))
  r2 <- c(0.0005, 0.002, 0.01, 0.1, 0.3)
  run <- function(d) {
    binary_fixed_r(glm(y ~ tb + x1 + x2 + x3, pr, d), "tb", r2_T = r2,
                   r2_Y = r2)
  }
  a <- run(D); b <- run(D2); s <- run(D3)
  ## 1.0.0 returned no value ("optim_stalled") for every row of the second
  ## data set, and stopped short of the maximum in the first at small r2
  expect_true(all(a$status == "ok"))
  expect_true(all(b$status == "ok"))
  expect_true(all(s$status == "ok"))
  expect_equal(a$ape, s$ape, tolerance = 1e-6)
  expect_equal(b$ape, s$ape, tolerance = 1e-6)
  expect_equal(a$se, s$se, tolerance = 1e-5)
  expect_equal(b$se, s$se, tolerance = 1e-5)
  ## the log-likelihood reached is the same in the three parametrisations
  ll <- function(d, r) {
    f <- glm(y ~ tb + x1 + x2 + x3, pr, d); mm <- model.matrix(f)
    apesens:::.fit_biprobit_fixed_r(f$y, mm[, "tb"],
      mm[, setdiff(colnames(mm), "tb")], r, se = FALSE)$logLik
  }
  for (r in c(-0.3, -0.002, 0.0005, 0.01, 0.6)) {
    expect_equal(ll(D, r), ll(D3, r), tolerance = 1e-9)
    expect_equal(ll(D2, r), ll(D3, r), tolerance = 1e-9)
  }
})

test_that("the fixed-correlation fit reaches the maximum at a small correlation", {
  skip_if_not_installed("MASS")
  ## Reference values: the same likelihood coded with pbivnorm::pbivnorm()
  ## and maximised with nlminb() from several starts on standardized
  ## regressors. 1.0.0 returned 0.13224467 in the first cell (the search
  ## stopped short of the maximum).
  bw <- MASS::birthwt
  fit <- glm(low ~ smoke + age + lwt + ht + ui, pr, bw)
  got <- binary_fixed_r(fit, "smoke", r2_T = c(0.002, 0.0005, 0.1),
                        r2_Y = c(0.002, 0.0005, 0.1), sign_prod = 1L)
  expect_equal(got$ape, c(0.13118410, 0.13198711, 0.07623425),
               tolerance = 2e-6)
  ## and the fit is a maximum: no nearby parameter value has a higher
  ## likelihood (random perturbations in standard-error units)
  mm <- model.matrix(fit); X <- mm[, setdiff(colnames(mm), "smoke")]
  f <- apesens:::.fit_biprobit_fixed_r(fit$y, mm[, "smoke"], X, got$r[1])
  p <- ncol(X); q1 <- 2 * fit$y - 1; q2 <- 2 * mm[, "smoke"] - 1
  Z <- cbind(mm[, "smoke"], X)
  loglik <- function(th) {
    sum(log(apesens:::.pbvn(q1 * drop(Z %*% th[1:(p + 1)]),
                            q2 * drop(X %*% th[(p + 2):(2 * p + 1)]),
                            q1 * q2 * got$r[1])))
  }
  expect_equal(loglik(f$coef), f$logLik, tolerance = 1e-10)
  set.seed(3)
  sc <- abs(f$coef) * 1e-3 + 1e-6
  worse <- vapply(1:40, function(i) {
    loglik(f$coef + sc * rnorm(length(sc))) <= f$logLik + 1e-9
  }, logical(1))
  expect_true(all(worse))
})

test_that("a multiple at which the benchmark's partial R2 reaches one has no value", {
  set.seed(5); n <- 3000
  x1 <- rnorm(n); x2 <- rnorm(n)
  t2 <- 1.2 * x1 + 0.3 * x2 + rnorm(n, 0, 0.8)
  y2 <- as.integer(0.3 * t2 + 0.4 * x1 - 0.2 * x2 + rnorm(n) > 0)
  D <- data.frame(y2, t2, x1, x2)
  fit <- glm(y2 ~ t2 + x1 + x2, pr, D)
  ro <- apesens(fit, "t2", "x1", k = c(1, 1.4, 2), mode = "observable")
  e <- ro$envelope
  r2T <- e$r2_T_bench[1]
  expect_gt(r2T, 0.5); expect_lt(1.4 * r2T, 1); expect_gt(2 * r2T, 1)
  ## k = 1: evaluated; k = 1.4: between the cap and one, evaluated at the
  ## cap and flagged; k = 2: no such omitted variable (1.0.0 showed the
  ## value at the cap, -0.40)
  expect_true(is.finite(e$ape[e$kT == 1]) && !e$capped[e$kT == 1])
  expect_true(is.finite(e$ape[e$kT == 1.4]) && e$capped[e$kT == 1.4])
  expect_true(is.na(e$ape[e$kT == 2]) && e$capped[e$kT == 2])
  d <- ro$details
  expect_true(all(is.na(d$ape[d$kT == 2])) && all(is.na(d$se[d$kT == 2])))
  expect_output(print(ro), "no omitted")
  ## the search for a breakdown multiple stops at the largest admissible one
  mm <- model.matrix(fit)
  X <- mm[, setdiff(colnames(mm), "t2")]
  nf <- apesens:::fit_naive_probit(D$y2, D$t2, X)
  bk <- breakdown_k("x1", D$y2, D$t2, X, nf, criterion = "zero")
  expect_true(bk$status %in% c("ok", "ok_cap_active"))
  expect_lt(bk$k * r2T, 1)
  ## a benchmark that cannot break the estimate below a partial R2 of one
  set.seed(6)
  t3 <- 3 * x1 + rnorm(n, 0, 0.5)
  y3 <- as.integer(0.5 * t3 + 0.001 * x1 + rnorm(n) > 0)
  X3 <- cbind("(Intercept)" = 1, x1 = x1, x2 = x2)
  nf3 <- apesens:::fit_naive_probit(y3, t3, X3)
  bt3 <- benchmark_covariates(y3, t3, X3)
  r2m <- max(bt3$r2_T_bench[bt3$covariate == "x1"],
             bt3$r2_Y_bench[bt3$covariate == "x1"])
  expect_gt(r2m, 0.9)
  b3 <- breakdown_k("x1", y3, t3, X3, nf3, criterion = "zero")
  ## 1.0.0 went on to multiples of 1.5 and more, at which k times the
  ## benchmark's partial R2 with the treatment (0.97) is above one
  expect_identical(b3$k, Inf)
  expect_identical(b3$status, "not_broken_below_inadmissible")
  expect_equal(b3$k_inadmissible, 1 / r2m)
  ## plots, bootstrap and the simultaneous interval take the empty rows
  rb <- apesens(fit, "t2", "x1", k = c(1, 1.4, 2), mode = "observable",
                bootstrap = TRUE, n_boot = 30, progress = FALSE)
  expect_true(all(rb$details$n_boot_ok[rb$details$kT == 2] == 0))
  expect_true(all(rb$details$n_boot_ok[rb$details$kT == 1] == 30))
  expect_true(is.na(rb$envelope$ape_lo[rb$envelope$kT == 2]))
  pf <- tempfile(fileext = ".pdf"); grDevices::pdf(pf)
  on.exit({ grDevices::dev.off(); unlink(pf) }, add = TRUE)
  expect_error(suppressMessages(plot(ro)), NA)
  expect_error(suppressMessages(suppressWarnings(plot(ro, boot = rb))), NA)
})

test_that("build_aie_sbi_corpus() leaves the caller's random numbers alone", {
  set.seed(99); a <- runif(3)
  set.seed(99)
  co <- build_aie_sbi_corpus(N = 5L, n_per = 300L, seed = 4L)
  b <- runif(3)
  expect_identical(a, b)
  ## and the corpus is the same whatever the caller's stream
  set.seed(1)
  co2 <- build_aie_sbi_corpus(N = 5L, n_per = 300L, seed = 4L)
  expect_identical(co$features, co2$features)
})

test_that("apesens_aie_sbi() says when the corpus has another sample size than the fit", {
  corpus <- build_aie_sbi_corpus(N = 120L, n_per = 400L, seed = 2L)
  mk <- function(n) {
    set.seed(8)
    X1 <- rnorm(n); X2 <- rnorm(n); W <- rnorm(n)
    Y <- as.integer(0.3 * X1 + 0.4 * X2 + 0.2 * X1 * X2 + 0.4 * W +
                      rnorm(n) > 0)
    glm(Y ~ X1 * X2 + W, pr, data.frame(Y, X1, X2, W))
  }
  expect_warning(
    apesens_aie_sbi(mk(1600), c("X1", "X2"), "W", corpus, k_max = Inf,
                    K_knn = 30L),
    "n_per = 400 observations per sample and the fit has 1600")
  expect_warning(
    apesens_aie_sbi(mk(400), c("X1", "X2"), "W", corpus, k_max = Inf,
                    K_knn = 30L), NA)
  expect_warning(
    apesens_aie_sbi(mk(450), c("X1", "X2"), "W", corpus, k_max = Inf,
                    K_knn = 30L), NA)
})
