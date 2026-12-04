## v0.9.3: simultaneous sampling interval for a sensitivity range.

test_that("simultaneous_interval computes the bootstrap maximum over labelled candidates", {
  est <- c(a = 0.10, b = 0.14)
  draws <- cbind(a = c(0.11, 0.08, 0.10, 0.13),
                 b = c(0.14, 0.15, 0.10, 0.14))
  si <- simultaneous_interval(est, draws, alpha = 0.25)
  md <- pmax(abs(draws[, "a"] - 0.10), abs(draws[, "b"] - 0.14))
  expect_equal(si$max_dev, md)
  q <- as.numeric(quantile(md, 0.75))
  expect_equal(si$critical, q)
  expect_equal(c(si$lo, si$hi), c(0.10 - q, 0.14 + q))
  expect_equal(c(si$range_lo, si$range_hi), c(0.10, 0.14))
  expect_identical(si$status, "ok")
  expect_identical(si$n_complete, 4L)
  ## columns are matched by name
  si2 <- simultaneous_interval(est, draws[, c("b", "a")], alpha = 0.25)
  expect_equal(si2$critical, q)
  expect_error(simultaneous_interval(est, draws[, "a", drop = FALSE]))
  ## one candidate: the symmetric bootstrap interval
  s1 <- simultaneous_interval(c(a = 0.10), draws[, "a"], alpha = 0.25)
  expect_equal(s1$hi - s1$lo, 2 * as.numeric(quantile(abs(draws[, "a"] - 0.10), 0.75)))
})

test_that("resamples that lose a candidate are counted, not dropped silently", {
  est <- c(a = 0.10, b = 0.14)
  draws <- cbind(a = c(0.11, 0.08, 0.10, 0.13, 0.12),
                 b = c(0.14, NA, 0.10, 0.14, NA))
  si <- simultaneous_interval(est, draws, alpha = 0.2)
  expect_identical(si$status, "incomplete_draws")
  expect_identical(si$n_incomplete, 2L)
  expect_identical(unname(si$missing_by_candidate), c(0, 2))
  expect_equal(si$critical,
               as.numeric(quantile(pmax(abs(draws[c(1, 3, 4), "a"] - 0.10),
                                        abs(draws[c(1, 3, 4), "b"] - 0.14)), 0.8)))
  none <- simultaneous_interval(est, cbind(a = c(0.1, 0.1), b = c(NA, NA)))
  expect_identical(none$status, "no_complete_draws")
  expect_true(is.na(none$lo))
  expect_identical(simultaneous_interval(c(a = NA_real_), matrix(0.1, 3, 1))$status,
                   "estimate_not_evaluable")
})

test_that("the interval covers a vector of normal means at about the nominal level", {
  set.seed(42)
  cover <- replicate(300, {
    mu <- c(0.1, 0.12, 0.2)
    x <- matrix(rnorm(3 * 200, rep(mu, each = 200), 1), 200, 3)   # 200 obs per replicate
    est <- colMeans(x)
    idx <- replicate(200, sample.int(200, replace = TRUE))
    draws <- t(apply(idx, 2, function(i) colMeans(x[i, , drop = FALSE])))
    si <- simultaneous_interval(est, draws, alpha = 0.10)
    si$lo <= min(mu) && si$hi >= max(mu)
  })
  expect_gt(mean(cover), 0.86)
})

.sim_cont <- function(n = 900, seed = 2, py = 0.2) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rnorm(n)
  T_ <- 0.2 * X1 + 0.3 * X2 + rnorm(n)
  Y <- as.integer(0.4 * T_ + py * X1 + 0.2 * X2 + rnorm(n) > 0)
  data.frame(Y, T_, X1, X2)
}

test_that("apesens_simultaneous: structural range, labels by correlation and root", {
  skip_on_cran()
  d <- .sim_cont()
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = c(1, 2), progress = FALSE)
  bt <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = c(1, 2), bootstrap = TRUE,
                n_boot = 40, progress = FALSE)
  si <- apesens_simultaneous(res, bt)
  expect_s3_class(si, "apesens_simultaneous")
  expect_equal(nrow(si), 2L)
  expect_true(all(si$status == "ok"))
  expect_true(all(si$n_candidates == 2L & si$n_complete == 40L & si$n_incomplete == 0L))
  expect_equal(si$range_lo, res$envelope$ape_lo, tolerance = 1e-12)
  expect_equal(si$range_hi, res$envelope$ape_hi, tolerance = 1e-12)
  expect_true(all(si$int_lo < si$range_lo & si$int_hi > si$range_hi))
  ## by hand for k = 1
  pb <- attr(bt$details, "per_boot")
  dirn <- sign(res$naive$ape)
  f <- res$details[res$details$k == 1 & res$details$s_T == 1 & res$details$s_Y == dirn, ]
  b <- pb[pb$k == 1 & pb$s_T == 1 & pb$s_Y == dirn, ]
  dev <- vapply(1:40, function(r) {
    max(abs(b$ape[b$boot_rep == r][match(f$cor_XU, b$cor_XU[b$boot_rep == r])] - f$ape))
  }, numeric(1))
  q <- as.numeric(quantile(dev, 0.95))
  expect_equal(si$int_lo[si$k == 1], min(f$ape) - q, tolerance = 1e-12)
  expect_equal(si$int_hi[si$k == 1], max(f$ape) + q, tolerance = 1e-12)
  ## both sign products: a wider range
  sb <- apesens_simultaneous(res, bt, branch = "both")
  expect_true(all(sb$n_candidates == 4L))
  expect_true(all(sb$range_hi > si$range_hi))
  ## another level
  s90 <- apesens_simultaneous(res, bt, alpha = 0.10)
  expect_true(all(s90$int_hi - s90$int_lo < si$int_hi - si$int_lo))
  expect_output(print(si), "Simultaneous 95% intervals")
  ## inputs that do not belong together
  expect_error(apesens_simultaneous(bt, bt), "full-sample")
  other <- apesens(fit, "T_", "X2", cor_XU = c(0, 0.2), k = c(1, 2), bootstrap = TRUE,
                   n_boot = 5, progress = FALSE)
  expect_error(apesens_simultaneous(res, other), "not the bootstrap")
})

test_that("apesens_simultaneous reports grid points and resamples without a solution", {
  skip_on_cran()
  ## a strong benchmark: twice its strength is feasible only for part of the grid
  d <- .sim_cont(py = 0.6, seed = 4)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  sm <- structural_multiples(fit, "T_", "X1", cor_XU = c(0, 0.3))
  kk <- mean(sm$k_max)                         # between the two limits
  expect_true(sm$k_max[1] < kk && kk < sm$k_max[2])
  res <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.3), k = kk, progress = FALSE)
  bt <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.3), k = kk, bootstrap = TRUE,
                n_boot = 40, progress = FALSE)
  si <- suppressWarnings(apesens_simultaneous(res, bt))
  expect_identical(si$n_candidates, 1L)
  expect_identical(si$n_not_evaluable, 1L)
  expect_true(si$status %in% c("grid_partly_infeasible", "incomplete_draws"))
  expect_equal(si$n_complete + si$n_incomplete, 40L)
  ## just below the limit of the remaining grid point some resamples lose it
  res2 <- apesens(fit, "T_", "X1", cor_XU = 0.3, k = sm$k_max[2] * 0.97, progress = FALSE)
  bt2 <- apesens(fit, "T_", "X1", cor_XU = 0.3, k = sm$k_max[2] * 0.97, bootstrap = TRUE,
                 n_boot = 40, progress = FALSE)
  expect_warning(si2 <- apesens_simultaneous(res2, bt2), "lost a candidate")
  expect_identical(si2$status, "incomplete_draws")
  expect_gt(si2$n_incomplete, 0L)
  expect_lt(si2$n_complete, 40L)
})

test_that("apesens_simultaneous: binary treatment, range over the two sign products", {
  skip_on_cran()
  set.seed(6); n <- 700
  X1 <- rnorm(n); X2 <- rbinom(n, 1, 0.3)
  D <- as.integer(-0.2 + 0.4 * X1 + 0.3 * X2 + rnorm(n) > 0)
  Y <- as.integer(-0.5 + 0.3 * X1 + 0.5 * X2 + 0.3 * D + rnorm(n) > 0)
  fit <- glm(Y ~ D + X1 + X2, binomial("probit"))
  res <- apesens(fit, "D", "X1", k = 1)
  bt <- apesens(fit, "D", "X1", k = 1, bootstrap = TRUE, n_boot = 30, progress = FALSE)
  si <- apesens_simultaneous(res, bt)
  expect_identical(attr(si, "branch"), "both")
  expect_identical(si$n_candidates, 2L)
  expect_equal(c(si$range_lo, si$range_hi), range(res$details$ape), tolerance = 1e-12)
  expect_true(si$int_lo < si$range_lo && si$int_hi > si$range_hi)
})
