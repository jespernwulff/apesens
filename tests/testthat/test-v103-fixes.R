## Fixes after version 1.0.2: structural_multiples() counts every solution of a
## grouped benchmark and does not step over the singular multiple of a weak
## one; missing cluster ids stop; mode = "observable" computes the benchmark
## asked for only; notes under the printed tables.

pr <- binomial("probit")

## ---- structural_multiples() ----------------------------------------------------------

## Two correlated benchmark variables that raise the treatment and the
## outcome. When U has a strong positive correlation with each of them, a
## second solution on the branch toward zero appears at k > 1. (One
## correlation per member: a scalar prior is a multiple correlation since
## 1.1.0, see test-group-cor.R.)
v103_group <- function() {
  set.seed(21); n <- 1500
  V1 <- rnorm(n); V2 <- 0.9 * V1 + sqrt(1 - 0.81) * rnorm(n); W <- rnorm(n)
  T_ <- 0.12 * V1 + 0.10 * V2 + 0.2 * W + rnorm(n)
  Y <- as.integer(0.15 * T_ + 0.2 * V1 + 0.1 * V2 + 0.2 * W + rnorm(n) > 0)
  data.frame(Y, T_, V1, V2, W)
}

test_that("structural_multiples() counts every solution of a grouped benchmark", {
  d <- v103_group()
  fit <- glm(Y ~ T_ + V1 + V2 + W, pr, d)
  G <- list(g = c("V1", "V2"))
  mm <- model.matrix(fit)[, -2]
  nf <- fit_naive_probit(d$Y, d$T_, mm)
  bT <- coef(nf)[["T_"]]
  M <- mean(dnorm(predict(nf, type = "link")))
  expect_gt(bT, 0)
  each <- function(rho) c(V1 = rho, V2 = rho)
  ## every toward-zero solution at one multiple, from the inversion itself
  apes <- function(rho, k) {
    s <- suppressWarnings(implied_structural_identity_targets_group(
      "g", G$g, d$Y, d$T_, mm, naive_fit = nf, cor_XU = each(rho), k = k))$solutions
    if (is.null(s)) return(numeric(0))
    s <- s[s$orientation > 0, ]
    (bT - s$b_T * s$z) * M
  }
  rhos <- c(0, 0.3, 0.6, 0.7)
  sm <- structural_multiples(fit, "T_", G, cor_XU = lapply(rhos, each),
                             k_upper = 8)
  ks <- exp(seq(log(0.05), log(8), length.out = 350))
  several <- logical(length(rhos))
  for (i in seq_along(rhos)) {
    a <- lapply(ks, function(k) apes(rhos[i], k))
    n <- lengths(a)
    last <- if (any(n == 0L)) which(n == 0L)[1L] - 1L else length(ks)
    several[i] <- any(n[seq_len(last)] > 1L)
    neg <- which(vapply(a[seq_len(last)], function(v) min(v) <= 0, NA))
    if (length(neg) > 0L) {
      expect_true(is.finite(sm$k_zero[i]))
      expect_lte(sm$k_zero[i], ks[neg[1L]])
      expect_gte(sm$k_zero[i], ks[neg[1L] - 1L])
      ## some solution is at zero or past it just above k_zero, none just below
      expect_lte(min(apes(rhos[i], sm$k_zero[i] * (1 + 1e-7))), 1e-7)
      expect_gt(min(apes(rhos[i], sm$k_zero[i] * (1 - 1e-5))), 0)
      ## the range of apesens() says the same
      env <- apesens(fit, "T_", G, cor_XU = list(each(rhos[i])), progress = FALSE,
                     k = sm$k_zero[i] * c(1 - 1e-5, 1 + 1e-7))$envelope
      expect_gt(env$ape_lo[1L], 0)
      expect_lte(env$ape_lo[2L], 1e-7)
    } else {
      expect_true(is.na(sm$k_zero[i]) || sm$k_zero[i] > ks[last])
    }
    if (last < length(ks)) {
      expect_gte(sm$k_max[i], ks[last] * (1 - 1e-5))
      expect_lte(sm$k_max[i], ks[last + 1L])
    } else {
      expect_identical(sm$k_max[i], Inf)
    }
  }
  ## the design has cells with one solution and cells with several
  expect_true(any(several))
  expect_false(all(several))
  expect_identical(sm$n_roots > 1L, several)
})

test_that("the vectorised scan equals the grouped inversion", {
  d <- v103_group()
  mm <- model.matrix(~ V1 + V2 + W, d)
  nf <- fit_naive_probit(d$Y, d$T_, mm)
  mo <- apesens:::.group_moments(c("V1", "V2"), d$Y, d$T_, mm, nf)
  ks <- c(0.05, 0.5, 1, 1.3, 1.7, 2.2, 3, 5)
  n_all <- 0L
  for (rho in c(-0.5, 0, 0.4, 0.7)) for (dirn in c(1, -1)) {
    s <- apesens:::.group_scan_k(mo, rho, ks, dirn, 0.2, 0.3)
    for (j in seq_along(ks)) {
      r <- apesens:::.group_recover_under_k(mo$p, mo$g, mo$Sigma, rep(rho, 2),
                                            mo$w2, k = ks[j])$solutions
      if (!is.null(r)) r <- r[r$orientation == dirn, , drop = FALSE]
      n <- if (is.null(r)) 0L else nrow(r)
      n_all <- n_all + n
      expect_equal(s$n[j], n)
      if (n > 0L) {
        expect_equal(s$worst[j], min(dirn * (0.2 - r$b_T * r$z) * 0.3),
                     tolerance = 1e-9)
      }
    }
  }
  expect_gt(n_all, 20L)
})

test_that("structural_multiples() stops at the singular multiple of a weak benchmark", {
  set.seed(7); n <- 3000
  X <- matrix(rnorm(n * 2), n)
  X[, 1] <- residuals(lm(X[, 1] ~ X[, 2]))
  e <- residuals(lm(rnorm(n) ~ X))
  T_ <- 0.004 * X[, 1] + 0.3 * X[, 2] + e
  Y <- as.integer(0.4 * T_ + 0.3 * X[, 2] + rnorm(n) > 0)
  d <- data.frame(Y, T_, x1 = X[, 1], x2 = X[, 2])
  fit <- glm(Y ~ T_ + x1 + x2, pr, d)
  rho <- c(-0.7, -0.3, -0.12)
  sm <- structural_multiples(fit, "T_", "x1", cor_XU = rho)
  expect_true(all(is.finite(sm$k_max)))
  expect_true(all(sm$k_max < -1 / rho))
  expect_true(all(sm$k_max > 0.85 / -rho))
})

## ---- cluster ids ---------------------------------------------------------------------

test_that("missing cluster ids stop wherever cluster is used", {
  set.seed(3); n <- 400
  id <- rep(1:40, each = 10); idn <- id; idn[1:25] <- NA
  x <- rnorm(n); w <- rnorm(n)
  t_ <- 0.4 * x + 0.2 * w + rnorm(n)
  b <- as.integer(0.5 * x + rnorm(n) > 0)
  y <- as.integer(0.4 * t_ + 0.4 * x + rnorm(n) > 0)
  d <- data.frame(y, t_, b, x, w)
  fc <- glm(y ~ t_ + x + w, pr, d)
  fb <- glm(y ~ b + x + w, pr, d)
  fi <- glm(y ~ t_ * w + x, pr, d)
  msg <- "missing for 25 of 400 rows"
  for (md in c("structural_range", "observable", "structural_strict")) {
    expect_error(apesens(fc, "t_", "x", mode = md, k = 1, bootstrap = TRUE,
                         n_boot = 3, cluster = idn, progress = FALSE), msg)
  }
  expect_error(suppressMessages(apesens(fb, "b", "x", k = 1, cluster = idn)), msg)
  expect_error(suppressMessages(apesens(fb, "b", "x", k = 1, cluster = idn,
                                        bootstrap = TRUE, n_boot = 3,
                                        progress = FALSE)), msg)
  expect_error(binary_fixed_r(fb, "b", 0.1, 0.1, cluster = idn), msg)
  expect_error(apesens_rv(fb, "b", cluster = idn), msg)
  expect_error(plot_sensitivity_curve(fb, "b", cluster = idn, plot = FALSE), msg)
  expect_error(apesens_aie(fi, c("t_", "w"), "x", k = 1, bootstrap = TRUE,
                           n_boot = 5, cluster = idn, progress = FALSE), msg)
  ## a factor in which the missing ids are a level of their own
  expect_error(apesens(fc, "t_", "x", k = 1, bootstrap = TRUE, n_boot = 3,
                       cluster = addNA(factor(idn)), progress = FALSE), msg)
  ## After 1.1.0 a continuous treatment reads `cluster` without a bootstrap
  ## as well (it gave a warning that it was not used, and a result), so
  ## missing ids stop there too; with a `vcov_fun` it is still not used.
  expect_error(apesens(fc, "t_", "x", k = 1, cluster = idn), msg)
  expect_error(apesens_rv(fc, "t_", cluster = idn), msg)
  expect_error(plot_sensitivity_curve(fc, "t_", cluster = idn, plot = FALSE),
               msg)
  expect_error(apesens_aie(fi, c("t_", "w"), "x", k = 1, cluster = idn), msg)
  expect_message(r <- apesens(fc, "t_", "x", k = 1, cluster = id),
                 "cluster-robust covariance")
  expect_true(is.finite(r$envelope$ape_lo))
  ## complete ids
  r2 <- apesens(fc, "t_", "x", mode = "observable", k = 1, bootstrap = TRUE,
                n_boot = 3, cluster = id, progress = FALSE)
  expect_identical(attr(r2$details, "boot_kind"), "cluster (40 clusters)")
})

## ---- only the benchmark asked for ----------------------------------------------------

test_that("observable mode and breakdown_k() evaluate the benchmark asked for only", {
  set.seed(5); n <- 600
  X <- matrix(rnorm(n * 4), n, dimnames = list(NULL, paste0("x", 1:4)))
  t_ <- drop(X %*% c(0.3, 0.2, 0.1, 0.1)) + rnorm(n)
  y <- as.integer(0.4 * t_ + drop(X %*% c(0.3, 0.1, 0.2, 0.1)) + rnorm(n) > 0)
  mm <- cbind(`(Intercept)` = 1, X)
  nf <- fit_naive_probit(y, t_, mm)
  ## `vcov_fun` is called once per fitted model of the benchmark table, so
  ## counting its calls shows how many covariates were evaluated
  calls <- 0L
  vf <- function(f) { calls <<- calls + 1L; stats::vcov(f) }
  tab <- benchmark_covariates(y, t_, mm)
  one <- benchmark_sensitivity(y, t_, mm, nf, benchmarks = "x2", k = c(1, 2),
                               vcov_fun = vf)
  n_one <- calls; calls <- 0L
  full <- benchmark_sensitivity(y, t_, mm, nf, benchmarks = "x2", k = c(1, 2),
                                benchmark_table = tab, vcov_fun = vf)
  expect_identical(one, full)
  expect_lte(n_one - calls, 2L)
  expect_identical(benchmark_sensitivity(y, t_, mm, nf, k = 1),
                   benchmark_sensitivity(y, t_, mm, nf, k = 1, benchmark_table = tab))
  expect_identical(breakdown_k("x2", y, t_, mm, nf),
                   breakdown_k("x2", y, t_, mm, nf, benchmark_table = tab))
  expect_error(benchmark_sensitivity(y, t_, mm, nf, benchmarks = "zz"),
               "'zz' not found in benchmark_table")
  expect_error(breakdown_k("zz", y, t_, mm, nf), "'zz' not found in benchmark_table")
})

## ---- printed notes -------------------------------------------------------------------

test_that("the printed tables say what their standard errors and columns are", {
  set.seed(6); n <- 500
  x <- rnorm(n); w <- rnorm(n); t_ <- 0.4 * x + rnorm(n)
  b <- as.integer(0.5 * x + rnorm(n) > 0)
  y <- as.integer(0.4 * t_ + 0.4 * x + 0.2 * w + rnorm(n) > 0)
  fc <- glm(y ~ t_ + x + w, pr); fb <- glm(y ~ b + x + w, pr)
  note <- "estimated strength as given"
  for (md in c("observable", "structural_strict")) {
    expect_output(print(apesens(fc, "t_", "x", mode = md, k = 1)), note)
    r <- apesens(fc, "t_", "x", mode = md, k = 1, bootstrap = TRUE, n_boot = 4,
                 progress = FALSE)
    out <- paste(capture.output(print(r)), collapse = "\n")
    expect_match(out, "mean and the standard deviation over the resamples")
    expect_false(grepl(note, out))
  }
  expect_output(print(apesens(fb, "b", "x", k = 1)), "t_wc takes")
  ## a range has no standard error in its table and gets no note
  expect_false(any(grepl(note, capture.output(print(apesens(fc, "t_", "x", k = 1))))))
  expect_output(print(apesens_aggregate(fc, "t_", list("x", "w"))),
                "approximation, not a bound")
})
