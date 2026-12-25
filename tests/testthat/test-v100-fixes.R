## Fixes after version 0.9.3: calls that returned a wrong or mislabelled
## number without an error. Every block fails under 0.9.3, except "the
## linearity guard still lets ordinary models through", which guards against
## the new checks refusing too much.

make_cont <- function(n = 3000, seed = 202) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rnorm(n); u <- rnorm(n)
  d <- 0.5 * x1 + 0.3 * x2 + 0.5 * u + rnorm(n)
  tb <- as.integer(0.5 * x1 + 0.3 * x2 + 0.5 * u + rnorm(n) > 0)
  y <- as.integer(0.4 * d + 0.5 * x1 + 0.2 * x2 + 0.5 * u + rnorm(n) > 0)
  yb <- as.integer(0.6 * tb + 0.5 * x1 + 0.2 * x2 + 0.5 * u + rnorm(n) > 0)
  data.frame(y, yb, d, dpos = exp(d / 3), tb, tb12 = tb + 1L,
             tbm = 2L * tb - 1L, tbl = tb == 1L,
             tbf = factor(ifelse(tb == 1, "yes", "no")),
             g3 = factor(rep(c("a", "b", "c"), length.out = n)),
             x1, x2, firm = rep(seq_len(n / 10), each = 10))
}
pr <- binomial("probit")

test_that("structural_strict evaluates the benchmark's own sign product", {
  ## benchmark and confounder load + on the treatment and - on the outcome
  set.seed(101); n <- 20000
  x1 <- rnorm(n); x2 <- rnorm(n); u <- rnorm(n)
  d <- 0.5 * x1 + 0.3 * x2 + 0.5 * u + rnorm(n)
  y <- as.integer(0.4 * d - 0.5 * x1 + 0.2 * x2 - 0.5 * u + rnorm(n) > 0)
  dat <- data.frame(y, d, x1, x2, u)
  fo <- glm(y ~ d + x1 + x2, pr, dat)
  ff <- glm(y ~ d + x1 + x2 + u, pr, dat)
  truth <- mean(dnorm(predict(ff, type = "link"))) * coef(ff)[["d"]]
  naive <- mean(dnorm(predict(fo, type = "link"))) * coef(fo)[["d"]]
  rs <- apesens(fo, "d", "x1", mode = "structural_strict", k = c(1, 1.2))
  expect_equal(rs$details$sign_product, c(-1L, -1L))
  ## the naive estimate is biased toward zero here; strict must move it up
  expect_gt(rs$details$ape[1], naive)
  expect_lt(abs(rs$details$ape[1] - truth), 0.01)
  ## and it is the own-branch row of structural_range at cor_XU = 0
  rr <- apesens(fo, "d", "x1", cor_XU = 0, k = c(1, 1.2))$details
  own <- rr[rr$own_branch & rr$s_T == 1L, ]
  expect_equal(rs$details$ape, own$ape[order(own$k)], tolerance = 1e-12)
  expect_equal(rs$details$se, own$se[order(own$k)], tolerance = 1e-12)
  ## the bootstrap uses the same branch
  bs <- apesens(fo, "d", "x1", mode = "structural_strict", k = 1,
                bootstrap = TRUE, n_boot = 4, progress = FALSE)
  pb <- attr(bs$details, "per_boot")
  expect_true(all(pb$sign_product == -1L))
  expect_true(all(pb$ape > naive))
})

test_that("structural_strict is unchanged for same-signed loadings", {
  D <- make_cont()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  rs <- apesens(fc, "d", "x1", mode = "structural_strict", k = 1)
  expect_equal(rs$details$sign_product, 1L)
  rr <- apesens(fc, "d", "x1", cor_XU = 0, k = 1)$details
  expect_equal(rs$details$ape, rr$ape[rr$s_T == 1L & rr$s_Y == 1L],
               tolerance = 1e-12)
})

test_that("the linearity guard sees the treatment's term, not its column name", {
  D <- make_cont()
  expect_error(apesens(glm(y ~ poly(d, 2) + x1 + x2, pr, D),
                       "poly(d, 2)1", "x1", k = 1),
               "polynomial or spline")
  expect_error(apesens(glm(y ~ log(dpos) * x2 + x1, pr, D),
                       "log(dpos)", "x1", k = 1),
               "linearly and alone")
  expect_error(apesens(glm(yb ~ tbl * x2 + x1, pr, D), "tblTRUE", "x1", k = 1),
               "linearly and alone")
  expect_error(apesens(glm(yb ~ tbf * x2 + x1, pr, D), "tbfyes", "x1", k = 1),
               "linearly and alone")
  expect_error(apesens(glm(y ~ d + I(d^2) + x1 + x2, pr, D),
                       "I(d^2)", "x1", k = 1),
               "linearly and alone")
  expect_error(apesens_rv(glm(yb ~ tbl * x2 + x1, pr, D), "tblTRUE"),
               "linearly and alone")
})

test_that("the linearity guard still lets ordinary models through", {
  D <- make_cont()
  r <- apesens(glm(y ~ log(dpos) + x1 + x2, pr, D), "log(dpos)", "x1", k = 1)
  expect_identical(r$treatment_type, "continuous")
  r <- apesens(glm(yb ~ tbl + x1 + x2, pr, D), "tblTRUE", "x1", k = 1)
  expect_identical(r$treatment_type, "binary")
  r <- apesens(glm(yb ~ tbf + x1 + x2, pr, D), "tbfyes", "x1", k = 1)
  expect_identical(r$treatment_type, "binary")
  ## one dummy of a three-level factor
  r <- apesens(glm(yb ~ g3 + x1 + x2, pr, D), "g3b", "x1", k = 1)
  expect_identical(r$treatment_type, "binary")
  ## a benchmark group with a square, and covariates interacted with each other
  r <- apesens(glm(y ~ d + x1 + I(x1^2) + x2, pr, D), "d",
               list(g = c("x1", "I(x1^2)")), k = 1, progress = FALSE)
  expect_true(all(is.finite(r$envelope$ape_lo)))
  r <- apesens(glm(y ~ d + g3 * x2 + x1, pr, D), "d", "x1", k = 1)
  expect_true(all(is.finite(r$envelope$ape_lo)))
})

test_that("a two-valued treatment that is not coded 0/1 is refused", {
  D <- make_cont()
  expect_error(apesens(glm(yb ~ tb12 + x1 + x2, pr, D), "tb12", "x1", k = 1),
               "not coded 0/1")
  expect_error(apesens(glm(yb ~ tbm + x1 + x2, pr, D), "tbm", "x1", k = 1),
               "not coded 0/1")
  expect_error(apesens_rv(glm(yb ~ tb12 + x1 + x2, pr, D), "tb12"),
               "not coded 0/1")
})

test_that("k is validated", {
  D <- make_cont()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  f01 <- glm(yb ~ tb + x1 + x2, pr, D)
  for (kk in list(-1, "2", c(1, NA), Inf, numeric(0))) {
    expect_error(apesens(fc, "d", "x1", k = kk), "`k` must be a numeric vector")
  }
  expect_error(apesens(f01, "tb", "x1", k = -1), "`k` must be a numeric vector")
  expect_error(apesens(fc, "d", "x1", mode = "observable", k = -1),
               "`k` must be a numeric vector")
  expect_error(apesens_aggregate(fc, "d", list("x1", "x2"), k = -1),
               "`k` must be a numeric vector")
  ## pairs: observable mode of a continuous treatment only
  r <- apesens(fc, "d", "x1", mode = "observable", k = list(c(1, 2), c(2, 1)))
  expect_equal(nrow(r$envelope), 2L)
  expect_error(apesens(fc, "d", "x1", k = list(c(1, 2))),
               "`k` must be a numeric vector")
  expect_error(apesens(f01, "tb", "x1", mode = "observable",
                       k = list(c(1, 2))), "must be a numeric vector")
  ## k = 0 is the naive estimate
  r <- apesens(fc, "d", "x1", k = 0)
  expect_equal(r$envelope$ape_lo, r$naive$ape, tolerance = 1e-12)
  ## a vector of names is not a benchmark
  expect_error(apesens(fc, "d", c("x1", "x2")), "named list")
})

test_that("apesens_aie_sbi() refuses a non-probit fit instead of mislabelling it", {
  D <- make_cont()
  set.seed(303)
  D$ya <- as.integer(0.3 * D$x1 + 0.3 * D$x2 + 0.4 * D$x1 * D$x2 +
                       0.3 * D$d + rnorm(nrow(D)) > 0)
  fl <- glm(ya ~ x1 * x2 + d, binomial("logit"), D)
  expect_error(apesens_aie_sbi(fl, c("x1", "x2"), "d", corpus = NULL),
               "needs a probit fit")
  ## apesens() does refit a logit as a probit, and says so
  fc <- glm(y ~ d + x1 + x2, pr, D)
  expect_message(
    r <- apesens(glm(y ~ d + x1 + x2, binomial("logit"), D), "d", "x1", k = 1),
    "re-fit as a probit")
  expect_equal(r$naive$ape, apesens(fc, "d", "x1", k = 1)$naive$ape,
               tolerance = 1e-10)
})

test_that("ignored arguments are announced", {
  D <- make_cont()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  f01 <- glm(yb ~ tb + x1 + x2, pr, D)
  ## After 1.1.0 `cluster` is used here (it gave a warning that it was not):
  ## a message says what it does, and a `vcov_fun` beside it keeps precedence.
  expect_message(apesens(fc, "d", "x1", k = 1, cluster = D$firm),
                 "cluster-robust covariance of the probit coefficients")
  expect_warning(apesens(fc, "d", "x1", k = 1, cluster = D$firm,
                         vcov_fun = stats::vcov),
                 "`cluster` is not used in this call")
  expect_message(apesens(f01, "tb", "x1", k = 1, mode = "structural_range"),
                 "is not available")
  ## After 1.1.0 the naive standard error of a binary treatment is clustered
  ## by `cluster` too, so the message that it was not is gone.
  expect_silent(rcl <- apesens(f01, "tb", "x1", k = 1, cluster = D$firm))
  expect_identical(rcl$naive_vcov, "cluster")
  expect_silent(apesens(f01, "tb", "x1", k = 1))
  skip_if_not_installed("sandwich")
  expect_message(apesens(f01, "tb", "x1", k = 1, vcov_fun = sandwich::vcovHC),
                 "naive standard error only")
  ## the cluster-robust covariance for a continuous treatment: cluster as a
  ## vector (a formula cannot be resolved in the internal refit)
  r <- apesens(fc, "d", "x1", k = 1,
               vcov_fun = function(f) sandwich::vcovCL(f, cluster = D$firm))
  expect_true(is.finite(r$naive$se))
  expect_false(isTRUE(all.equal(r$naive$se,
                                apesens(fc, "d", "x1", k = 1)$naive$se)))
})

test_that("a named cor_XU vector for a group is flagged", {
  D <- make_cont()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  g <- list(g = c("x1", "x2"))
  expect_warning(a <- apesens(fc, "d", g, cor_XU = c(x1 = 0.2, x2 = 0.1),
                              k = 1, progress = FALSE), "names are ignored")
  expect_silent(b <- apesens(fc, "d", g, cor_XU = list(c(x1 = 0.2, x2 = 0.1)),
                             k = 1, progress = FALSE))
  expect_false(isTRUE(all.equal(a$envelope$ape_lo, b$envelope$ape_lo)))
  expect_silent(apesens(fc, "d", "x1", cor_XU = c(low = 0, high = 0.2), k = 1))
})

test_that("the range table says how much of the cor_XU grid a row rests on", {
  D <- make_cont()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  r <- suppressWarnings(apesens(fc, "d", "x1", k = c(1, 2, 3)))
  e <- r$envelope
  expect_true(all(c("cells_ok", "cells") %in% names(e)))
  expect_equal(e$cells, rep(4L, 3))
  expect_equal(e$cells_ok[e$k == 1], 4L)
  expect_lt(e$cells_ok[e$k == 3], 4L)
  ## the count is the number of cor_XU priors with a toward-zero value
  d3 <- r$details[r$details$k == 3 & r$details$s_T * r$details$s_Y == 1, ]
  expect_equal(e$cells_ok[e$k == 3],
               length(unique(d3$cor_XU[is.finite(d3$ape)])))
  expect_output(print(r), "cells_ok < cells")
  skip_on_cran()
  b <- suppressWarnings(apesens(fc, "d", "x1", k = c(1, 2, 3), bootstrap = TRUE,
                                n_boot = 20, progress = FALSE))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_message(rows <- plot(r, boot = b), "another set of cor_XU priors")
  expect_true("n_boot_same" %in% names(rows))
  expect_equal(rows$n_boot_same[rows$label == "k = 1"], 20L)
  expect_lt(rows$n_boot_same[rows$label == "k = 2"], 20L)
})

test_that("a bootstrap leaves the caller's random-number stream alone", {
  D <- make_cont(n = 600)
  fc <- glm(y ~ d + x1 + x2, pr, D)
  set.seed(11)
  b1 <- apesens(fc, "d", "x1", k = 1, bootstrap = TRUE, n_boot = 3,
                progress = FALSE)
  a <- runif(1)
  set.seed(11); a0 <- runif(1)
  expect_identical(a, a0)
  ## and the resamples do not depend on the caller's stream
  set.seed(999)
  b2 <- apesens(fc, "d", "x1", k = 1, bootstrap = TRUE, n_boot = 3,
                progress = FALSE)
  expect_equal(b1$details$ape_mean, b2$details$ape_mean, tolerance = 1e-14)
})

test_that("a binary fit that does not reach a maximum is not reported as ok", {
  set.seed(12); n <- 2000
  X1 <- rnorm(n); X2 <- rexp(n) - 1; X3 <- rbinom(n, 1, 0.3); U <- rnorm(n)
  D <- as.integer(0.5 * X1 + 0.4 * X2 - 0.6 * X3 + 0.5 * U + rnorm(n) > 0)
  Y <- as.integer(-0.2 + 0.5 * D + 0.6 * X1 - 0.5 * X2 + 0.5 * X3 +
                    0.5 * U + rnorm(n) > 0)
  fb <- glm(Y ~ D + X1 + X2 + X3, pr)
  p <- apesens:::.binary_fit_parts(fb, "D")
  naive <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0)$ape
  ## r = 0.95 and 0.976: under 0.9.3 optim() returned its start values with
  ## convergence code 0, i.e. the naive APE with status "ok".
  f93 <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0.93)
  f95 <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0.95)
  f96 <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0.96)
  f98 <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0.976)
  expect_identical(f95$status, "ok")
  expect_gt(abs(f95$ape - naive), 0.1)
  ## the implied APE falls in r
  expect_gt(f93$ape, f95$ape); expect_gt(f95$ape, f96$ape)
  expect_gt(f96$ape, f98$ape)
  expect_true(is.finite(f95$se_coef) && is.finite(f95$se))
  ## a correlation at which no maximum is found: no value, a status of its own
  f999 <- apesens:::.fit_biprobit_fixed_r(p$Y, p$T_, p$X, 0.999)
  expect_identical(f999$status, "optim_stalled")
  expect_true(is.na(f999$ape) && is.na(f999$se))
  expect_false(identical(f999$convergence, 0L))
  ## the user-facing table at a multiple with |r| = 0.976
  r <- apesens(fb, "D", "X1", k = 6.2)
  expect_true(all(abs(r$details$ape - r$naive$ape) > 0.1))
  expect_true(all(r$details$status == "ok"))
  ## stipulated coordinates that imply |r| = 0.999
  bf <- binary_fixed_r(fb, "D", r2_T = 0.999, r2_Y = 0.999)
  expect_true(all(bf$status == "optim_stalled"))
  expect_true(all(is.na(bf$ape)))
})

test_that("the feasible-set count is confined to structural ranges", {
  skip_on_cran()
  D <- make_cont(n = 300)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot_msgs <- function(r, b) {
    msgs <- character(0)
    rows <- withCallingHandlers(
      plot(r, boot = b),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
      })
    list(rows = rows, msgs = msgs)
  }
  ## binary treatment: one value per sign product, no cor_XU cells
  f01 <- glm(yb ~ tb + x1 + x2, pr, D)
  r <- apesens(f01, "tb", "x1", k = 1)
  b <- apesens(f01, "tb", "x1", k = 1, bootstrap = TRUE, n_boot = 4,
               progress = FALSE)
  out <- plot_msgs(r, b)
  expect_false(any(grepl("another set of cor_XU priors", out$msgs)))
  expect_true(all(is.na(out$rows$n_boot_same)))
  ## observable mode of a continuous treatment: likewise
  fc <- glm(y ~ d + x1 + x2, pr, D)
  r <- apesens(fc, "d", "x1", mode = "observable", k = 1)
  b <- apesens(fc, "d", "x1", mode = "observable", k = 1, bootstrap = TRUE,
               n_boot = 4, progress = FALSE)
  out <- plot_msgs(r, b)
  expect_false(any(grepl("another set of cor_XU priors", out$msgs)))
  expect_true(all(is.na(out$rows$n_boot_same)))
})

test_that("formulas written with $ or [[ pass the guard and are still guarded", {
  D <- make_cont(n = 1000)
  r <- apesens(glm(D$y ~ D$d + D$x1 + D$x2, pr), "D$d", "D$x1", k = 1)
  expect_identical(r$treatment_type, "continuous")
  r0 <- apesens(glm(y ~ d + x1 + x2, pr, D), "d", "x1", k = 1)
  expect_equal(r$naive$ape, r0$naive$ape, tolerance = 1e-10)
  r <- apesens(glm(D[["yb"]] ~ D[["tb"]] + D[["x1"]] + D[["x2"]], pr),
               "D[[\"tb\"]]", "D[[\"x1\"]]", k = 1)
  expect_identical(r$treatment_type, "binary")
  ## 0.9.3 let these two through
  expect_error(apesens(glm(D$y ~ D$d * D$x2 + D$x1, pr), "D$d", "D$x1",
                       k = 1), "linearly and alone")
  expect_error(apesens(glm(D$y ~ D$d + I(D$d^2) + D$x1, pr), "D$d", "D$x1",
                       k = 1), "linearly and alone")
})

test_that("a binary fit that stops short of the maximum is finished", {
  ## Regressors on raw scales (a weight around 130, an age around 23). At a
  ## correlation of 0.001 the optimizer of 0.9.3 returned its start values,
  ## so the implied APE did not move with r at all. The APE falls smoothly
  ## in r: the slope between -0.001 and 0.001 must be that between -0.05
  ## and 0.05.
  set.seed(4); n <- 190
  w <- round(rnorm(n, 130, 30)); a <- round(rnorm(n, 23, 5))
  x3 <- rbinom(n, 1, 0.4); x4 <- rbinom(n, 1, 0.1)
  x6 <- rbinom(n, 1, 0.15); x7 <- rpois(n, 0.8)
  z1 <- (w - 130) / 30; z2 <- (a - 23) / 5
  tb <- as.integer(-0.3 + 0.1 * z1 - 0.3 * x3 + 0.3 * x6 + rnorm(n) > 0)
  y <- as.integer(-0.8 + 0.5 * tb - 0.3 * z1 + 0.1 * z2 + 0.4 * x3 +
                    0.6 * x4 + 0.5 * x6 + 0.1 * x7 + rnorm(n) > 0)
  X <- cbind(`(Intercept)` = 1, w = w, a = a, x3 = x3, x4 = x4, x6 = x6,
             x7 = x7)
  g <- function(r) apesens:::.fit_biprobit_fixed_r(y, tb, X, r, se = FALSE)$ape
  slope_wide <- (g(-0.05) - g(0.05)) / 0.1
  slope_narrow <- (g(-0.001) - g(0.001)) / 0.002
  expect_gt(slope_wide, 0.3)
  expect_gt(slope_narrow / slope_wide, 0.7)
  expect_lt(slope_narrow / slope_wide, 1.3)
})
