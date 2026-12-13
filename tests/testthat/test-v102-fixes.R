## Fix after version 1.0.1: a bootstrap table of apesens() shows an interval
## only where the same call without bootstrap has a value. Before, a multiple
## that the full sample cannot evaluate was shown with an interval from the
## resamples in which it happened to be evaluable.

pr <- binomial("probit")

## Continuous treatment; the benchmark X1 is strong, so that multiples of it
## become infeasible in the full sample and stay feasible in some resamples.
v102_cont <- function() {
  set.seed(12); n <- 1500
  X2 <- rnorm(n); Z1 <- 0.4 * X2 + rnorm(n); X1 <- 2 * Z1 + 5
  Xa <- 0.3 * X2 + rnorm(n); Xb <- 0.5 * Xa + rnorm(n)
  U <- rnorm(n)
  T_ <- 1 + 0.4 * Z1 + 0.3 * X2 + 0.25 * Xa + 0.15 * Xb + 0.4 * U + rnorm(n)
  eta <- -0.2 + 0.5 * T_ - 0.3 * Z1 + 0.2 * X2 + 0.2 * Xa + 0.25 * Xb + 0.3 * U
  data.frame(Y = as.integer(eta + rnorm(n) > 0), T_, X1, X2, Xa, Xb)
}
v102_fit <- function(d) glm(Y ~ T_ + X1 + X2 + Xa + Xb, pr, d)

test_that("strict mode with bootstrap has no interval where the full sample has no value", {
  fit <- v102_fit(v102_cont())
  fr <- apesens(fit, "T_", "X1", mode = "structural_strict", k = c(1, 2))
  bt <- apesens(fit, "T_", "X1", mode = "structural_strict", k = c(1, 2),
                bootstrap = TRUE, n_boot = 40, progress = FALSE)
  ## the design: k = 2 is infeasible in the full sample and feasible in some
  ## resamples
  expect_identical(fr$details$status, c("ok", "ceiling_exceeded"))
  expect_true(is.na(fr$details$ape[2]))
  det <- as.data.frame(bt$details)
  expect_gt(det$n_boot_ok[det$k == 2], 0)
  expect_true(is.finite(det$ape_lo[det$k == 2]))
  ## the table: no value at k = 2 (1.0.1 showed the mean and the percentile
  ## interval of those resamples), the count and the full sample's status
  env <- bt$envelope
  e2 <- env[env$k == 2, ]
  expect_true(all(is.na(c(e2$ape, e2$se, e2$ape_lo, e2$ape_hi))))
  expect_identical(e2$status, "ceiling_exceeded")
  expect_identical(e2$n_boot_ok, det$n_boot_ok[det$k == 2])
  expect_identical(e2$n_boot, 40L)
  ## a multiple with a full-sample value is summarised as before
  e1 <- env[env$k == 1, ]; d1 <- det[det$k == 1, ]
  expect_identical(c(e1$ape, e1$se, e1$ape_lo, e1$ape_hi),
                   c(d1$ape_mean, d1$ape_sd, d1$ape_lo, d1$ape_hi))
  expect_identical(e1$status, "ok")
  out <- paste(capture.output(print(bt)), collapse = "\n")
  expect_match(out, "No interval (NA) at k = 2", fixed = TRUE)
})

test_that("the default mode with bootstrap rests on the cells that have a value in the full sample", {
  fit <- v102_fit(v102_cont())
  ks <- c(1, 2, 3.5); rho <- c(-0.2, 0, 0.2)
  fr <- apesens(fit, "T_", "X1", cor_XU = rho, k = ks)
  bt <- apesens(fit, "T_", "X1", cor_XU = rho, k = ks,
                bootstrap = TRUE, n_boot = 40, progress = FALSE)
  det <- as.data.frame(bt$details); env <- bt$envelope
  ## the design: full grid at k = 1, part of it at k = 2, nothing at k = 3.5,
  ## where some resamples still have a value
  expect_identical(fr$envelope$cells_ok, c(3L, 1L, 0L))
  expect_true(is.na(fr$envelope$ape_lo[3]))
  expect_gt(max(det$n_boot_ok[det$k == 3.5]), 0)
  ## `$details` keeps its layout
  expect_identical(names(det),
                   c("benchmark", "k", "cor_XU", "rho_label", "s_T", "s_Y",
                     "n_boot_ok", "ape_mean", "ape_sd", "ape_lo", "ape_hi",
                     "root"))
  expect_false(is.null(attr(bt$details, "per_boot")))
  ## the table: the columns of 1.0.1 and the counts
  expect_identical(names(env),
                   c("benchmark", "k", "ape_envelope_lo", "ape_envelope_hi",
                     "width", "ape_lo", "ape_hi", "cells_ok", "cells",
                     "n_boot_min", "n_boot"))
  expect_identical(env$cells_ok, fr$envelope$cells_ok)
  expect_identical(env$cells, fr$envelope$cells)
  expect_true(all(env$n_boot == 40L))
  ## no interval at the multiple without a full-sample value
  e3 <- env[env$k == 3.5, ]
  expect_true(all(is.na(c(e3$ape_lo, e3$ape_hi, e3$width,
                          e3$ape_envelope_lo, e3$ape_envelope_hi))))
  expect_identical(e3$n_boot_min, 0L)
  ## elsewhere: the hull over the cells that have a value in the full sample
  key <- function(z) paste(z$k, z$rho_label, z$s_T, z$s_Y, z$root)
  full_ok <- key(fr$details)[!is.na(fr$details$ape)]
  for (kv in c(1, 2)) {
    sub <- det[det$k == kv, ]
    use <- key(sub) %in% full_ok
    e <- env[env$k == kv, ]
    expect_identical(e$ape_lo, min(sub$ape_lo[use]))
    expect_identical(e$ape_hi, max(sub$ape_hi[use]))
    expect_identical(e$n_boot_min, min(sub$n_boot_ok[use]))
    expect_identical(c(e$ape_envelope_lo, e$ape_envelope_hi, e$width),
                     c(e$ape_lo, e$ape_hi, e$ape_hi - e$ape_lo))
  }
  ## at k = 1 every cell has a value, so the row is the hull over all cells,
  ## as in 1.0.1; at k = 2 the cells without a full-sample value are left out
  s1 <- det[det$k == 1, ]
  expect_identical(c(env$ape_lo[1], env$ape_hi[1]),
                   c(min(s1$ape_lo), max(s1$ape_hi)))
  s2 <- det[det$k == 2, ]
  expect_true(any(!(key(s2) %in% full_ok) & !is.na(s2$ape_lo)))
  out <- paste(capture.output(print(bt)), collapse = "\n")
  expect_match(out, "No interval (NA) at k = 3.5", fixed = TRUE)
  expect_match(out, "Rows with cells_ok < cells (k = 2)", fixed = TRUE)
  ## plot() and the simultaneous interval read `$details`, not the table
  si <- suppressWarnings(apesens_simultaneous(fr, bt))
  expect_identical(si$status[si$k == 3.5], "no_candidate")
})

test_that("a bootstrap table without infeasible multiples has no note", {
  fit <- v102_fit(v102_cont())
  bt <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = 1,
                bootstrap = TRUE, n_boot = 20, progress = FALSE)
  expect_identical(bt$envelope$n_boot_min, 20L)
  expect_identical(c(bt$envelope$cells_ok, bt$envelope$cells), c(2L, 2L))
  out <- paste(capture.output(print(bt)), collapse = "\n")
  expect_false(grepl("No interval", out, fixed = TRUE))
  expect_false(grepl("Rows with", out, fixed = TRUE))
})

test_that("observable mode with bootstrap has no value where k times a partial R2 reaches one", {
  fit <- v102_fit(v102_cont())
  r2 <- apesens(fit, "T_", "X1", mode = "observable", k = 1)$envelope
  r2m <- max(r2$r2_T_ach, r2$r2_Y_ach)
  ks <- c(1, round(1.02 / r2m, 2))
  fr <- apesens(fit, "T_", "X1", mode = "observable", k = ks)
  bt <- apesens(fit, "T_", "X1", mode = "observable", k = ks,
                bootstrap = TRUE, n_boot = 40, progress = FALSE)
  ## the design: no value in the full sample at the second multiple, a value
  ## in some resamples
  expect_true(is.na(fr$envelope$ape[2]))
  det <- as.data.frame(bt$details)
  expect_gt(max(det$n_boot_ok[det$kT == ks[2]]), 0)
  env <- bt$envelope
  e2 <- env[env$kT == ks[2], ]
  expect_true(all(is.na(c(e2$ape, e2$se, e2$ape_lo, e2$ape_hi))))
  expect_true(e2$capped)
  expect_gt(e2$n_boot_ok, 0)
  expect_identical(e2$n_boot, 40L)
  e1 <- env[env$kT == 1, ]
  expect_true(all(is.finite(c(e1$ape, e1$se, e1$ape_lo, e1$ape_hi))))
  expect_identical(e1$n_boot_ok, 40L)
  expect_false(e1$capped)
})

test_that("a binary treatment with bootstrap has no interval at an inadmissible multiple", {
  set.seed(21); n <- 800
  X2 <- rnorm(n); X1 <- 0.4 * X2 + rnorm(n); U <- rnorm(n)
  D <- as.integer(-0.1 + 0.5 * X1 + 0.3 * X2 + 0.5 * U + rnorm(n) > 0)
  Y <- as.integer(-0.2 + 0.6 * D + 0.4 * X1 + 0.3 * X2 + 0.4 * U + rnorm(n) > 0)
  fit <- glm(Y ~ D + X1 + X2, pr, data.frame(Y, D, X1, X2))
  b1 <- apesens(fit, "D", "X1", k = 1)$envelope
  ks <- c(1, round(1.02 / max(b1$r2_T, b1$r2_Y), 2))
  fr <- apesens(fit, "D", "X1", k = ks)
  bt <- apesens(fit, "D", "X1", k = ks, bootstrap = TRUE, n_boot = 30,
                progress = FALSE)
  expect_identical(fr$envelope$status, c("ok", "inadmissible"))
  det <- as.data.frame(bt$details)
  expect_gt(max(det$n_boot_ok[det$k == ks[2]]), 0)
  env <- bt$envelope
  expect_identical(env$status, c("ok", "inadmissible"))
  expect_true(all(is.na(c(env$ape_lo[2], env$ape_hi[2], env$width[2]))))
  expect_identical(env$n_boot_min[2], 0L)
  ## the admissible multiple: the range over the two sign products, as before
  s1 <- det[det$k == 1, ]
  expect_identical(c(env$ape_lo[1], env$ape_hi[1]),
                   c(min(s1$ape_lo), max(s1$ape_hi)))
  expect_identical(env$n_boot_min[1], min(s1$n_boot_ok))
  out <- paste(capture.output(print(bt)), collapse = "\n")
  expect_match(out, "NA rows are inadmissible", fixed = TRUE)
})

test_that("a bootstrap call leaves the caller's random-number stream as it was", {
  d <- v102_cont()[1:400, ]
  fit <- v102_fit(d)
  for (eng in c("closed_form", "construction")) {
    set.seed(99); s0 <- .Random.seed
    bt <- suppressWarnings(apesens(fit, "T_", "X1", cor_XU = 0, k = 1,
                                   engine = eng, bootstrap = TRUE, n_boot = 4,
                                   progress = FALSE))
    expect_identical(.Random.seed, s0)
  }
})

## plot() of a strict-mode result: one cell per multiple, no sign branch to
## select. Before, rows and resamples were selected by the sign product.

test_that("plot() of a strict-mode result keeps the multiples with a value when another is infeasible", {
  fit <- v102_fit(v102_cont())
  fr <- apesens(fit, "T_", "X1", mode = "structural_strict", k = c(1, 2))
  ## the design: the benchmark's own branch moves the estimate away from
  ## zero, and k = 2 is infeasible
  expect_identical(as.integer(fr$details$sign_product[1]),
                   -as.integer(sign(fr$naive$ape)))
  expect_true(is.na(fr$details$ape[2]))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  p <- suppressMessages(plot(fr))
  expect_identical(p$k, c(NA, 1, 2))
  expect_identical(c(p$lo[2], p$hi[2]), rep(fr$details$ape[1], 2))
  expect_true(is.na(p$lo[3]))
  bt <- apesens(fit, "T_", "X1", mode = "structural_strict", k = c(1, 2),
                bootstrap = TRUE, n_boot = 40, progress = FALSE)
  det <- as.data.frame(bt$details)
  pb <- suppressMessages(plot(fr, boot = bt))
  expect_identical(pb$k, c(NA, 1, 2))
  ## k = 1: the percentile interval of the bootstrap table
  expect_equal(c(pb$int_lo[2], pb$int_hi[2]),
               c(det$ape_lo[1], det$ape_hi[1]), tolerance = 1e-12)
  expect_identical(pb$n_boot_ok[2], 40L)
  ## k = 2: no interval, and the count of the resamples with a value
  expect_true(all(is.na(c(pb$int_lo[3], pb$int_hi[3]))))
  expect_identical(pb$n_boot_ok[3], det$n_boot_ok[2])
})

test_that("plot() of a strict-mode bootstrap uses every resample, whatever the sign of the benchmark's branch", {
  set.seed(31); n <- 600
  X1 <- rnorm(n); Xw <- 0.3 * X1 + rnorm(n); U <- rnorm(n)
  T_ <- 0.5 * X1 + 0.25 * Xw + 0.4 * U + rnorm(n)
  Y <- as.integer(-0.1 + 0.5 * T_ + 0.3 * X1 + 0.02 * Xw + 0.3 * U + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1 + Xw, pr, data.frame(Y, T_, X1, Xw))
  fr <- apesens(fit, "T_", "Xw", mode = "structural_strict", k = c(1, 2))
  bt <- apesens(fit, "T_", "Xw", mode = "structural_strict", k = c(1, 2),
                bootstrap = TRUE, n_boot = 40, progress = FALSE)
  ## the design: a weak benchmark, whose own sign product differs between
  ## resamples
  per <- attr(bt$details, "per_boot")
  expect_true(all(c(-1, 1) %in% per$sign_product[per$k == 1]))
  det <- as.data.frame(bt$details)
  expect_identical(det$n_boot_ok, c(40L, 40L))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  pb <- suppressMessages(plot(fr, boot = bt))
  expect_identical(pb$n_boot_ok[2:3], c(40L, 40L))
  expect_equal(pb$int_lo[2:3], det$ape_lo, tolerance = 1e-12)
  expect_equal(pb$int_hi[2:3], det$ape_hi, tolerance = 1e-12)
  ## the interval contains the value it belongs to (it did not at k = 2)
  expect_true(all(pb$int_lo[2:3] < pb$lo[2:3] & pb$hi[2:3] < pb$int_hi[2:3]))
})
