## v0.9.2: the sensitivity curve on the latent-error correlation axis
## (plot_sensitivity_curve) and the benchmark-ranges plot (plot method for
## apesens() results). Every plot is drawn on a null device.

## `pt`, `py`: loadings of the benchmark X1 on the treatment and the outcome.
## With the defaults X1 is a strong benchmark, and since v0.9.3 (inversion
## under k) two and three times its strength are infeasible; tests that need
## evaluable multiples up to 3 use a weaker benchmark (pt = py = 0.2).
.pl_cont <- function(seed = 1, n = 1000, b = 0.5, pt = 0.5, py = 0.7) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  T_ <- pt * X1 + 0.3 * X2 + 0.3 * U + rnorm(n)
  Y <- as.integer(b * T_ - 0.2 + py * X1 + 0.4 * X2 + 0.7 * U + rnorm(n) > 0)
  data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
}
.pl_bin <- function(seed = 6, n = 800, b = 0.25) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rbinom(n, 1, 0.3); U <- rnorm(n)
  D <- as.integer(-0.2 + 0.4 * X1 + 0.3 * X2 + 0.5 * U + rnorm(n) > 0)
  Y <- as.integer(-0.5 + 0.3 * X1 + 0.5 * X2 + b * D + 0.5 * U + rnorm(n) > 0)
  data.frame(Y = Y, D = D, X1 = X1, X2 = X2)
}
.pl_dev <- function(code) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}
.pl_r <- function(a, b, sp = 1) sp * sqrt(a * b / (1 - a + a * b))

test_that("the diagonal coordinate inverts the map from the coordinate to r", {
  x <- c(0, 0.01, 0.16, 0.24, 0.5, 0.9)
  expect_equal(apesens:::.r_to_diag(apesens:::.r_from_coordinate(x, x)), x,
               tolerance = 1e-12)
  expect_equal(apesens:::.r_to_diag(-apesens:::.r_from_coordinate(x, x)), x,
               tolerance = 1e-12)
})

test_that("continuous T: the curve at r = 0 is the naive APE and SE", {
  d <- .pl_cont()
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "T_", "X1")
  cv <- plot_sensitivity_curve(fit, "T_", plot = FALSE)
  expect_s3_class(cv, "apesens_curve")
  at0 <- cv$curve[cv$curve$r == 0, ]
  expect_equal(nrow(at0), 1L)
  expect_equal(at0$ape, res$naive$ape, tolerance = 1e-12)
  expect_equal(at0$se, res$naive$se, tolerance = 1e-12)
  expect_equal(cv$naive$ape, res$naive$ape, tolerance = 1e-12)
  ## decreasing in r, band around the curve
  expect_true(all(diff(cv$curve$ape) < 0))
  expect_true(all(cv$curve$lo < cv$curve$ape & cv$curve$ape < cv$curve$hi))
  ## a grid that leaves out 0 still gets the naive point
  cv2 <- plot_sensitivity_curve(fit, "T_", r = c(0.1, 0.2), plot = FALSE)
  expect_equal(cv2$curve$r, c(0, 0.1, 0.2))
})

test_that("continuous T: the curve at a benchmark coordinate is apesens()'s value", {
  d <- .pl_cont()
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  ## observable strength: every sign branch, APE and SE
  obs <- apesens(fit, "T_", "X1", mode = "observable")
  od <- obs$details
  r_o <- .pl_r(od$r2_T_ach, od$r2_Y_ach, od$s_T * od$s_Y)
  cv <- plot_sensitivity_curve(fit, "T_", r = unique(r_o), plot = FALSE)
  ix <- match(r_o, cv$curve$r)
  expect_false(anyNA(ix))
  expect_equal(cv$curve$ape[ix], od$ape, tolerance = 1e-10)
  expect_equal(cv$curve$se[ix], od$se, tolerance = 1e-10)
  ## structural range: every (k, cor_XU, sign) cell
  str <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2))
  sd_ <- str$details[str$details$status == "ok", ]
  r_s <- .pl_r(sd_$r2_T_ach, sd_$r2_Y_ach, sd_$s_T * sd_$s_Y)
  cv <- plot_sensitivity_curve(fit, "T_", r = unique(r_s), plot = FALSE)
  ix <- match(r_s, cv$curve$r)
  expect_equal(cv$curve$ape[ix], sd_$ape, tolerance = 1e-10)
  expect_equal(cv$curve$se[ix], sd_$se, tolerance = 1e-10)
  ## robust covariance is passed through
  skip_if_not_installed("sandwich")
  vf <- function(f) sandwich::vcovHC(f, type = "HC1")
  obs_r <- apesens(fit, "T_", "X1", mode = "observable", vcov_fun = vf)
  cv_r <- plot_sensitivity_curve(fit, "T_", r = unique(r_o), vcov_fun = vf,
                                 plot = FALSE)
  expect_equal(cv_r$curve$se[match(r_o, cv_r$curve$r)], obs_r$details$se,
               tolerance = 1e-10)
  expect_false(isTRUE(all.equal(cv_r$curve$se, cv$curve$se)))
})

test_that("continuous T: the positions table locates the multiples on the curve", {
  d <- .pl_cont(pt = 0.2, py = 0.2)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  obs <- apesens(fit, "T_", "X1", mode = "observable")
  str <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2))
  cv <- plot_sensitivity_curve(fit, "T_", result = list(obs, str),
                               plot = FALSE)
  p <- cv$positions
  expect_setequal(unique(p$anchoring), c("observable", "structural"))
  expect_equal(nrow(p), 2L * 3L * 2L)       # 2 results x 3 multiples x 2 sign products
  ev <- function(r) plot_sensitivity_curve(fit, "T_", r = r, plot = FALSE)$curve
  for (i in seq_len(nrow(p))) {
    cu <- ev(c(p$r_lo[i], p$r_hi[i]))
    ## APE is decreasing in r: the low end of r carries the high APE
    expect_equal(cu$ape[cu$r == p$r_lo[i]], p$ape_hi[i], tolerance = 1e-10)
    expect_equal(cu$ape[cu$r == p$r_hi[i]], p$ape_lo[i], tolerance = 1e-10)
  }
  ## observable entries are points, structural ones are ranges over cor_XU
  expect_true(all(p$r_lo[p$anchoring == "observable"] ==
                    p$r_hi[p$anchoring == "observable"]))
  expect_true(all(p$r_lo[p$anchoring == "structural"] <
                    p$r_hi[p$anchoring == "structural"]))
  expect_equal(p$toward_zero, p$sign_prod == 1L)
  ## the toward-zero structural range is the range apesens() prints
  tz <- p[p$anchoring == "structural" & p$toward_zero, ]
  expect_equal(tz$ape_lo, str$envelope$ape_lo, tolerance = 1e-12)
  expect_equal(tz$ape_hi, str$envelope$ape_hi, tolerance = 1e-12)
  ## side = "toward_zero" keeps one sign product
  cv_t <- plot_sensitivity_curve(fit, "T_", result = list(obs, str),
                                 side = c("both", "toward_zero"), plot = FALSE)
  expect_equal(nrow(cv_t$positions), 6L + 3L)
})

test_that("continuous T: the crossings are the robustness values on the r scale", {
  d <- .pl_cont()
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  cv <- plot_sensitivity_curve(fit, "T_", plot = FALSE)
  rv <- apesens_rv(fit, "T_")
  cr <- cv$crossings
  expect_identical(cr$what, c("zero", "interval"))
  expect_true(all(cr$status == "ok"))
  ## apesens_rv() finds its roots with tolerance 1e-4
  expect_lt(abs(cr$rv[cr$what == "zero"] - rv$rv_q), 2e-4)
  expect_lt(abs(cr$rv[cr$what == "interval"] - rv$rv_qa), 2e-4)
  expect_lt(abs(cr$r[cr$what == "zero"] -
                  apesens:::.r_from_coordinate(rv$rv_q, rv$rv_q)), 2e-4)
  expect_lt(abs(cr$r[cr$what == "interval"] -
                  apesens:::.r_from_coordinate(rv$rv_qa, rv$rv_qa)), 2e-4)
  ## the curve is zero, and its band touches zero, at the two crossings
  at <- plot_sensitivity_curve(fit, "T_", r = cr$r, plot = FALSE)$curve
  expect_equal(at$ape[at$r == cr$r[1]], 0, tolerance = 1e-12)
  expect_equal(at$lo[at$r == cr$r[2]], 0, tolerance = 1e-9)
  expect_lt(cr$r[2], cr$r[1])
  ## another level moves the interval crossing only
  cv90 <- plot_sensitivity_curve(fit, "T_", alpha = 0.10, plot = FALSE)
  expect_equal(cv90$crossings$r[1], cr$r[1])
  expect_gt(cv90$crossings$r[2], cr$r[2])
})

test_that("a negative naive APE has its crossings at negative r (mirror of -T)", {
  d <- .pl_cont(seed = 3)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  d2 <- d; d2$T_ <- -d$T_
  fit2 <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d2)
  cv <- plot_sensitivity_curve(fit, "T_", plot = FALSE)
  cv2 <- plot_sensitivity_curve(fit2, "T_", r = -cv$curve$r, plot = FALSE)
  expect_equal(cv2$direction, -1)
  expect_lt(cv2$naive$ape, 0)
  ## APE'(r) = -APE(-r), same standard error
  m <- match(-cv$curve$r, cv2$curve$r)
  expect_equal(cv2$curve$ape[m], -cv$curve$ape, tolerance = 1e-10)
  expect_equal(cv2$curve$se[m], cv$curve$se, tolerance = 1e-10)
  expect_equal(cv2$crossings$r, -cv$crossings$r, tolerance = 1e-8)
  expect_true(all(cv2$crossings$r < 0))
  expect_equal(cv2$crossings$rv, cv$crossings$rv, tolerance = 1e-8)
  ## default grid extends on the toward-zero side, which is now the negative one
  cv2d <- plot_sensitivity_curve(fit2, "T_", plot = FALSE)
  expect_lt(min(cv2d$curve$r), -0.55)
  expect_equal(max(cv2d$curve$r), 0.4)
  ## benchmark multiples: toward zero is the negative sign product
  obs2 <- apesens(fit2, "T_", "X1", mode = "observable")
  p <- plot_sensitivity_curve(fit2, "T_", result = obs2, side = "toward_zero",
                              plot = FALSE)$positions
  expect_true(all(p$sign_prod == -1L) && all(p$r_hi < 0))
  expect_equal(p$ape_lo, obs2$envelope$ape[order(obs2$envelope$kT)],
               tolerance = 1e-12)
  .pl_dev(expect_silent(plot_sensitivity_curve(fit2, "T_", result = obs2)))
})

test_that("an insignificant naive estimate has its interval crossing at r = 0", {
  ## a true effect of -0.10 against upward confounding: naive z about 0.6
  d <- .pl_cont(seed = 6, n = 300, b = -0.10)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  nv <- apesens(fit, "T_", "X1")$naive
  expect_lt(abs(nv$t), 1.5)
  cv <- .pl_dev(plot_sensitivity_curve(fit, "T_"))
  expect_identical(cv$crossings$status[2], "at_zero")
  expect_equal(cv$crossings$r[2], 0)
  expect_output(print(cv), "already includes zero")
})

test_that("plotting the curve returns the data invisibly and restores par", {
  d <- .pl_cont()
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  obs <- apesens(fit, "T_", "X1", mode = "observable")
  str <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2))
  .pl_dev({
    op <- graphics::par(no.readonly = TRUE)
    expect_invisible(plot_sensitivity_curve(fit, "T_"))
    cv <- plot_sensitivity_curve(fit, "T_")
    expect_null(cv$positions)
    expect_named(cv$curve, c("r", "ape", "se", "lo", "hi", "status"))
    ## without benchmark multiples the current panel and margins are used
    expect_equal(graphics::par("mar"), op$mar)
    expect_invisible(plot_sensitivity_curve(fit, "T_", result = list(obs, str)))
    cv2 <- plot_sensitivity_curve(
      fit, "T_", result = list(obs, str), main = "title", col = "darkred",
      xlim = c(-0.3, 0.5), annotate = FALSE)
    expect_s3_class(cv2$positions, "data.frame")
    ## the two-panel layout is undone afterwards
    expect_equal(graphics::par("mfrow"), op$mfrow)
    expect_equal(graphics::par("mar"), op$mar)
    ## redraw from the returned object; positions can be added at that stage
    expect_invisible(plot(cv2))
    cv3 <- plot(cv, result = str, side = "toward_zero")
    expect_equal(nrow(cv3$positions), 3L)
    expect_equal(cv3$curve, cv$curve)
  })
  expect_output(print(cv2), "Benchmark multiples on the r axis")
  expect_output(print(cv2), "effect is zero")
})

test_that("bootstrap results supply whiskers and interval lines (continuous T)", {
  skip_on_cran()
  d <- .pl_cont(n = 600, pt = 0.2, py = 0.2)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  obs <- apesens(fit, "T_", "X1", mode = "observable", k = 1:2)
  str <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = 1:2)
  obs_b <- apesens(fit, "T_", "X1", mode = "observable", k = 1:2,
                   bootstrap = TRUE, n_boot = 40, progress = FALSE)
  str_b <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = 1:2,
                   bootstrap = TRUE, n_boot = 40, progress = FALSE)
  ## the benchmark is re-estimated in every resample
  pb <- attr(obs_b$details, "per_boot")
  expect_gt(stats::sd(pb$r2_T_ach[pb$kT == 1 & pb$s_T == 1 & pb$s_Y == 1]), 0)

  cv <- .pl_dev(plot_sensitivity_curve(fit, "T_", result = list(obs, str),
                                       boot = list(obs_b, str_b)))
  p <- cv$positions
  expect_true(all(is.finite(p$w_lo) & is.finite(p$w_hi)))
  expect_true(all(p$w_lo < p$w_hi))
  expect_true(all(p$n_boot == 40L & p$n_boot_ok <= 40L))
  ## whisker of a point = percentile limits of the resampled position
  r1 <- .pl_r(pb$r2_T_ach, pb$r2_Y_ach)[pb$kT == 1 & pb$s_T == 1 & pb$s_Y == 1]
  w1 <- p[p$anchoring == "observable" & p$k == 1 & p$sign_prod == 1, ]
  expect_equal(c(w1$w_lo, w1$w_hi),
               as.numeric(stats::quantile(r1, c(0.025, 0.975))),
               tolerance = 1e-12)
  ## mirrored for the other sign product
  w1m <- p[p$anchoring == "observable" & p$k == 1 & p$sign_prod == -1, ]
  expect_equal(c(w1m$w_lo, w1m$w_hi), -c(w1$w_hi, w1$w_lo), tolerance = 1e-12)
  ## a NULL entry leaves that result without whiskers
  cv_n <- plot_sensitivity_curve(fit, "T_", result = list(obs, str),
                                 boot = list(NULL, str_b), plot = FALSE)
  expect_true(all(is.na(cv_n$positions$w_lo[cv_n$positions$series == 1])))
  expect_true(all(is.finite(cv_n$positions$w_lo[cv_n$positions$series == 2])))

  ## ranges plot, observable: the interval is the bootstrap's own percentile CI
  to <- .pl_dev(plot(obs, boot = obs_b))
  bo <- to[to$kind != "naive", ]
  eb <- obs_b$envelope[order(obs_b$envelope$kT), ]
  expect_equal(bo$int_lo, eb$ape_lo, tolerance = 1e-12)
  expect_equal(bo$int_hi, eb$ape_hi, tolerance = 1e-12)
  expect_equal(bo$est, obs$envelope$ape[order(obs$envelope$kT)],
               tolerance = 1e-12)
  expect_equal(attr(to, "boot_level"), 0.95)
  ## ranges plot, structural: resampled ends, on the toward-zero cells only
  ts <- .pl_dev(plot(str, boot = str_b))
  bs <- ts[ts$kind != "naive", ]
  expect_equal(bs$lo, str$envelope$ape_lo, tolerance = 1e-12)
  expect_equal(bs$hi, str$envelope$ape_hi, tolerance = 1e-12)
  bd <- str_b$details
  tw <- bd[bd$s_T * bd$s_Y == sign(str$naive$ape), ]
  cell_lo <- tapply(tw$ape_lo, tw$k, min); cell_hi <- tapply(tw$ape_hi, tw$k, max)
  expect_true(all(bs$int_lo <= as.numeric(cell_lo) + 1e-12))
  expect_true(all(bs$int_hi >= as.numeric(cell_hi) - 1e-12))
  ## and it is not the all-branches envelope the bootstrap result prints
  expect_true(all(bs$int_hi < str_b$envelope$ape_hi))
  pbs <- attr(bd, "per_boot")
  pbs <- pbs[pbs$k == 1 & pbs$s_T * pbs$s_Y == sign(str$naive$ape) &
               is.finite(pbs$ape), ]
  expect_equal(bs$int_lo[1],
               as.numeric(stats::quantile(tapply(pbs$ape, pbs$boot_rep, min), 0.025)),
               tolerance = 1e-12)
  expect_equal(bs$int_hi[1],
               as.numeric(stats::quantile(tapply(pbs$ape, pbs$boot_rep, max), 0.975)),
               tolerance = 1e-12)
})

test_that("plot(<apesens_result>) returns the drawn rows for every mode", {
  d <- .pl_cont(pt = 0.2, py = 0.2)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  str <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2))
  .pl_dev({
    op <- graphics::par(no.readonly = TRUE)
    expect_invisible(plot(str))
    tb <- plot(str)
    expect_equal(graphics::par("mai"), op$mai)
  })
  expect_identical(tb$kind, c("naive", "range", "range", "range"))
  expect_identical(tb$label[1], "Naive (95% CI)")
  expect_identical(tb$label[-1], paste0("k = ", 1:3))
  expect_equal(tb$est[1], str$naive$ape)
  expect_equal(c(tb$int_lo[1], tb$int_hi[1]),
               str$naive$ape + c(-1, 1) * stats::qnorm(0.975) * str$naive$se)
  expect_equal(tb$lo[-1], str$envelope$ape_lo, tolerance = 1e-12)
  expect_equal(tb$hi[-1], str$envelope$ape_hi, tolerance = 1e-12)
  ## no bootstrap, no interval at a benchmark multiple
  expect_true(all(is.na(tb$int_lo[-1])))
  expect_identical(attr(tb, "anchoring"), "structural")
  tb90 <- .pl_dev(plot(str, alpha = 0.10, legend = FALSE, main = "m"))
  expect_identical(tb90$label[1], "Naive (90% CI)")

  obs <- apesens(fit, "T_", "X1", mode = "observable")
  to <- .pl_dev(plot(obs))
  expect_identical(to$kind[-1], rep("value", 3))
  expect_equal(to$est[-1], obs$envelope$ape[order(obs$envelope$kT)])

  sst <- apesens(fit, "T_", "X1", mode = "structural_strict")
  tst <- .pl_dev(plot(sst))
  expect_equal(tst$est[-1], sst$details$ape)
  cvs <- .pl_dev(plot_sensitivity_curve(fit, "T_", result = sst))
  expect_identical(unique(cvs$positions$anchoring), "structural (strict)")
  expect_equal(cvs$positions$r_lo,
               .pl_r(sst$details$r2_T, sst$details$r2_Y), tolerance = 1e-12)

  ## two groups: one block of rows per group, each with its own range (the
  ## stored envelope pools groups; the plot reads the per-cell table)
  two <- apesens(fit, "T_", list(first = "X1", second = "X2"),
                 cor_XU = c(0, 0.2), k = 1:2)
  t2 <- .pl_dev(plot(two))
  expect_identical(t2$label[-1], c("first, k = 1", "first, k = 2",
                                   "second, k = 1", "second, k = 2"))
  dt <- two$details[two$details$s_T * two$details$s_Y == 1 &
                      two$details$status == "ok", ]
  expect_equal(t2$lo[-1], as.numeric(tapply(dt$ape, list(dt$k, dt$benchmark), min)),
               tolerance = 1e-12)
  expect_equal(t2$hi[-1], as.numeric(tapply(dt$ape, list(dt$k, dt$benchmark), max)),
               tolerance = 1e-12)
  cv2 <- .pl_dev(plot_sensitivity_curve(fit, "T_", result = two))
  expect_setequal(unique(cv2$positions$benchmark), c("first", "second"))
})

test_that("binary T: curve, crossings and benchmark positions", {
  d <- .pl_bin()
  fit <- glm(Y ~ D + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "D", "X1", k = c(1, 2))
  ok <- res$details[res$details$status == "ok", ]
  cv <- .pl_dev(plot_sensitivity_curve(fit, "D", result = res,
                                       r = sort(c(-0.2, 0.2, 0.4, ok$r))))
  expect_identical(cv$treatment_type, "binary")
  ## r = 0 is the naive APE
  expect_equal(cv$curve$ape[cv$curve$r == 0], res$naive$ape, tolerance = 1e-5)
  expect_equal(cv$naive$ape, res$naive$ape, tolerance = 1e-5)
  ## the curve at the benchmark positions is apesens()'s implied APE
  expect_equal(cv$curve$ape[match(ok$r, cv$curve$r)], ok$ape, tolerance = 1e-5)
  expect_equal(cv$curve$se[match(ok$r, cv$curve$r)], ok$se, tolerance = 1e-4)
  expect_true(all(cv$curve$status == "ok"))
  expect_true(all(diff(cv$curve$ape) < 0))
  ## positions come straight from the result
  p <- cv$positions
  expect_equal(sort(p$r_lo), sort(ok$r))
  expect_identical(unique(p$anchoring), "observable")
  ## crossings against apesens_rv() (its binary roots have tolerance 1e-3)
  rv <- apesens_rv(fit, "D", n_grid = 3, cap_r2 = 0.7)
  cr <- cv$crossings
  expect_true(all(cr$status == "ok"))
  expect_lt(abs(cr$rv[1] - rv$rv_q), 2e-3)
  expect_lt(abs(cr$rv[2] - rv$rv_qa), 2e-3)
  expect_lt(cr$r[2], cr$r[1])
  ## the implied APE is zero at the diagonal coordinate of the first crossing
  at <- binary_fixed_r(fit, "D", cr$rv[1], cr$rv[1], sign_prod = 1L)
  expect_equal(at$r, cr$r[1], tolerance = 1e-10)
  expect_lt(abs(at$ape), 1e-4)
  ## redraw without refitting; ranges plot
  .pl_dev({
    expect_invisible(plot(cv))
    tb <- plot(res)
  })
  expect_identical(tb$kind[-1], c("range", "range"))
  expect_equal(tb$lo[-1], res$envelope$ape_lo, tolerance = 1e-12)
  expect_equal(tb$hi[-1], res$envelope$ape_hi, tolerance = 1e-12)
})

test_that("binary T: recoding the treatment as 1 - D mirrors curve and crossings", {
  ## Exercises root-finding for a negative naive APE and the probes beyond a
  ## grid that stops short of the zero crossing. 1 - D flips the sign of the
  ## latent treatment index, hence of the error correlation and of the effect:
  ## APE'(r) = -APE(-r).
  d <- .pl_bin()
  d$D2 <- 1L - d$D
  f1 <- glm(Y ~ D + X1 + X2, binomial("probit"), d)
  f2 <- glm(Y ~ D2 + X1 + X2, binomial("probit"), d)
  c1 <- plot_sensitivity_curve(f1, "D", r = c(-0.1, 0.1), plot = FALSE)
  c2 <- plot_sensitivity_curve(f2, "D2", r = c(-0.1, 0.1), plot = FALSE)
  expect_equal(c(c1$direction, c2$direction), c(1, -1))
  ## the grid ends at 0.1: the search went on to a probe on the toward-zero side
  expect_gt(max(c1$curve$r), 0.1)
  expect_lt(min(c2$curve$r), -0.1)
  expect_equal(sort(-c2$curve$r), sort(c1$curve$r))
  expect_true(all(c1$crossings$status == "ok"))
  expect_true(all(c2$crossings$status == "ok"))
  expect_true(all(c2$crossings$r < 0))
  expect_lt(max(abs(c1$crossings$r + c2$crossings$r)), 2e-4)
  m <- match(-c1$curve$r, c2$curve$r)
  expect_equal(c2$curve$ape[m], -c1$curve$ape, tolerance = 1e-4)
  expect_equal(c2$curve$se[m], c1$curve$se, tolerance = 1e-4)
  .pl_dev(expect_invisible(plot(c2)))
})

test_that("binary T: an inadmissible multiple is labelled, not dropped", {
  d <- .pl_bin(n = 600)
  fit <- glm(Y ~ D + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "D", "X1", k = c(1, 50))
  tb <- .pl_dev(plot(res))
  expect_identical(tb$status[tb$k_label == "50" & !is.na(tb$k_label)],
                   "inadmissible")
  expect_true(is.na(tb$lo[3]))
  cv <- .pl_dev(plot_sensitivity_curve(fit, "D", result = res,
                                       r = c(-0.2, 0.2, 0.4)))
  p <- cv$positions
  expect_true(all(is.na(p$r_lo[p$k == 50])))
  expect_true(all(p$status[p$k == 50] == "inadmissible"))
})

test_that("binary T: bootstrap whiskers and intervals", {
  skip_on_cran()
  d <- .pl_bin(n = 600)
  fit <- glm(Y ~ D + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "D", "X1", k = c(1, 50))
  bt <- apesens(fit, "D", "X1", k = c(1, 50), bootstrap = TRUE, n_boot = 8,
                progress = FALSE)
  tb <- .pl_dev(plot(res, boot = bt))
  ## range over the two sign products: lower limit from the lower end
  d1 <- bt$details[bt$details$k == 1, ]
  expect_equal(tb$int_lo[2], min(d1$ape_lo), tolerance = 1e-12)
  expect_equal(tb$int_hi[2], max(d1$ape_hi), tolerance = 1e-12)
  expect_equal(tb$n_boot_ok[2], 8L)
  ## the inadmissible multiple gets no interval
  expect_true(is.na(tb$int_lo[3]) && is.na(tb$int_hi[3]))
  cv <- plot_sensitivity_curve(fit, "D", result = res, boot = bt,
                               r = c(-0.2, 0.2), plot = FALSE)
  pb <- attr(bt$details, "per_boot")
  p <- cv$positions
  w <- p[p$sign_prod == 1 & p$k == 1, ]
  expect_equal(c(w$w_lo, w$w_hi),
               as.numeric(stats::quantile(pb$r[pb$sign_prod == 1 & pb$k == 1],
                                          c(0.025, 0.975))),
               tolerance = 1e-12)
  expect_true(all(is.na(p$w_lo[p$k == 50])))
  .pl_dev(expect_invisible(plot(cv)))
})

test_that("an interval resting on part of the resamples is announced", {
  tab <- data.frame(benchmark = "b", k_label = c("1", "2", "3"),
                    lo = c(0.1, 0.05, NA), r_lo = c(0.1, 0.2, NA),
                    n_boot = 40L, n_boot_ok = c(40L, 31L, 11L),
                    stringsAsFactors = FALSE)
  expect_message(apesens:::.note_partial_boot(tab, "interval"),
                 "b k = 2 \\(31 of 40 resamples\\)")
  expect_message(apesens:::.note_partial_boot(tab, "whisker"), "whisker")
  ## complete rows, and rows that are not evaluable anyway, say nothing
  expect_silent(apesens:::.note_partial_boot(tab[c(1, 3), ], "interval"))
})

test_that("inputs that do not belong together are rejected", {
  d <- .pl_cont(n = 400)
  fit <- glm(Y ~ T_ + X1 + X2, binomial("probit"), d)
  res <- apesens(fit, "T_", "X1", mode = "observable", k = 1)
  bt <- apesens(fit, "T_", "X1", mode = "observable", k = 1, bootstrap = TRUE,
                n_boot = 3, progress = FALSE)
  ## a bootstrap result is not a full-sample result
  expect_error(.pl_dev(plot(bt)), "full-sample result")
  expect_error(plot_sensitivity_curve(fit, "T_", result = bt, plot = FALSE),
               "full-sample result")
  expect_error(.pl_dev(plot(res, boot = res)), "bootstrap = TRUE")
  ## bootstrap of another analysis
  bt2 <- apesens(fit, "T_", "X2", mode = "observable", k = 1, bootstrap = TRUE,
                 n_boot = 3, progress = FALSE)
  expect_error(.pl_dev(plot(res, boot = bt2)), "same analysis")
  expect_error(plot_sensitivity_curve(fit, "T_", result = res, boot = bt2,
                                      plot = FALSE), "same analysis")
  expect_error(plot_sensitivity_curve(fit, "T_", boot = bt, plot = FALSE),
               "full-sample result in `result`")
  ## result from another model
  fit2 <- glm(Y ~ T_ + X1, binomial("probit"), d)
  expect_error(plot_sensitivity_curve(fit2, "T_", result = res, plot = FALSE),
               "does not belong")
  ## arguments
  expect_error(plot_sensitivity_curve(fit, "T_", r = c(0, 1), plot = FALSE),
               "inside \\(-1, 1\\)")
  expect_error(plot_sensitivity_curve(fit, "nope", plot = FALSE), "not found")
  expect_error(plot_sensitivity_curve(fit, "T_", result = res, side = "left",
                                      plot = FALSE), "side")
  expect_error(plot_sensitivity_curve(fit, "T_", result = "X1", plot = FALSE),
               "apesens\\(\\) result")
  db <- .pl_bin(n = 300)
  fb <- glm(Y ~ D + X1 + X2, binomial("probit"), db)
  expect_error(plot_sensitivity_curve(fb, "D", r = c(0, 0.95), plot = FALSE),
               "\\[-0.9, 0.9\\]")
})
