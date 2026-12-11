## Further fixes after version 0.9.3: units of the treatment, the
## robustness value of an insignificant estimate, (kT, kY) pairs in the
## simultaneous interval, breakdown_k() beyond its probes, the contour plot,
## the retired binary inversion, data that no longer reproduce a fit, failed
## bootstrap resamples, and clearer errors.

make_r2 <- function(n = 3000, seed = 202) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n); u <- rnorm(n)
  d <- 0.5 * x1 + 0.3 * x2 + 0.12 * x3 + 0.5 * u + rnorm(n)
  tb <- as.integer(0.5 * x1 + 0.3 * x2 + 0.5 * u + rnorm(n) > 0)
  y <- as.integer(0.4 * d + 0.5 * x1 + 0.2 * x2 + 0.1 * x3 + 0.5 * u +
                    rnorm(n) > 0)
  yb <- as.integer(0.6 * tb + 0.5 * x1 + 0.2 * x2 + 0.5 * u + rnorm(n) > 0)
  yw <- as.integer(0.03 * d + 0.5 * x1 + rnorm(n) > 0)
  yn <- as.integer(-0.4 * d + 0.5 * x1 + 0.2 * x2 + rnorm(n) > 0)
  ya <- as.integer(0.3 * x1 + 0.3 * x2 + 0.4 * x1 * x2 + 0.3 * d +
                     rnorm(n) > 0)
  data.frame(y, yb, yw, yn, ya, d, tb, x1, x2, x3,
             g = factor(rep(c("a", "b", "c"), length.out = n)),
             id = rep(seq_len(n / 10), each = 10))
}
pr <- binomial("probit")
parts <- function(fit, treatment, y) {
  mm <- model.matrix(fit)
  T_ <- mm[, treatment]
  X <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  list(Y = y, T_ = T_, X = X, nf = apesens:::fit_naive_probit(y, T_, X))
}

test_that("the structural calibration does not depend on the treatment's units", {
  D <- make_r2()
  r1 <- suppressWarnings(apesens(glm(y ~ d + x1 + x2 + x3, pr, D), "d", "x1",
                                 cor_XU = c(0, 0.2), k = c(1, 1.5)))
  for (sc in c(1e-6, 1e6)) {
    D$ds <- D$d * sc
    rs <- suppressWarnings(apesens(glm(y ~ ds + x1 + x2 + x3, pr, D), "ds",
                                   "x1", cor_XU = c(0, 0.2), k = c(1, 1.5)))
    ## 0.9.3 reported every cell as t_residual_infeasible at 1e-6
    expect_identical(as.character(rs$details$status),
                     as.character(r1$details$status))
    expect_equal(rs$details$ape * sc, r1$details$ape, tolerance = 1e-8)
  }
  ## and not on the benchmark's units
  D$x1s <- D$x1 * 1e-6
  rb <- suppressWarnings(apesens(glm(y ~ d + x1s + x2 + x3, pr, D), "d",
                                 "x1s", cor_XU = c(0, 0.2), k = c(1, 1.5)))
  expect_equal(rb$details$ape, r1$details$ape, tolerance = 1e-8)
})

test_that("rv_qa is zero for an estimate that is already insignificant", {
  D <- make_r2()
  rv <- apesens_rv(glm(yw ~ d + x1 + x2, pr, D), "d")
  expect_lt(abs(rv$naive_t), 1.96)
  expect_identical(rv$rv_qa, 0)
  expect_output(print(rv), "already insignificant")
  ## a significant estimate is untouched
  rv2 <- apesens_rv(glm(y ~ d + x1 + x2 + x3, pr, D), "d")
  expect_gt(rv2$rv_qa, 0.01)
})

test_that("the simultaneous interval keeps (kT, kY) pairs apart", {
  skip_on_cran()
  D <- make_r2()
  fc <- glm(y ~ d + x1 + x2 + x3, pr, D)
  kp <- list(c(1, 1), c(1, 2), c(2, 1))
  ro <- apesens(fc, "d", "x1", mode = "observable", k = kp)
  bo <- apesens(fc, "d", "x1", mode = "observable", k = kp, bootstrap = TRUE,
                n_boot = 12, progress = FALSE)
  s <- apesens_simultaneous(ro, bo)
  expect_equal(nrow(s), 3L)
  expect_equal(s$k, c(1, 1, 2)); expect_equal(s$kY, c(1, 2, 1))
  ## each row is the pair's own value
  env <- ro$envelope
  expect_equal(s$range_lo,
               env$ape[match(paste(s$k, s$kY), paste(env$kT, env$kY))],
               tolerance = 1e-12)
  ## scalar multiples: no extra column
  r2 <- apesens(fc, "d", "x1", mode = "observable", k = c(1, 2))
  b2 <- apesens(fc, "d", "x1", mode = "observable", k = c(1, 2),
                bootstrap = TRUE, n_boot = 12, progress = FALSE)
  expect_false("kY" %in% names(apesens_simultaneous(r2, b2)))
  ## a result without the toward-zero branch
  sg <- list(c(1L, -1L))
  ra <- suppressWarnings(apesens(fc, "d", "x1", cor_XU = 0, k = 1, signs = sg))
  ba <- suppressWarnings(apesens(fc, "d", "x1", cor_XU = 0, k = 1, signs = sg,
                                 bootstrap = TRUE, n_boot = 6,
                                 progress = FALSE))
  expect_error(apesens_simultaneous(ra, ba), "toward zero")
  expect_s3_class(suppressWarnings(apesens_simultaneous(ra, ba,
                                                        branch = "both")),
                  "apesens_simultaneous")
})

test_that("breakdown_k examines k_max itself", {
  D <- make_r2()
  p <- parts(glm(y ~ d + x1 + x2 + x3, pr, D), "d", D$y)
  full <- breakdown_k("x2", p$Y, p$T_, p$X, p$nf, k_max = 10)
  expect_identical(full$status, "ok")
  expect_gt(full$k, 4); expect_lt(full$k, 9)
  ## probes that stop short of the breakdown: 0.9.3 answered Inf
  short <- breakdown_k("x2", p$Y, p$T_, p$X, p$nf, k_max = 9,
                       k_probes = c(1, 2, 4))
  expect_identical(short$status, "ok")
  expect_equal(short$k, full$k, tolerance = 0.02)
  ## the caller's own glm is not the internal refit
  expect_error(breakdown_k("x2", p$Y, p$T_, p$X,
                           glm(y ~ d + x1 + x2 + x3, pr, D)),
               "fit_naive_probit")
})

test_that("the contour plot shows the worst case and takes a breakdown_k result", {
  D <- make_r2()
  ## negative estimate: the first sign row of a sweep moves it AWAY from zero
  p <- parts(glm(yn ~ d + x1 + x2, pr, D), "d", D$yn)
  ni <- apesens:::ape_delta_method_se(p$nf, p$T_, p$X)
  expect_lt(ni$ape, 0)
  sw <- sensitivity_sweep(p$Y, p$T_, p$X, p$nf, r2_T_grid = c(0, 0.1, 0.2),
                          r2_Y_ach_grid = c(0, 0.1, 0.2))
  wc <- worst_case_pointwise(sw, ni$ape)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  a <- plot_sensitivity_contour(wc, naive_ape = ni$ape, naive_se = ni$se)
  b <- plot_sensitivity_contour(sw, naive_ape = ni$ape, naive_se = ni$se)
  expect_equal(b$ape_mat, a$ape_mat, tolerance = 1e-12)
  expect_true(all(a$ape_mat >= ni$ape - 1e-12))      # toward zero from below
  ## breakdown markers from breakdown_k(), with and without a breakdown
  bk <- breakdown_k("x1", p$Y, p$T_, p$X, p$nf, k_max = 10)
  expect_silent(plot_sensitivity_contour(wc, naive_ape = ni$ape,
                                         naive_se = ni$se, breakdown_pts = bk))
  none <- list(k = Inf, status = "not_broken_within_k_max",
               criterion = "zero")
  expect_silent(plot_sensitivity_contour(wc, naive_ape = ni$ape,
                                         naive_se = ni$se,
                                         breakdown_pts = list(bk, none)))
  expect_error(plot_sensitivity_contour(wc, naive_ape = ni$ape,
                                        naive_se = ni$se,
                                        breakdown_pts = data.frame(a = 1)),
               "needs the columns")
  expect_error(plot_sensitivity_contour(wc), "needed for the default title")
  ## with a title of the caller's own the naive values are not needed (as
  ## before), unless the table still has one row per sign pair
  expect_silent(plot_sensitivity_contour(wc, main = "title"))
  expect_error(plot_sensitivity_contour(sw, main = "title"),
               "`naive_ape` is needed")
})

test_that("lower-level functions say that the binary inversion is retired", {
  D <- make_r2(n = 1500)
  p <- parts(glm(yb ~ tb + x1 + x2, pr, D), "tb", D$yb)
  expect_warning(implied_structural_identity_targets("x1", p$Y, p$T_, p$X,
                                                     naive_fit = p$nf),
                 "structural inversion, which apesens")
  w <- character(0)
  withCallingHandlers(
    benchmark_structural_range(p$Y, p$T_, p$X, p$nf, benchmarks = "x1",
                               cor_XU_grid = 0, k = 1),
    warning = function(c) {
      w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
    })
  expect_equal(sum(grepl("structural inversion, which apesens", w)), 1L)   # once
  ## continuous treatments and apesens() itself are silent about it
  pc <- parts(glm(y ~ d + x1 + x2 + x3, pr, D), "d", D$y)
  expect_silent(implied_structural_identity_targets("x1", pc$Y, pc$T_, pc$X,
                                                    naive_fit = pc$nf))
  expect_silent(apesens(glm(yb ~ tb + x1 + x2, pr, D), "tb", "x1", k = 1))
})

test_that("data that no longer reproduce the fit are refused", {
  D <- make_r2()
  fa <- glm(ya ~ x1 * x2 + d + g, pr, D)
  ok <- aie_glm_2way_cc(fa, "x1", "x2")
  keep <- D
  D$x1 <- D$x1 * 1.1                      # the data change after the fit
  expect_error(aie_glm_2way_cc(fa, "x1", "x2"), "do not reproduce the fit")
  D <- keep
  expect_equal(aie_glm_2way_cc(fa, "x1", "x2")$aie, ok$aie, tolerance = 1e-14)
  ## a fit without its model frame
  fm <- glm(y ~ d + x1 + x2 + x3, pr, D, model = FALSE)
  r0 <- apesens(fm, "d", "x1", k = 1)
  D$x2 <- D$x2 + 0.5
  expect_error(apesens(fm, "d", "x1", k = 1), "do not reproduce the fit")
  ## a fit WITH its model frame does not re-read the data
  fc <- glm(y ~ d + x1 + x2 + x3, pr, keep)
  keep2 <- keep; keep$x2 <- keep$x2 + 0.5
  expect_equal(apesens(fc, "d", "x1", k = 1)$naive$ape, r0$naive$ape,
               tolerance = 1e-10)
  keep <- keep2
})

test_that("the data check lets ordinary fits through", {
  D <- make_r2()
  ## subset, missing values, a polynomial and a factor at once (0.9.3
  ## stopped here with "variable lengths differ")
  Dn <- D; Dn$x3[seq(7, nrow(Dn), by = 41)] <- NA
  f1 <- glm(ya ~ x1 * x2 + poly(d, 2) + g + x3, pr, Dn, subset = id > 20)
  a1 <- aie_glm_2way_cc(f1, "x1", "x2")
  expect_true(is.finite(a1$aie))
  expect_equal(a1$n_used, nobs(f1))
  ## a fit made inside a function, on local data
  a2 <- (function() {
    loc <- D[D$id <= 200, ]
    aie_glm_2way_cc(glm(ya ~ x1 * x2 + scale(d), pr, loc), "x1", "x2")
  })()
  expect_true(is.finite(a2$aie))
  ## lm and logit fits
  expect_true(is.finite(aie_glm_2way_cc(lm(ya ~ x1 * x2 + d, D), "x1",
                                        "x2")$aie))
  expect_true(is.finite(aie_glm_2way_cc(glm(ya ~ x1 * x2 + d,
                                            binomial("logit"), D), "x1",
                                        "x2")$aie))
  ## formulas with $: nothing to re-read, nothing refused
  r <- apesens(glm(D$y ~ D$d + D$x1 + D$x2, pr, model = FALSE), "D$d",
               "D$x1", k = 1)
  expect_true(is.finite(r$naive$ape))
})

test_that("aie_glm_2way_cc refuses weights and offsets", {
  D <- make_r2(n = 900)
  fw <- suppressWarnings(glm(ya ~ x1 * x2 + d, pr, D,
                             weights = rep(c(1, 2), length.out = nrow(D))))
  expect_error(aie_glm_2way_cc(fw, "x1", "x2"), "prior weights")
  fo <- glm(ya ~ x1 * x2 + d + offset(0.1 * x3), pr, D)
  expect_error(aie_glm_2way_cc(fo, "x1", "x2"), "offsets")
})

test_that("bootstrap resamples without a result are announced once", {
  set.seed(3); n <- 60
  x1 <- rnorm(n); x2 <- rbinom(n, 1, 0.08); dd <- 0.5 * x1 + rnorm(n)
  yy <- as.integer(0.6 * dd + 0.5 * x1 + 2.5 * x2 + rnorm(n) > 0.3)
  ft <- suppressWarnings(glm(yy ~ dd + x1 + x2, pr))
  w <- character(0)
  b <- withCallingHandlers(
    apesens(ft, "dd", "x1", mode = "observable", k = 1, bootstrap = TRUE,
            n_boot = 20, progress = FALSE),
    warning = function(c) {
      w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
    })
  n_ok <- attr(b$details, "n_boot_successful")
  expect_lt(n_ok, 20L); expect_gt(n_ok, 0L)
  hit <- grep("gave no result", w, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, sprintf("%d of 20", 20L - n_ok))
  ## nothing is said when every resample has a result
  D <- make_r2(n = 600)
  expect_silent(apesens(glm(y ~ d + x1 + x2 + x3, pr, D), "d", "x1",
                        mode = "observable", k = 1, bootstrap = TRUE,
                        n_boot = 4, progress = FALSE))
  ## a number of resamples that is not whole runs its integer part, as it
  ## did before, and is not counted as a failure
  b45 <- expect_silent(apesens(glm(y ~ d + x1 + x2 + x3, pr, D), "d", "x1",
                               mode = "observable", k = 1, bootstrap = TRUE,
                               n_boot = 4.5, progress = FALSE))
  expect_equal(length(unique(attr(b45$details, "per_boot")$boot_rep)), 4L)
})

test_that("reasonable mistakes get a message that says what to change", {
  D <- make_r2(n = 900)
  fc <- glm(y ~ d + x1 + x2 + x3, pr, D)
  f01 <- glm(yb ~ tb + x1 + x2, pr, D)
  expect_error(apesens(fc, c("d", "x2"), "x1"), "one column name")
  expect_error(apesens(fc, D$d, "x1"), "one column name")
  expect_error(apesens(fc, "(Intercept)", "x1"), "cannot be the intercept")
  expect_error(apesens(fc, "d", "x1", vcov_fun = vcov(fc)),
               "must be a function")
  expect_error(apesens(fc, "d", "x1", vcov_fun = "HC3"), "must be a function")
  expect_error(apesens_rv(fc, "d", vcov_fun = vcov(fc)), "must be a function")
  expect_error(apesens(fc, "d", "x1", signs = c(1, 1)), "list of c\\(s_T, s_Y\\)")
  expect_error(apesens(glm(y ~ 0 + d + x1 + x2, pr, D), "d", "x1"),
               "no intercept")
  expect_error(apesens_rv(glm(y ~ 0 + d + x1 + x2, pr, D), "d"),
               "no intercept")
  D$x4 <- 2 * D$x1
  fal <- glm(y ~ d + x1 + x2 + x4, pr, D)
  expect_error(apesens(fal, "d", "x1"), "could not be estimated")
  expect_error(structural_multiples(fal, "d", "x1"), "could not be estimated")
  ## input that was answered before is still answered: `signs` is not read
  ## in the strict mode, and apesens_rv() for a binary treatment returns its
  ## robustness values for a fit with an aliased covariate
  expect_error(apesens(fc, "d", "x1", mode = "structural_strict", k = 1,
                       signs = c(1, 1)), NA)
  f01al <- glm(yb ~ tb + x1 + x2 + x4, pr, D)
  rvb <- suppressWarnings(apesens_rv(f01al, "tb", n_grid = 8))
  expect_true(is.finite(rvb$rv_q))
  expect_error(apesens(f01, "tb", "x1", k = 1, cluster = "id"),
               "one entry per observation")
  expect_error(apesens(f01, "tb", "x1", k = 1, cluster = ~id),
               "one entry per observation")
  ## a design matrix without the intercept column
  Xn <- cbind(x1 = D$x1, x2 = D$x2)
  nfn <- fit_naive_probit(D$y, D$d, Xn)
  expect_error(breakdown_k("x1", D$y, D$d, Xn, nfn), "has no column named")
  expect_error(ape_delta_method_se(nfn, D$d, Xn), "\\(Intercept\\)")
  ## a seed above the old limit builds a corpus; small seeds are unchanged
  co <- build_aie_sbi_corpus(N = 3L, n_per = 300L, seed = 20260526)
  expect_s3_class(co, "apesens_aie_sbi_corpus")
})

test_that("the AIE uses the fit's own basis for poly(), ns() and scale()", {
  ## With `subset` (or dropped rows) the basis of poly(d, 2) was rebuilt on
  ## the rows at hand, which are not the rows it was computed on, and the
  ## coefficients were applied to another basis: the AIE was off by 19% in
  ## this design (42% with a spline) without a message.
  D <- make_r2()
  D$ya2 <- as.integer(0.3 * D$x1 + 0.3 * D$x2 + 0.4 * D$x1 * D$x2 +
                        0.3 * D$d - 0.2 * D$d^2 + rnorm(nrow(D)) > 0)
  ref <- function(fit, data, h = 0.01) {     # cross difference via predict()
    pp <- function(a, b) {
      dd <- data; dd$x1 <- dd$x1 + a * h; dd$x2 <- dd$x2 + b * h
      mean(predict(fit, newdata = dd, type = "response"))
    }
    (pp(1, 1) - pp(1, -1) - pp(-1, 1) + pp(-1, -1)) / (2 * h)^2
  }
  sub <- D[D$d > -0.5, ]
  f_poly <- glm(ya2 ~ x1 * x2 + poly(d, 2) + g, pr, D, subset = d > -0.5)
  expect_equal(aie_glm_2way_cc(f_poly, "x1", "x2")$aie, ref(f_poly, sub),
               tolerance = 1e-4)
  f_ns <- glm(ya2 ~ x1 * x2 + splines::ns(d, 3), pr, D, subset = d > -0.5)
  expect_equal(aie_glm_2way_cc(f_ns, "x1", "x2")$aie, ref(f_ns, sub),
               tolerance = 1e-4)
  f_sc <- glm(ya2 ~ x1 * x2 + scale(d) + g, pr, D, subset = d > -0.5)
  expect_equal(aie_glm_2way_cc(f_sc, "x1", "x2")$aie, ref(f_sc, sub),
               tolerance = 1e-4)
  ## a basis that cannot be rebuilt (nested inside I()) stops with a reason
  f_nest <- glm(ya2 ~ x1 * x2 + scale(d) + I(scale(d)^2), pr, D,
                subset = d > -0.5)
  expect_error(aie_glm_2way_cc(f_nest, "x1", "x2"),
               "nests a data-dependent transformation")
})

test_that("the AIE does not depend on the units of the interacted variables", {
  ## Up to 0.9.3 one finite-difference step, 0.01 * max(sd), served both
  ## variables: with the second variable multiplied by 1000 the function
  ## returned 22% of the analytic AIE.
  set.seed(11); n <- 6000
  x1 <- rnorm(n); x2 <- rnorm(n); w <- rnorm(n)
  y <- as.integer(-0.2 + 0.4 * x1 + 0.5 * x2 + 0.3 * x1 * x2 + 0.5 * w +
                    rnorm(n) > 0)
  analytic <- function(fit, v1, v2) {        # average cross-partial of a probit
    b <- coef(fit); mf <- model.frame(fit); eta <- fit$linear.predictors
    b12 <- b[[paste0(v1, ":", v2)]]
    mean(dnorm(eta) * b12 -
           eta * dnorm(eta) * (b[[v1]] + b12 * mf[[v2]]) * (b[[v2]] + b12 * mf[[v1]]))
  }
  base <- NULL
  for (s in c(1, 1000, 1e-4)) {
    D <- data.frame(y, x1, x2s = x2 * s, w)
    f <- glm(y ~ x1 * x2s + w, pr, D)
    a <- aie_glm_2way_cc(f, "x1", "x2s")
    expect_equal(a$aie, analytic(f, "x1", "x2s"), tolerance = 1e-4)
    if (is.null(base)) base <- a
    expect_equal(a$aie * s, base$aie, tolerance = 1e-5)
    expect_equal(a$se * s, base$se, tolerance = 1e-5)
    expect_equal(unname(a$h), 0.01 * c(sd(x1), sd(x2) * s))
    expect_named(a$h, c("x1", "x2s"))
  }
  ## one number is a common step (the earlier computation), two numbers are
  ## the two steps
  D <- data.frame(y, x1, x2, w)
  f <- glm(y ~ x1 * x2 + w, pr, D)
  a1 <- aie_glm_2way_cc(f, "x1", "x2", h = 0.02)
  a2 <- aie_glm_2way_cc(f, "x1", "x2", h = c(0.02, 0.02))
  expect_equal(a1$aie, a2$aie, tolerance = 1e-14)
  expect_equal(unname(a1$h), c(0.02, 0.02))
  expect_error(aie_glm_2way_cc(f, "x1", "x2", h = 0), "non-zero")
  expect_error(aie_glm_2way_cc(f, "x1", "x2", h = c(1, 2, 3)), "non-zero")
})

test_that("the simulation-based AIE interval does not depend on the units of the variables", {
  ## Up to 0.9.3 the raw coefficients of the fit were compared with a corpus
  ## simulated in standardized variables: with one interacted variable
  ## multiplied by 10 the posterior median, put back on the same scale, was
  ## 3.6 times the one for standardized data.
  corpus <- build_aie_sbi_corpus(N = 400L, n_per = 1500L, seed = 7L)
  set.seed(31); n <- 1500
  X1 <- rnorm(n); X2 <- rnorm(n)
  W <- 0.3 * X1 + sqrt(1 - 0.09) * rnorm(n)
  U <- 0.3 * X1 + sqrt(1 - 0.09) * rnorm(n)
  Y <- as.integer(-0.2 + 0.4 * X1 + 0.5 * X2 + 0.3 * X1 * X2 + 0.5 * W +
                    0.5 * U + rnorm(n) > 0)
  D0 <- data.frame(Y, X1, X2, W)
  run <- function(D) {
    apesens_aie_sbi(glm(Y ~ X1 * X2 + W, pr, D), c("X1", "X2"), "W", corpus,
                    k_max = c(1, Inf))
  }
  r0 <- run(D0)
  cols <- c("median", "ci_lower_90", "ci_upper_90", "ci_lower_95",
            "ci_upper_95")
  alt <- list(list(transform(D0, X2 = 10 * X2), 10),
              list(transform(D0, X1 = 50 * X1 + 3), 50),
              list(transform(D0, W = 7 * W - 2), 1),
              list(transform(D0, X2 = X2 + 5), 1))
  for (a in alt) {
    r <- run(a[[1]])
    expect_equal(r$naive_aie * a[[2]], r0$naive_aie, tolerance = 1e-5)
    expect_equal(as.matrix(r$envelope[, cols]) * a[[2]],
                 as.matrix(r0$envelope[, cols]), tolerance = 1e-5)
    expect_equal(unlist(r$query_features), unlist(r0$query_features),
                 tolerance = 1e-5)
  }
  ## for variables that are standardized already the features are the
  ## coefficients of the fit, and the two scales coincide
  Ds <- transform(D0, X1 = as.numeric(scale(X1)), X2 = as.numeric(scale(X2)),
                  W = as.numeric(scale(W)))
  fs <- glm(Y ~ X1 * X2 + W, pr, Ds)
  rs <- apesens_aie_sbi(fs, c("X1", "X2"), "W", corpus, k_max = 1)
  expect_equal(
    unname(unlist(rs$query_features[c("b_1", "b_2", "b_12", "b_W", "b_0")])),
    unname(coef(fs)[c("X1", "X2", "X1:X2", "W", "(Intercept)")]),
    tolerance = 1e-8)
  expect_equal(rs$standardization$aie_factor, 1, tolerance = 1e-12)
  expect_named(rs$standardization$scale, c("X1", "X2", "W"))
  expect_output(print(rs), "units", fixed = TRUE)
  ## a benchmark that is a level of a factor, not a variable of the model
  Df <- transform(D0, g = factor(rep(c("a", "b"), length.out = nrow(D0))))
  ff <- glm(Y ~ X1 * X2 + W + g, pr, Df)
  expect_error(apesens_aie_sbi(ff, c("X1", "X2"), "gb", corpus),
               "variables of the model")
})
