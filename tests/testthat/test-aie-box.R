## apesens_aie(): range of the AIE over a loading box calibrated to a
## benchmark covariate, with a simultaneous bootstrap interval.

box_dgp <- function(n, seed, m1 = 0.5, m2 = -0.4, g = 0.7) {
  ## w (the benchmark) and u (left out) are exchangeable: the same slopes on
  ## the two interacted variables, the same outcome coefficient, independent
  ## of each other given the regressors.
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- 0.3 * x1 + rnorm(n)
  z <- rnorm(n)
  w <- m1 * x1 + m2 * x2 + rnorm(n)
  u <- m1 * x1 + m2 * x2 + rnorm(n)
  eta <- -0.2 + 0.4 * x1 + 0.3 * x2 + 0.3 * x1 * x2 + g * w + g * u + 0.2 * z
  data.frame(y = as.integer(eta + rnorm(n) > 0), x1, x2, w, u, z)
}

test_that("apesens_aie(): corners equal the correction formula computed by hand", {
  d <- box_dgp(3000, 11)
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2.5))
  expect_s3_class(res, "apesens_aie_result")
  expect_false(res$bootstrap)
  expect_equal(res$k, c(1, 2.5))

  cf <- coef(fit)
  eta <- as.numeric(predict(fit, type = "link"))
  d1 <- cf[["x1"]] + cf[["x1:x2"]] * d$x2
  d2 <- cf[["x2"]] + cf[["x1:x2"]] * d$x1
  A0 <- mean(eta * dnorm(eta))
  A1 <- mean(eta * dnorm(eta) * d1)
  A2 <- mean(eta * dnorm(eta) * d2)
  lam <- coef(lm(w ~ x1 + x2 + z, data = d))
  naive <- aie_glm_2way_cc(fit, "x1", "x2")
  expect_equal(res$naive$aie, naive$aie)
  expect_equal(res$naive$se, naive$se)
  expect_equal(unname(res$moments), c(A0, A1, A2), tolerance = 1e-12)
  expect_equal(res$box$lambda, unname(lam[c("x1", "x2")]), tolerance = 1e-10)
  expect_equal(res$box$gamma_B, rep(cf[["w"]], 2))

  for (kk in c(1, 2.5)) {
    ct <- res$corners[res$corners$k == kk, ]
    expect_equal(nrow(ct), 4L)
    g1 <- kk * cf[["w"]] * lam[["x1"]]
    g2 <- kk * cf[["w"]] * lam[["x2"]]
    by_hand <- vapply(seq_len(4L), function(j) {
      h1 <- ct$s1[j] * g1
      h2 <- ct$s2[j] * g2
      naive$aie + h1 * A2 + h2 * A1 - h1 * h2 * A0
    }, numeric(1))
    expect_equal(ct$aie, by_hand, tolerance = 1e-12)
    expect_equal(ct$h1, ct$s1 * g1, tolerance = 1e-12)
    rt <- res$range[res$range$k == kk, ]
    expect_equal(rt$range_lo, min(by_hand), tolerance = 1e-12)
    expect_equal(rt$range_hi, max(by_hand), tolerance = 1e-12)
    ## the naive AIE (no confounder) lies inside the range
    expect_true(rt$range_lo <= naive$aie && naive$aie <= rt$range_hi)
  }
  ## a wider box has a wider range
  expect_lt(res$range$range_lo[2], res$range$range_lo[1])
  expect_gt(res$range$range_hi[2], res$range$range_hi[1])
  ## k = 0 is the naive AIE
  r0 <- apesens_aie(fit, c("x1", "x2"), "w", k = 0)
  expect_equal(r0$range$range_lo, naive$aie)
  expect_equal(r0$range$range_hi, naive$aie)
})

test_that("apesens_aie(): a confounder like the benchmark is recovered at its corner", {
  skip_on_cran()
  d <- box_dgp(200000, 1)
  fit <- suppressWarnings(glm(y ~ x1 * x2 + w + z, family = binomial("probit"),
                              data = d))
  full <- suppressWarnings(glm(y ~ x1 * x2 + w + z + u,
                               family = binomial("probit"), data = d))
  truth <- aie_glm_2way_cc(full, "x1", "x2")$aie
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = 1)
  corner <- res$corners$aie[res$corners$s1 == 1 & res$corners$s2 == 1]
  bias_naive <- abs(res$naive$aie - truth)
  ## the omitted variable is related to BOTH interacted variables and moves
  ## the naive AIE by about ten of its standard errors
  expect_gt(bias_naive, 5 * res$naive$se)
  ## the corner removes at least 85% of that
  expect_lt(abs(corner - truth), 0.15 * bias_naive)
})

test_that("apesens_aie(): units of the variables and their order do not matter", {
  d <- box_dgp(3000, 12)
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 3))

  ## other units and origins: x1 * 40 + 7, x2 / 300 - 2, benchmark * 12 + 5
  d2 <- transform(d, x1 = 40 * x1 + 7, x2 = x2 / 300 - 2, w = 12 * w + 5)
  fit2 <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d2)
  res2 <- apesens_aie(fit2, c("x1", "x2"), "w", k = c(1, 3))
  sc <- 40 / 300                     # the AIE is per unit of x1 and of x2
  expect_equal(res2$naive$aie * sc, res$naive$aie, tolerance = 1e-6)
  expect_equal(res2$corners$aie * sc, res$corners$aie, tolerance = 1e-6)
  expect_equal(res2$range$range_lo * sc, res$range$range_lo, tolerance = 1e-6)
  expect_equal(res2$range$range_hi * sc, res$range$range_hi, tolerance = 1e-6)

  ## the two variables the other way round: the same four corners
  res3 <- apesens_aie(fit, c("x2", "x1"), "w", k = c(1, 3))
  expect_equal(res3$range$range_lo, res$range$range_lo, tolerance = 1e-10)
  expect_equal(res3$range$range_hi, res$range$range_hi, tolerance = 1e-10)
  for (kk in c(1, 3)) {
    a <- res$corners[res$corners$k == kk, ]
    b <- res3$corners[res3$corners$k == kk, ]
    b <- b[match(paste(a$s1, a$s2), paste(b$s2, b$s1)), ]
    expect_equal(b$aie, a$aie, tolerance = 1e-10)
  }
  ## the product written the other way round in the formula
  fit4 <- glm(y ~ x2 * x1 + w + z, family = binomial("probit"), data = d)
  res4 <- apesens_aie(fit4, c("x1", "x2"), "w", k = c(1, 3))
  expect_equal(res4$range$range_lo, res$range$range_lo, tolerance = 1e-8)
  expect_equal(res4$range$range_hi, res$range$range_hi, tolerance = 1e-8)
})

test_that("apesens_aie(): simultaneous interval from the resamples", {
  d <- box_dgp(800, 13)
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d)
  set.seed(99)
  before <- runif(1)
  set.seed(99)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2), bootstrap = TRUE,
                     n_boot = 40, alpha = 0.1, seed = 5, progress = FALSE)
  ## the caller's random-number stream is where it was
  expect_equal(runif(1), before)
  expect_true(res$bootstrap)
  expect_equal(res$boot$n_boot, 40L)
  expect_equal(dim(res$boot$primitives), c(40L, 8L))
  expect_true(all(res$range$status == "ok"))
  expect_true(all(res$range$n_complete == 40L))

  ## the resamples are those of set.seed(seed) and sample.int(), one by one;
  ## the first one, redone by hand
  set.seed(5)
  ix <- sample.int(nrow(d), replace = TRUE)
  db <- d[ix, ]
  fb <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = db)
  nb <- aie_glm_2way_cc(fb, "x1", "x2", data = db)$aie
  expect_equal(unname(res$boot$primitives[1, "naive"]), nb, tolerance = 1e-10)
  lamb <- coef(lm(w ~ x1 + x2 + z, data = db))
  expect_equal(unname(res$boot$primitives[1, "lambda2"]), lamb[["x2"]],
               tolerance = 1e-10)
  expect_equal(unname(res$boot$primitives[1, "gamma_B"]), coef(fb)[["w"]],
               tolerance = 1e-10)

  ## the interval, by hand, from the stored corner draws
  for (kk in c(1, 2)) {
    ct <- res$corners[res$corners$k == kk, ]
    drw <- res$boot$draws[[as.character(kk)]]
    expect_equal(colnames(drw), ct$corner)
    maxdev <- apply(abs(sweep(drw, 2, ct$aie, "-")), 1, max)
    q <- as.numeric(quantile(maxdev, 0.9))
    rt <- res$range[res$range$k == kk, ]
    expect_equal(rt$critical, q, tolerance = 1e-12)
    expect_equal(rt$sim_lo, min(ct$aie) - q, tolerance = 1e-12)
    expect_equal(rt$sim_hi, max(ct$aie) + q, tolerance = 1e-12)
    expect_lt(rt$sim_lo, rt$range_lo)
    expect_gt(rt$sim_hi, rt$range_hi)
    expect_equal(ct$boot_sd, unname(apply(drw, 2, sd)), tolerance = 1e-12)
  }
  ## the same seed gives the same result, another seed another one
  res_b <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2), bootstrap = TRUE,
                       n_boot = 40, alpha = 0.1, seed = 5, progress = FALSE)
  expect_identical(res_b$range, res$range)
  res_c <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2), bootstrap = TRUE,
                       n_boot = 40, alpha = 0.1, seed = 6, progress = FALSE)
  expect_false(isTRUE(all.equal(res_c$range$sim_lo, res$range$sim_lo)))
  ## the point range does not depend on the bootstrap
  res_p <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2))
  expect_equal(res$range$range_lo, res_p$range$range_lo)
  expect_output(print(res), "simultaneous interval")
  expect_output(print(res_p), "bootstrap = TRUE")
})

test_that("apesens_aie(): cluster bootstrap resamples whole clusters", {
  d <- box_dgp(600, 14)
  d$id <- rep(seq_len(150), each = 4)
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = 1, bootstrap = TRUE,
                     n_boot = 20, cluster = d$id, seed = 3, progress = FALSE)
  expect_match(res$boot$resampled, "clusters \\(150\\)")
  expect_true(all(is.finite(c(res$range$sim_lo, res$range$sim_hi))))
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", k = 1, bootstrap = TRUE,
                           n_boot = 20, cluster = d$id[-1], progress = FALSE),
               "length n")
})

test_that("apesens_aie(): fits with subset and missing values", {
  d <- box_dgp(1500, 15)
  d$w[c(5, 60, 700)] <- NA
  d$grp <- rep(c("a", "b", "c"), length.out = nrow(d))
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d,
             subset = grp != "c")
  dd <- d[d$grp != "c" & !is.na(d$w), ]
  fit_dd <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = dd)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = 2)
  ref <- apesens_aie(fit_dd, c("x1", "x2"), "w", k = 2)
  expect_equal(res$n, nrow(dd))
  expect_equal(res$corners$aie, ref$corners$aie, tolerance = 1e-10)
  ## a factor among the controls
  fit_f <- glm(y ~ x1 * x2 + w + z + factor(grp), family = binomial("probit"),
               data = d)
  res_f <- apesens_aie(fit_f, c("x1", "x2"), "w", k = 1, bootstrap = TRUE,
                       n_boot = 10, progress = FALSE)
  lam <- coef(lm(w ~ x1 + x2 + z + factor(grp), data = d))
  expect_equal(res_f$box$lambda, unname(lam[c("x1", "x2")]), tolerance = 1e-10)
  expect_true(all(res_f$range$n_complete == 10L))
})

test_that("apesens_aie(): input that the method does not cover stops", {
  d <- box_dgp(1200, 16)
  d$b <- as.integer(d$z > 0)
  d$f <- factor(ifelse(d$z > 0.5, "hi", "lo"))
  fit <- glm(y ~ x1 * x2 + w + z, family = binomial("probit"), data = d)

  ## arguments of other methods are not accepted
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", k = 1,
                           mode = "structural_range"), "mode")
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", cor_XU = 0.1),
               "cor_XU")
  ## not a probit
  fit_l <- glm(y ~ x1 * x2 + w + z, family = binomial("logit"), data = d)
  expect_error(apesens_aie(fit_l, c("x1", "x2"), "w"), "probit")
  expect_error(apesens_aie(lm(y ~ x1 * x2 + w, data = d), c("x1", "x2"), "w"),
               "glm")
  ## the interaction
  expect_error(apesens_aie(fit, "x1", "w"), "two interacted variables")
  expect_error(apesens_aie(fit, c("x1", "x1"), "w"), "two interacted variables")
  expect_error(apesens_aie(fit, c("x1", "nope"), "w"), "not a coefficient")
  fit_no <- glm(y ~ x1 + x2 + w + z, family = binomial("probit"), data = d)
  expect_error(apesens_aie(fit_no, c("x1", "x2"), "w"), "no product term")
  fit_sq <- glm(y ~ x1 * x2 + I(x1^2) + w + z, family = binomial("probit"),
                data = d)
  expect_error(apesens_aie(fit_sq, c("x1", "x2"), "w"), "nowhere else")
  fit_3 <- glm(y ~ x1 * x2 + x1:z + w + z, family = binomial("probit"),
               data = d)
  expect_error(apesens_aie(fit_3, c("x1", "x2"), "w"), "nowhere else")
  fit_bin <- glm(y ~ x1 * b + w, family = binomial("probit"), data = d)
  expect_error(apesens_aie(fit_bin, c("x1", "b"), "w"), "more than two values")
  ## the benchmark
  expect_error(apesens_aie(fit, c("x1", "x2"), "x1"),
               "must not be one of the interacted")
  expect_error(apesens_aie(fit, c("x1", "x2"), "nope"), "one linear term")
  expect_error(apesens_aie(fit, c("x1", "x2"), c("w", "z")), "one covariate")
  fit_f <- glm(y ~ x1 * x2 + w + f, family = binomial("probit"), data = d)
  expect_error(apesens_aie(fit_f, c("x1", "x2"), "f"), "one linear term")
  expect_error(apesens_aie(fit_f, c("x1", "x2"), "flo"), "one linear term")
  fit_bi <- glm(y ~ x1 * x2 + w * z, family = binomial("probit"), data = d)
  expect_error(apesens_aie(fit_bi, c("x1", "x2"), "w"), "one linear term")
  fit_lg <- glm(y ~ x1 * x2 + log(w + 10) + z, family = binomial("probit"),
                data = d)
  expect_error(apesens_aie(fit_lg, c("x1", "x2"), "w"), "one linear term")
  ## multiples, level, resamples
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", k = -1), "multiples")
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", alpha = 2), "alpha")
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", bootstrap = TRUE,
                           n_boot = 1, progress = FALSE), "n_boot")
  expect_error(apesens_aie(fit, c("x1", "x2"), "w", bootstrap = NA),
               "TRUE or FALSE")
  ## weights
  fit_w <- suppressWarnings(glm(y ~ x1 * x2 + w + z,
                                family = binomial("probit"), data = d,
                                weights = runif(nrow(d), 0.5, 1.5)))
  expect_error(apesens_aie(fit_w, c("x1", "x2"), "w"), "weights")
  ## a formula whose variables are not in a data frame
  yy <- d$y; a1 <- d$x1; a2 <- d$x2; ww <- d$w
  fit_env <- glm(yy ~ a1 * a2 + ww, family = binomial("probit"))
  r_env <- apesens_aie(fit_env, c("a1", "a2"), "ww", k = 1)
  r_ref <- apesens_aie(glm(y ~ x1 * x2 + w, family = binomial("probit"),
                           data = d), c("x1", "x2"), "w", k = 1)
  expect_equal(r_env$corners$aie, r_ref$corners$aie, tolerance = 1e-10)
})

test_that("apesens_aie(): print() and summary()", {
  d <- box_dgp(1500, 5)
  fit <- glm(y ~ x1 * x2 + w, family = binomial("probit"), data = d)
  res <- apesens_aie(fit, c("x1", "x2"), "w", k = c(1, 2))
  out <- capture.output(ret <- print(res))
  expect_identical(ret, res)
  expect_true(any(grepl("Naive AIE", out, fixed = TRUE)))
  expect_true(any(grepl("range_lo", out, fixed = TRUE)))
  expect_true(any(grepl("bootstrap = TRUE", out, fixed = TRUE)))
  expect_false(any(grepl("sim_lo", out, fixed = TRUE)))
  ## numbers in the header carry the same number of significant digits
  hdr <- grep("probit coefficient", out, value = TRUE)
  expect_false(grepl("  [0-9-]", sub("^ +", "", hdr)))

  sm <- capture.output(ret <- summary(res))
  expect_identical(ret, res)
  expect_true(all(out %in% sm))
  expect_true(any(grepl("corners of the box", sm, fixed = TRUE)))
  expect_true(any(grepl("s_x1", sm, fixed = TRUE)) && any(grepl("h_x2", sm, fixed = TRUE)))
  ## one line per multiple and corner after the header of the corner table
  i <- grep("s_x1", sm)
  expect_length(sm[(i + 1):length(sm)], nrow(res$corners))

  rb <- apesens_aie(fit, c("x1", "x2"), "w", k = 1, bootstrap = TRUE,
                    n_boot = 30, progress = FALSE)
  ob <- capture.output(print(rb))
  expect_true(any(grepl("95% simultaneous interval (30 resamples of rows)", ob, fixed = TRUE)))
  expect_true(any(grepl("sim_lo", ob, fixed = TRUE)))
  expect_true(any(grepl("boot_sd", capture.output(summary(rb)), fixed = TRUE)))
})

test_that("the bootstrap helpers of the earlier apesens_aie() are not in the package", {
  ns <- asNamespace("apesens")
  for (nm in c("bootstrap_apesens_aie", "bootstrap_aie_envelope",
               ".aie_closed_form_setup", ".aie_closed_form_cell")) {
    expect_false(exists(nm, envir = ns, inherits = FALSE), info = nm)
  }
  expect_false(any(c("bootstrap_apesens_aie", "bootstrap_aie_envelope") %in%
                     getNamespaceExports("apesens")))
})
