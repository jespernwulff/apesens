## test-nonbare-formula.R
##
## v0.7.7. Regression coverage for the formula-reconstruction bug.
##
## Pre-v0.7.7, apesens() and apesens_aie() errored on probit fits whose
## formula contained inline `factor()`, `poly()`, `I()`, `log()`, or
## `a:b` interaction terms — because the internal refit pasted
## design-matrix-expanded column names (e.g. "factor(year)2002",
## "poly(x, 2)1", "I(z^2)", "a:b") into a formula string. Those tokens
## are not valid bare identifiers and `as.formula() / str2lang()`
## bailed with "unexpected numeric constant" (factor case) or analogous
## parser errors for the other constructions.
##
## Fix (v0.7.7):
##   * APE side: `.safe_glm_fit()` backticks every RHS column, then
##     strips the surrounding backticks R injects into coef / qr / R /
##     effects names so downstream by-name lookup still works.
##   * AIE side: `.recover_original_data()` recovers the raw data frame
##     from `fit$call$data`, so `update(fit, . ~ . + U_construct,
##     data = ...)` can re-evaluate the original `factor(year)` term
##     against the raw `year` column. The augmented fit's data is also
##     threaded into `aie_glm_2way_cc()` via the new `data =` arg.
##
## These tests pin down the user-facing behaviour: apesens() and
## aie_glm_2way_cc() must NOT error on the four classes of non-bare term
## (up to 0.9.3 the AIE side was tested through apesens_aie(), removed in 1.0.0),
## and the numbers must match the equivalent pre-expanded-column model
## up to the slight randomness in the orthogonal-basis construction.

test_that("apesens() runs on a model with inline factor(year)", {
  set.seed(1)
  n <- 4000
  id <- rep(1:8, length.out = n)
  x <- rnorm(n); z <- rnorm(n)
  y <- as.integer(-0.3 + 0.5 * x + 0.2 * z + rnorm(n) > 0)
  d <- data.frame(y = y, x = x, z = z, year = factor(2000 + id))

  m <- glm(y ~ x + z + factor(year),
            family = binomial("probit"), data = d)
  expect_error(
    res <- suppressWarnings(
      apesens(m, treatment = "x", benchmark = "z",
              cor_XU = c(0, 0.1), k = c(1))),
    NA)
  expect_s3_class(res, "apesens_result")
  expect_true(all(c("ape_lo", "ape_hi") %in% colnames(res$envelope)))
})

test_that("apesens() matches pre-expanded-dummy equivalent on factor model", {
  set.seed(2)
  n <- 4000
  id <- rep(1:8, length.out = n)
  x <- rnorm(n); z <- rnorm(n)
  y <- as.integer(-0.3 + 0.5 * x + 0.2 * z + rnorm(n) > 0)
  d <- data.frame(y = y, x = x, z = z, year = factor(2000 + id))

  ## (a) inline factor()
  m1 <- glm(y ~ x + z + factor(year),
             family = binomial("probit"), data = d)

  ## (b) pre-expanded dummies — drop one for identifiability
  Xd <- model.matrix(~ factor(year) - 1, data = d)[, -1L, drop = FALSE]
  colnames(Xd) <- paste0("yd_", seq_len(ncol(Xd)))
  d2 <- cbind(d[, c("y", "x", "z")], Xd)
  m2 <- glm(stats::reformulate(c("x", "z", colnames(Xd)), response = "y"),
             family = binomial("probit"), data = d2)

  res1 <- suppressWarnings(apesens(m1, "x", "z",
                                     cor_XU = c(0, 0.1), k = c(1)))
  res2 <- suppressWarnings(apesens(m2, "x", "z",
                                     cor_XU = c(0, 0.1), k = c(1)))
  ## Naive APE matches exactly (same probit fit, same model.matrix).
  expect_equal(res1$naive$ape, res2$naive$ape, tolerance = 1e-8)
  ## Envelope endpoints match too (orthogonal construction depends only
  ## on the design matrix, which is identical).
  expect_equal(res1$envelope$ape_lo, res2$envelope$ape_lo,
                tolerance = 1e-4)
  expect_equal(res1$envelope$ape_hi, res2$envelope$ape_hi,
                tolerance = 1e-4)
})

test_that("apesens() runs on poly() / I() / log() / a:b interactions", {
  set.seed(3)
  n <- 4000
  x <- rnorm(n); z <- rnorm(n); q <- rnorm(n)
  a <- rnorm(n); b <- rnorm(n)
  y <- as.integer(-0.2 + 0.5 * x + 0.2 * z + 0.1 * (q^2) +
                    0.15 * a * b + rnorm(n) > 0)
  d <- data.frame(y = y, x = x, z = z, q = q, a = a, b = b,
                  qpos = abs(q) + 0.1)

  ## poly(): on a variable independent of the treatment (poly on the
  ## treatment itself collides with the orthogonal-U construction — a
  ## pre-existing scope limit, unrelated to the formula-parsing bug).
  m_poly <- glm(y ~ x + z + poly(q, 2),
                family = binomial("probit"), data = d)
  expect_error(
    suppressWarnings(apesens(m_poly, "x", "z",
                              cor_XU = c(0, 0.1), k = c(1))),
    NA)

  ## I()
  m_i <- glm(y ~ x + z + I(q^2),
              family = binomial("probit"), data = d)
  expect_error(
    suppressWarnings(apesens(m_i, "x", "z",
                              cor_XU = c(0, 0.1), k = c(1))),
    NA)

  ## log()
  m_log <- glm(y ~ x + z + log(qpos),
                family = binomial("probit"), data = d)
  expect_error(
    suppressWarnings(apesens(m_log, "x", "z",
                              cor_XU = c(0, 0.1), k = c(1))),
    NA)

  ## a:b interaction (independent of treatment).
  m_int <- glm(y ~ x + z + a + b + a:b,
                family = binomial("probit"), data = d)
  expect_error(
    suppressWarnings(apesens(m_int, "x", "z",
                              cor_XU = c(0, 0.1), k = c(1))),
    NA)
})

test_that("aie_glm_2way_cc() runs on factor() / poly() / I() models", {
  set.seed(4)
  n <- 3000
  id <- rep(1:6, length.out = n)
  x1 <- rnorm(n); x2 <- rnorm(n); w <- rnorm(n)
  y <- as.integer(-0.3 + 0.4 * x1 + 0.3 * x2 + 0.2 * x1 * x2 +
                    0.1 * w + rnorm(n) > 0)
  d <- data.frame(y = y, x1 = x1, x2 = x2, w = w,
                  year = factor(2000 + id), pos = abs(w) + 0.1)

  ## factor()
  m1 <- glm(y ~ x1 * x2 + w + factor(year),
             family = binomial("probit"), data = d)
  expect_true(is.finite(aie_glm_2way_cc(m1, "x1", "x2")$aie))

  ## poly(x1, 2)  is NOT allowed when x1 is one of the interaction vars
  ## (interaction term and poly term aren't independent). Use poly() on
  ## an unrelated covariate instead — but the benchmark must still exist
  ## in model.matrix(fit). Use w as benchmark; poly on a different col.
  m2 <- glm(y ~ x1 * x2 + w + poly(pos, 2),
             family = binomial("probit"), data = d)
  expect_true(is.finite(aie_glm_2way_cc(m2, "x1", "x2")$aie))

  ## I()
  m3 <- glm(y ~ x1 * x2 + w + I(w^2),
             family = binomial("probit"), data = d)
  expect_true(is.finite(aie_glm_2way_cc(m3, "x1", "x2")$aie))
})

test_that("aie_glm_2way_cc() on factor() matches pre-expanded equivalent", {
  set.seed(5)
  n <- 3000
  id <- rep(1:6, length.out = n)
  x1 <- rnorm(n); x2 <- rnorm(n); w <- rnorm(n)
  y <- as.integer(-0.3 + 0.4 * x1 + 0.3 * x2 + 0.2 * x1 * x2 +
                    0.1 * w + rnorm(n) > 0)
  d <- data.frame(y = y, x1 = x1, x2 = x2, w = w,
                  year = factor(2000 + id))

  m_inline <- glm(y ~ x1 * x2 + w + factor(year),
                   family = binomial("probit"), data = d)

  Xd <- model.matrix(~ factor(year) - 1, data = d)[, -1L, drop = FALSE]
  colnames(Xd) <- paste0("yd_", seq_len(ncol(Xd)))
  d2 <- cbind(d[, c("y", "x1", "x2", "w")], Xd)
  m_pre <- glm(stats::reformulate(c("x1 * x2", "w", colnames(Xd)),
                                    response = "y"),
                family = binomial("probit"), data = d2)

  ## Naive AIE matches exactly: same model.matrix, same coefficients.
  a1 <- apesens:::aie_glm_2way_cc(m_inline, "x1", "x2")
  a2 <- apesens:::aie_glm_2way_cc(m_pre,    "x1", "x2")
  expect_equal(a1$aie, a2$aie, tolerance = 1e-8)
  expect_equal(a1$se,  a2$se,  tolerance = 1e-8)
})
