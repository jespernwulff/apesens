## test-v081-audit.R — regression guards for the v0.8.1 audit fixes
## (A1 RNG pollution + binary-bootstrap collapse; A2 promise
## serialization + error masking; A3 treatment-linearity guard;
## B1-B10 validation and degenerate-result hardening).

## Shared small binary-T DGP (mirrors the audit repro).
.mk_binary_fit <- function(seed = 1, n = 400) {
  set.seed(seed)
  X1 <- rnorm(n)
  U  <- 0.5 * X1 + sqrt(0.75) * rnorm(n)
  T_ <- as.integer(0.6 * X1 + 0.6 * U + rnorm(n) > 0)
  Y  <- as.integer(-0.2 + 0.5 * T_ + 0.5 * X1 + 0.5 * U + rnorm(n) > 0)
  df <- data.frame(Y = Y, T_ = T_, X1 = X1)
  glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
}

## ---------------------------------------------------------------------------
## A1 — RNG pollution + binary bootstrap resampling collapse
## ---------------------------------------------------------------------------

test_that("binary inversion restores the caller's RNG state (A1)", {
  fitb <- .mk_binary_fit()

  ## (i) The call must not advance/reset the global RNG: draws after the
  ## call equal draws without the call, given the same prior seed.
  set.seed(101)
  invisible(suppressWarnings(binary_structural_simulation(
    fitb, "T_", "X1", cor_XU_grid = 0, k = 1, inversion_n_sim = 800L)))
  with_call <- runif(1)
  set.seed(101)
  without_call <- runif(1)
  expect_identical(with_call, without_call)

  ## (ii) The audit's smoking gun: post-call draws under DIFFERENT user
  ## seeds must differ (pre-0.8.1 both equalled the fixed
  ## post-set.seed(42) state).
  set.seed(101)
  invisible(suppressWarnings(binary_structural_simulation(
    fitb, "T_", "X1", cor_XU_grid = 0, k = 1, inversion_n_sim = 800L)))
  a <- runif(1)
  set.seed(202)
  invisible(suppressWarnings(binary_structural_simulation(
    fitb, "T_", "X1", cor_XU_grid = 0, k = 1, inversion_n_sim = 800L)))
  b <- runif(1)
  expect_false(identical(a, b))
})

test_that("binary bootstrap replicates draw distinct resamples (A1)", {
  skip_on_cran()
  fitb <- .mk_binary_fit()
  agg <- suppressWarnings(bootstrap_binary_structural_simulation(
    fitb, "T_", "X1", cor_XU_grid = 0, k = 1,
    n_boot = 6, inversion_n_sim = 800L, progress = FALSE))
  pb <- attr(agg, "per_boot")
  cell <- pb[pb$s_T == 1 & pb$s_Y == 1 & !is.na(pb$ape), "ape"]
  ## Pre-0.8.1 the collapse gave 2 unique values out of n_boot; with
  ## pre-generated indices each successful replicate is distinct.
  expect_gte(length(unique(round(cell, 12))), 5L)
})

## ---------------------------------------------------------------------------
## A2 — promise serialization to PSOCK workers + error-message capture
## ---------------------------------------------------------------------------

test_that("bootstrap_structural_range accepts expression args under n_cores > 1 (A2)", {
  skip_on_cran()
  set.seed(3)
  nc <- 300
  cX1 <- rnorm(nc)
  cT  <- 0.5 * cX1 + rnorm(nc)
  cY  <- as.integer(0.4 * cT + 0.5 * cX1 + rnorm(nc) > 0)
  Xd  <- cbind(`(Intercept)` = 1, X1 = cX1)
  kk  <- 1
  ## Mirrors the audit repro that failed with "object 'cT' not found":
  ## every argument is an expression referencing a test-local object.
  expect_no_error({
    agg <- suppressWarnings(bootstrap_structural_range(
      cY, cT, Xd, benchmarks = "X1", cor_XU_grid = 0,
      k = kk, n_boot = 2, n_cores = 2L, progress = FALSE))
  })
  expect_true(is.data.frame(agg))
  expect_true(all(c("ape_lo", "ape_hi") %in% names(agg)))
})

test_that("all-replicates-failed stop() carries the first underlying error (A2)", {
  set.seed(31)
  n <- 200
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + rnorm(n) > 0)
  Xd <- cbind(`(Intercept)` = 1, X1 = X1)
  ## A benchmark that exists in no replicate: every replicate errors,
  ## and the wrapped stop() must now surface that first error message.
  expect_error(
    suppressWarnings(bootstrap_structural_range(
      Y, T_, Xd, benchmarks = "does_not_exist", cor_XU_grid = 0,
      k = 1, n_boot = 2, progress = FALSE)),
    "First underlying error")
})

## ---------------------------------------------------------------------------
## A3 — treatment-in-interaction guard
## ---------------------------------------------------------------------------

test_that("apesens() rejects fits where the treatment enters an interaction (A3)", {
  set.seed(4)
  n <- 500
  Ti <- rnorm(n); Zi <- rnorm(n, mean = 1)
  Yi <- as.integer(0.3 * Ti + 0.3 * Zi + 0.5 * Ti * Zi + rnorm(n) > 0)
  di <- data.frame(Yi = Yi, Ti = Ti, Zi = Zi)
  fit_i <- glm(Yi ~ Ti * Zi, family = binomial("probit"), data = di)
  expect_error(apesens(fit_i, "Ti", "Zi", cor_XU = 0, k = 1), "linear")
  expect_error(apesens_rv(fit_i, "Ti"), "linear")

  ## Transformations of the treatment are rejected too.
  fit_sq <- glm(Yi ~ Ti + I(Ti^2) + Zi, family = binomial("probit"),
                data = di)
  expect_error(apesens(fit_sq, "Ti", "Zi", cor_XU = 0, k = 1), "linear")

  ## Interactions NOT involving the treatment still pass.
  di$Ai <- rnorm(n); di$Bi <- rnorm(n)
  Y2 <- as.integer(0.4 * di$Ti + 0.4 * di$Zi + 0.2 * di$Ai * di$Bi +
                     rnorm(n) > 0)
  di$Y2 <- Y2
  fit_ok <- glm(Y2 ~ Ti + Zi + Ai * Bi, family = binomial("probit"),
                data = di)
  expect_no_error(
    suppressWarnings(apesens(fit_ok, "Ti", "Zi", cor_XU = 0, k = 1)))
})

## ---------------------------------------------------------------------------
## B2 + B3 — family / response validation
## ---------------------------------------------------------------------------

test_that("non-binomial family stops; logit family messages and runs (B2)", {
  set.seed(5)
  n <- 500
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  yp <- pnorm(0.4 * T_ + 0.3 * X1 + rnorm(n))   # continuous in (0, 1)
  dg <- data.frame(yp = yp, T_ = T_, X1 = X1)
  fit_g <- suppressWarnings(glm(yp ~ T_ + X1, family = gaussian(),
                                data = dg))
  expect_error(apesens(fit_g, "T_", "X1", cor_XU = 0, k = 1), "binomial")

  Yb <- as.integer(0.4 * T_ + 0.3 * X1 + rnorm(n) > 0)
  dl <- data.frame(Yb = Yb, T_ = T_, X1 = X1)
  fit_l <- glm(Yb ~ T_ + X1, family = binomial("logit"), data = dl)
  expect_message(
    r <- suppressWarnings(apesens(fit_l, "T_", "X1", cor_XU = 0, k = 1)),
    "probit")
  expect_s3_class(r, "apesens_result")
  expect_true(is.finite(r$naive$ape))
})

test_that("factor response works and matches the numeric-Y answer (B3)", {
  set.seed(6)
  n <- 600
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + rnorm(n) > 0)
  d  <- data.frame(Y = Y, yf = factor(ifelse(Y == 1, "yes", "no")),
                   T_ = T_, X1 = X1)
  fit_num <- glm(Y  ~ T_ + X1, family = binomial("probit"), data = d)
  fit_fac <- glm(yf ~ T_ + X1, family = binomial("probit"), data = d)
  r_num <- suppressWarnings(apesens(fit_num, "T_", "X1", cor_XU = 0, k = 1))
  r_fac <- suppressWarnings(apesens(fit_fac, "T_", "X1", cor_XU = 0, k = 1))
  expect_equal(r_fac$naive$ape, r_num$naive$ape, tolerance = 1e-10)
  expect_equal(r_fac$envelope$ape_lo, r_num$envelope$ape_lo,
               tolerance = 1e-10)
  ## apesens_rv on the factor fit runs too (audit E2).
  rv <- suppressWarnings(apesens_rv(fit_fac, "T_", n_grid = 5))
  expect_s3_class(rv, "apesens_rv_result")
})

test_that("cbind (matrix) responses stop with an informative error (B3)", {
  set.seed(7)
  n <- 300
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  succ <- rbinom(n, 5, pnorm(0.3 * T_ + 0.3 * X1))
  dm <- data.frame(succ = succ, fail = 5L - succ, T_ = T_, X1 = X1)
  fit_m <- glm(cbind(succ, fail) ~ T_ + X1, family = binomial("probit"),
               data = dm)
  expect_error(apesens(fit_m, "T_", "X1", cor_XU = 0, k = 1),
               "cbind")
})

## ---------------------------------------------------------------------------
## B1 — weights / offset guard
## ---------------------------------------------------------------------------

test_that("prior weights and offsets are rejected (B1)", {
  set.seed(8)
  n <- 300
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + rnorm(n) > 0)
  w  <- runif(n, 0.2, 3)
  off <- rep(0.1, n)
  d <- data.frame(Y = Y, T_ = T_, X1 = X1, w = w, off = off)
  fit_w <- suppressWarnings(glm(Y ~ T_ + X1, family = binomial("probit"),
                                data = d, weights = w))
  expect_error(suppressWarnings(apesens(fit_w, "T_", "X1", cor_XU = 0, k = 1)),
               "weights or offsets")
  fit_o <- glm(Y ~ T_ + X1, family = binomial("probit"), data = d,
               offset = off)
  expect_error(apesens(fit_o, "T_", "X1", cor_XU = 0, k = 1),
               "weights or offsets")
})

## ---------------------------------------------------------------------------
## B4 — reserved-name collision
## ---------------------------------------------------------------------------

test_that("covariates named with reserved internal names are rejected (B4)", {
  set.seed(9)
  n <- 400
  U  <- rnorm(n)
  T_ <- 0.5 * U + rnorm(n)
  X1 <- rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.8 * U + 0.3 * X1 + rnorm(n) > 0)
  d <- data.frame(Y = Y, Tr = T_, X1 = X1, U = U)
  fit_u <- glm(Y ~ Tr + X1 + U, family = binomial("probit"), data = d)
  expect_error(apesens(fit_u, "Tr", "X1", cor_XU = 0, k = 1),
               "collide")
  ## The treatment itself may be named T_ (internal rename by design).
  fit_ok <- .mk_binary_fit()
  expect_no_error(
    invisible(suppressWarnings(binary_structural_simulation(
      fit_ok, "T_", "X1", cor_XU_grid = 0, k = 1,
      inversion_n_sim = 800L))))
})

## ---------------------------------------------------------------------------
## B5 / B10 — degenerate-result hardening
## ---------------------------------------------------------------------------

test_that("all-infeasible cor_XU gives NA envelope bounds, printable (B5)", {
  set.seed(10)
  n2 <- 800
  X12 <- rnorm(n2)
  T2  <- 0.6 * X12 + rnorm(n2)
  Y2  <- as.integer(0.4 * T2 + 0.8 * X12 + rnorm(n2) > 0)
  d2  <- data.frame(Y2 = Y2, T2 = T2, X12 = X12)
  fit2 <- glm(Y2 ~ T2 + X12, family = binomial("probit"), data = d2)
  ri <- suppressWarnings(apesens(fit2, "T2", "X12", cor_XU = -0.95, k = 1))
  expect_true(all(is.na(ri$envelope$ape_lo)))
  expect_true(all(is.na(ri$envelope$ape_hi)))
  expect_false(any(is.infinite(ri$envelope$ape_lo)))
  ## print notes the non-ok statuses instead of erroring.
  out <- utils::capture.output(print(ri))
  expect_true(any(grepl("not evaluable", out)))
})

## ---------------------------------------------------------------------------
## B6 / B7 — validation sweep
## ---------------------------------------------------------------------------

test_that("binary bootstrap validates treatment / benchmark names (B6)", {
  fitb <- .mk_binary_fit()
  expect_error(
    suppressWarnings(bootstrap_binary_structural_simulation(fitb, "nope", "X1",
                                           n_boot = 2, progress = FALSE)),
    "not in model.matrix")
  expect_error(
    suppressWarnings(bootstrap_binary_structural_simulation(fitb, "T_", "nope",
                                           n_boot = 2, progress = FALSE)),
    "not in model.matrix")
  expect_error(
    suppressWarnings(bootstrap_binary_structural_simulation_grouped(
      fitb, "nope", "g", "X1", n_boot = 2, progress = FALSE)),
    "not in model.matrix")
})

test_that("alpha / n_boot / cor_XU arguments are validated (B7)", {
  set.seed(12)
  n <- 300
  X1 <- rnorm(n)
  T_ <- 0.5 * X1 + rnorm(n)
  Y  <- as.integer(0.4 * T_ + 0.5 * X1 + rnorm(n) > 0)
  d <- data.frame(Y = Y, T_ = T_, X1 = X1)
  fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = d)
  Xd <- cbind(`(Intercept)` = 1, X1 = X1)

  expect_error(apesens(fit, "T_", "X1", alpha = 1.5), "alpha")
  expect_error(apesens_rv(fit, "T_", alpha = 0), "alpha")
  expect_error(apesens(fit, "T_", "X1", cor_XU = 1.2, k = 1), "cor_XU")
  expect_error(apesens_aggregate(fit, "T_", list("X1"), cor_XU = 1.5),
               "cor_XU")
  expect_error(
    bootstrap_structural_range(Y, T_, Xd, benchmarks = "X1",
                               n_boot = 1, progress = FALSE),
    "n_boot")
  expect_error(apesens(fit, "T_", "X1", bootstrap = TRUE, n_boot = 1),
               "n_boot")
})

test_that("binary T + grouped benchmark list of length > 1 stops (B7)", {
  set.seed(13)
  n <- 500
  X1 <- rnorm(n); X2 <- rnorm(n)
  T_ <- as.integer(0.5 * X1 + rnorm(n) > 0)
  Y  <- as.integer(0.4 * T_ + 0.4 * X1 + 0.3 * X2 + rnorm(n) > 0)
  d <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = d)
  expect_error(
    apesens(fit, "T_", benchmark = list(g1 = "X1", g2 = "X2"),
            mode = "structural_range", cor_XU = 0, k = 1),
    "one group")
})
