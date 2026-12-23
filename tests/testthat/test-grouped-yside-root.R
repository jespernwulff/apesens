## v0.9.1: grouped structural inversion, outcome-side root (2026-11-18).
##
## Versions 0.8.0-0.9.0 selected the outcome-side root for a positive
## confounder loading only. Consequences, each covered below: a one-member
## group whose member loads negatively on Y did not reproduce the
## single-variable inversion; grouped results changed when Y was recoded as
## 1 - Y; and when no positive-orientation root existed, the
## negative-orientation root was returned as positive under status "ok".

## Population inputs built from the identities in the header of
## .multirho_recover: a confounder exactly as strong as the bundle, with
## outcome loading of sign `sgn` relative to its (nonnegative) T loading.
pop_bundle <- function(Sig, rho, pib, gb, sgn, s2 = 1.3) {
  piU <- sqrt(drop(t(pib) %*% Sig %*% pib))
  gU  <- sgn * sqrt(drop(t(gb) %*% Sig %*% gb))
  Sr  <- drop(solve(Sig) %*% rho)
  VX  <- 1 - sum(rho * Sr)
  w2  <- piU^2 * VX + s2
  aT  <- piU * VX / w2
  VU  <- VX * s2 / w2
  bX  <- Sr * (1 - aT * piU) - aT * pib
  list(pi_OLS = pib + piU * Sr,
       g = (gb + gU * bX) / sqrt(1 + gU^2 * VU),
       w2 = w2, piU = piU, gU = gU)
}

test_that(".multirho_recover returns each orientation of the outcome loading exactly", {
  Sig <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  cases <- list(
    list(rho = c(0, 0),     pib = c(0.4, 0.3),  gb = c(0.5, 0.4)),
    list(rho = c(0.3, 0.1), pib = c(0.4, 0.3),  gb = c(0.5, 0.4)),
    list(rho = c(0.2, 0.2), pib = c(0.3, 0.2),  gb = c(-0.4, 0.5)))
  for (cs in cases) {
    for (sgn in c(1, -1)) {
      p <- pop_bundle(Sig, cs$rho, cs$pib, cs$gb, sgn)
      rec <- apesens:::.multirho_recover(pi_OLS = p$pi_OLS, gamma_naive = p$g,
                                         Sigma_T = Sig, rho_vec = cs$rho,
                                         var_T_resid = p$w2)
      expect_equal(rec$pi_U, p$piU, tolerance = 1e-10)
      sol <- if (sgn > 0) rec else rec$opp
      expect_identical(sol$status, "ok")
      expect_equal(sol$gamma_U, p$gU, tolerance = 1e-10)
      ## top-level fields are the gamma_U > 0 solution, `opp` the other one
      if (identical(rec$status, "ok")) expect_true(rec$gamma_U > 0)
      if (identical(rec$opp$status, "ok")) expect_true(rec$opp$gamma_U < 0)
    }
  }
})

test_that("an orientation without a solution gets a status, never the other root", {
  Sig <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  p <- pop_bundle(Sig, rho = c(-0.2, 0.2), pib = c(0.5, -0.3),
                  gb = c(0.3, -0.6), sgn = -1)
  rec <- apesens:::.multirho_recover(pi_OLS = p$pi_OLS, gamma_naive = p$g,
                                     Sigma_T = Sig, rho_vec = c(-0.2, 0.2),
                                     var_T_resid = p$w2)
  expect_identical(rec$status, "ceiling_exceeded")
  expect_true(is.na(rec$gamma_U))
  expect_identical(rec$opp$status, "ok")
  expect_equal(rec$opp$gamma_U, p$gU, tolerance = 1e-10)
})

test_that("one-member group == single-variable inversion for all four loading signs", {
  set.seed(87)
  n <- 12000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  n_compared <- 0L
  for (s_t in c(1, -1)) for (s_y in c(1, -1)) {
    T_vec <- s_t * 0.7 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n)
    Y <- as.integer(0.5 * T_vec + s_y * 0.4 * X1 + 0.3 * X2 + 0.6 * U +
                      rnorm(n) > 0)
    X_design <- cbind("(Intercept)" = 1, X1 = X1, X2 = X2)
    fit <- fit_naive_probit(Y, T_vec, X_design)
    for (rho in c(-0.2, 0, 0.3)) for (kv in c(1, 2)) {
      single <- suppressWarnings(implied_structural_identity_targets(
        "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = rho, k = kv,
        treatment_type = "continuous"))
      grouped <- implied_structural_identity_targets_group(
        "g", "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = rho, k = kv,
        interpretation = "structural")
      expect_identical(grouped$status, single$status)
      if (identical(single$status, "ok")) {
        n_compared <- n_compared + 1L
        expect_equal(grouped$pi, single$pi, tolerance = 1e-8)
        expect_equal(grouped$gamma_struct, single$gamma_struct,
                     tolerance = 1e-8)
        expect_equal(grouped$r2_T, single$r2_T, tolerance = 1e-8)
        expect_equal(grouped$r2_Y, single$r2_Y, tolerance = 1e-8)
        ## one solution serves every sign branch of a one-member group
        expect_equal(grouped$r2_Y_opp, grouped$r2_Y, tolerance = 1e-12)
      }
    }
  }
  expect_true(n_compared >= 16L)
})

test_that("a one-member group above the ceiling reports the single-variable status", {
  set.seed(871)
  n <- 12000
  X1 <- rnorm(n); X2 <- rnorm(n); U <- rnorm(n)
  T_vec <- 0.7 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n)
  Y <- as.integer(0.5 * T_vec + 0.9 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n) > 0)
  X_design <- cbind("(Intercept)" = 1, X1 = X1, X2 = X2)
  fit <- fit_naive_probit(Y, T_vec, X_design)
  single <- suppressWarnings(implied_structural_identity_targets(
    "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = -0.4,
    treatment_type = "continuous"))
  grouped <- implied_structural_identity_targets_group(
    "g", "X1", Y, T_vec, X_design, naive_fit = fit, cor_XU = -0.4)
  expect_identical(single$status, "ceiling_exceeded")
  expect_identical(grouped$status, "ceiling_exceeded")
  expect_true(is.na(grouped$r2_Y))
})

test_that("grouped structural ranges mirror exactly when Y or T is recoded", {
  set.seed(5)
  n <- 4000
  X1 <- rnorm(n); X2 <- 0.4 * X1 + rnorm(n); X3 <- rnorm(n); U <- rnorm(n)
  T_ <- 0.4 * X1 - 0.3 * X2 + 0.2 * X3 + 0.5 * U + rnorm(n)
  Yv <- as.integer(-0.2 + 0.4 * T_ - 0.3 * X1 + 0.35 * X2 + 0.2 * X3 +
                     0.5 * U + rnorm(n) > 0)
  d <- data.frame(Yv = Yv, Yf = 1L - Yv, T_ = T_, Tf = -T_,
                  X1 = X1, X2 = X2, X3 = X3)
  rho <- c(-0.2, 0, 0.2)          # symmetric, as the K >= 2 convention asks
  run <- function(y, t, b) {
    fit <- glm(stats::as.formula(paste(y, "~", t, "+ X1 + X2 + X3")),
               family = binomial("probit"), data = d)
    apesens(fit, t, b, cor_XU = rho, k = c(1, 2), mode = "structural_range")
  }
  for (b in list(list(g = "X1"), list(g = c("X1", "X2")))) {
    base  <- run("Yv", "T_", b)
    flipY <- run("Yf", "T_", b)
    flipT <- run("Yv", "Tf", b)
    expect_true(all(is.finite(base$envelope$ape_lo)))
    for (fl in list(flipY, flipT)) {
      expect_equal(fl$envelope$ape_lo, -base$envelope$ape_hi,
                   tolerance = 1e-10)
      expect_equal(fl$envelope$ape_hi, -base$envelope$ape_lo,
                   tolerance = 1e-10)
    }
    ## Y recoding mirrors cell by cell: branch (s_T, s_Y) maps to
    ## (s_T, -s_Y) with the same targets.
    key <- function(x) paste(x$k, x$cor_XU, x$s_T, x$s_Y)
    bd <- base$details; fd <- flipY$details
    m <- match(paste(bd$k, bd$cor_XU, bd$s_T, -bd$s_Y), key(fd))
    expect_false(anyNA(m))
    expect_equal(fd$ape[m], -bd$ape, tolerance = 1e-10)
    ## (the ends for two or more members come from a search, whose position
    ## is known to about 1e-8)
    expect_equal(fd$r2_Y_target[m], bd$r2_Y_target,
                 tolerance = if (length(b$g) > 1L) 1e-7 else 1e-10)
  }
})

test_that("a group's range does not depend on the sign coding of a member at cor_XU = 0", {
  set.seed(6)
  n <- 4000
  X1 <- rnorm(n); X2 <- 0.4 * X1 + rnorm(n); U <- rnorm(n)
  T_ <- 0.4 * X1 - 0.3 * X2 + 0.5 * U + rnorm(n)
  Yv <- as.integer(-0.2 + 0.4 * T_ + 0.3 * X1 + 0.35 * X2 + 0.5 * U +
                     rnorm(n) > 0)
  d <- data.frame(Yv = Yv, T_ = T_, X1 = X1, X2 = X2, X1n = -X1)
  a <- apesens(glm(Yv ~ T_ + X1 + X2, family = binomial("probit"), data = d),
               "T_", list(g = c("X1", "X2")), cor_XU = 0, k = c(1, 2))
  b <- apesens(glm(Yv ~ T_ + X1n + X2, family = binomial("probit"), data = d),
               "T_", list(g = c("X1n", "X2")), cor_XU = 0, k = c(1, 2))
  expect_equal(b$envelope$ape_lo, a$envelope$ape_lo, tolerance = 1e-10)
  expect_equal(b$envelope$ape_hi, a$envelope$ape_hi, tolerance = 1e-10)
})

test_that("the matched sign branch recovers the truth for either orientation of a two-member bundle", {
  set.seed(66)
  n <- 60000
  pib <- c(0.4, 0.3); gb <- c(0.4, 0.3)
  Sig <- matrix(c(1, 0.3, 0.3, 1), 2, 2)
  piU <- sqrt(drop(t(pib) %*% Sig %*% pib))
  for (sgn in c(1, -1)) {
    X1 <- rnorm(n); X2 <- 0.3 * X1 + sqrt(1 - 0.09) * rnorm(n); U <- rnorm(n)
    gU <- sgn * sqrt(drop(t(gb) %*% Sig %*% gb))
    T_ <- pib[1] * X1 + pib[2] * X2 + piU * U + rnorm(n)
    Y <- as.integer(-0.2 + 0.4 * T_ + gb[1] * X1 + gb[2] * X2 + gU * U +
                      rnorm(n) > 0)
    d <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2, U = U)
    full <- glm(Y ~ T_ + X1 + X2 + U, family = binomial("probit"), data = d)
    truth <- mean(coef(full)[["T_"]] * dnorm(predict(full, type = "link")))
    res <- apesens(glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = d),
                   "T_", list(g = c("X1", "X2")), cor_XU = 0, k = 1)
    de <- res$details
    matched <- de[de$s_T == 1 & de$s_Y == sgn, ]
    expect_identical(matched$status, "ok")
    expect_equal(sign(matched$gamma_struct), sgn)
    ## recovers the truth, and by far better than the naive estimate does
    expect_lt(abs(matched$ape - truth), 0.06 * abs(truth))
    expect_lt(abs(matched$ape - truth), 0.25 * abs(res$naive$ape - truth))
  }
})

test_that("apesens() does not put the away-from-zero branch in place of a non-evaluable worst case", {
  ## Strong bundle, no confounder in the DGP: at cor_XU = 0 a confounder of
  ## equal strength with the toward-zero orientation has no solution.
  set.seed(20)
  n <- 2000
  X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + 0.1 * X3 + rnorm(n)
  Y <- as.integer(0.5 * T_ + 0.6 * X1 + 0.4 * X2 + 0.2 * X3 + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"))
  b <- list(ses = c("X1", "X2"))

  r0 <- apesens(fit, "T_", b, cor_XU = 0, k = 1)
  d0 <- r0$details
  expect_true(r0$naive$ape > 0)
  expect_true(all(d0$status[d0$s_T * d0$s_Y == 1] == "ceiling_exceeded"))
  expect_true(all(d0$status[d0$s_T * d0$s_Y == -1] == "ok"))
  expect_true(is.na(r0$envelope$ape_lo) && is.na(r0$envelope$ape_hi))
  expect_output(print(r0), "not evaluable")

  ## With a second prior value at which the toward-zero branch is evaluable,
  ## the range is that cell's value, not the away-from-zero branch at 0.
  r2 <- apesens(fit, "T_", b, cor_XU = c(0, 0.2), k = 1)
  d2 <- r2$details
  ok_cell <- d2$ape[d2$cor_XU == 0.2 & d2$s_T == 1 & d2$s_Y == 1]
  expect_true(is.finite(ok_cell))
  expect_equal(r2$envelope$ape_lo, ok_cell, tolerance = 1e-12)
  expect_equal(r2$envelope$ape_hi, ok_cell, tolerance = 1e-12)
  expect_true(r2$envelope$ape_hi < r2$naive$ape)
  expect_output(print(r2), "left\\s+out of the range")
})

test_that("the bootstrap envelope is NA when the toward-zero branch fails in every replicate", {
  skip_on_cran()
  set.seed(21)
  n <- 6000
  X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
  T_ <- 0.4 * X1 + 0.3 * X2 + 0.1 * X3 + rnorm(n)
  Y <- as.integer(0.5 * T_ + 0.8 * X1 + 0.6 * X2 + 0.2 * X3 + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"))
  rb <- suppressWarnings(apesens(fit, "T_", list(ses = c("X1", "X2")),
                                 cor_XU = 0, k = 1, bootstrap = TRUE,
                                 n_boot = 12, progress = FALSE))
  d <- rb$details
  expect_true(rb$naive$ape > 0)
  expect_true(all(d$n_boot_ok[d$s_T * d$s_Y == 1] == 0L))
  expect_true(all(d$n_boot_ok[d$s_T * d$s_Y == -1] > 0L))
  ## not Inf / -Inf, and not the away-from-zero branch
  expect_true(is.na(rb$envelope$ape_lo) && is.na(rb$envelope$ape_hi))
})
