## v0.9.3: structural calibration inverts under the proposed multiplier k.
##
## "U is k times as strong as the benchmark" compares coefficients in the same
## full model, so the benchmark's loadings are recovered under k (scalar
## benchmark: signed rule; group of two or more: matched magnitudes, every
## root kept). Versions <= 0.9.2 recovered at k = 1 and scaled.

sim_k <- function(n, k, rho, pi_j = 0.3, gam_j = 0.35, beta_T = 0.4, seed = 1) {
  set.seed(seed)
  X1 <- rnorm(n); X2 <- rnorm(n)
  U <- rho * X1 + sqrt(1 - rho^2) * rnorm(n)
  T_ <- pi_j * X1 + 0.2 * X2 + k * pi_j * U + rnorm(n)
  eta <- beta_T * T_ + gam_j * X1 + 0.25 * X2 + k * gam_j * U
  Y <- as.integer(eta + rnorm(n) > 0)
  list(d = data.frame(Y, T_, X1, X2), true_ape = beta_T * mean(dnorm(eta)))
}

test_that("scalar inversion under k reproduces the observed coefficients exactly", {
  s <- sim_k(3000, k = 1, rho = 0.2)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
  mm <- model.matrix(fit)
  Xd <- mm[, c("(Intercept)", "X1", "X2")]
  nf <- fit_naive_probit(s$d$Y, s$d$T_, Xd)
  for (k in c(0.5, 1, 2)) for (rho in c(-0.6, -0.2, 0, 0.3)) {
    tg <- suppressWarnings(implied_structural_identity_targets(
      "X1", s$d$Y, s$d$T_, Xd, naive_fit = nf, cor_XU = rho, k = k, gamma_max = Inf))
    if (tg$status != "ok") next
    q <- 1 - rho^2
    p <- tg$pi_hat_obs * tg$s_x
    g <- tg$gamma_hat_naive * tg$s_x
    ## forward map of the model with (pi_U, gamma_U) = k (pi, gamma)
    expect_equal((1 + k * rho) * tg$pi, p, tolerance = 1e-12)
    r2T <- q * (k * tg$pi)^2 / tg$w2
    v <- q * (1 - r2T)
    A <- (1 + k * rho) * (1 - r2T)
    expect_equal(A * tg$gamma_struct / sqrt(1 + k^2 * v * tg$gamma_struct^2), g,
                 tolerance = 1e-10)
    expect_equal(tg$r2_T, r2T, tolerance = 1e-12)
    expect_equal(tg$r2_Y, k^2 * tg$gamma_struct^2 * v / (1 + k^2 * tg$gamma_struct^2 * v),
                 tolerance = 1e-12)
    expect_equal(tg$s2, tg$w2 * (1 - r2T), tolerance = 1e-12)
    expect_equal(tg$sign_product, sign(tg$pi * tg$gamma_struct))
  }
})

test_that("scalar statuses: singular, treatment side, outcome side", {
  s <- sim_k(3000, k = 1, rho = 0)
  Xd <- cbind("(Intercept)" = 1, X1 = s$d$X1, X2 = s$d$X2)
  nf <- fit_naive_probit(s$d$Y, s$d$T_, Xd)
  tg <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                            cor_XU = -0.5, k = 2)
  expect_identical(tg$status, "k_rho_singular")
  expect_true(is.na(tg$r2_T))
  ## just beside the singular point the implied treatment loading explodes
  expect_warning(
    tg <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                              cor_XU = -0.5, k = 2.02),
    "Var\\(T \\| X, U\\)")
  expect_identical(tg$status, "t_residual_infeasible")
  ## three times this benchmark: the outcome side has no finite real loading
  expect_warning(
    tg <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                              cor_XU = 0, k = 3),
    "ceiling")
  expect_identical(tg$status, "ceiling_exceeded")
  ## four times: already the treatment side is infeasible
  expect_warning(
    tg <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                              cor_XU = 0, k = 4),
    "Var\\(T \\| X, U\\)")
  expect_identical(tg$status, "t_residual_infeasible")
  ## twice is feasible, and a finite gamma_max can still be imposed
  tg2 <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                             cor_XU = 0, k = 2)
  expect_identical(tg2$status, "ok")
  tg2b <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, Xd, naive_fit = nf,
                                              cor_XU = 0, k = 2,
                                              gamma_max = abs(tg2$gamma_struct) / 2)
  expect_identical(tg2b$status, "gamma_exceeds_gamma_max")
})

test_that("the implied APE recovers the truth when U is twice the benchmark", {
  skip_on_cran()
  for (rho in c(0, 0.3)) {
    s <- sim_k(150000, k = 2, rho = rho, seed = 7)
    fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
    res <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = rho, k = c(1, 2),
                   progress = FALSE)
    d <- res$details
    own2 <- d[d$k == 2 & d$own_branch, ]
    expect_equal(nrow(own2), 2L)
    expect_lt(abs(own2$ape[1] / s$true_ape - 1), 0.03)
    ## the k = 1 hypothesis is a different one and misses
    own1 <- d[d$k == 1 & d$own_branch, ]
    expect_gt(abs(own1$ape[1] / s$true_ape - 1), 0.03)
  }
})

test_that("own_branch marks the sign product of the hypothesis for a scalar benchmark", {
  s <- sim_k(3000, k = 1, rho = 0)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
  d <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = c(0, 0.2), k = 1,
               progress = FALSE)$details
  expect_true(all(c("root", "own_branch") %in% names(d)))
  expect_identical(d$own_branch, (d$s_T * d$s_Y) == 1)   # both loadings positive here
  expect_true(all(d$root == 1L))
})

## ---- grouped benchmark ----------------------------------------------------------------

grp_pop <- function(pi_b, gam_b, Sigma, rho, k, sy, beta_T = 0.5, sig2 = 1) {
  d <- solve(Sigma, rho); q <- 1 - sum(rho * d)
  x <- k * sqrt(drop(t(pi_b) %*% Sigma %*% pi_b))
  y <- sy * k * sqrt(drop(t(gam_b) %*% Sigma %*% gam_b))
  w2 <- x^2 * q + sig2
  bT <- x * q / w2; v <- q * (1 - q * x^2 / w2)
  p <- pi_b + x * d; e <- d - bT * p; S <- sqrt(1 + v * y^2)
  list(p = p, g = (gam_b + y * e) / S, w2 = w2, x = x, y = y)
}

test_that(".group_recover_under_k reproduces the worked example of the paper's appendix", {
  r <- apesens:::.group_recover_under_k(pi_OLS = c(0.10, 0), gamma_naive = c(0.02, 0),
                                        Sigma_T = diag(2), rho_vec = c(0.75, 0),
                                        var_T_resid = 1, k = 2)
  s <- r$solutions
  expect_identical(r$status, "ok")
  expect_equal(nrow(s), 4L)
  expect_equal(sort(unique(round(s$x, 10))), c(0.08, 0.40))
  expect_true(all(s$orientation == 1))
  expect_equal(sort(s$b_T * s$z), c(0.000561572, 0.002839757, 0.002839757, 0.015053763),
               tolerance = 1e-6)
  ## ordered by treatment loading, then by outcome loading
  expect_false(is.unsorted(s$x))
  expect_identical(r$status_opp, "ceiling_exceeded")
})

test_that(".group_recover_under_k recovers a confounder k times as strong as the group", {
  Sg <- matrix(c(1, 0.5, 0.5, 1), 2)
  cases <- list(list(c(0.3, -0.2), c(0.25, 0.4), c(0.2, -0.1), 1, 1),
                list(c(0.3, -0.2), c(0.25, 0.4), c(0.2, -0.1), 2, 1),
                list(c(0.3, -0.2), c(0.25, 0.4), c(0.2, -0.1), 2, -1),
                list(c(0.2, 0.3), c(-0.3, 0.1), c(-0.2, -0.2), 3, 1),
                list(c(0.15, 0.1), c(0.2, 0.2), c(0.5, 0.4), 2, 1))
  for (cs in cases) {
    tr <- grp_pop(cs[[1]], cs[[2]], Sg, cs[[3]], cs[[4]], cs[[5]])
    r <- apesens:::.group_recover_under_k(tr$p, tr$g, Sg, cs[[3]], tr$w2, k = cs[[4]])
    s <- r$solutions
    hit <- which.min(abs(s$x - tr$x) + abs(s$y - tr$y))
    expect_equal(s$x[hit], tr$x, tolerance = 1e-10)
    expect_equal(s$y[hit], tr$y, tolerance = 1e-10)
    expect_identical(s$orientation[hit], cs[[5]])
    ## every returned solution satisfies both magnitude restrictions and maps
    ## forward to the observed coefficients
    d <- solve(Sg, cs[[3]]); q <- 1 - sum(cs[[3]] * d); k <- cs[[4]]
    for (i in seq_len(nrow(s))) {
      S <- sqrt(1 + s$v[i] * s$y[i]^2)
      pi_b <- tr$p - s$x[i] * d
      e <- d - s$b_T[i] * tr$p
      gam_b <- S * (tr$g - s$z[i] * e)
      expect_equal(s$x[i]^2, k^2 * drop(t(pi_b) %*% Sg %*% pi_b), tolerance = 1e-10)
      expect_equal(s$y[i]^2, k^2 * drop(t(gam_b) %*% Sg %*% gam_b), tolerance = 1e-9)
      expect_gt(s$s2[i], 0)
      expect_lt(s$r2_Y[i], 1)
    }
  }
})

test_that("at k = 1 the grouped inversion equals .multirho_recover for both orientations", {
  Sg <- matrix(c(1, 0.4, 0.4, 1), 2)
  for (rho in list(c(0, 0), c(0.2, -0.1), c(-0.3, -0.2))) {
    tr <- grp_pop(c(0.3, 0.2), c(0.25, -0.3), Sg, rho, 1, 1)
    old <- apesens:::.multirho_recover(pi_OLS = tr$p, gamma_naive = tr$g, Sigma_T = Sg,
                                       rho_vec = rho, var_T_resid = tr$w2)
    new <- apesens:::.group_recover_under_k(tr$p, tr$g, Sg, rho, tr$w2, k = 1)$solutions
    expect_equal(nrow(new), 2L)
    expect_equal(unique(new$x), old$pi_U, tolerance = 1e-12)
    expect_equal(new$y[new$orientation == 1], old$gamma_U, tolerance = 1e-10)
    expect_equal(new$y[new$orientation == -1], old$opp$gamma_U, tolerance = 1e-10)
  }
})

test_that("a group of one follows the signed scalar rule at every k", {
  s <- sim_k(3000, k = 1, rho = 0.1, seed = 3)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
  a <- suppressWarnings(apesens(fit, "T_", "X2", mode = "structural_range",
                                cor_XU = c(-0.3, 0, 0.3), k = c(1, 2, 3), progress = FALSE))$details
  b <- suppressWarnings(apesens(fit, "T_", list(g = "X2"), mode = "structural_range",
                                cor_XU = c(-0.3, 0, 0.3), k = c(1, 2, 3), progress = FALSE))$details
  expect_equal(nrow(a), nrow(b))
  expect_identical(a$status, b$status)
  expect_equal(a$ape, b$ape, tolerance = 1e-12)
  expect_equal(a$r2_T_target, b$r2_T_target, tolerance = 1e-12)
  expect_equal(a$r2_Y_target, b$r2_Y_target, tolerance = 1e-12)
  expect_identical(a$own_branch, b$own_branch)
})

## ---- evaluation at the solution's own coordinate, and the two multiples --------------

test_that("an exact solution above cap_r2 is evaluated at its own coordinate", {
  s <- sim_k(4000, k = 1, rho = 0, gam_j = 0.6, seed = 11)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
  sm <- structural_multiples(fit, "T_", "X1", cor_XU = 0)
  expect_identical(sm$limit, "outcome")
  k_hi <- sm$k_max * 0.999
  d <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = 0, k = k_hi,
               cap_r2 = 0.95, progress = FALSE)$details
  expect_true(all(d$status == "ok"))
  expect_gt(d$r2_Y_target[1], 0.95)
  expect_equal(d$r2_Y_ach, d$r2_Y_target)
  expect_equal(d$r2_T_ach, d$r2_T_target)
  expect_false(any(d$cap_active))
  ## the value is the closed form at that coordinate
  w <- sd(lm(T_ ~ X1 + X2, s$d)$residuals)
  M <- mean(dnorm(predict(fit, type = "link")))
  kap <- sqrt(d$r2_T_target[1] * d$r2_Y_target[1] / (1 - d$r2_T_target[1]))
  expect_equal(d$ape[d$s_T == 1 & d$s_Y == 1], (coef(fit)[["T_"]] - kap / w) * M,
               tolerance = 1e-10)
})

test_that("structural_multiples returns the zero crossing and the feasibility limit", {
  s <- sim_k(4000, k = 1, rho = 0, gam_j = 0.6, seed = 11)
  fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = s$d)
  rhos <- c(0, 0.2)
  sm <- structural_multiples(fit, "T_", "X1", cor_XU = rhos)
  expect_equal(nrow(sm), 2L)
  expect_true(all(is.finite(sm$k_zero)) && all(sm$k_zero < sm$k_max))
  for (i in seq_along(rhos)) {
    ## zero at k_zero
    z <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = rhos[i],
                 k = sm$k_zero[i], progress = FALSE)$details
    expect_lt(abs(z$ape[z$s_T == 1 & z$s_Y == 1]), 1e-7)
    ## feasible just below k_max, not just above
    below <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = rhos[i],
                     k = sm$k_max[i] * (1 - 1e-4), progress = FALSE)$details
    above <- suppressWarnings(apesens(fit, "T_", "X1", mode = "structural_range",
                                      cor_XU = rhos[i], k = sm$k_max[i] * (1 + 1e-4),
                                      progress = FALSE))$details
    expect_true(all(below$status == "ok"))
    expect_true(all(above$status == "ceiling_exceeded"))
    expect_gt(sm$r2_Y_at_k_max[i], 0.999)
  }
  ## the same latent-error correlation at the zero crossing, whatever cor_XU
  rr <- vapply(seq_along(rhos), function(i) {
    z <- apesens(fit, "T_", "X1", mode = "structural_range", cor_XU = rhos[i],
                 k = sm$k_zero[i], progress = FALSE)$details[1, ]
    sqrt(z$r2_T_target * z$r2_Y_target / (1 - z$r2_T_target + z$r2_T_target * z$r2_Y_target))
  }, numeric(1))
  expect_equal(rr[1], rr[2], tolerance = 1e-6)
  ## scalar closed form of the limit at cor_XU = 0: k^2 (g^2 + p^2 / w2) < 1
  mm <- model.matrix(fit)
  tg <- implied_structural_identity_targets("X1", s$d$Y, s$d$T_, mm[, c(1, 3, 4)],
                                            cor_XU = 0, k = 1)
  p <- tg$pi_hat_obs * tg$s_x; g <- tg$gamma_hat_naive * tg$s_x
  expect_equal(sm$k_max[1], 1 / sqrt(g^2 + p^2 / tg$w2), tolerance = 1e-4)
  expect_error(structural_multiples(glm(Y ~ I(T_ > 0) + X1, binomial("probit"), s$d),
                                    "I(T_ > 0)TRUE", "X1"))
})

test_that("structural_multiples works for a group and matches apesens()", {
  set.seed(5); n <- 4000
  X1 <- rnorm(n); X2 <- 0.6 * X1 + 0.8 * rnorm(n); X3 <- rnorm(n)
  T_ <- 0.3 * X1 + 0.2 * X2 + 0.2 * X3 + rnorm(n)
  Y <- as.integer(0.4 * T_ + 0.5 * X1 + 0.3 * X2 + 0.2 * X3 + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"))
  sm <- structural_multiples(fit, "T_", list(g = c("X1", "X2")), cor_XU = c(0, 0.2))
  expect_true(all(is.finite(sm$k_max)))
  r1 <- apesens(fit, "T_", list(g = c("X1", "X2")), mode = "structural_range",
                cor_XU = c(0, 0.2), k = 1, progress = FALSE)$details
  tz <- r1[r1$s_T == 1 & r1$s_Y == 1, ]
  expect_equal(sm$ape_at_1, tz$ape, tolerance = 1e-12)
  expect_true(all(r1$own_branch))
})

test_that("apesens() gives one envelope row per benchmark and multiple", {
  set.seed(5); n <- 3000
  X1 <- rnorm(n); X2 <- rnorm(n); X3 <- rnorm(n); X4 <- rnorm(n)
  T_ <- 0.3 * X1 + 0.2 * X2 + 0.2 * X3 + 0.1 * X4 + rnorm(n)
  Y <- as.integer(0.4 * T_ + 0.3 * X1 + 0.2 * X2 + 0.1 * X3 + 0.3 * X4 + rnorm(n) > 0)
  fit <- glm(Y ~ T_ + X1 + X2 + X3 + X4, family = binomial("probit"))
  res <- apesens(fit, "T_", list(a = c("X1", "X2"), b = c("X3", "X4")),
                 mode = "structural_range", cor_XU = 0, k = c(1, 1.5), progress = FALSE)
  env <- res$envelope
  expect_equal(nrow(env), 4L)
  expect_identical(as.character(env$benchmark), c("a", "a", "b", "b"))
  d <- res$details
  for (i in seq_len(nrow(env))) {
    tz <- d[d$benchmark == env$benchmark[i] & d$k == env$k[i] & d$s_T * d$s_Y == 1, ]
    expect_equal(env$ape_lo[i], min(tz$ape), tolerance = 1e-12)
  }
})
