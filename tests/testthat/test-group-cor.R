## A scalar cor_XU for a group of two or more variables is the largest multiple
## correlation of U with the group (version 1.1.0): results do not depend on
## the coding of the group, and the two ends are the strongest and the weakest
## confounding over all member correlations up to that size.

pr <- binomial("probit")
tight <- glm.control(epsilon = 1e-13, maxit = 60)

gc_data <- function(n = 1200, seed = 4) {
  set.seed(seed)
  x <- rexp(n) * 6; w <- rnorm(n)
  f <- factor(sample(letters[1:4], n, TRUE, c(0.4, 0.3, 0.2, 0.1)))
  T_ <- 0.10 * x - 0.003 * x^2 + 0.2 * w + c(0, 0.3, 0.5, -0.2)[f] + rnorm(n)
  Y <- as.integer(-0.8 + 0.25 * T_ + 0.09 * x - 0.002 * x^2 + 0.2 * w +
                    c(0, 0.2, 0.5, 0.1)[f] + rnorm(n) > 0)
  data.frame(Y, T_, x, w, f)
}
r5 <- seq(-0.2, 0.2, by = 0.1)

test_that("a variable and its square: every coding gives the same results", {
  d <- gc_data()
  po <- poly(d$x, 2)
  cod <- list(cbind(d$x, d$x^2), cbind(d$x - 7, (d$x - 7)^2),
              cbind(po[, 1], po[, 2]), cbind(d$x, -d$x^2))
  res <- lapply(cod, function(G) {
    d$g1 <- G[, 1]; d$g2 <- G[, 2]
    fit <- glm(Y ~ T_ + g1 + g2 + w, pr, d, control = tight)
    b <- list(g = c("g1", "g2"))
    a <- apesens(fit, "T_", b, cor_XU = r5, k = c(1, 1.5, 2))
    a1 <- apesens(fit, "T_", b, cor_XU = r5, k = 1)
    bt <- apesens(fit, "T_", b, cor_XU = r5, k = 1, bootstrap = TRUE,
                  n_boot = 12, progress = FALSE)
    list(env = as.matrix(a$envelope[, c("ape_lo", "ape_hi", "cells_ok")]),
         ape = a$details$ape, status = a$details$status, se = a$details$se,
         sm = structural_multiples(fit, "T_", b, cor_XU = c(-0.2, 0.2)),
         si = unlist(apesens_simultaneous(a1, bt)[c("int_lo", "int_hi")]))
  })
  expect_true(all(is.finite(res[[1]]$env[1, ])))
  for (r in res[-1]) {
    expect_equal(r$env, res[[1]]$env, tolerance = 1e-6)
    expect_equal(r$ape, res[[1]]$ape, tolerance = 1e-6)
    expect_identical(r$status, res[[1]]$status)
    expect_equal(r$se, res[[1]]$se, tolerance = 1e-5)
    expect_equal(r$sm[, c("k_zero", "k_max")], res[[1]]$sm[, c("k_zero", "k_max")],
                 tolerance = 1e-5)
    expect_equal(r$si, res[[1]]$si, tolerance = 1e-5)
  }
})

test_that("the dummies of a factor: contrasts and base level do not matter", {
  d <- gc_data()
  one <- function(contr, lev = levels(d$f)) {
    q <- factor(d$f, levels = lev)
    contrasts(q) <- contr(4)
    D <- model.matrix(~ q)[, -1]
    d[c("q1", "q2", "q3")] <- as.data.frame(D)
    fit <- glm(Y ~ T_ + q1 + q2 + q3 + x + w, pr, d, control = tight)
    q3 <- list(g = c("q1", "q2", "q3"))
    each <- lapply(c(-0.2, 0.2), function(r) c(q1 = r, q2 = r, q3 = r))
    list(new = apesens(fit, "T_", q3, cor_XU = r5, k = c(1, 1.5))$envelope,
         each = apesens(fit, "T_", q3, cor_XU = each, k = 1)$envelope)
  }
  a <- one(contr.treatment)
  for (b in list(one(contr.sum), one(contr.helmert),
                 one(contr.treatment, c("c", "a", "d", "b")))) {
    expect_equal(b$new, a$new, tolerance = 1e-6)
  }
  ## one correlation for every member does depend on the contrasts
  expect_gt(abs(one(contr.helmert)$each$ape_lo - a$each$ape_lo), 1e-3)
})

test_that("the ends equal the per-member calculation and nothing goes beyond", {
  d <- gc_data()
  d$x2 <- d$x^2; d$v <- 0.5 * d$w + rnorm(nrow(d))
  fit <- glm(Y ~ T_ + x + x2 + v + w, pr, d, control = tight)
  for (mem in list(c("x", "x2"), c("x", "x2", "v"))) {
    b <- list(g = mem)
    a <- apesens(fit, "T_", b, cor_XU = c(-0.25, 0.25), k = 1.2)$details
    mc <- attr(a, "member_cor")
    expect_identical(sort(unique(mc$member)), sort(mem))
    for (r in c(-0.25, 0.25)) for (sp in c(1, -1)) {
      s <- mc[mc$cor_XU == r & mc$sign_prod == sp, ]
      if (nrow(s) == 0L) next
      v <- stats::setNames(s$cor, s$member)
      one <- apesens(fit, "T_", b, cor_XU = list(v), k = 1.2)$details
      cell <- a$ape[a$cor_XU == r & a$s_T == 1 & a$s_Y == sp]
      expect_lt(min(abs(one$ape[one$s_T == 1 & one$s_Y == sp] - cell)), 1e-9)
    }
    ## random member correlations with a multiple correlation up to 0.25
    X <- model.matrix(fit)[, -2]
    mo <- apesens:::.group_moments(mem, d$Y, d$T_, X,
                                   fit_naive_probit(d$Y, d$T_, X))
    nf <- fit_naive_probit(d$Y, d$T_, X)
    M <- mean(dnorm(predict(nf))); bT <- coef(nf)[["T_"]]
    lim <- vapply(c(-0.25, 0.25), function(r)
      a$ape[a$cor_XU == r & a$s_T == 1 & a$s_Y == 1], 0)
    set.seed(1)
    got <- unlist(lapply(1:300, function(i) {
      z <- rnorm(length(mem))
      z <- 0.25 * runif(1)^0.3 * z / sqrt(sum(z * solve(mo$Sigma, z)))
      s <- apesens:::.group_recover_under_k(mo$p, mo$g, mo$Sigma, z, mo$w2,
                                            k = 1.2)$solutions
      s <- s[s$orientation == 1, ]
      (bT - s$b_T * s$z) * M
    }))
    expect_gte(length(got), 300L)
    expect_gte(min(got), lim[1] - 1e-10)
    expect_lte(max(got), lim[2] + 1e-10)
    expect_lt(min(got) - lim[1], 0.1 * diff(lim))
    expect_lt(lim[2] - max(got), 0.1 * diff(lim))
  }
})

test_that("the search agrees with the inversion on random designs", {
  set.seed(9)
  n_val <- n_none <- 0L
  for (i in 1:60) {
    K <- sample(2:4, 1); A <- matrix(rnorm(K^2), K) + diag(K)
    S <- cov2cor(crossprod(A)); p <- rnorm(K); g <- rnorm(K)
    k <- sample(c(0.5, 1, 1.5, 2), 1); h <- runif(1, 0.05, 0.6) / k^2
    s <- runif(1, 0.1, 0.9); w2 <- exp(rnorm(1))
    mo <- list(p = p * sqrt(h * s * w2 / sum(p * S %*% p)),
               g = g * sqrt(h * (1 - s) / sum(g * S %*% g)), Sigma = S, w2 = w2)
    r <- sample(c(-1, 1), 1) * runif(1, 0.05, 0.4)
    e <- apesens:::.group_extreme(mo, r, k, 1)
    z <- matrix(rnorm(80 * K), 80)
    z <- z * abs(r) / sqrt(rowSums((z %*% solve(S)) * z))
    v <- lapply(seq_len(80), function(j) {
      q <- apesens:::.group_recover_under_k(mo$p, mo$g, S, z[j, ], w2, k)$solutions
      if (is.null(q)) return(numeric(0))
      q <- q[q$orientation == 1, ]; q$b_T * q$z
    })
    if (identical(e$status, "ok")) {
      n_val <- n_val + 1L
      end <- e$sol$b_T * e$sol$z
      expect_lte(sum(e$rho * solve(S, e$rho)), r^2 * (1 + 1e-12))
      if (r < 0) {
        expect_true(all(lengths(v) > 0L))
        expect_lte(max(unlist(v)), end * (1 + 1e-9))
      } else if (length(unlist(v)) > 0L) {
        expect_gte(min(unlist(v)), end * (1 - 1e-9))
      }
    } else {
      n_none <- n_none + 1L
      if (r > 0) expect_length(unlist(v), 0L)
    }
  }
  expect_gt(n_val, 40L); expect_gt(n_none, 2L)
})

test_that("a member without any role leaves the single-benchmark result", {
  for (k in c(0.7, 1, 1.4)) for (r in c(-0.3, 0.3)) {
    two <- apesens:::.group_extreme(
      list(p = c(0.3, 0), g = c(0.25, 0), Sigma = diag(2), w2 = 1.3), r, k, 1)
    one <- apesens:::.group_recover_under_k(0.3, 0.25, matrix(1), r, 1.3, k)
    one <- one$solutions[one$solutions$orientation == 1, ]
    ## at the strongest end every solution counts, at the weakest the smallest
    want <- if (r < 0) max(one$b_T * one$z) else min(one$b_T * one$z)
    if (k == 1) expect_equal(two$sol$b_T * two$sol$z, want, tolerance = 1e-9)
    if (r < 0) expect_gte(two$sol$b_T * two$sol$z, want * (1 - 1e-9))
    else expect_lte(two$sol$b_T * two$sol$z, want * (1 + 1e-9))
  }
  ## groups of one and cor_XU = 0 use the rule they always used
  d <- gc_data(); d$x2 <- d$x^2
  fit <- glm(Y ~ T_ + x + x2 + w, pr, d)
  g1 <- apesens(fit, "T_", list(g = "w"), cor_XU = r5, k = c(1, 2))$details
  s1 <- apesens(fit, "T_", "w", cor_XU = r5, k = c(1, 2))$details
  expect_equal(g1$ape, s1$ape, tolerance = 1e-12)
  b <- list(g = c("x", "x2"))
  expect_equal(apesens(fit, "T_", b, cor_XU = 0, k = 1)$details$ape,
               apesens(fit, "T_", b, cor_XU = list(c(x = 0, x2 = 0)), k = 1)$details$ape,
               tolerance = 1e-12)
})

test_that("structural_multiples() and apesens() agree for a group", {
  d <- gc_data(); d$x2 <- d$x^2
  fit <- glm(Y ~ T_ + x + x2 + w, pr, d, control = tight)
  b <- list(g = c("x", "x2"))
  sm <- structural_multiples(fit, "T_", b, cor_XU = r5)
  expect_true(all(is.finite(sm$k_zero)) && all(is.finite(sm$k_max)))
  expect_true(all(diff(sm$k_zero) > 0) && all(diff(sm$k_max) > 0))
  for (i in c(1, 2, 4, 5)) {
    ev <- function(k) apesens(fit, "T_", b, cor_XU = r5[i], k = k)$details
    z <- ev(sm$k_zero[i] * c(1 - 1e-4, 1 + 1e-4))
    z <- z$ape[z$s_T == 1 & z$s_Y == 1]
    expect_gt(z[1], 0); expect_lt(z[2], 0)
    m <- ev(sm$k_max[i] * c(1 - 1e-4, 1 + 1e-4))
    m <- m[m$s_T == 1 & m$s_Y == 1, ]
    expect_identical(is.na(m$ape), c(FALSE, TRUE))
    expect_identical(m$status[2] == "partly_infeasible", r5[i] < 0)
  }
  txt <- capture.output(print(apesens(fit, "T_", b, cor_XU = r5,
                                      k = c(1, sm$k_max[1] * 1.01))))
  expect_true(any(grepl("multiple", txt)))
  expect_true(any(grepl("partly_infeasible:", txt)))
  ## one correlation per member
  L <- structural_multiples(fit, "T_", b, cor_XU = list(0.1, c(x = 0.1, x2 = 0.1)))
  expect_identical(is.na(L$cor_XU), c(FALSE, TRUE))
  expect_match(L$rho_label[2], "x=0.100,x2=0.100")
  expect_error(structural_multiples(fit, "T_", b, cor_XU = list(c(x = 0.1, z = 0.1))),
               "every member")
  expect_error(structural_multiples(fit, "T_", "w", cor_XU = list(c(x = 0.1, x2 = 0.1))),
               "every member")
})

test_that("the range holds the truth for a confounder as strong as the group", {
  skip_on_cran()
  set.seed(12)
  n <- 150000
  v1 <- rnorm(n); v2 <- 0.6 * v1 + 0.8 * rnorm(n); w <- rnorm(n)
  S <- matrix(c(1, 0.6, 0.6, 1), 2)
  p <- c(0.35, 0.10); g <- c(0.10, 0.40)
  sT <- sqrt(sum(p * S %*% p)); sY <- sqrt(sum(g * S %*% g))
  for (rho in list(c(-0.15, 0.10), c(0.05, 0.20))) {
    dd <- solve(S, rho); R <- sqrt(sum(rho * dd))
    U <- v1 * dd[1] + v2 * dd[2] + sqrt(1 - R^2) * rnorm(n)
    T_ <- p[1] * v1 + p[2] * v2 + 0.2 * w + sT * U + rnorm(n)
    eta <- 0.3 * T_ + g[1] * v1 + g[2] * v2 + 0.2 * w + sY * U
    Y <- as.integer(eta + rnorm(n) > 0)
    truth <- 0.3 * mean(dnorm(eta))
    fit <- glm(Y ~ T_ + v1 + v2 + w, pr)
    b <- list(g = c("v1", "v2"))
    a <- apesens(fit, "T_", b, cor_XU = c(-R, R), k = 1)$envelope
    o <- apesens(fit, "T_", b, cor_XU = list(c(v1 = rho[1], v2 = rho[2])), k = 1)
    o <- o$details[o$details$s_T == 1 & o$details$s_Y == 1, ]
    expect_lt(abs(o$ape - truth), 4 * o$se)
    expect_lt(a$ape_lo, truth + 4 * o$se); expect_gt(a$ape_hi, truth - 4 * o$se)
    expect_lt(a$ape_lo, o$ape); expect_gt(a$ape_hi, o$ape)
    naive <- mean(dnorm(predict(fit))) * coef(fit)[["T_"]]
    expect_gt(naive - truth, 20 * o$se)
  }
})
