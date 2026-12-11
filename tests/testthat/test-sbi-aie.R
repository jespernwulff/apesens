## test-sbi-aie.R  —  packaged SBI-for-AIE (apesens_aie_sbi)
##
## Small N (~150) keeps tests fast (~5-10s each). Coverage calibration is
## a separate study.

test_that("build_aie_sbi_corpus returns a usable corpus object", {
  corpus <- build_aie_sbi_corpus(N = 150L, n_per = 600L, n_cores = 1L,
                                  seed = 1L, verbose = FALSE)
  expect_s3_class(corpus, "apesens_aie_sbi_corpus")
  expect_true(corpus$n_built >= 130L)
  expect_true(all(c("b_1", "b_2", "b_12", "b_W", "b_0",
                     "mean_eta", "var_eta", "r2_X1X2_resid",
                     "y_rate", "cor_X1_W", "naive_aie", "truth_aie")
                   %in% names(corpus$features)))
  expect_true(all(c("alpha0", "beta_1", "beta_2", "beta_12",
                     "gam_W", "gam_U", "rho_X1W", "rho_X1U")
                   %in% names(corpus$prior)))
})

test_that("filter_aie_sbi_corpus shrinks the corpus monotonically in k_max", {
  corpus <- build_aie_sbi_corpus(N = 150L, n_per = 600L,
                                  seed = 1L, verbose = FALSE)
  n_inf <- filter_aie_sbi_corpus(corpus, Inf)$n_built
  n_3   <- filter_aie_sbi_corpus(corpus, 3)$n_built
  n_1   <- filter_aie_sbi_corpus(corpus, 1)$n_built
  n_05  <- filter_aie_sbi_corpus(corpus, 0.5)$n_built
  expect_equal(n_inf, corpus$n_built)
  expect_true(n_05 <= n_1)
  expect_true(n_1  <= n_3)
  expect_true(n_3  <= n_inf)
})

test_that("apesens_aie_sbi runs end-to-end with the k-NN estimator", {
  corpus <- build_aie_sbi_corpus(N = 200L, n_per = 800L,
                                  seed = 1L, verbose = FALSE)
  set.seed(20260526L)
  n <- 800
  X1 <- rnorm(n); X2 <- rnorm(n); W <- rnorm(n)
  eta <- -0.1 + 0.3 * X1 + 0.4 * X2 + 0.2 * X1 * X2 + 0.4 * W
  Y  <- as.integer(eta + rnorm(n) > 0)
  df <- data.frame(Y = Y, X1 = X1, X2 = X2, W = W)
  fit <- glm(Y ~ X1 * X2 + W, family = binomial("probit"), data = df)
  r <- apesens_aie_sbi(fit, c("X1", "X2"), benchmark = "W",
                       corpus = corpus,
                       k_max = c(1, 2, Inf),
                       estimator = "knn",
                       K_knn = 40L)
  expect_s3_class(r, "apesens_aie_sbi_result")
  expect_true(all(r$envelope$status == "ok"))
  expect_true(all(r$envelope$ci_lower_90 <= r$envelope$ci_upper_90))
  expect_true(all(r$envelope$ci_lower_95 <= r$envelope$ci_upper_95))
  ## At larger k_max we accept more of the corpus, so n_filtered grows.
  e <- r$envelope[order(r$envelope$k_max), ]
  expect_true(all(diff(e$n_filtered) >= 0))
})

test_that("apesens_aie_sbi rejects malformed input", {
  set.seed(1L); n <- 500
  X1 <- rnorm(n); X2 <- rnorm(n); W <- rnorm(n)
  Y <- as.integer(0.3 * X1 + 0.4 * X2 + 0.2 * X1 * X2 +
                  0.4 * W + rnorm(n) > 0)
  df <- data.frame(Y = Y, X1 = X1, X2 = X2, W = W)
  fit <- glm(Y ~ X1 * X2 + W, family = binomial("probit"), data = df)
  corpus <- build_aie_sbi_corpus(N = 100L, n_per = 500L,
                                  seed = 1L, verbose = FALSE)
  ## Wrong-class corpus
  expect_error(
    apesens_aie_sbi(fit, c("X1", "X2"), "W", corpus = list(a = 1)),
    "apesens_aie_sbi_corpus"
  )
  ## benchmark not in fit
  expect_error(
    apesens_aie_sbi(fit, c("X1", "X2"), "NotThere", corpus = corpus),
    "not a covariate"
  )
  ## benchmark is one of the interacted variables
  expect_error(
    apesens_aie_sbi(fit, c("X1", "X2"), "X1", corpus = corpus),
    "must not be one of the interaction"
  )
})

test_that("apesens_aie_sbi qrf estimator runs when ranger is available", {
  skip_if_not_installed("ranger")
  corpus <- build_aie_sbi_corpus(N = 200L, n_per = 800L,
                                  seed = 1L, verbose = FALSE)
  set.seed(20260526L)
  n <- 800
  X1 <- rnorm(n); X2 <- rnorm(n); W <- rnorm(n)
  Y <- as.integer(0.3 * X1 + 0.4 * X2 + 0.2 * X1 * X2 +
                  0.4 * W + rnorm(n) > 0)
  df <- data.frame(Y = Y, X1 = X1, X2 = X2, W = W)
  fit <- glm(Y ~ X1 * X2 + W, family = binomial("probit"), data = df)
  r <- apesens_aie_sbi(fit, c("X1", "X2"), "W",
                       corpus = corpus,
                       k_max = c(1, Inf),
                       estimator = "qrf",
                       num_trees_qrf = 100L)
  expect_s3_class(r, "apesens_aie_sbi_result")
  expect_equal(r$estimator, "qrf")
  expect_true(all(r$envelope$status == "ok"))
  expect_true(all(r$envelope$ci_lower_90 <= r$envelope$ci_upper_90))
})
