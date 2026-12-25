## Fixes after version 1.1.0, all about clustered data:
##  - a cluster bootstrap and a cluster-robust `vcov_fun` in one call (it
##    stopped when the clusters differ in size);
##  - a formula inside `vcov_fun` is flagged (it is looked up outside the
##    data of the fit);
##  - `cluster` without `vcov_fun` gives cluster-robust standard errors
##    wherever a call computes one: the naive standard error of apesens(),
##    apesens_rv() and apesens_aie(), the cells of a continuous treatment,
##    rv_qa and the band of plot_sensitivity_curve(). It used to be ignored
##    there, in apesens_rv() without a word.
## Clusters of unequal size throughout. Every block fails under 1.1.0
## except "results without `cluster` keep their layout".

pr <- binomial("probit")

v111_data <- function(seed = 111, G = 50) {
  set.seed(seed)
  sz <- sample(4:22, G, replace = TRUE)
  clus <- rep(seq_len(G), sz); n <- length(clus)
  a <- rnorm(G)[clus]; b <- rnorm(G)[clus]
  x1 <- rnorm(n) + 0.6 * a; x2 <- rnorm(n)
  d <- 0.4 * x1 + 0.2 * x2 + 0.7 * a + rnorm(n)
  y <- as.integer(0.5 * d + 0.4 * x1 - 0.3 * x2 + 0.7 * b + rnorm(n) > 0)
  tg <- as.integer(0.3 * x1 + rnorm(G)[clus] + 0.3 * rnorm(n) > 0)
  yb <- as.integer(0.6 * tg + 0.4 * x1 - 0.3 * x2 + 0.7 * b + rnorm(n) > 0)
  data.frame(y, yb, d, tg, x1, x2, clus)
}
rel <- function(a, b) max(abs(a / b - 1))
quiet <- function(expr) suppressMessages(expr)

test_that("the cluster covariance is sandwich::vcovCL() for a glm", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  expect_gt(length(unique(table(D$clus))), 5)             # unequal sizes
  ## a tightly converged fit: agreement to rounding
  ft <- glm(y ~ d + x1 + x2, pr, D,
            control = glm.control(epsilon = 1e-14, maxit = 200))
  V <- apesens:::.vcov_probit_cluster(ft, D$clus)
  expect_equal(V, sandwich::vcovCL(ft, cluster = D$clus), tolerance = 1e-6)
  expect_equal(V, sandwich::vcovCL(ft, cluster = D$clus, type = "HC0",
                                   cadjust = TRUE), tolerance = 1e-6)
  expect_identical(dimnames(V), dimnames(vcov(ft)))
  ## ids as character or factor, in any labelling
  expect_equal(apesens:::.vcov_probit_cluster(ft, paste0("c", D$clus)), V)
  expect_equal(apesens:::.vcov_probit_cluster(ft, factor(D$clus)), V)
  ## a default fit: to the convergence tolerance of glm()
  fd <- glm(y ~ d + x1 + x2, pr, D)
  expect_lt(rel(sqrt(diag(apesens:::.vcov_probit_cluster(fd, D$clus))),
                sqrt(diag(sandwich::vcovCL(fd, cluster = D$clus)))), 1e-3)
  expect_error(apesens:::.vcov_probit_cluster(fd, rep(1, nrow(D))),
               "one cluster only")
  expect_error(apesens:::.vcov_probit_cluster(fd, D$clus[-1]),
               "one entry per observation")
})

test_that("`cluster` alone gives the standard errors of a cluster-robust vcov_fun", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  vc <- function(f) sandwich::vcovCL(f, cluster = D$clus)
  r0 <- apesens(fc, "d", "x1", mode = "observable", k = c(1, 2))
  expect_message(rc <- apesens(fc, "d", "x1", mode = "observable",
                               k = c(1, 2), cluster = D$clus),
                 "cluster-robust covariance of the probit coefficients")
  rv <- apesens(fc, "d", "x1", mode = "observable", k = c(1, 2), vcov_fun = vc)
  ## values are those of the call without `cluster`; standard errors are
  ## those of the vcovCL function, and not the default ones
  expect_identical(rc$details$ape, r0$details$ape)
  expect_identical(rc$naive$ape, r0$naive$ape)
  expect_lt(rel(rc$naive$se, rv$naive$se), 1e-3)
  expect_lt(rel(rc$details$se, rv$details$se), 1e-3)
  expect_gt(rel(rc$naive$se, r0$naive$se), 0.05)
  expect_identical(rc$naive_vcov, "cluster")
  expect_identical(rc$n_clusters, length(unique(D$clus)))
  ## `naive` stays three numbers
  expect_identical(names(rc$naive), c("ape", "se", "t"))
  expect_type(unlist(rc$naive), "double")
  expect_output(print(rc), "SE cluster-robust, 50 clusters", fixed = TRUE)
  ## the other two modes, a group, and the construction engine
  for (md in c("structural_range", "structural_strict")) {
    a <- quiet(apesens(fc, "d", "x1", mode = md, cor_XU = c(0, 0.2), k = 1,
                       cluster = D$clus))
    b <- apesens(fc, "d", "x1", mode = md, cor_XU = c(0, 0.2), k = 1,
                 vcov_fun = vc)
    expect_lt(rel(a$details$se, b$details$se), 1e-3)
    expect_identical(a$details$ape, b$details$ape)
  }
  g <- list(g = c("x1", "x2"))
  a <- quiet(apesens(fc, "d", g, mode = "observable", k = 1, cluster = D$clus))
  b <- apesens(fc, "d", g, mode = "observable", k = 1, vcov_fun = vc)
  expect_lt(rel(a$details$se, b$details$se), 1e-3)
  a <- quiet(apesens(fc, "d", "x1", mode = "observable", k = 1,
                     engine = "construction", cluster = D$clus))
  b <- apesens(fc, "d", "x1", mode = "observable", k = 1,
               engine = "construction", vcov_fun = vc)
  expect_lt(rel(a$details$se, b$details$se), 1e-3)
  ## a `vcov_fun` that is given keeps precedence, and the call says that
  ## `cluster` is then not used
  expect_warning(rb <- apesens(fc, "d", "x1", mode = "observable", k = 1,
                               cluster = D$clus, vcov_fun = stats::vcov),
                 "`cluster` is not used in this call")
  expect_identical(rb$naive$se, r0$naive$se)
  expect_null(rb$naive_vcov)
})

test_that("a cluster bootstrap and a cluster-robust vcov_fun work in one call", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  vc <- function(f) sandwich::vcovCL(f, cluster = D$clus)
  pb <- function(r) attr(r$details, "per_boot")
  for (md in c("structural_range", "observable", "structural_strict")) {
    cl <- apesens(fc, "d", "x1", mode = md, cor_XU = c(0, 0.2), k = 1,
                  bootstrap = TRUE, n_boot = 8, cluster = D$clus,
                  progress = FALSE)
    ## under 1.1.0: "All bootstrap replicates failed"
    both <- apesens(fc, "d", "x1", mode = md, cor_XU = c(0, 0.2), k = 1,
                    bootstrap = TRUE, n_boot = 8, cluster = D$clus,
                    vcov_fun = vc, progress = FALSE)
    expect_equal(attr(both$details, "n_boot_successful"), 8)
    expect_identical(pb(both)$ape, pb(cl)$ape)
    expect_identical(both$envelope, cl$envelope)
    expect_identical(attr(cl$details, "boot_kind"), "cluster (50 clusters)")
    ## the naive standard error: clustered in both calls
    expect_identical(cl$naive_vcov, "cluster")
    expect_null(both$naive_vcov)
    expect_lt(rel(cl$naive$se, both$naive$se), 1e-3)
  }
  ## the lower-level function, called directly
  X <- model.matrix(fc); Xd <- X[, colnames(X) != "d", drop = FALSE]
  a <- bootstrap_structural_range(D$y, D$d, Xd, benchmarks = "x1",
                                  cor_XU_grid = 0, k = 1, n_boot = 6,
                                  cluster = D$clus, vcov_fun = vc,
                                  progress = FALSE)
  b <- bootstrap_structural_range(D$y, D$d, Xd, benchmarks = "x1",
                                  cor_XU_grid = 0, k = 1, n_boot = 6,
                                  cluster = D$clus, progress = FALSE)
  expect_identical(a$ape_mean, b$ape_mean)
  expect_equal(attr(a, "n_boot_successful"), 6)
  ## a row bootstrap with a robust covariance: the same resample values as
  ## without one (the covariance function is not applied in the resamples)
  h <- apesens(fc, "d", "x1", mode = "observable", k = 1, bootstrap = TRUE,
               n_boot = 6, vcov_fun = sandwich::vcovHC, progress = FALSE)
  r <- apesens(fc, "d", "x1", mode = "observable", k = 1, bootstrap = TRUE,
               n_boot = 6, progress = FALSE)
  expect_identical(pb(h)$ape, pb(r)$ape)
  expect_false(isTRUE(all.equal(h$naive$se, r$naive$se)))
})

test_that("a formula inside vcov_fun is flagged", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  fb <- glm(yb ~ tg + x1 + x2, pr, D)
  vf <- function(f) sandwich::vcovCL(f, cluster = ~clus_v111)
  msg <- "contains a formula with 'clus_v111'"
  expect_identical(apesens:::.vcov_fun_formula_vars(vf), "clus_v111")
  ## no object of that name: the warning, then R's own error
  expect_false(exists("clus_v111"))
  expect_warning(expect_error(apesens(fc, "d", "x1", k = 1, vcov_fun = vf),
                              "clus_v111"), msg)
  ## an object of that name in the workspace is used, whatever it holds: a
  ## shuffled copy gives another standard error, and now a warning
  assign("clus_v111", sample(D$clus), envir = globalenv())
  on.exit(rm("clus_v111", envir = globalenv()), add = TRUE)
  expect_warning(rs <- apesens(fc, "d", "x1", mode = "observable", k = 1,
                               vcov_fun = vf), msg)
  rc <- quiet(apesens(fc, "d", "x1", mode = "observable", k = 1,
                      cluster = D$clus))
  expect_gt(rel(rs$naive$se, rc$naive$se), 0.02)
  expect_warning(apesens_rv(fc, "d", n_grid = 6, vcov_fun = vf), msg)
  expect_warning(plot_sensitivity_curve(fc, "d", vcov_fun = vf, plot = FALSE),
                 msg)
  expect_warning(quiet(apesens(fb, "tg", "x1", k = 1, vcov_fun = vf)), msg)
  ## not flagged: package functions, the cluster as a vector, a formula in
  ## a regressor of the model
  ok <- list(stats::vcov, sandwich::vcovHC, sandwich::vcovCL,
             function(f) sandwich::vcovHC(f, type = "HC3"),
             function(f) sandwich::vcovCL(f, cluster = D$clus),
             function(f) sandwich::vcovCL(f, cluster = D[, "clus"]),
             function(f) sandwich::vcovCL(f, cluster = ~x2))
  for (f in ok) {
    expect_warning(apesens(fc, "d", "x1", mode = "observable", k = 1,
                           vcov_fun = f), NA)
  }
  expect_identical(apesens:::.vcov_fun_formula_vars(
    function(f) { V <- vcov(f); V[, 1]; sandwich::vcovPL(f, ~ a + b) }),
    c("a", "b"))
  expect_identical(apesens:::.vcov_fun_formula_vars(sum), character(0))
})

test_that("apesens_rv() and plot_sensitivity_curve() use `cluster` for a continuous treatment", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  vc <- function(f) sandwich::vcovCL(f, cluster = D$clus)
  v0 <- apesens_rv(fc, "d")
  vcl <- apesens_rv(fc, "d", cluster = D$clus)      # 1.1.0: equal to v0, no message
  vvc <- apesens_rv(fc, "d", vcov_fun = vc)
  expect_identical(vcl$rv_q, v0$rv_q)
  expect_lt(abs(vcl$rv_qa - vvc$rv_qa), 1e-3)
  expect_gt(abs(vcl$rv_qa - v0$rv_qa), 5e-3)
  expect_lt(rel(vcl$naive_se, vvc$naive_se), 1e-3)
  expect_identical(vcl$naive_vcov, "cluster")
  expect_output(print(vcl), "SE cluster-robust, 50 clusters", fixed = TRUE)
  expect_null(v0$naive_vcov)
  expect_warning(vb <- apesens_rv(fc, "d", cluster = D$clus, vcov_fun = stats::vcov),
                 "`cluster` is not used")
  expect_identical(vb$rv_qa, v0$rv_qa)
  p0 <- plot_sensitivity_curve(fc, "d", plot = FALSE)
  pcl <- plot_sensitivity_curve(fc, "d", cluster = D$clus, plot = FALSE)
  pvc <- plot_sensitivity_curve(fc, "d", vcov_fun = vc, plot = FALSE)
  expect_identical(pcl$curve$ape, p0$curve$ape)
  expect_lt(rel(pcl$curve$se, pvc$curve$se), 1e-3)
  expect_lt(rel(pcl$naive$se, pvc$naive$se), 1e-3)
  expect_gt(rel(pcl$naive$se, p0$naive$se), 0.05)
  expect_warning(plot_sensitivity_curve(fc, "d", cluster = D$clus,
                                        vcov_fun = stats::vcov, plot = FALSE),
                 "`cluster` is not used")
})

test_that("for a binary treatment `cluster` also clusters the naive standard error", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fb <- glm(yb ~ tg + x1 + x2, pr, D)
  vc <- function(f) sandwich::vcovCL(f, cluster = D$clus)
  q0 <- apesens(fb, "tg", "x1", k = 1)
  ## 1.1.0 gave the message that the naive standard error is not clustered
  expect_silent(qc <- apesens(fb, "tg", "x1", k = 1, cluster = D$clus))
  qv <- quiet(apesens(fb, "tg", "x1", k = 1, cluster = D$clus, vcov_fun = vc))
  expect_identical(qc$naive_vcov, "cluster")
  expect_lt(rel(qc$naive$se, qv$naive$se), 1e-3)
  expect_gt(qc$naive$se / q0$naive$se, 1.2)
  ## the cells were clustered before and are unchanged
  expect_identical(qc$details, qv$details)
  expect_gt(qc$details$se[1L] / q0$details$se[1L], 1.2)
  w0 <- apesens_rv(fb, "tg", n_grid = 8)
  wc <- apesens_rv(fb, "tg", n_grid = 8, cluster = D$clus)
  expect_identical(wc$naive_se, qc$naive$se)
  expect_gt(wc$naive_se / w0$naive_se, 1.2)
  expect_lt(wc$rv_qa, w0$rv_qa)
  expect_error(apesens_rv(fb, "tg", n_grid = 8, cluster = D$clus[-1]),
               "one entry per observation")
})

test_that("apesens_aie() clusters the standard error of the naive AIE", {
  skip_if_not_installed("sandwich")
  D <- v111_data()
  fi <- glm(y ~ d * x1 + x2, pr, D)
  a0 <- apesens_aie(fi, c("d", "x1"), "x2", k = 1)
  ac <- apesens_aie(fi, c("d", "x1"), "x2", k = 1, cluster = D$clus)  # 1.1.0: equal to a0
  ref <- aie_glm_2way_cc(fi, "d", "x1",
                         vcov_fun = function(f) sandwich::vcovCL(f, cluster = D$clus))
  expect_identical(ac$naive$aie, a0$naive$aie)
  expect_identical(ac$range, a0$range)
  expect_lt(rel(ac$naive$se, ref$se), 1e-3)
  expect_gt(rel(ac$naive$se, a0$naive$se), 0.02)
  expect_identical(ac$n_clusters, 50L)
  expect_identical(ac$naive_vcov, "cluster")
  expect_output(print(ac), "cluster-robust, 50 clusters", fixed = TRUE)
  expect_identical(names(ac$naive), c("aie", "se", "t"))
  expect_identical(names(a0), setdiff(names(ac), c("naive_vcov", "n_clusters")))
  ab <- apesens_aie(fi, c("d", "x1"), "x2", k = 1, bootstrap = TRUE,
                    n_boot = 30, cluster = D$clus, progress = FALSE)
  expect_identical(ab$naive$se, ac$naive$se)
  expect_identical(ab$boot$resampled, "clusters (50)")
})

test_that("ids that do not fit the rows of the fit stop on every path", {
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  fi <- glm(y ~ d * x1 + x2, pr, D)
  idn <- D$clus; idn[c(3, 50)] <- NA
  miss <- "missing for 2 of"
  ## continuous treatment without a bootstrap: 1.1.0 did not read `cluster`
  expect_error(apesens(fc, "d", "x1", k = 1, cluster = idn), miss)
  expect_error(apesens(fc, "d", "x1", k = 1, cluster = D$clus[-1]),
               "one entry per observation")
  expect_error(apesens(fc, "d", "x1", k = 1, cluster = ~clus),
               "one entry per observation")
  expect_error(apesens(fc, "d", "x1", k = 1, cluster = rep("a", nrow(D))),
               "one cluster only")
  expect_error(apesens_rv(fc, "d", cluster = idn), miss)
  expect_error(apesens_rv(fc, "d", cluster = D$clus[-1]),
               "one entry per observation")
  expect_error(plot_sensitivity_curve(fc, "d", cluster = idn, plot = FALSE),
               miss)
  expect_error(apesens_aie(fi, c("d", "x1"), "x2", k = 1, cluster = idn), miss)
  expect_error(apesens_aie(fi, c("d", "x1"), "x2", k = 1,
                           cluster = D$clus[-1]), "must have length n")
  ## where `cluster` is not used (a `vcov_fun` is given, no bootstrap) it is
  ## not checked: a warning and a result, as in 1.1.0
  expect_warning(ru <- apesens(fc, "d", "x1", k = 1, cluster = idn,
                               vcov_fun = stats::vcov),
                 "`cluster` is not used in this call")
  expect_true(is.finite(ru$naive$se))
  expect_warning(vu <- apesens_rv(fc, "d", n_grid = 6, cluster = idn,
                                  vcov_fun = stats::vcov),
                 "`cluster` is not used")
  expect_true(is.finite(vu$naive_se))
  ## a list with one id per row is read as the bootstrap reads it
  rl <- quiet(apesens(fc, "d", "x1", mode = "observable", k = 1,
                      cluster = as.list(D$clus)))
  rn <- quiet(apesens(fc, "d", "x1", mode = "observable", k = 1,
                      cluster = D$clus))
  expect_identical(rl$details$se, rn$details$se)
  ## rows dropped by glm(): ids of the full data are refused, ids of the
  ## rows of the fit work
  Dm <- D; Dm$x2[c(5, 77, 300, 301)] <- NA
  fm <- glm(y ~ d + x1 + x2, pr, Dm)
  expect_error(apesens(fm, "d", "x1", k = 1, cluster = Dm$clus),
               "drop the same rows")
  keep <- !is.na(Dm$x2)
  rm_ <- quiet(apesens(fm, "d", "x1", mode = "observable", k = 1,
                       cluster = Dm$clus[keep]))
  expect_identical(rm_$n_obs, sum(keep))
  expect_identical(rm_$naive_vcov, "cluster")
  skip_if_not_installed("sandwich")
  rv <- apesens(fm, "d", "x1", mode = "observable", k = 1,
                vcov_fun = function(f) sandwich::vcovCL(f, cluster = Dm$clus[keep]))
  expect_lt(rel(rm_$details$se, rv$details$se), 1e-3)
  ## and the combined bootstrap call on such a fit
  b <- apesens(fm, "d", "x1", mode = "observable", k = 1, bootstrap = TRUE,
               n_boot = 6, cluster = Dm$clus[keep],
               vcov_fun = function(f) sandwich::vcovCL(f, cluster = Dm$clus[keep]),
               progress = FALSE)
  expect_equal(attr(b$details, "n_boot_successful"), 6)
})

test_that("results without `cluster` keep their layout", {
  D <- v111_data()
  fc <- glm(y ~ d + x1 + x2, pr, D)
  fb <- glm(yb ~ tg + x1 + x2, pr, D)
  r <- apesens(fc, "d", "x1", k = 1)
  expect_identical(names(r$naive), c("ape", "se", "t"))
  expect_null(r$n_clusters)
  expect_null(r$naive_vcov)
  expect_false(any(grepl("cluster-robust", capture.output(print(r)))))
  q <- apesens(fb, "tg", "x1", k = 1)
  expect_identical(names(q$naive), c("ape", "se", "t"))
  v <- apesens_rv(fc, "d")
  expect_null(v$naive_vcov)
  expect_null(v$n_clusters)
  expect_false(any(grepl("cluster-robust", capture.output(print(v)))))
})
