## sbi_aie.R
##
## Generative simulation-based-inference (SBI) for the probit AIE under
## omitted-variable bias.
##
## ============================================================================
## WHY THIS EXISTS — read before using or extending.
## ============================================================================
##
## apesens_aie() (R/ape_sens_aie.R) gives the range of the AIE over a
## loading box calibrated to a benchmark, for a Gaussian omitted variable
## with a linear conditional mean. AIE bias under scalar-additive U has two
## cancelling channels (coefficient and index-density).
##
## SBI takes a different route. Instead of inverting (naive coefs ->
## structural params -> implied AIE under assumptions), we SIMULATE
## forward (draw structural params from a prior -> generate fake data ->
## fit naive probit -> record (naive features, truth AIE)) and learn
## the local map from naive features to truth AIE at inference time.
## Bias direction emerges from the empirical naive fit, not from a fixed
## correction sign.
##
## The calibration claim is PRIOR-PREDICTIVE, not fixed-DGP frequentist:
## if a DGP is drawn from the corpus prior pi(theta), the credible
## interval covers tau(theta) with the nominal probability. Coverage
## in simulations, and the formal statement, are in the accompanying
## paper; neither is part of the package.
##
## Two estimator variants are exposed:
##   - k-NN  (default, no extra dependency): wider intervals.
##   - QRF   (requires `ranger` in Suggests): narrower intervals.
##
## See ?apesens_aie_sbi for the user-facing entry point.
##
## ============================================================================
## §SBI.1 — DGP prior over AIE-relevant structural parameters
## ============================================================================

## Internal: sample N structural-parameter draws from the prior.
.sample_dgp_prior_aie <- function(N, seed = 1L) {
  set.seed(seed)
  data.frame(
    alpha0   = stats::runif(N, -0.5, 0.3),
    beta_1   = stats::runif(N,  0.0, 0.7),
    beta_2   = stats::runif(N,  0.0, 0.7),
    beta_12  = stats::runif(N, -0.1, 0.5),
    gam_W    = stats::runif(N,  0.0, 0.7),
    gam_U    = stats::runif(N,  0.0, 0.7),
    rho_X1W  = stats::runif(N, -0.3, 0.5),
    rho_X1U  = stats::runif(N, -0.3, 0.5))
}

## Internal: closed-form AIE for probit Y ~ X1 * X2 + ...
.aie_probit_inline <- function(eta, b1, b2, b12, X1, X2) {
  d1 <- b1 + b12 * X2
  d2 <- b2 + b12 * X1
  mean(-eta * stats::dnorm(eta) * d1 * d2 + stats::dnorm(eta) * b12)
}

## ============================================================================
## §SBI.2 — Forward simulator + corpus build
## ============================================================================

## Internal: simulate one (X1, X2, W, U, Y) dataset, fit naive probit,
## return (truth AIE, naive AIE, feature vector). NULL on convergence
## failure.
.simulate_one_aie <- function(p, n = 2000L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  X1 <- stats::rnorm(n)
  X2 <- stats::rnorm(n)
  W  <- p$rho_X1W * X1 + sqrt(1 - p$rho_X1W^2) * stats::rnorm(n)
  U  <- p$rho_X1U * X1 + sqrt(1 - p$rho_X1U^2) * stats::rnorm(n)
  eta_true <- p$alpha0 + p$beta_1 * X1 + p$beta_2 * X2 +
               p$beta_12 * X1 * X2 + p$gam_W * W + p$gam_U * U
  Y <- as.integer(eta_true + stats::rnorm(n) > 0)
  aie_true <- .aie_probit_inline(eta_true, p$beta_1, p$beta_2,
                                  p$beta_12, X1, X2)
  fit <- tryCatch(
    suppressWarnings(stats::glm(Y ~ X1 * X2 + W,
                                  family = stats::binomial("probit"))),
    error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit$converged)) return(NULL)
  cf <- stats::coef(fit)
  if (any(is.na(cf))) return(NULL)
  b1_n  <- unname(cf["X1"])
  b2_n  <- unname(cf["X2"])
  b12_n <- unname(cf["X1:X2"])
  bW_n  <- unname(cf["W"])
  a0_n  <- unname(cf["(Intercept)"])
  eta_naive <- stats::predict(fit, type = "link")
  aie_naive <- .aie_probit_inline(eta_naive, b1_n, b2_n, b12_n, X1, X2)
  X1X2 <- X1 * X2
  resid_full <- stats::lm(X1X2 ~ X1 + X2 + W)
  r2_X1X2_resid <- 1 - stats::var(stats::resid(resid_full)) /
                       stats::var(X1X2)
  list(truth_aie     = aie_true,
       naive_aie     = aie_naive,
       b_1 = b1_n, b_2 = b2_n, b_12 = b12_n, b_W = bW_n, b_0 = a0_n,
       mean_eta      = mean(eta_naive),
       var_eta       = stats::var(eta_naive),
       r2_X1X2_resid = r2_X1X2_resid,
       y_rate        = mean(Y),
       cor_X1_W      = stats::cor(X1, W))
}

## Build an SBI corpus by drawing N structural parameter sets from the
## prior and forward-simulating each into (truth AIE, naive features).
##
## The corpus is the expensive part of SBI; users typically build once
## with a moderate-to-large N (5000-20000) and reuse the corpus across
## many `apesens_aie_sbi()` calls.
##
## Arguments:
##   N        : number of DGPs to simulate.
##   n_per    : sample size per simulated DGP. Default 2000.
##   n_cores  : if > 1, parallelise via PSOCK.
##   seed     : RNG seed used to draw the prior. Per-simulation seeds
##              are derived deterministically from this.
##   verbose  : if TRUE, print drop count when sims fail.
##
## Returns: list(prior = data.frame, features = data.frame), class
##   "apesens_aie_sbi_corpus".
build_aie_sbi_corpus <- function(N = 10000L, n_per = 2000L,
                                  n_cores = 1L,
                                  seed = 1L, verbose = FALSE) {
  ## After 1.0.0: the corpus is drawn from `seed`; the caller's
  ## random-number stream is left as it was (it used to be reset).
  .keep_callers_rng()
  prior <- .sample_dgp_prior_aie(N, seed = seed)
  worker <- function(i) {
    ## After 0.9.3: the per-simulation seed is wrapped into the integer
    ## range. It equals the earlier value whenever that was a valid seed;
    ## larger seeds (above about 2.1 million) used to stop with "supplied
    ## seed is not a valid integer".
    .simulate_one_aie(as.list(prior[i, ]),
                       n = n_per,
                       seed = as.integer((200000 + as.numeric(seed) * 1000 +
                                            i) %% .Machine$integer.max))
  }
  if (n_cores > 1L) {
    cl <- parallel::makePSOCKcluster(min(n_cores, N))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    pkg_path <- find.package("apesens")
    parallel::clusterCall(cl, function(p) {
      suppressPackageStartupMessages(library(apesens, lib.loc = dirname(p)))
    }, p = pkg_path)
    parallel::clusterExport(cl, varlist = c("prior", "n_per", "seed"),
                             envir = environment())
    results <- parallel::parLapply(cl, seq_len(N), worker)
  } else {
    results <- lapply(seq_len(N), worker)
  }
  ok <- !vapply(results, is.null, logical(1))
  if (verbose && sum(ok) < N) {
    message(sprintf("  %d / %d sims failed (kept %d)",
                    N - sum(ok), N, sum(ok)))
  }
  results <- results[ok]
  prior   <- prior[ok, , drop = FALSE]
  feats <- do.call(rbind, lapply(results, function(r) data.frame(
    b_1 = r$b_1, b_2 = r$b_2, b_12 = r$b_12, b_W = r$b_W, b_0 = r$b_0,
    mean_eta = r$mean_eta, var_eta = r$var_eta,
    r2_X1X2_resid = r$r2_X1X2_resid, y_rate = r$y_rate,
    cor_X1_W = r$cor_X1_W,
    naive_aie = r$naive_aie, truth_aie = r$truth_aie)))
  out <- list(prior = prior, features = feats,
               n_per = n_per, seed = seed,
               n_built = nrow(feats))
  class(out) <- "apesens_aie_sbi_corpus"
  out
}

print.apesens_aie_sbi_corpus <- function(x, ...) {
  cat("\napesens AIE SBI corpus\n")
  cat(strrep("-", 40), "\n", sep = "")
  cat(sprintf("  N built     : %d\n", x$n_built))
  cat(sprintf("  n_per (DGP) : %d\n", x$n_per))
  cat(sprintf("  seed        : %d\n", x$seed))
  invisible(x)
}

## ============================================================================
## §SBI.3 — Benchmark conditioning (corpus filter)
## ============================================================================

## Filter the corpus to "U at most k_max as strong as benchmark W on both
## axes" (latent loading + correlation with X1). k_max = Inf returns the
## unconditional corpus unchanged.
filter_aie_sbi_corpus <- function(corpus, k_max, eps = 1e-8) {
  if (!inherits(corpus, "apesens_aie_sbi_corpus")) {
    stop("corpus must be of class apesens_aie_sbi_corpus.")
  }
  if (!is.finite(k_max)) return(corpus)
  ratio_gam <- corpus$prior$gam_U / pmax(corpus$prior$gam_W, eps)
  ratio_rho <- abs(corpus$prior$rho_X1U) /
                pmax(abs(corpus$prior$rho_X1W), eps)
  keep <- (ratio_gam <= k_max) & (ratio_rho <= k_max)
  out <- list(prior    = corpus$prior[keep, , drop = FALSE],
               features = corpus$features[keep, , drop = FALSE],
               n_per    = corpus$n_per,
               seed     = corpus$seed,
               n_built  = sum(keep))
  class(out) <- "apesens_aie_sbi_corpus"
  out
}

## ============================================================================
## §SBI.4 — Feature extraction from the user's actual fit
## ============================================================================

## Internal: extract the 11-feature query vector that matches the corpus
## training features. The user's fit must contain the interaction term
## `var1:var2` and the benchmark variable.
.extract_aie_sbi_features <- function(fit, var1, var2, benchmark) {
  cf <- stats::coef(fit)
  needed <- c("(Intercept)", var1, var2,
              paste0(var1, ":", var2), benchmark)
  needed_alt_int <- paste0(var2, ":", var1)
  if (!all(needed %in% names(cf)) &&
      !all(c(needed[1:3], needed_alt_int, benchmark) %in% names(cf))) {
    stop("Fit must have coefficients for ", paste(needed, collapse = ", "),
         " (got: ", paste(names(cf), collapse = ", "), ").")
  }
  int_name <- if (paste0(var1, ":", var2) %in% names(cf))
                 paste0(var1, ":", var2) else paste0(var2, ":", var1)
  data_fit <- if (!is.null(fit$model)) fit$model
              else stats::model.frame(fit)
  ## After 0.9.3: a name that is a coefficient but not a variable of the
  ## model frame (a level of a factor, a transformed term) stopped further
  ## down with "variable lengths differ".
  not_var <- setdiff(c(var1, var2, benchmark), names(data_fit))
  if (length(not_var) > 0L) {
    stop("apesens_aie_sbi() needs `interaction_vars` and `benchmark` to be ",
         "variables of the model as they stand; not found among them: ",
         paste(sQuote(not_var), collapse = ", "),
         ". A level of a factor or a transformed term cannot be used here: ",
         "create the variable in the data and re-fit.", call. = FALSE)
  }
  X1 <- as.numeric(data_fit[[var1]])
  X2 <- as.numeric(data_fit[[var2]])
  W  <- as.numeric(data_fit[[benchmark]])
  if (any(is.na(X1)) || any(is.na(X2)) || any(is.na(W))) {
    stop("interaction or benchmark variables contain NA in fit's data.")
  }
  ## After 0.9.3: the features are those of the fit re-expressed in
  ## STANDARDIZED variables z = (x - mean) / sd, the units of the corpus
  ## (its simulator draws var1, var2 and the benchmark with mean zero and
  ## unit variance). Up to 0.9.3 the raw coefficients were compared with
  ## that corpus, so the answer changed with the units and the centring of
  ## the variables. The re-expression is exact when the three variables
  ## enter the index linearly, apart from the var1:var2 product: with
  ## x_j = m_j + s_j z_j,
  ##   b12 x1 x2 + b1 x1 + b2 x2 + bW w
  ##     = (b12 s1 s2) z1 z2 + (b1 + b12 m2) s1 z1 + (b2 + b12 m1) s2 z2
  ##       + (bW sW) zW + constant,
  ## and the fitted probabilities are those of the user's fit. The
  ## intercept feature is the intercept with every other regressor centred,
  ## mean(eta) - b12_std * mean(z1 z2): the simulator has no other
  ## regressors.
  m1 <- mean(X1); s1 <- stats::sd(X1)
  m2 <- mean(X2); s2 <- stats::sd(X2)
  mW <- mean(W);  sW <- stats::sd(W)
  if (!all(is.finite(c(s1, s2, sW))) || any(c(s1, s2, sW) <= 0)) {
    stop("The interacted variables and the benchmark must vary in the ",
         "data of the fit (a standard deviation is zero or not finite).",
         call. = FALSE)
  }
  Z1 <- (X1 - m1) / s1; Z2 <- (X2 - m2) / s2; ZW <- (W - mW) / sW
  b12_std <- unname(cf[int_name]) * s1 * s2
  b1_std  <- (unname(cf[var1]) + unname(cf[int_name]) * m2) * s1
  b2_std  <- (unname(cf[var2]) + unname(cf[int_name]) * m1) * s2
  bW_std  <- unname(cf[benchmark]) * sW
  eta <- stats::predict(fit, type = "link")
  Z1Z2 <- Z1 * Z2
  b0_std <- mean(eta) - b12_std * mean(Z1Z2)
  rfit <- stats::lm(Z1Z2 ~ Z1 + Z2 + ZW)
  r2_X1X2_resid <- 1 - stats::var(stats::resid(rfit)) / stats::var(Z1Z2)
  Y_resp <- stats::model.response(stats::model.frame(fit))
  ## v0.8.1: a 2-level factor response maps to {1, 2} under as.numeric;
  ## shift to {0, 1} so y_rate is the event rate (numeric 0/1 unchanged).
  y_num <- if (is.factor(Y_resp)) as.numeric(Y_resp) - 1
           else as.numeric(Y_resp)
  naive <- aie_glm_2way_cc(fit, var1, var2)
  ## The AIE is a cross-partial: in standardized units it is s1 * s2 times
  ## the AIE in the units of the data.
  out <- data.frame(
    b_1 = b1_std, b_2 = b2_std,
    b_12 = b12_std, b_W = bW_std,
    b_0 = b0_std,
    mean_eta = mean(eta), var_eta = stats::var(eta),
    r2_X1X2_resid = r2_X1X2_resid,
    y_rate = mean(y_num),
    cor_X1_W = stats::cor(X1, W),
    naive_aie = naive$aie * s1 * s2)
  attr(out, "standardization") <- list(
    center = stats::setNames(c(m1, m2, mW), c(var1, var2, benchmark)),
    scale  = stats::setNames(c(s1, s2, sW), c(var1, var2, benchmark)),
    aie_factor = s1 * s2,
    naive_aie = naive$aie)
  out
}

## ============================================================================
## §SBI.5 — Estimators (k-NN and QRF)
## ============================================================================

.FEATURE_COLS_AIE_SBI <- c("b_1", "b_2", "b_12", "b_W", "b_0",
                            "mean_eta", "var_eta", "r2_X1X2_resid",
                            "y_rate", "cor_X1_W", "naive_aie")

.fit_scaler_aie_sbi <- function(features) {
  mu    <- colMeans(features[, .FEATURE_COLS_AIE_SBI])
  sigma <- apply(features[, .FEATURE_COLS_AIE_SBI], 2, stats::sd)
  list(cols = .FEATURE_COLS_AIE_SBI, mu = mu, sigma = sigma)
}
.apply_scaler_aie_sbi <- function(x, scaler) {
  mat <- as.matrix(x[, scaler$cols, drop = FALSE])
  scaled <- sweep(mat, 2, scaler$mu, FUN = "-")
  sweep(scaled, 2, scaler$sigma, FUN = "/")
}

## Internal: k-NN posterior at one query point.
.sbi_posterior_aie_knn <- function(Xc, xq, truth_vec, K,
                                    alpha_levels = c(0.05, 0.025)) {
  d <- sqrt(rowSums(sweep(Xc, 2, as.numeric(xq))^2))
  K_use <- min(K, length(d))
  idx <- order(d)[seq_len(K_use)]
  truth_nb <- truth_vec[idx]
  q <- function(a) unname(stats::quantile(truth_nb, a, names = FALSE))
  list(
    mean        = mean(truth_nb),
    median      = stats::median(truth_nb),
    sd          = stats::sd(truth_nb),
    ci_lower_90 = q(alpha_levels[1L]),
    ci_upper_90 = q(1 - alpha_levels[1L]),
    ci_lower_95 = q(alpha_levels[2L]),
    ci_upper_95 = q(1 - alpha_levels[2L]),
    K_used      = K_use,
    sample      = truth_nb)
}

## ============================================================================
## §SBI.6 — Top-level wrapper: apesens_aie_sbi
## ============================================================================

## Compute the SBI posterior for the AIE of a fitted probit, given an
## SBI corpus and a benchmark observable. Returns one posterior per
## k_max value (the benchmark-conditioning multiplier).
##
## See file header for the methodological motivation: this answers
## "what is the posterior over the true AIE under a prior that the
## omitted confounder is at most k_max times as strong as the chosen
## benchmark on each axis (latent + correlation with var1)?"
##
## Calibration is PRIOR-PREDICTIVE: the credible interval covers the
## true AIE with nominal probability when the DGP is drawn from the
## corpus prior. This is NOT a fixed-DGP frequentist coverage statement
## (see the accompanying paper).
##
## Arguments:
##   fit              : fitted glm (probit) with `var1 * var2` and
##                       `benchmark` in its formula.
##   interaction_vars : length-2 character vector, e.g. c("X1", "X2").
##                       var1 (= the first element) plays X1 of the
##                       simulator, the variable the benchmark and the
##                       confounder are related to; the order matters.
##   benchmark        : character(1) name of the observable that plays
##                       the W-role of the corpus simulator. Must be a
##                       covariate in `fit`.
##   corpus           : an apesens_aie_sbi_corpus object (from
##                       `build_aie_sbi_corpus`).
##   k_max            : numeric vector of benchmark-conditioning
##                       multipliers. Default c(1, 2, 3, Inf). Each
##                       value produces one posterior row.
##   estimator        : "knn" (default; no extra dependency) or "qrf"
##                       (tighter intervals; requires `ranger`).
##   K_knn            : neighborhood size for k-NN. Default 100.
##   num_trees_qrf    : number of trees for QRF. Default 500.
##   alpha            : posterior CI level. Default 0.05 = 90% interval
##                       reported (q(alpha/2), q(1 - alpha/2)) plus 95%.
##   verbose          : print progress.
##
## Returns object of class "apesens_aie_sbi_result".
apesens_aie_sbi <- function(fit, interaction_vars, benchmark,
                             corpus,
                             k_max = c(1, 2, 3, Inf),
                             estimator = c("knn", "qrf"),
                             K_knn = 100L,
                             num_trees_qrf = 500L,
                             alpha = 0.1,
                             verbose = FALSE) {
  estimator <- match.arg(estimator)
  if (!inherits(fit, "glm")) stop("Only glm fits are supported.")
  if (length(interaction_vars) != 2L)
    stop("interaction_vars must be a length-2 character vector.")
  ## v0.8.1: shared fit / family / response validation (binomial family
  ## required; non-probit link messaged; weights / offsets / cbind
  ## responses rejected). No reserved-name restriction here: this
  ## function only reads features off the fit.
  .check_probit_fit(fit, treatment = interaction_vars[1L],
                    reserved = character(0),
                    refits = FALSE, caller = "apesens_aie_sbi")
  .check_alpha(alpha)
  if (!inherits(corpus, "apesens_aie_sbi_corpus")) {
    stop("`corpus` must be an apesens_aie_sbi_corpus object ",
         "(from build_aie_sbi_corpus()).")
  }
  var1 <- interaction_vars[1L]
  var2 <- interaction_vars[2L]
  if (!(benchmark %in% names(stats::coef(fit)))) {
    stop("benchmark '", benchmark, "' not a covariate in the fit.")
  }
  ## After 1.0.0: the spread of the posterior includes the sampling error of
  ## the features at the corpus's sample size, so the interval is calibrated
  ## for samples of that size. Say so when the fit has another size.
  n_fit <- tryCatch(stats::nobs(fit), error = function(e) NA_real_)
  n_cor <- corpus$n_per
  if (is.numeric(n_cor) && length(n_cor) == 1L && is.finite(n_cor) &&
      is.finite(n_fit) && (n_fit < 0.8 * n_cor || n_fit > 1.25 * n_cor)) {
    warning(sprintf(paste0(
      "The corpus was simulated with n_per = %d observations per sample ",
      "and the fit has %d. The interval is calibrated for samples of the ",
      "corpus's size (too narrow for a smaller sample, too wide for a ",
      "larger one): build the corpus with n_per equal to the number of ",
      "observations of the fit."),
      as.integer(n_cor), as.integer(n_fit)), call. = FALSE)
  }
  if (benchmark %in% c(var1, var2)) {
    stop("benchmark must not be one of the interaction variables.")
  }
  if (estimator == "qrf" &&
      !requireNamespace("ranger", quietly = TRUE)) {
    stop("estimator = 'qrf' requires the `ranger` package: ",
         "install.packages('ranger').")
  }

  ## Extract query features from the user's actual fit.
  query <- .extract_aie_sbi_features(fit, var1, var2, benchmark)
  ## After 0.9.3: the query is in standardized units (see the extractor);
  ## the naive AIE and the posterior are reported in the units of the data.
  std <- attr(query, "standardization")
  naive_aie_val <- std$naive_aie

  ## Diagnose prior-support: how many query features land within the
  ## corpus's per-feature [min, max] range? (Out-of-range
  ## features flag corpus mismatch and call for retuning.)
  feat_ranges <- lapply(corpus$features[, .FEATURE_COLS_AIE_SBI],
                         range, na.rm = TRUE)
  in_range <- vapply(.FEATURE_COLS_AIE_SBI, function(nm) {
    qv <- as.numeric(query[[nm]])
    r  <- feat_ranges[[nm]]
    isTRUE(qv >= r[1L] && qv <= r[2L])
  }, logical(1L))
  prior_support <- list(
    n_in   = sum(in_range), n_total = length(in_range),
    in_range_per_feature = in_range)

  ## For each k_max, filter the corpus and run the chosen estimator.
  per_k <- lapply(k_max, function(km) {
    sub <- filter_aie_sbi_corpus(corpus, km)
    if (sub$n_built < 5L) {
      return(list(k_max = km, n_filtered = sub$n_built,
                   estimator = estimator,
                   median = NA_real_, mean = NA_real_, sd = NA_real_,
                   ci_lower_90 = NA_real_, ci_upper_90 = NA_real_,
                   ci_lower_95 = NA_real_, ci_upper_95 = NA_real_,
                   status = "too_few_neighbors"))
    }
    if (estimator == "knn") {
      scaler <- .fit_scaler_aie_sbi(sub$features)
      Xc <- .apply_scaler_aie_sbi(sub$features, scaler)
      xq <- .apply_scaler_aie_sbi(query, scaler)
      post <- .sbi_posterior_aie_knn(Xc, xq,
                                       sub$features$truth_aie,
                                       K = K_knn,
                                       alpha_levels = c(alpha / 2,
                                                         0.025))
      list(k_max = km, n_filtered = sub$n_built, estimator = "knn",
           median = post$median, mean = post$mean, sd = post$sd,
           ci_lower_90 = post$ci_lower_90, ci_upper_90 = post$ci_upper_90,
           ci_lower_95 = post$ci_lower_95, ci_upper_95 = post$ci_upper_95,
           K_used = post$K_used, status = "ok")
    } else {
      form <- stats::as.formula(paste("truth_aie ~",
                                paste(.FEATURE_COLS_AIE_SBI,
                                       collapse = " + ")))
      qrf <- ranger::ranger(form, data = sub$features,
                              num.trees = num_trees_qrf,
                              quantreg = TRUE,
                              mtry = max(1L, floor(
                                length(.FEATURE_COLS_AIE_SBI) / 3L)),
                              min.node.size = 5L,
                              verbose = FALSE)
      qs <- c(alpha / 2, 0.5, 1 - alpha / 2, 0.025, 0.975)
      pred <- stats::predict(qrf, data = query,
                              type = "quantiles", quantiles = qs)$predictions
      pred <- as.numeric(pred)
      list(k_max = km, n_filtered = sub$n_built, estimator = "qrf",
           median = pred[2L], mean = NA_real_, sd = NA_real_,
           ci_lower_90 = pred[1L], ci_upper_90 = pred[3L],
           ci_lower_95 = pred[4L], ci_upper_95 = pred[5L],
           status = "ok")
    }
  })

  envelope <- do.call(rbind, lapply(per_k, function(r) data.frame(
    k_max       = r$k_max,
    n_filtered  = r$n_filtered,
    estimator   = r$estimator,
    median      = r$median,
    mean        = if (is.null(r$mean)) NA_real_ else r$mean,
    sd          = if (is.null(r$sd))   NA_real_ else r$sd,
    ci_lower_90 = r$ci_lower_90, ci_upper_90 = r$ci_upper_90,
    ci_lower_95 = r$ci_lower_95, ci_upper_95 = r$ci_upper_95,
    status      = r$status,
    stringsAsFactors = FALSE)))
  ## Back to the units of the data: the corpus holds the true AIE of
  ## standardized variables, which is s1 * s2 times the AIE of the data.
  for (cl in c("median", "mean", "sd", "ci_lower_90", "ci_upper_90",
               "ci_lower_95", "ci_upper_95")) {
    envelope[[cl]] <- envelope[[cl]] / std$aie_factor
  }

  result <- list(
    call             = match.call(),
    interaction_vars = interaction_vars,
    benchmark        = benchmark,
    estimator        = estimator,
    naive_aie        = naive_aie_val,
    query_features   = query,
    standardization  = std[c("center", "scale", "aie_factor")],
    prior_support    = prior_support,
    corpus_n         = corpus$n_built,
    envelope         = envelope,
    alpha            = alpha)
  class(result) <- "apesens_aie_sbi_result"
  result
}

print.apesens_aie_sbi_result <- function(x, digits = 5, ...) {
  cat("\napesens_aie_sbi -- SBI posterior on the true AIE\n")
  cat(strrep("=", 64), "\n", sep = "")
  cat(sprintf("  interaction : %s : %s\n",
              x$interaction_vars[1L], x$interaction_vars[2L]))
  cat(sprintf("  benchmark   : %s\n", x$benchmark))
  cat(sprintf("  estimator   : %s\n", x$estimator))
  cat(sprintf("  naive AIE   : %.*f\n", digits, x$naive_aie))
  if (!is.null(x$standardization)) {
    cat("  units       : those of the data (the variables are standardized\n")
    cat("                internally to match the simulated corpus)\n")
  }
  cat(sprintf("  corpus      : %d DGPs\n", x$corpus_n))
  ps <- x$prior_support
  cat(sprintf("  prior support: %d / %d features inside corpus range\n",
              ps$n_in, ps$n_total))
  if (ps$n_in < ps$n_total) {
    out <- names(ps$in_range_per_feature)[!ps$in_range_per_feature]
    cat(sprintf("    out-of-range: %s\n", paste(out, collapse = ", ")))
    cat("    (Posterior is approximate when query features extrapolate\n")
    cat("    beyond the corpus support; consider retuning the corpus.)\n")
  }
  pct_lo <- 100 * (x$alpha / 2)
  pct_hi <- 100 * (1 - x$alpha / 2)
  pct_ci <- 100 * (1 - x$alpha)
  cat(sprintf("\n  Per-k_max posterior (median + %.0f%% CI):\n", pct_ci))
  cols <- c("k_max", "n_filtered", "median",
             "ci_lower_90", "ci_upper_90")
  ## Rename the CI columns dynamically so the header reflects the
  ## requested alpha (we still store as "_90" internally; if user picks
  ## non-default alpha the column names are stable but the printed
  ## values reflect the actual percentile).
  display <- x$envelope[, cols, drop = FALSE]
  names(display)[4:5] <- c(sprintf("q%g", pct_lo / 100),
                            sprintf("q%g", pct_hi / 100))
  print(display, row.names = FALSE, digits = digits)
  cat("\n  Read: this is a credible interval on the TRUE AIE under the\n")
  cat("  analyst's prior that the omitted confounder is at most k_max\n")
  cat("  times as strong as the benchmark observable. Calibration is\n")
  cat("  PRIOR-PREDICTIVE: if a DGP is drawn from the corpus prior, the\n")
  cat("  interval covers tau(theta) with the nominal probability on\n")
  cat("  average over that prior. This is NOT a fixed-DGP frequentist\n")
  cat("  coverage statement -- if the empirical DGP lies outside the\n")
  cat("  corpus prior, coverage can degrade (see prior-support diag-\n")
  cat("  nostic above and the apesens_aie_sbi help page).\n")
  invisible(x)
}
