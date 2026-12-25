## ape_sens_aie.R
##
## The Average Interaction Effect (AIE) of a two-way continuous-continuous
## interaction in a fitted GLM: aie_glm_2way_cc(), following the analytic
## engine of Radean (2023) (Stata ginteff), and the helpers it needs.
##
## apesens_aie(), at the end of this file, is the sensitivity range of the
## AIE over a loading box calibrated to a benchmark covariate, with a
## simultaneous bootstrap interval. The simulation-based interval for the
## AIE is in R/sbi_aie.R.

## ============================================================================
## v0.7.7 helper -- recover the original data the fit was built from
## ============================================================================
##
## When a fit's formula contains `factor(year)`, `poly(x, 2)`, `I(x^2)`,
## `log(x)`, or `a:b` interactions, `model.frame(fit)` stores those
## columns under their EVALUATED name ("factor(year)" is a factor object
## in a column literally named "factor(year)"), not under the original
## raw variable name ("year"). `aie_glm_2way_cc()` perturbs `var1` /
## `var2` in a copy of the data and feeds it to
## `model.frame(rhs_form, modified, ...)`, which evaluates `factor(year)`
## against the data and fails with "object 'year' not found" if the data
## are the model frame.
##
## It works if we supply the ORIGINAL data frame the fit was built from.
## We try to recover it by evaluating `fit$call$data` in the formula's
## environment, subsetting via `fit$call$subset` and `fit$na.action` to
## match the fitted rows. If recovery fails, we fall back to
## `model.frame(fit)`; `aie_glm_2way_cc()` may then stop for
## function-of-variable terms, but bare-variable fits still work.

.recover_original_data <- function(fit) {
  d_call <- fit$call$data
  if (!is.null(d_call)) {
    env <- environment(stats::formula(fit))
    raw <- tryCatch(eval(d_call, envir = env), error = function(e) NULL)
    if (is.data.frame(raw)) {
      ## Honour a `subset =` arg if one was supplied. After 0.9.3 the subset
      ## is applied BEFORE the rows of na.action are dropped, as glm() does
      ## it: na.action holds positions in the subsetted data. The earlier
      ## order removed the wrong rows when a fit had both a subset and
      ## missing values (the row count then usually did not match and the
      ## function fell back to model.frame(fit)).
      sub_call <- fit$call$subset
      if (!is.null(sub_call)) {
        sub_idx <- tryCatch(eval(sub_call, envir = raw, enclos = env),
                            error = function(e) NULL)
        if (!is.null(sub_idx)) {
          if (is.logical(sub_idx)) sub_idx[is.na(sub_idx)] <- FALSE
          raw <- raw[sub_idx, , drop = FALSE]
        }
      }
      ## Drop rows na.action removed.
      if (!is.null(fit$na.action)) {
        omitted <- as.integer(fit$na.action)
        if (length(omitted) > 0L && all(omitted >= 1L) &&
            all(omitted <= nrow(raw))) {
          raw <- raw[-omitted, , drop = FALSE]
        }
      }
      n_fit <- if (!is.null(fit$y)) length(fit$y)
                else if (!is.null(fit$fitted.values)) length(fit$fitted.values)
                else NA_integer_
      if (is.na(n_fit) || nrow(raw) == n_fit) return(raw)
    }
  }
  stats::model.frame(fit)
}

## After 0.9.3: the right-hand side of the model as the FIT's own terms. They
## carry the "predvars" of data-dependent terms: the basis of poly() and
## ns(), the centre and scale of scale(). Rebuilding the design from
## terms(formula(fit)) recomputed such a basis on the rows at hand; for a fit
## that used `subset` or dropped rows with missing values these are fewer
## rows than the basis was built on, so the coefficients were applied to a
## different basis and the effect was wrong without any message.
.rhs_terms <- function(fit) {
  tt <- tryCatch(stats::terms(fit), error = function(e) NULL)
  if (is.null(tt)) tt <- stats::terms(stats::formula(fit))
  stats::delete.response(tt)
}

## ============================================================================
## §AIE.1 — Naive AIE on a fitted GLM (probit / lm / logit)
## ============================================================================

## Compute the 2-way continuous-continuous AIE from a fitted GLM at the
## observed data using ginteff's analytic engine (model-matrix Jacobian
## at 4 hypercube vertices, signed linear combination divided by (2h)^2).
## Returns list(aie, se, gradient).
##
## Inputs:
##   - fit: glm or lm with an explicit interaction term `var1:var2`.
##   - var1, var2: character names of the interacted variables.
##   - h: numerical step(s). NULL: one step per variable, 0.01 * sd. A
##     single number is one common step for both variables (the rule of
##     versions up to 0.9.3 was the common step 0.01 * max(sd)).
##   - vcov_fun: function(fit) -> covariance matrix.

aie_glm_2way_cc <- function(fit, var1, var2, h = NULL,
                             vcov_fun = stats::vcov,
                             data = NULL) {
  if (!inherits(fit, c("glm", "lm"))) {
    stop("aie_glm_2way_cc currently supports glm and lm only.")
  }
  ## After 0.9.3: prior weights, offsets and survey designs were accepted
  ## and then ignored (the effect is an unweighted average over the rows,
  ## and the covariance is the one `vcov_fun` returns).
  if (inherits(fit, "svyglm")) {
    stop("aie_glm_2way_cc() does not support survey-design fits (svyglm): ",
         "the design weights would be ignored in the average.")
  }
  pw <- if (inherits(fit, "glm")) fit$prior.weights else fit$weights
  if (!is.null(pw) && any(pw != 1)) {
    stop("aie_glm_2way_cc() does not support prior weights: the average ",
         "over the sample would ignore them. Remove `weights` from the fit.")
  }
  if (!is.null(fit$offset) && any(fit$offset != 0)) {
    stop("aie_glm_2way_cc() does not support offsets. Remove the offset ",
         "from the fit.")
  }
  data_recovered <- is.null(data)
  ## v0.7.7: use the ORIGINAL data (raw variable names) rather than
  ## model.frame(fit), so the perturb-then-model.frame loop below
  ## re-evaluates function-of-variable terms like factor(year),
  ## poly(x, 2), I(x^2), log(x) against the raw column they were built
  ## from. model.frame stores e.g. "factor(year)" as a factor in a
  ## column literally named "factor(year)" — passing that data back to
  ## model.frame(rhs_form, ...) errors with "object 'year' not found".
  ##
  ## `data` may be supplied explicitly when the caller already has a raw
  ## data frame in hand (e.g. a fit whose `$call$data` is a function-local
  ## symbol the formula environment cannot resolve). When NULL, recover
  ## from the fit.
  if (is.null(data)) {
    data <- .recover_original_data(fit)
  }
  if (!all(c(var1, var2) %in% names(data))) {
    stop("interaction variables not in model frame: ",
         paste(setdiff(c(var1, var2), names(data)), collapse = ", "))
  }
  x1 <- as.numeric(data[[var1]])
  x2 <- as.numeric(data[[var2]])
  ## After 0.9.3: one step per variable. The default used to be ONE step
  ## for both, 0.01 * max(sd). With the two variables on very different
  ## scales that step is enormous in units of the smaller one, the central
  ## difference is no longer local, and the AIE was wrong without a message
  ## (ratio of standard deviations 100: 4.6% off; 1000: 22% of the analytic
  ## value). A single number given as `h` is still one common step.
  if (is.null(h)) {
    sds <- c(sd(x1), sd(x2))
    sds[!is.finite(sds) | sds == 0] <- 1
    h <- 0.01 * sds
  } else if (!is.numeric(h) || !(length(h) %in% c(1L, 2L)) ||
             any(!is.finite(h)) || any(h == 0)) {
    stop("`h` must be one non-zero number (a common step for both ",
         "interacted variables) or two (one step per variable, in the ",
         "order of the variables).", call. = FALSE)
  }
  h <- rep_len(as.numeric(h), 2L)
  names(h) <- c(var1, var2)

  ## Inverse link + mu.eta (= G'). For lm, identity.
  fam <- if (inherits(fit, "glm")) stats::family(fit)
          else list(linkinv = function(x) x,
                    mu.eta  = function(x) rep_len(1, length(x)))

  beta <- stats::coef(fit)
  valid <- !is.na(beta)
  beta <- beta[valid]
  p <- length(beta)

  V <- vcov_fun(fit)
  if (!identical(dim(V), c(p, p))) {
    if (!is.null(rownames(V)) && all(names(beta) %in% rownames(V))) {
      V <- V[names(beta), names(beta), drop = FALSE]
    } else {
      stop("vcov dimension does not match coef vector.")
    }
  }

  rhs_form <- .rhs_terms(fit)
  xlev <- if (inherits(fit, "glm")) fit$xlevels else fit$xlevels
  contr <- if (inherits(fit, "glm")) fit$contrasts else fit$contrasts

  ## After 0.9.3: the data are re-read through the fit's call. Check that
  ## they still reproduce the fit before any effect is computed from them.
  if (data_recovered) {
    X_now <- tryCatch({
      mf0 <- stats::model.frame(rhs_form, data, xlev = xlev,
                                na.action = stats::na.pass)
      stats::model.matrix(rhs_form, mf0, contrasts.arg = contr)
    }, error = function(e) NULL)
    .check_data_reproduces_fit(fit, X_now, caller = "aie_glm_2way_cc")
  }

  ## 4 vertices of (var1, var2) hypercube: (-,-), (+,-), (-,+), (+,+)
  combos <- as.matrix(expand.grid(c(-1L, 1L), c(-1L, 1L),
                                   KEEP.OUT.ATTRS = FALSE))
  colnames(combos) <- c(var1, var2)
  signs <- (-1L)^(2L - rowSums(combos == 1L))

  n <- nrow(data)
  avgP <- numeric(4L)
  Jt <- matrix(0, 4L, p, dimnames = list(NULL, names(beta)))

  for (k_v in seq_len(4L)) {
    d_v <- data
    d_v[[var1]] <- x1 + h[[1L]] * combos[k_v, 1]
    d_v[[var2]] <- x2 + h[[2L]] * combos[k_v, 2]
    mf <- stats::model.frame(rhs_form, d_v, xlev = xlev,
                              na.action = stats::na.pass)
    keep <- stats::complete.cases(mf)
    if (any(!keep)) {
      mf <- mf[keep, , drop = FALSE]
    }
    X <- stats::model.matrix(rhs_form, mf, contrasts.arg = contr)
    Xa <- matrix(0, nrow(X), p, dimnames = list(NULL, names(beta)))
    common <- intersect(colnames(X), names(beta))
    Xa[, common] <- X[, common]
    eta <- as.numeric(Xa %*% beta)
    mu <- fam$linkinv(eta)
    me <- fam$mu.eta(eta)
    nk <- nrow(Xa)
    avgP[k_v] <- mean(mu)
    Jt[k_v, ] <- as.numeric(crossprod(Xa, me)) / nk
  }

  divisor <- (2 * h[[1L]]) * (2 * h[[2L]])
  scale <- 1 / divisor
  aie <- as.numeric(sum(signs * avgP)) * scale
  g <- as.numeric(crossprod(Jt, signs)) * scale
  var_aie <- as.numeric(t(g) %*% V %*% g)
  var_aie <- max(var_aie, 0)
  se <- sqrt(var_aie)

  list(aie = aie, se = se, t = if (se > 0) aie / se else NA_real_,
       gradient = g, h = h, n_used = n)
}

## ============================================================================
## apesens_aie() -- loading-box sensitivity range for the AIE
## ============================================================================
##
## Model: a probit whose index is linear in the two interacted variables X1
## and X2 and their product. An omitted variable U that is Gaussian given the
## regressors, with constant variance and a conditional mean that is linear
## in the regressors, leaves the fitted probit a probit; the slope of U's
## conditional mean on X_j, times U's coefficient, divided by the probit
## rescaling factor, is the contribution h_j of the omitted variable to the
## slope of the fitted index in X_j. The AIE with U held fixed is then
##
##     AIE(h1, h2) = naive + h1 * A2 + h2 * A1 - h1 * h2 * A0,
##     A0 = mean(eta * phi(eta)),  A_j = mean(eta * phi(eta) * d_j),
##
## with eta the fitted index and d_j its slope in X_j. The benchmark covariate
## B says how large h_j might be: g_j = gamma_B * lambda_Bj, the probit
## coefficient of B times the slope of X_j in the least-squares projection of
## B on the other regressors (the product term left out). The loading box at
## multiple k is |h_j| <= k * |g_j|; the correction is linear in each h_j
## given the other, so the smallest and the largest implied AIE are at the
## four corners.
##
## With bootstrap = TRUE the rows (or clusters) are resampled, everything is
## re-estimated in each resample (probit, projection, naive AIE, A0, A1, A2),
## and simultaneous_interval() gives an interval for all four corner effects
## at once, hence for the whole range.

## The name of the product coefficient, whichever way round the fit has it.
.aie_product_name <- function(coef_names, var1, var2) {
  cand <- c(paste(var1, var2, sep = ":"), paste(var2, var1, sep = ":"))
  hit <- cand[cand %in% coef_names]
  if (length(hit) == 0L) return(NA_character_)
  hit[[1L]]
}

## Everything the box needs from one fit and its data, so that the full
## sample and every bootstrap resample go through the same code.
.aie_box_prims <- function(fit, data, var1, var2, benchmark, h = NULL) {
  cf <- stats::coef(fit)
  prod_name <- .aie_product_name(names(cf), var1, var2)
  nv <- aie_glm_2way_cc(fit, var1, var2, h = h, data = data)
  X <- stats::model.matrix(fit)
  eta <- as.numeric(fit$linear.predictors)
  d1 <- cf[[var1]] + cf[[prod_name]] * X[, var2]
  d2 <- cf[[var2]] + cf[[prod_name]] * X[, var1]
  w0 <- eta * stats::dnorm(eta)
  ## The benchmark on the other regressors: the two interacted variables and
  ## the controls, not the product term. Columns that are aliased in the
  ## probit are left out here as well.
  keep <- setdiff(names(cf)[!is.na(cf)], c(benchmark, prod_name))
  lam <- stats::lm.fit(X[, keep, drop = FALSE], X[, benchmark])$coefficients
  c(naive = nv$aie, naive_se = nv$se,
    A0 = mean(w0), A1 = mean(w0 * d1), A2 = mean(w0 * d2),
    gamma_B = cf[[benchmark]],
    lambda1 = lam[[var1]], lambda2 = lam[[var2]])
}

.AIE_BOX_SIGNS <- data.frame(s1 = c(1, 1, -1, -1), s2 = c(1, -1, 1, -1))

## The four corner effects at multiple k. `P` is one vector of primitives or
## a matrix with one row per resample. Corner (s1, s2): h_j = s_j * g_j with
## g_j = k * gamma_B * lambda_j (signed), so that a labelled corner is a
## smooth function of the estimates.
.aie_box_corners <- function(P, k, labels) {
  if (is.null(dim(P))) P <- matrix(P, nrow = 1L, dimnames = list(NULL, names(P)))
  g1 <- k * P[, "gamma_B"] * P[, "lambda1"]
  g2 <- k * P[, "gamma_B"] * P[, "lambda2"]
  out <- vapply(seq_len(4L), function(j) {
    h1 <- .AIE_BOX_SIGNS$s1[j] * g1
    h2 <- .AIE_BOX_SIGNS$s2[j] * g2
    P[, "naive"] + h1 * P[, "A2"] + h2 * P[, "A1"] - h1 * h2 * P[, "A0"]
  }, numeric(nrow(P)))
  out <- matrix(out, nrow = nrow(P))
  colnames(out) <- labels
  out
}

## What the formula of the correction needs from the fit: each interacted
## variable enters as itself and in the product, nowhere else; the benchmark
## enters as one linear term.
.check_aie_box_terms <- function(fit, var1, var2, benchmark) {
  tt <- stats::terms(fit)
  labs <- attr(tt, "term.labels")
  vars_of <- lapply(labs, function(l)
    tryCatch(all.vars(str2lang(l)), error = function(e) character(0)))
  cf <- stats::coef(fit)
  for (v in c(var1, var2)) {
    if (!(v %in% names(cf))) {
      stop("apesens_aie(): interaction variable '", v, "' is not a ",
           "coefficient of the fit. Both variables must be numeric and ",
           "enter the model under their own names, as in y ~ x1 * x2 + ...",
           call. = FALSE)
    }
  }
  prod_name <- .aie_product_name(names(cf), var1, var2)
  if (is.na(prod_name)) {
    stop("apesens_aie(): the fit has no product term of '", var1, "' and '",
         var2, "'. Fit the model with ", var1, " * ", var2, ".",
         call. = FALSE)
  }
  allowed <- c(var1, var2, paste(var1, var2, sep = ":"),
               paste(var2, var1, sep = ":"))
  touches <- vapply(vars_of, function(v) any(c(var1, var2) %in% v),
                    logical(1L))
  other <- setdiff(labs[touches], allowed)
  if (length(other) > 0L) {
    stop("apesens_aie(): the correction is derived for a model in which ",
         "each interacted variable enters as itself and in the product of ",
         "the two, and nowhere else. The fit also has: ",
         paste(other, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.character(benchmark) || length(benchmark) != 1L || is.na(benchmark)) {
    stop("apesens_aie(): `benchmark` must be the name of one covariate.",
         call. = FALSE)
  }
  if (benchmark %in% c(var1, var2)) {
    stop("apesens_aie(): the benchmark must not be one of the interacted ",
         "variables.", call. = FALSE)
  }
  b_touches <- vapply(vars_of, function(v) benchmark %in% v, logical(1L))
  if (!(benchmark %in% names(cf)) || !(benchmark %in% labs) ||
      !identical(labs[b_touches], benchmark)) {
    stop("apesens_aie(): benchmark '", benchmark, "' must be a numeric ",
         "covariate that enters the fit as one linear term under its own ",
         "name (not a factor, not transformed, not in an interaction).",
         call. = FALSE)
  }
  na_cf <- names(cf)[is.na(cf)]
  bad <- intersect(c(var1, var2, prod_name, benchmark), na_cf)
  if (length(bad) > 0L) {
    stop("apesens_aie(): the fit has no estimate (NA coefficient) for ",
         paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  invisible(prod_name)
}

apesens_aie <- function(fit, interaction_vars, benchmark,
                        k = c(1, 2, 3),
                        bootstrap = FALSE,
                        n_boot = 1000,
                        alpha = 0.05,
                        cluster = NULL,
                        seed = 1L,
                        h = NULL,
                        n_cores = 1L,
                        progress = TRUE) {
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object ",
         "(e.g., glm(y ~ x1 * x2 + w, family = binomial('probit'))).")
  }
  if (!is.character(interaction_vars) || length(interaction_vars) != 2L ||
      anyNA(interaction_vars) || interaction_vars[1L] == interaction_vars[2L]) {
    stop("`interaction_vars` must name the two interacted variables.")
  }
  var1 <- interaction_vars[1L]
  var2 <- interaction_vars[2L]
  .check_probit_fit(fit, treatment = var1, reserved = character(0),
                    refits = FALSE, caller = "apesens_aie")
  .check_k(k)
  .check_alpha(alpha)
  if (!is.logical(bootstrap) || length(bootstrap) != 1L || is.na(bootstrap)) {
    stop("`bootstrap` must be TRUE or FALSE.")
  }
  prod_name <- .check_aie_box_terms(fit, var1, var2, benchmark)

  data <- .recover_original_data(fit)
  fml <- stats::formula(fit)
  miss <- setdiff(all.vars(fml), names(data))
  if (length(miss) > 0L) {
    stop("apesens_aie(): cannot find the data of the fit for ",
         paste(miss, collapse = ", "), ". Fit the model with `data = ` and ",
         "plain variable names, and keep that data frame available.",
         call. = FALSE)
  }
  for (v in c(var1, var2)) {
    x <- data[[v]]
    if (!is.numeric(x) || length(unique(x)) < 3L) {
      stop("apesens_aie(): '", v, "' must be a numeric variable with more ",
           "than two values; the AIE here is the average cross-partial ",
           "derivative with respect to two continuous variables.",
           call. = FALSE)
    }
  }
  n <- nrow(data)
  k <- sort(unique(as.numeric(k)))
  labels <- sprintf("s_%s=%+d|s_%s=%+d", var1, as.integer(.AIE_BOX_SIGNS$s1),
                    var2, as.integer(.AIE_BOX_SIGNS$s2))

  ## After 1.1.0: `cluster` is checked whether or not there is a bootstrap,
  ## and it makes the standard error of the naive AIE cluster-robust (it
  ## used to be read by the bootstrap only).
  n_clusters <- NA_integer_
  if (!is.null(cluster)) {
    if (length(cluster) != n) {
      stop("`cluster` must have length n (= ", n, ", the rows of the ",
           "fit); got length ", length(cluster), ".")
    }
    n_clusters <- length(unique(.check_cluster_ids(cluster)))
  }

  ## Full sample. aie_glm_2way_cc() with data = NULL re-reads the data of the
  ## fit and checks that they still reproduce it.
  nv <- aie_glm_2way_cc(fit, var1, var2, h = h,
                        vcov_fun = if (is.null(cluster)) stats::vcov
                                   else .cluster_vcov_fun(cluster))
  P0 <- .aie_box_prims(fit, data, var1, var2, benchmark, h = h)
  if (any(!is.finite(P0))) {
    stop("apesens_aie(): the fit does not give finite values for the ",
         "loading box (", paste(names(P0)[!is.finite(P0)], collapse = ", "),
         ").", call. = FALSE)
  }
  est <- lapply(k, function(kk) .aie_box_corners(P0, kk, labels)[1L, ])

  ## Bootstrap: resample rows or clusters, refit, recompute everything.
  BP <- NULL
  boot_kind <- NULL
  if (bootstrap) {
    .check_n_boot(n_boot)
    n_boot <- as.integer(floor(n_boot))
    if (is.null(cluster)) {
      sample_idx_fun <- function() sample.int(n, replace = TRUE)
      boot_kind <- "rows"
    } else {
      if (length(cluster) != n) {
        stop("`cluster` must have length n (= ", n, ", the rows of the ",
             "fit); got length ", length(cluster), ".")
      }
      cluster_idx_list <- split(seq_len(n), .check_cluster_ids(cluster))
      unique_clusters <- names(cluster_idx_list)
      G <- length(unique_clusters)
      sample_idx_fun <- function() {
        drawn <- sample(unique_clusters, G, replace = TRUE)
        unlist(cluster_idx_list[drawn], use.names = FALSE)
      }
      boot_kind <- sprintf("clusters (%d)", G)
    }
    .keep_callers_rng()
    set.seed(seed)
    boot_idx_list <- lapply(seq_len(n_boot), function(b) sample_idx_fun())
    na_full <- is.na(stats::coef(fit))
    prim_names <- names(P0)
    run_one_rep <- function(ix) {
      out <- stats::setNames(rep(NA_real_, length(prim_names)), prim_names)
      db <- data[ix, , drop = FALSE]
      rownames(db) <- NULL
      f <- tryCatch(suppressWarnings(
        stats::glm(fml, family = stats::binomial("probit"), data = db)),
        error = function(e) NULL)
      if (is.null(f) || !isTRUE(f$converged) ||
          length(f$y) != nrow(db) ||
          !identical(is.na(stats::coef(f)), na_full)) return(out)
      p <- tryCatch(.aie_box_prims(f, db, var1, var2, benchmark, h = h),
                    error = function(e) NULL)
      if (is.null(p) || any(!is.finite(p))) return(out)
      p
    }
    per_boot <- .run_boot_reps(boot_idx_list, run_one_rep,
                               n_cores = n_cores, progress = progress)
    BP <- do.call(rbind, per_boot)
    colnames(BP) <- prim_names
    n_fail <- sum(!stats::complete.cases(BP))
    if (n_fail == n_boot) {
      stop("apesens_aie(): the probit could not be refitted in any ",
           "bootstrap resample.", call. = FALSE)
    }
    if (n_fail > 0L) {
      warning(sprintf(paste0(
        "%d of %d bootstrap resamples gave no result (the probit did not ",
        "converge in them, or lost a coefficient). They are counted as ",
        "incomplete; the simultaneous intervals rest on the other %d."),
        n_fail, n_boot, n_boot - n_fail), call. = FALSE)
    }
  }

  corner_rows <- list()
  range_rows <- list()
  draws <- list()
  for (i in seq_along(k)) {
    kk <- k[i]
    e <- est[[i]]
    g1 <- kk * P0[["gamma_B"]] * P0[["lambda1"]]
    g2 <- kk * P0[["gamma_B"]] * P0[["lambda2"]]
    ct <- data.frame(k = kk, corner = labels,
                     s1 = .AIE_BOX_SIGNS$s1, s2 = .AIE_BOX_SIGNS$s2,
                     h1 = .AIE_BOX_SIGNS$s1 * g1, h2 = .AIE_BOX_SIGNS$s2 * g2,
                     aie = as.numeric(e), stringsAsFactors = FALSE)
    rt <- data.frame(k = kk, range_lo = min(e), range_hi = max(e),
                     corner_lo = labels[which.min(e)],
                     corner_hi = labels[which.max(e)],
                     stringsAsFactors = FALSE)
    if (bootstrap) {
      drw <- .aie_box_corners(BP, kk, labels)
      si <- simultaneous_interval(e, drw, alpha = alpha)
      ct$boot_sd <- apply(drw, 2L, stats::sd, na.rm = TRUE)
      rt$sim_lo <- si$lo
      rt$sim_hi <- si$hi
      rt$critical <- si$critical
      rt$n_boot <- si$n_draws
      rt$n_complete <- si$n_complete
      rt$n_incomplete <- si$n_incomplete
      rt$status <- si$status
      draws[[as.character(kk)]] <- drw
    }
    corner_rows[[i]] <- ct
    range_rows[[i]] <- rt
  }
  corners <- do.call(rbind, corner_rows)
  rng <- do.call(rbind, range_rows)
  rownames(corners) <- NULL
  rownames(rng) <- NULL

  box <- data.frame(variable = c(var1, var2),
                    lambda = c(P0[["lambda1"]], P0[["lambda2"]]),
                    gamma_B = P0[["gamma_B"]],
                    g = P0[["gamma_B"]] * c(P0[["lambda1"]], P0[["lambda2"]]),
                    stringsAsFactors = FALSE)
  boot_out <- NULL
  if (bootstrap) {
    ok <- stats::complete.cases(BP)
    gb1 <- BP[ok, "gamma_B"] * BP[ok, "lambda1"]
    gb2 <- BP[ok, "gamma_B"] * BP[ok, "lambda2"]
    box$share_sign_differs <- c(mean(sign(gb1) != sign(box$g[1L])),
                                mean(sign(gb2) != sign(box$g[2L])))
    boot_out <- list(n_boot = n_boot, n_complete = sum(ok),
                     resampled = boot_kind, seed = seed,
                     naive_sd = stats::sd(BP[ok, "naive"]),
                     primitives = BP, draws = draws)
  }
  out <- list(
    naive = list(aie = nv$aie, se = nv$se, t = nv$t),
    interaction_vars = c(var1, var2),
    benchmark = benchmark,
    k = k,
    moments = P0[c("A0", "A1", "A2")],
    box = box,
    corners = corners,
    range = rng,
    bootstrap = bootstrap,
    alpha = alpha,
    boot = boot_out,
    h = nv$h,
    n = n)
  ## After 1.1.0 (only then, so that other results keep their layout).
  if (!is.null(cluster)) {
    out$naive_vcov <- "cluster"
    out$n_clusters <- n_clusters
  }
  structure(out, class = "apesens_aie_result")
}

print.apesens_aie_result <- function(x, digits = 4, ...) {
  v <- x$interaction_vars
  fmt <- function(z) sub("[.]$", "", trimws(formatC(z, digits = digits,
                                                  format = "g", flag = "#")))
  cat("Average interaction effect (AIE) of ", v[1L], " x ", v[2L],
      ": sensitivity to an omitted variable\n", sep = "")
  cat("  Naive AIE ", fmt(x$naive$aie), " (SE ", fmt(x$naive$se),
      if (identical(x$naive_vcov, "cluster"))
        paste0(", cluster-robust, ", x$n_clusters, " clusters"),
      "), n = ", x$n, "\n", sep = "")
  cat("  Benchmark '", x$benchmark, "': probit coefficient ",
      fmt(x$box$gamma_B[1L]), "; slope of ", v[1L], " ", fmt(x$box$lambda[1L]),
      " and of ", v[2L], " ", fmt(x$box$lambda[2L]),
      " in its projection on the other regressors\n", sep = "")
  cat("  Loading box at multiple k: the omitted variable moves the slope of ",
      "the probit index\n  in ", v[1L], " by at most k * ",
      fmt(abs(x$box$g[1L])), " and in ", v[2L], " by at most k * ",
      fmt(abs(x$box$g[2L])), ".\n\n", sep = "")
  col <- function(z) format(z, digits = digits)
  tab <- data.frame(k = x$range$k,
                    range_lo = col(x$range$range_lo),
                    range_hi = col(x$range$range_hi),
                    stringsAsFactors = FALSE)
  if (isTRUE(x$bootstrap)) {
    tab$sim_lo <- col(x$range$sim_lo)
    tab$sim_hi <- col(x$range$sim_hi)
    cat("  Range of the implied AIE over the box, and its ",
        format(100 * (1 - x$alpha)), "% simultaneous interval (",
        x$boot$n_boot, " resamples of ", x$boot$resampled, "):\n", sep = "")
  } else {
    cat("  Range of the implied AIE over the box:\n")
  }
  print(tab, row.names = FALSE)
  if (isTRUE(x$bootstrap)) {
    inc <- x$range$n_incomplete
    if (any(inc > 0L)) {
      cat("  ", max(inc), " of ", x$boot$n_boot, " resamples gave no result ",
          "and are counted as incomplete.\n", sep = "")
    }
    fl <- x$box$share_sign_differs
    if (any(fl > 0.05)) {
      cat("  The benchmark's loading changes sign in ",
          paste(sprintf("%.0f%%", 100 * fl), collapse = " / "),
          " of the resamples (", v[1L], " / ", v[2L],
          "): its direction is not well determined.\n", sep = "")
    }
  } else {
    cat("  The range is a point estimate without a sampling interval; ",
        "call with bootstrap = TRUE\n  for a simultaneous interval.\n",
        sep = "")
  }
  invisible(x)
}

## summary(): the printed result, then the implied AIE at each corner of the
## box.
summary.apesens_aie_result <- function(object, digits = 4, ...) {
  print(object, digits = digits)
  v <- object$interaction_vars
  cr <- object$corners
  col <- function(z) format(z, digits = digits)
  tab <- data.frame(k = cr$k,
                    s1 = sprintf("%+d", as.integer(cr$s1)),
                    s2 = sprintf("%+d", as.integer(cr$s2)),
                    h1 = col(cr$h1), h2 = col(cr$h2), aie = col(cr$aie),
                    stringsAsFactors = FALSE)
  names(tab)[2:5] <- c(paste0("s_", v), paste0("h_", v))
  if (isTRUE(object$bootstrap)) tab$boot_sd <- col(cr$boot_sd)
  cat("\n  Implied AIE at the corners of the box. h: the part of the slope of ",
      "the probit index\n  that is due to the omitted variable; s: its sign ",
      "relative to the benchmark's.\n", sep = "")
  print(tab, row.names = FALSE)
  invisible(object)
}
