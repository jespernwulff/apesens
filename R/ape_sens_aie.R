## ape_sens_aie.R
##
## The Average Interaction Effect (AIE) of a two-way continuous-continuous
## interaction in a fitted GLM: aie_glm_2way_cc(), following the analytic
## engine of Radean (2023) (Stata ginteff), and the helpers it needs.
##
## Up to version 0.9.3 this file also held apesens_aie(), a what-if range for
## the AIE calibrated to a benchmark covariate, with its bootstrap and its
## print and summary methods. That function was removed in version 1.0.0
## (see NEWS.md). The name is kept at the end of this file and stops with a
## message. The simulation-based interval for the AIE is in R/sbi_aie.R.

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
## apesens_aie() -- removed in version 1.0.0; the name stops with a message
## ============================================================================
##
## Versions 0.7.0 to 0.9.3 had apesens_aie(): the implied AIE under a
## hypothetical confounder k times as strong as a benchmark covariate, with a
## bootstrap (bootstrap_apesens_aie(), bootstrap_aie_envelope()) and print and
## summary methods. It was removed because
##   - with a correlation prior it treated the confounder as unrelated to
##     the second interacted variable,
##   - its result depended on which of the two interacted variables was
##     listed first,
##   - it took the benchmark's strength from a fit without the interaction
##     term,
## and the accompanying paper no longer uses it. The name is not given to
## another method in this version, so that a call written for the old
## function cannot run something else by accident.
apesens_aie <- function(...) {
  stop("apesens_aie() was removed in version 1.0.0 of apesens. It returned ",
       "a what-if range for the Average Interaction Effect calibrated to a ",
       "benchmark covariate; that calculation had known errors (see NEWS) ",
       "and is no longer part of the package. Use aie_glm_2way_cc() for the ",
       "AIE and its standard error, and apesens_aie_sbi() for a ",
       "simulation-based sensitivity interval. The removed function is in ",
       "versions up to 0.9.3.", call. = FALSE)
}
