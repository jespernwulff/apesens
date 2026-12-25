## ape_sens_v1.R
##
## v1 function library for APE sensitivity-to-omitted-variables in probit
## models with continuous focal regressor T.
##
## Public functions:
##   pseudo_latent_outcome(naive_fit, Y)           §6.1
##   build_orthogonal_basis(...)                   §6.2
##   construct_U(basis, a, b, s_T, s_Y)            §6.3
##   fit_augmented_probit(Y, T_vec, X_design, U)
##   ape_continuous(beta_T, gamma, delta, T_vec, X_design, U)
##   ape_continuous_naive(beta_T, gamma, T_vec, X_design)
##   ape_delta_method_se(fit, T_vec, X_design, U, T_name="T_", U_name="U")
##   achieved_r2(fit, T_vec, X_design, U)          §7.1
##   solve_target_b(basis, a, b_star_achieved, s_T, s_Y, Y, T_vec, X_design, ...)
##   eval_grid_point(basis, a, b, s_T, s_Y, Y, T_vec, X_design)
##   sensitivity_sweep(...)                        §9 top-level
##   worst_case_pointwise(sens_table, naive_ape)   §8
##   benchmark_covariates(Y, T_vec, X_design, X_names)   §12
##
## Conventions:
##   - X_design always includes the intercept column (first column).
##   - Naive and augmented probit fits use glm() with binomial(probit).
##   - Sensitivity table is a data.frame with one row per (a, b_star, s_T, s_Y).

## ============================================================================
## Low-level helpers
## ============================================================================

.residualize <- function(y, X) {
  drop(qr.resid(qr(X), y))
}

.standardize <- function(v) {
  v <- v - mean(v)
  v / sqrt(mean(v^2))
}

## ============================================================================
## v0.8.1 — shared input-validation and hardening helpers
##
## These implement the audit fixes of the v0.8.1 release: shared fit /
## family / response validation (.check_probit_fit), the treatment-
## linearity guard (.check_treatment_linear), scalar argument checks
## (.check_alpha, .check_n_boot, .check_cor_grid), bootstrap failure
## sentinels that let the FIRST worker-side error message survive to the
## "All bootstrap replicates failed." stop() (.boot_fail and friends),
## and an envelope-row builder that returns NA bounds instead of
## Inf/-Inf when every cell at a (benchmark, k) is non-evaluable
## (.envelope_row).
## ============================================================================

## After 0.9.3: does a design matrix rebuilt from re-read data reproduce the
## fit? `X` is the design built from the data as they are NOW; the fit
## stores the linear predictor it had when it was estimated. If a column of
## the data was changed after fitting, the two differ and every quantity
## computed from the re-read data would silently describe other data. The
## check is skipped (never fails) when it cannot be made: no stored
## predictor, another number of rows, or a coefficient without a column.
.check_data_reproduces_fit <- function(fit, X, caller = "apesens") {
  target <- if (inherits(fit, "glm")) fit$linear.predictors
            else fit$fitted.values
  b <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (is.null(target) || is.null(b) || is.null(X)) return(invisible(TRUE))
  b <- b[!is.na(b)]
  if (nrow(X) != length(target) || !all(names(b) %in% colnames(X))) {
    return(invisible(TRUE))
  }
  eta <- drop(X[, names(b), drop = FALSE] %*% b)
  off <- fit$offset
  if (!is.null(off) && length(off) == length(eta)) eta <- eta + off
  ok <- is.finite(eta) & is.finite(target)
  if (!any(ok)) return(invisible(TRUE))
  gap <- max(abs(eta[ok] - target[ok]))
  if (gap > 1e-6 * max(1, max(abs(target[ok])))) {
    stop(caller, "(): the data behind `fit` do not reproduce the fit any ",
         "more (the linear predictor recomputed from the current data ",
         "differs from the one stored in the fit by up to ",
         format(gap, digits = 3), "). Either the data were changed after ",
         "the model was fitted (re-fit it on the current data), or the ",
         "formula nests a data-dependent transformation inside another ",
         "call, such as I(scale(x)^2), in a fit that used `subset` or ",
         "dropped rows with missing values (create the transformed ",
         "variable in the data instead).", call. = FALSE)
  }
  invisible(TRUE)
}

## After 0.9.3: argument checks that replace internal R errors ("the
## condition has length > 1", "subscript out of bounds", "missing value
## where TRUE/FALSE needed", "could not find function") by a message that
## says what to change. Each refuses only input that failed before.
.check_treatment_name <- function(treatment) {
  if (!is.character(treatment) || length(treatment) != 1L ||
      is.na(treatment)) {
    stop("`treatment` must be one column name of model.matrix(fit), in ",
         "quotes, e.g. treatment = \"d\".", call. = FALSE)
  }
  invisible(treatment)
}
.check_vcov_fun <- function(vcov_fun) {
  if (!is.function(vcov_fun)) {
    stop("`vcov_fun` must be a function that takes the fit and returns a ",
         "covariance matrix, e.g. function(f) sandwich::vcovHC(f, type = ",
         "\"HC3\"). A matrix or the name of a type is not accepted.",
         call. = FALSE)
  }
  invisible(vcov_fun)
}
## After 1.1.0: the variables of formulas written inside `vcov_fun`. The
## function is applied to an internal refit whose data hold the outcome, the
## treatment and the other regressors under the column names of the design
## matrix, and nothing else. A formula such as `cluster = ~id` is therefore
## not looked up in the user's data: R stops with "object not found", or
## takes an object of that name from the workspace, whatever it holds.
## Functions that belong to a package are not searched (their formulas are
## not the user's).
.vcov_fun_formula_vars <- function(vcov_fun) {
  if (!is.function(vcov_fun) || is.primitive(vcov_fun)) return(character(0))
  env <- environment(vcov_fun)
  if (is.environment(env) && isNamespace(env)) return(character(0))
  out <- character(0)
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    if (identical(e[[1L]], as.name("~"))) {
      out <<- c(out, all.vars(e))
      return(invisible(NULL))
    }
    for (i in seq_along(e)) {
      if (identical(e[[i]], quote(expr = ))) next
      walk(e[[i]])
    }
    invisible(NULL)
  }
  b <- tryCatch(body(vcov_fun), error = function(e) NULL)
  tryCatch(walk(b), error = function(e) NULL)
  unique(out)
}
## One warning when such a formula names something that the internal refit
## does not hold (`known`: the column names of the design matrix).
.warn_vcov_fun_formula <- function(vcov_fun, known) {
  vars <- setdiff(.vcov_fun_formula_vars(vcov_fun),
                  c(known, "Y", "T_", "U", "."))
  if (length(vars) == 0L) return(invisible(FALSE))
  warning("`vcov_fun` contains a formula with ",
          paste(sQuote(vars, FALSE), collapse = ", "),
          ". `vcov_fun` is applied to an internal refit whose data hold ",
          "only the regressors of the model, so the formula is not looked ",
          "up in your data: R stops with \"object not found\", or uses an ",
          "object of that name from the workspace, whether or not it ",
          "matches the rows of the fit. Give the variable itself, e.g. ",
          "function(f) sandwich::vcovCL(f, cluster = df$id), or pass the ",
          "ids as `cluster` and leave `vcov_fun` out.", call. = FALSE)
  invisible(TRUE)
}
## `cluster` as an argument of a function that takes a fit: one entry per
## row of the fit, none missing. Returns the number of clusters. `lists`:
## also accept a plain list with one id per row, which the cluster bootstrap
## of a continuous treatment has always read through as.character().
.check_cluster_arg <- function(cluster, n, lists = FALSE) {
  as_list <- isTRUE(lists) && is.list(cluster) && !is.data.frame(cluster) &&
    length(cluster) == n && all(lengths(cluster) == 1L)
  if (!as_list && (!is.atomic(cluster) || length(cluster) != n)) {
    stop("`cluster` must be a vector with one entry per observation used ",
         "in the fit (n = ", n, "); got ",
         if (is.atomic(cluster)) paste("length", length(cluster))
         else paste("an object of class", class(cluster)[1L]),
         ". Pass the variable itself (not its name or a formula), and if ",
         "glm() dropped rows with missing values, drop the same rows.")
  }
  length(unique(.check_cluster_ids(cluster)))
}
.check_signs <- function(signs) {
  ok <- is.list(signs) && length(signs) >= 1L &&
    all(vapply(signs, function(sg) is.numeric(sg) && length(sg) >= 2L,
               logical(1L)))
  if (!ok) {
    stop("`signs` must be a list of c(s_T, s_Y) pairs with entries 1 or -1, ",
         "e.g. list(c(1, 1), c(1, -1)).", call. = FALSE)
  }
  invisible(signs)
}
## intercept = TRUE also requires an intercept column (the entry points
## for which a model without one is known to fail). na_coef = FALSE leaves
## out the test for NA coefficients (apesens_rv() for a binary treatment
## returns its robustness values for such a fit).
.check_design_estimable <- function(fit, mm, treatment, intercept = TRUE,
                                    na_coef = TRUE) {
  if (identical(treatment, "(Intercept)")) {
    stop("The treatment cannot be the intercept.", call. = FALSE)
  }
  if (isTRUE(intercept) && !("(Intercept)" %in% colnames(mm))) {
    stop("The model has no intercept. apesens needs a probit with an ",
         "intercept: remove `0 +` or `- 1` from the formula and re-fit.",
         call. = FALSE)
  }
  b <- tryCatch(stats::coef(fit), error = function(e) NULL)
  na <- names(b)[is.na(b)]
  if (isTRUE(na_coef) && length(na) > 0L) {
    stop("The fit has ", length(na), " coefficient(s) that could not be ",
         "estimated (NA): ", paste(sQuote(na), collapse = ", "),
         ". A covariate is constant or an exact linear combination of ",
         "others. Remove it and re-fit.", call. = FALSE)
  }
  invisible(TRUE)
}

## Validate a single alpha level in (0, 1).
.check_alpha <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number strictly between 0 and 1.")
  }
  invisible(alpha)
}

## Validate the bootstrap replicate count.
.check_n_boot <- function(n_boot) {
  if (!is.numeric(n_boot) || length(n_boot) != 1L || is.na(n_boot) ||
      n_boot < 2) {
    stop("`n_boot` must be a single number >= 2.")
  }
  invisible(n_boot)
}

## Validate scalar correlation entries in (-1, 1). Accepts a numeric
## vector (each entry checked) or a list of numeric specs (each spec's
## entries checked; used by the list-valued cor_XU grids of v0.6.0+).
.check_cor_grid <- function(cor_XU, arg_name = "cor_XU") {
  check_num <- function(v) {
    if (!is.numeric(v) || any(is.na(v)) || any(abs(v) >= 1)) {
      stop("`", arg_name, "` entries must be numeric and strictly ",
           "inside (-1, 1).")
    }
  }
  if (is.list(cor_XU)) {
    lapply(cor_XU, check_num)
  } else {
    check_num(cor_XU)
  }
  invisible(cor_XU)
}

## Shared fit validation for every exported entry point that consumes a
## fitted glm (v0.8.1, audit items B1-B4):
##   (a) binomial family required (a gaussian fit on a response inside
##       (0, 1) used to pass silently after as.integer truncation);
##   (b) non-probit links get a one-line message that the sensitivity
##       machinery re-fits / operates on the probit scale internally;
##   (c) prior weights and offsets are rejected (the internal refits
##       would silently drop them);
##   (d) covariates may not use the reserved internal column names
##       (Y / T_ / U and, for the AIE side, U_construct): the internal
##       data-frame assembly would silently overwrite or shadow them;
##   (e) the response is extracted robustly: numeric strictly in {0, 1}
##       (validated BEFORE integer truncation), logical, or a 2-level
##       factor (mapped to 0/1); matrix (cbind) responses and factors
##       with more than 2 levels stop with an informative message.
## Returns list(Y = <integer 0/1 response>, link = <fit's link>).
.check_probit_fit <- function(fit, treatment = NULL,
                              reserved = c("Y", "T_", "U"),
                              refits = TRUE, caller = "apesens") {
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object ",
         "(e.g., glm(Y ~ T + X, family = binomial('probit'))).")
  }
  fam <- fit$family
  if (is.null(fam) || !identical(fam$family, "binomial")) {
    stop("apesens requires a binomial-family fit; got family '",
         if (is.null(fam)) "<none>" else fam$family,
         "'. Fit the model with family = binomial('probit').")
  }
  if (!identical(fam$link, "probit") && !isTRUE(refits)) {
    ## After 0.9.3: the AIE functions read the naive effect and its features off
    ## the fit as it is and do NOT refit. Up to 0.9.3 they printed the
    ## "re-fit as a probit" message below and then reported the logit
    ## fit's own effect under it.
    stop(caller, "() needs a probit fit: its sensitivity map is derived ",
         "for the probit link and the function does not refit the model. ",
         "The fit uses link '", fam$link, "'. Re-fit with ",
         "family = binomial('probit').", call. = FALSE)
  }
  if (!identical(fam$link, "probit")) {
    message("apesens: fit uses link '", fam$link, "'; the sensitivity ",
            "machinery works on the probit scale and the model is ",
            "re-fit as a probit internally. Results are probit-scale.")
  }
  ## Robust response extraction. The matrix-response check must run
  ## BEFORE the weights check: a cbind() binomial fit stores the trial
  ## totals as prior.weights, and the matrix message is the useful one.
  Y_raw <- stats::model.response(stats::model.frame(fit))
  ## After 0.9.3: a fit made with model = FALSE does not carry its model
  ## frame, so model.frame() and model.matrix() re-read the data. Check that
  ## they still reproduce the fit.
  if (is.null(fit$model)) {
    X_now <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
    .check_data_reproduces_fit(fit, X_now, caller = caller)
  }
  if (is.matrix(Y_raw)) {
    stop("Matrix (cbind(successes, failures)) responses are not ",
         "supported: apesens needs one binary 0/1 outcome per row. ",
         "Re-fit on disaggregated 0/1 data.")
  }
  if (!is.null(fit$offset) && any(fit$offset != 0)) {
    stop("apesens refits the model internally and does not support ",
         "prior weights or offsets. Remove the offset from the fit.")
  }
  pw <- fit$prior.weights
  if (!is.null(pw) && any(pw != 1)) {
    stop("apesens refits the model internally and does not support ",
         "prior weights or offsets. Remove `weights` from the fit.")
  }
  ## Reserved internal names: covariates (other than the treatment
  ## column itself, which is renamed T_ internally by design) must not
  ## collide with the internal assembly columns.
  mm_cols <- colnames(stats::model.matrix(fit))
  bad <- intersect(reserved,
                   setdiff(mm_cols, c(treatment, "(Intercept)")))
  if (length(bad) > 0L) {
    stop("Covariate name(s) ", paste(sQuote(bad), collapse = ", "),
         " collide with apesens's reserved internal column names (",
         paste(sQuote(reserved), collapse = ", "),
         "). Rename the variable(s) in the data and re-fit.")
  }
  if (is.factor(Y_raw)) {
    if (nlevels(Y_raw) != 2L) {
      stop("Factor response must have exactly 2 levels; got ",
           nlevels(Y_raw), ".")
    }
    Y <- as.integer(Y_raw) - 1L
  } else if (is.logical(Y_raw)) {
    Y <- as.integer(Y_raw)
  } else if (is.numeric(Y_raw)) {
    if (!all(Y_raw == 0 | Y_raw == 1)) {
      stop("Response must be binary, with values exactly 0 or 1 ",
           "(non-integer values would be silently truncated).")
    }
    Y <- as.integer(Y_raw)
  } else {
    stop("Unsupported response type '", class(Y_raw)[1L],
         "'. Use a 0/1 numeric, logical, or 2-level factor response.")
  }
  list(Y = Y, link = fam$link)
}

## v0.8.1 (audit A3): the APE machinery requires the treatment to enter
## the index LINEARLY AND ALONE. If the fit contains any term involving
## the treatment other than the bare treatment itself (interactions
## `T:Z`, `I(T^2)`, `poly(T, 2)`, `log(T)`, ...), the "naive APE" the
## procedure computes from the refit drops those terms and silently
## misstates the model's actual marginal effect (confirmed 56%
## understatement on a T*Z DGP). Stop, with a pointer to
## aie_glm_2way_cc() for the effect of an interaction.
##
## After 0.9.3: the guard compared term labels with the treatment's COLUMN
## name, so it was bypassed whenever the two differ: `poly(d, 2)` or
## `ns(d, 3)` (columns "poly(d, 2)1", ...), `log(d) * z` (column
## "log(d)"), and a logical or factor treatment with an interaction
## (column "tbTRUE", term "tb:z"). It now works on the term the treatment
## column belongs to and on the variables of that term. It also checks
## the coding of a two-valued treatment (.check_treatment_coding).
.check_treatment_linear <- function(fit, treatment) {
  tt <- tryCatch(stats::terms(fit), error = function(e) NULL)
  if (is.null(tt)) return(invisible(TRUE))
  labs <- attr(tt, "term.labels")
  if (is.null(labs) || length(labs) == 0L) return(invisible(TRUE))
  vars_of <- function(lb) {
    tryCatch(.term_leaves(str2lang(lb)),
             error = function(e) {
               ## Fallback for unparseable labels: split
               ## interaction terms on ":".
               strsplit(lb, ":", fixed = TRUE)[[1L]]
             })
  }
  ## The term behind the treatment column, and that term's variables.
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  asg <- if (is.null(mm)) NULL else attr(mm, "assign")
  j <- if (is.null(mm)) NA_integer_ else match(treatment, colnames(mm))
  lab_T <- treatment
  if (!is.na(j) && !is.null(asg) && length(asg) == ncol(mm) &&
      asg[j] >= 1L && asg[j] <= length(labs)) {
    lab_T <- labs[asg[j]]
    n_cols <- sum(asg == asg[j])
    dc <- attr(tt, "dataClasses")
    cls <- if (!is.null(dc) && lab_T %in% names(dc)) dc[[lab_T]] else ""
    if (n_cols > 1L && !(cls %in% c("factor", "ordered", "logical",
                                     "character"))) {
      stop("Treatment column '", treatment, "' is one of ", n_cols,
           " columns of the term ", sQuote(lab_T), ". The treatment must ",
           "enter the index linearly and alone; a polynomial or spline ",
           "of the treatment is not supported by the APE machinery.")
    }
  }
  vars_T <- unique(c(vars_of(lab_T), if (identical(lab_T, treatment))
    treatment))
  involves <- vapply(labs, function(lb) {
    if (identical(lb, treatment) || identical(lb, lab_T)) return(FALSE)
    any(vars_T %in% vars_of(lb))
  }, logical(1L))
  if (any(involves)) {
    stop("Treatment '", treatment, "' must enter the index linearly ",
         "and alone; the fit contains term(s) involving it: ",
         paste(sQuote(labs[involves]), collapse = ", "),
         ". Interactions or transformations of the treatment are not ",
         "supported by the APE machinery (for the effect of an ",
         "interaction of two continuous variables see ?aie_glm_2way_cc).")
  }
  if (!is.na(j)) .check_treatment_coding(mm[, j], treatment)
  invisible(TRUE)
}

## The variables a model term is built from. A data access such as `D$d`,
## `D[["d"]]` or `D[, "d"]` counts as ONE variable (all.vars() would return
## `D` and `d`, and every term of `glm(D$y ~ D$d + D$x1)` would then share
## the variable `D` with the treatment).
.term_leaves <- function(e) {
  if (is.symbol(e)) return(as.character(e))
  if (!is.call(e)) return(character(0))
  f <- e[[1L]]
  if (is.symbol(f) && as.character(f) %in% c("$", "[[", "[", "@")) {
    return(paste(deparse(e, width.cutoff = 500L), collapse = ""))
  }
  unique(unlist(lapply(as.list(e)[-1L], .term_leaves)))
}

## After 0.9.3: a treatment with exactly two distinct values that is not coded
## 0/1 (1/2, -1/1, ...) used to be treated as continuous without a
## message: the APE reported was a derivative, and the anchoring that of
## a continuous treatment. Stop and ask for the 0/1 coding.
.check_treatment_coding <- function(T_vec, treatment = "treatment") {
  u <- sort(unique(T_vec[!is.na(T_vec)]))
  if (length(u) == 2L && !all(u %in% c(0, 1))) {
    stop("Treatment '", treatment, "' takes two distinct values (",
         format(u[1L]), " and ", format(u[2L]), ") but is not coded 0/1. ",
         "A two-valued treatment is analysed as binary; recode it to 0/1 ",
         "(for example as.integer(x == ", format(u[2L]), ")) and re-fit.")
  }
  invisible(TRUE)
}

## After 0.9.3: validate the multiples `k`. A numeric vector, or (observable
## mode) a list of c(kT, kY) pairs; finite and non-negative. Negative
## multiples used to be accepted and returned negative partial R2s with
## status "ok"; character, NA, infinite and empty input stopped with
## internal R errors.
.check_k <- function(k, arg_name = "k", allow_pairs = FALSE,
                     allow_zero = TRUE) {
  bad <- function() {
    stop("`", arg_name, "` must be a numeric vector of finite, ",
         if (allow_zero) "non-negative" else "positive",
         " multiples of the benchmark's strength",
         if (allow_pairs) ", or a list of c(kT, kY) pairs" else "",
         ".", call. = FALSE)
  }
  ok_num <- function(v) {
    is.numeric(v) && length(v) >= 1L && all(is.finite(v)) &&
      all(if (allow_zero) v >= 0 else v > 0)
  }
  if (is.list(k)) {
    if (!allow_pairs || length(k) < 1L) bad()
    for (kv in k) if (!ok_num(kv) || length(kv) != 2L) bad()
  } else if (!ok_num(k)) {
    bad()
  }
  invisible(k)
}

## After 0.9.3: every bootstrap sets its own seed (the resamples must not depend
## on the caller's stream), and up to 0.9.3 left the caller's stream at that
## seed: a Monte Carlo loop around apesens(bootstrap = TRUE) drew the same
## data from its second replicate on. Call this before set.seed() to put the
## caller's random-number state back when the calling function exits.
.keep_callers_rng <- function(frame = parent.frame()) {
  has <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (has) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
         else NULL
  restore <- function() {
    if (has) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = frame)
  invisible(NULL)
}

## Bootstrap failure sentinel (v0.8.1, audit A2). Pre-v0.8.1 the
## per-replicate tryCatch handlers returned NULL on error, so a
## configuration error that killed EVERY replicate (e.g. an unforced
## promise evaluated on a PSOCK worker) surfaced only as the opaque
## "All bootstrap replicates failed." — undiagnosable. Handlers now
## return a classed sentinel carrying the message; the stop() sites
## harvest the first one.
.boot_fail <- function(e) {
  structure(list(msg = conditionMessage(e)), class = "apesens_boot_err")
}
.boot_failed <- function(x) {
  is.null(x) || inherits(x, "apesens_boot_err")
}
.boot_first_error <- function(per_boot) {
  for (x in per_boot) {
    if (inherits(x, "apesens_boot_err")) return(x$msg)
  }
  NULL
}
## After 0.9.3: resamples that give no result at all (the probit does not
## converge in the resample, or the analysis stops with an error) were left
## out without a word; the count was only in attr(, "n_boot_successful").
## One warning per bootstrap call. Cells that are not evaluable in SOME
## resamples (an infeasible multiple) are not failures and are not reported
## here; their counts are in `n_boot_ok`.
.warn_boot_failures <- function(n_fail, n_boot, per_boot_raw = NULL) {
  ## Whole resamples are counted from the list of runs: `n_boot` need not be
  ## a whole number (n_boot = 10.5 runs ten resamples), and the difference
  ## n_boot - (number of results) is then not the number of failures.
  if (!is.null(per_boot_raw)) {
    n_boot <- length(per_boot_raw)
    n_fail <- sum(vapply(per_boot_raw, .boot_failed, logical(1L)))
  }
  if (!is.finite(n_fail) || n_fail < 1) return(invisible(NULL))
  msg1 <- if (is.null(per_boot_raw)) NULL else .boot_first_error(per_boot_raw)
  warning(sprintf("%.0f of %.0f bootstrap resamples gave no result and are left out",
                  n_fail, n_boot),
          if (!is.null(msg1)) paste0(" (first error: ", msg1, ")")
          else " (the probit did not converge in them)",
          ". The intervals rest on the other ",
          sprintf("%.0f", n_boot - n_fail),
          "; with many failures they are not reliable.", call. = FALSE)
  invisible(NULL)
}

.boot_all_failed_stop <- function(per_boot_raw) {
  msg1 <- .boot_first_error(per_boot_raw)
  stop("All bootstrap replicates failed.",
       if (!is.null(msg1)) paste0(" First underlying error: ", msg1)
       else "")
}

## Envelope row with NA bounds when every cell is non-evaluable
## (v0.8.1, audit B5). Pre-v0.8.1 min/max(numeric(0), na.rm = TRUE)
## produced Inf/-Inf envelopes with warnings when e.g. every cor_XU
## cell hit a feasibility ceiling.
.envelope_row <- function(benchmark, k, lo_vec, hi_vec = lo_vec) {
  lo_vec <- lo_vec[!is.na(lo_vec)]
  hi_vec <- hi_vec[!is.na(hi_vec)]
  if (length(lo_vec) == 0L || length(hi_vec) == 0L) {
    return(data.frame(benchmark = benchmark, k = k,
                      ape_lo = NA_real_, ape_hi = NA_real_,
                      width = NA_real_, stringsAsFactors = FALSE))
  }
  data.frame(benchmark = benchmark, k = k,
             ape_lo = min(lo_vec), ape_hi = max(hi_vec),
             width = max(hi_vec) - min(lo_vec),
             stringsAsFactors = FALSE)
}

## After 1.0.1: what a bootstrap table may show. A cell or a multiple that
## has no value in the full sample (an infeasible multiple, a partial R2 of
## one or more, a fit that did not reach a maximum) gets no interval with
## bootstrap = TRUE either. The resamples in which it happens to be
## evaluable are a selected subset, and an interval from them describes no
## quantity of the sample at hand. The bootstrap branches of apesens()
## therefore evaluate the full sample exactly as the call without bootstrap
## does, quietly, and keep the cells that have a value there. plot() and
## apesens_simultaneous() have followed this rule since 0.9.3; `$details`
## of a bootstrap result is not changed by it.
.quiet <- function(expr) suppressMessages(suppressWarnings(expr))

## Cell key of a structural-range table (full sample or bootstrap aggregate).
.range_cell_key <- function(d) {
  rho <- if (!is.null(d$rho_label)) as.character(d$rho_label)
         else as.character(d$cor_XU)
  root <- if (!is.null(d$root)) d$root else 1L
  paste(d$benchmark, d$k, rho, d$s_T, d$s_Y, root, sep = "|")
}

## The envelope of mode = "structural_range" without bootstrap: one row per
## benchmark and k, the range of the worst case toward zero over the cor_XU
## priors. (The code of apesens() up to 1.0.1, moved here unchanged so that
## the bootstrap branch can use it for the full sample.)
.structural_range_envelope <- function(br, naive_ape) {
  ## Worst-case-toward-zero per (benchmark, k, cor_XU), inline since
  ## benchmark_worst_case() targets the benchmark_sensitivity schema
  ## (kT, kY) whereas benchmark_structural_range uses just k.
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1
  ## Split key: use rho_label (string) if present, else cor_XU (numeric).
  ## rho_label is always defined in v0.6.0+; falls back gracefully.
  split_key <- if (!is.null(br$rho_label)) br$rho_label
                else as.character(br$cor_XU)
  by_grp <- split(seq_len(nrow(br)),
                   list(br$benchmark, br$k, split_key),
                   drop = TRUE)
  wc_rows <- lapply(by_grp, function(idx) {
    sub <- br[idx, , drop = FALSE]
    metric <- -direction * sub$ape
    if (all(is.na(metric))) return(sub[1L, , drop = FALSE])
    ## v0.9.1: the implied APE is (beta - s_T s_Y c) m with c >= 0 and
    ## m > 0, so the branches that move it toward zero are those with
    ## s_T * s_Y = direction. If none of them is evaluable at this cell
    ## (a grouped benchmark whose toward-zero orientation has no
    ## solution), the worst case is not evaluable either: do not put
    ## the away-from-zero branch in its place.
    toward <- (sub$s_T * sub$s_Y) == direction
    if (any(toward) && all(is.na(metric[toward]))) {
      return(sub[which(toward)[1L], , drop = FALSE])
    }
    ## v0.9.3: when the toward-zero branch has several solutions at
    ## this cell, every one of them belongs to the range.
    if (!is.null(sub$root) && any(toward)) {
      tw <- sub[toward & !is.na(sub$ape), , drop = FALSE]
      tw <- tw[!duplicated(tw$root), , drop = FALSE]
      if (nrow(tw) > 1L) return(tw)
    }
    sub[which.max(metric), , drop = FALSE]
  })
  wc <- do.call(rbind, wc_rows)
  ## v0.9.3: one envelope row per benchmark and k, benchmarks in the
  ## order given and k ascending. Earlier versions split on k alone,
  ## which pooled several benchmarks under the first.
  wc <- wc[order(match(wc$benchmark, unique(br$benchmark)), wc$k), ,
           drop = FALSE]
  rownames(wc) <- NULL
  env_key <- paste(match(wc$benchmark, unique(wc$benchmark)),
                   match(wc$k, unique(wc$k)), sep = "|")
  env_grp <- split(seq_len(nrow(wc)), factor(env_key, unique(env_key)))
  env <- do.call(rbind, lapply(env_grp, function(ix) {
    sub <- wc[ix, , drop = FALSE]
    ## v0.8.1 (audit B5): NA bounds instead of Inf/-Inf when every
    ## cell at this (benchmark, k) is non-evaluable.
    row <- .envelope_row(sub$benchmark[1L], sub$k[1L], lo_vec = sub$ape)
    ## After 0.9.3: how many of the cor_XU priors the range rests on. A
    ## multiple that is feasible on part of the grid gives a range over
    ## that part only, which is not comparable with a row that covers
    ## the whole grid (it can look milder than a smaller multiple).
    cell_id <- if (!is.null(sub$rho_label)) as.character(sub$rho_label)
               else as.character(sub$cor_XU)
    row$cells_ok <- length(unique(cell_id[!is.na(sub$ape)]))
    row$cells <- length(unique(cell_id))
    row
  }))
  rownames(env) <- NULL
  env
}

## The envelope of mode = "structural_range" with bootstrap: per benchmark
## and k the smallest lower and the largest upper percentile limit over the
## cells (cor_XU prior, sign branch, root) that have a value in the full
## sample. No interval when the full-sample range has none, or (v0.9.1) when
## the toward-zero branch has no value in any resample. `cells_ok`, `cells`
## are those of the full-sample envelope; `n_boot_min` is the smallest
## number of resamples behind a cell of the row.
.boot_range_envelope <- function(boot_agg, full_br, full_env, naive_ape) {
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1
  n_boot <- attr(boot_agg, "n_boot")
  in_full <- .range_cell_key(boot_agg) %in%
    .range_cell_key(full_br)[!is.na(full_br$ape)]
  by_grp <- split(seq_len(nrow(boot_agg)),
                  list(boot_agg$benchmark, boot_agg$k), drop = TRUE)
  do.call(rbind, lapply(by_grp, function(idx) {
    sub <- boot_agg[idx, , drop = FALSE]
    use <- in_full[idx]
    tw <- use & (sub$s_T * sub$s_Y) == direction
    j <- which(full_env$benchmark == sub$benchmark[1L] &
                 full_env$k == sub$k[1L])
    full_has <- length(j) == 1L && !is.na(full_env$ape_lo[j])
    no_toward <- any(tw) && all(is.na(sub$ape_lo[tw]))
    lo <- hi <- NA_real_
    if (full_has && !no_toward && any(!is.na(sub$ape_lo[use]))) {
      lo <- min(sub$ape_lo[use], na.rm = TRUE)
      hi <- max(sub$ape_hi[use], na.rm = TRUE)
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      ape_envelope_lo = lo,
      ape_envelope_hi = hi,
      width = hi - lo,
      ape_lo = lo,
      ape_hi = hi,
      cells_ok = if (length(j) == 1L) as.integer(full_env$cells_ok[j])
                 else 0L,
      cells = if (length(j) == 1L) as.integer(full_env$cells[j])
              else NA_integer_,
      n_boot_min = if (is.na(lo)) 0L
                   else as.integer(min(sub$n_boot_ok[use])),
      n_boot = as.integer(n_boot),
      stringsAsFactors = FALSE
    )
  }))
}

## ============================================================================
## §6.1 — deterministic pseudo-latent outcome
## ============================================================================

pseudo_latent_outcome <- function(naive_fit, Y) {
  mu <- predict(naive_fit, type = "link")
  ifelse(
    Y == 1,
    mu + dnorm(mu) / pnorm(mu),
    mu - dnorm(mu) / (1 - pnorm(mu))
  )
}

## ============================================================================
## §6.2 — orthogonal residual basis
## ============================================================================

## §6.1b — Pseudo-latent T for binary treatments (Albert-Chib).
##
## For binary T, observed T is the truncation of a latent index. Fitting a
## probit of T on X gives us an estimate of the latent index; the conditional
## mean E[T_latent | T_obs, X] uses inverse Mills ratios, exactly analogous to
## the Y-side pseudo-latent in §6.1. We use this when building z_T so that
## the "treatment direction" lives on the latent scale (matching the
## structural-identity inversion in §12.14) rather than on the LPM scale.

pseudo_latent_T <- function(T_vec, X_design) {
  X_no_int <- .make_X_no_int(X_design)
  df_T <- if (ncol(X_no_int) > 0L) {
    cbind(data.frame(T_response = as.integer(T_vec)),
          as.data.frame(X_no_int, check.names = FALSE))
  } else {
    data.frame(T_response = as.integer(T_vec))
  }
  T_probit <- suppressWarnings(
    if (ncol(X_no_int) > 0L) {
      .safe_glm_fit("T_response", colnames(X_no_int), df_T,
                    stats::binomial("probit"))
    } else {
      stats::glm(T_response ~ 1, data = df_T,
                  family = stats::binomial("probit"))
    }
  )
  mu <- predict(T_probit, type = "link")
  ifelse(T_vec == 1L,
         mu + dnorm(mu) / pnorm(mu),
         mu - dnorm(mu) / (1 - pnorm(mu)))
}

build_orthogonal_basis <- function(Y_tilde_star, T_vec, X_design,
                                   seed = NULL,
                                   treatment_type = c("auto",
                                                       "continuous",
                                                       "binary")) {
  ## X_design must include intercept column.
  ## If seed is supplied, save and restore the global RNG state so that
  ## set.seed(seed) inside this call doesn't bleed out to the caller's
  ## RNG stream (important for bootstrap loops that rely on independent
  ## sample.int draws across iterations).
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
              add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
  }

  treatment_type <- match.arg(treatment_type)
  if (treatment_type == "auto") {
    treatment_type <- if (.is_binary_T(T_vec)) "binary" else "continuous"
  }
  ## For binary T, use the pseudo-latent T to put z_T on the latent scale.
  ## For continuous T, z_T uses the observed T directly (these coincide).
  if (treatment_type == "binary") {
    T_for_resid <- pseudo_latent_T(T_vec, X_design)
  } else {
    T_for_resid <- T_vec
  }

  TX_design <- cbind(X_design, T_vec)
  z_T <- .standardize(.residualize(T_for_resid, X_design))
  z_Y <- .standardize(.residualize(Y_tilde_star, TX_design))
  Z   <- rnorm(length(T_vec))
  z_0 <- .standardize(.residualize(Z, cbind(X_design, T_vec, z_Y)))
  list(z_T = z_T, z_Y = z_Y, z_0 = z_0,
       treatment_type = treatment_type)
}

## ============================================================================
## §6.3 — U construction
## ============================================================================

construct_U <- function(basis, a, b, s_T = +1L, s_Y = +1L) {
  stopifnot(a >= 0, a < 1, b >= 0, b < 1,
            s_T %in% c(-1L, 1L), s_Y %in% c(-1L, 1L))
  s_T * sqrt(a) * basis$z_T +
  s_Y * sqrt((1 - a) * b) * basis$z_Y +
        sqrt((1 - a) * (1 - b)) * basis$z_0
}

## ============================================================================
## Probit fits and APE
## ============================================================================

.make_X_no_int <- function(X_design) {
  ## Drop the intercept column. If the result has no column names, name them
  ## X1, X2, ... For an X_design that contains only the intercept, returns
  ## a 0-column matrix without attempting to name columns.
  X_no_int <- X_design[, -1L, drop = FALSE]
  if (ncol(X_no_int) > 0L && is.null(colnames(X_no_int))) {
    colnames(X_no_int) <- paste0("X", seq_len(ncol(X_no_int)))
  }
  X_no_int
}

## --- Safe glm() refitting on design-matrix-style data frames ----------------
##
## v0.7.7. apesens refits the naive and augmented probits internally on
## (Y, T_vec, X_design, U) where X_design is the user's
## `model.matrix(fit)` (with the treatment column removed). When the
## user's original formula contains non-bare terms like `factor(year)`,
## `poly(x, 2)`, `I(x^2)`, `log(x)`, or `a:b` interactions, the
## design-matrix column names that survive into X_design are things like
## "factor(year)2002", "poly(x, 2)1", "I(x^2)", "a:b" — none of which is
## a valid bare R identifier. Pasting those into a `"Y ~ ..."` string and
## handing it to `as.formula()` produces an unparseable expression
## (e.g. `factor(year)2002` is read as a call to factor() followed by a
## stray numeric constant), and `str2lang()` errors out.
##
## Fix: backtick every RHS identifier in the formula string. R's parser
## treats backticked text as an identifier rather than as a call, so
## `\`factor(year)2002\`` looks up that literal column name in the data
## frame. R does, however, retain the surrounding backticks in the
## resulting coef-name vector (and in `qr$qr`, `R`, `effects`), turning
## the name into the 18-character string `` `factor(year)2002` ``. That
## breaks downstream by-name lookup (`coef(fit)[["factor(year)2002"]]`,
## `match(name, colnames(X_design))`). So we strip the outer backticks
## from those four name vectors after fitting, restoring the contract
## that coef names match the data-frame column names.
##
## Strictly bare identifiers like "x", "T_", "U" are untouched by the
## strip — R parses them without backticks and they never get one
## injected. Only non-syntactic names get the backtick treatment.

.bt_strip <- function(nm) {
  if (length(nm) == 0L) return(nm)
  sub("^`(.+)`$", "\\1", nm)
}

.safe_glm_fit <- function(response_name, rhs_cols, df, family) {
  rhs <- paste(sprintf("`%s`", rhs_cols), collapse = " + ")
  form <- stats::as.formula(paste(response_name, "~", rhs))
  fit <- stats::glm(form, data = df, family = family)
  names(fit$coefficients) <- .bt_strip(names(fit$coefficients))
  if (!is.null(fit$qr$qr)) {
    colnames(fit$qr$qr) <- .bt_strip(colnames(fit$qr$qr))
  }
  if (!is.null(fit$R)) {
    colnames(fit$R) <- .bt_strip(colnames(fit$R))
    rownames(fit$R) <- .bt_strip(rownames(fit$R))
  }
  if (!is.null(fit$effects)) {
    names(fit$effects) <- .bt_strip(names(fit$effects))
  }
  fit
}

.assemble_df <- function(Y, T_vec, X_no_int, U = NULL) {
  ## Build a data.frame with one column per X-variable + Y + T_ (+ U).
  ## Using as.data.frame on the matrix avoids the X_no_int.X1 prefix problem.
  X_df <- as.data.frame(X_no_int, check.names = FALSE)
  df <- data.frame(Y = Y, T_ = T_vec, check.names = FALSE)
  if (ncol(X_df) > 0L) df <- cbind(df, X_df)
  if (!is.null(U)) df$U <- U
  df
}

fit_augmented_probit <- function(Y, T_vec, X_design, U) {
  X_no_int <- .make_X_no_int(X_design)
  df <- .assemble_df(Y, T_vec, X_no_int, U)
  ## v0.7.7: route through .safe_glm_fit so non-syntactic X column names
  ## (factor(year)2002, poly(x,2)1, I(x^2), a:b, ...) survive formula
  ## parsing and stay matchable downstream by their original names.
  .safe_glm_fit("Y", c("T_", colnames(X_no_int), "U"), df,
                stats::binomial("probit"))
}

fit_naive_probit <- function(Y, T_vec, X_design) {
  X_no_int <- .make_X_no_int(X_design)
  df <- .assemble_df(Y, T_vec, X_no_int)
  .safe_glm_fit("Y", c("T_", colnames(X_no_int)), df,
                stats::binomial("probit"))
}

ape_continuous <- function(beta_T, gamma, delta, T_vec, X_design, U) {
  eta <- as.numeric(beta_T * T_vec + X_design %*% gamma + delta * U)
  mean(beta_T * dnorm(eta))
}

ape_continuous_naive <- function(beta_T, gamma, T_vec, X_design) {
  eta <- as.numeric(beta_T * T_vec + X_design %*% gamma)
  mean(beta_T * dnorm(eta))
}

## Binary-T APE (discrete change on the probability scale):
##   theta = mean( Phi(beta_T + X'gamma + delta*U) - Phi(X'gamma + delta*U) )
ape_binary <- function(beta_T, gamma, delta, T_vec, X_design, U) {
  ## T_vec accepted for symmetric API; not used in the formula.
  base <- as.numeric(X_design %*% gamma + delta * U)
  mean(pnorm(beta_T + base) - pnorm(base))
}

ape_binary_naive <- function(beta_T, gamma, T_vec, X_design) {
  base <- as.numeric(X_design %*% gamma)
  mean(pnorm(beta_T + base) - pnorm(base))
}

## Auto-detection helper.
.is_binary_T <- function(T_vec) {
  u <- unique(T_vec[!is.na(T_vec)])
  length(u) == 2L && all(u %in% c(0, 1))
}

## ============================================================================
## §10 — delta-method SE for continuous-T APE
## ============================================================================

## ---------------------------------------------------------------------------
## v0.9.3: full delta-method variance (population target).
##
## Up to 0.9.2 every analytic standard error was the delta method over the
## probit coefficients alone, with the sample's regressors (and, at a
## sensitivity coordinate, the residual treatment variance w^2) held fixed.
## That is the sampling error of the effect averaged over THIS sample's
## regressors. For the population APE two more sources enter: the estimated
## w^2 (continuous treatment, at a coordinate with R2_T R2_Y > 0) and the
## empirical average over the regressors. With IF_i the influence value of
## the probit coefficients,
##   continuous T:  IF_theta,i = D' IF_i + D_v (xi_i^2 - w^2) + D_M (phi_i - M)
##   binary T    :  IF_theta,i = G' IF_i + (Delta_i - theta)
## and Var(theta_hat) = Var(IF_theta,i) / n.
## The coefficient part keeps the user's `vcov_fun`: the reported variance is
##   g' V g + Var(e_i) / n + 2 Cov(g' IF_i, e_i) / n,
## e_i the added terms, IF_i from the model-based bread. With an HC0
## covariance this is the sample variance of the summed influence values.
## The added terms treat observations as independent; with clustered data
## use the bootstrap.
##
## Both standard errors are returned (`se_coef`, `se_full`). `se` is the full
## one unless options(apesens.se = "coefficient"); for binary treatments
## options(apesens.se_binary = ...) overrides that choice.
## ---------------------------------------------------------------------------
.se_type <- function(binary = FALSE) {
  v <- getOption("apesens.se", "full")
  if (isTRUE(binary)) v <- getOption("apesens.se_binary", v)
  if (!is.character(v) || length(v) != 1L ||
      !(v %in% c("full", "coefficient"))) {
    stop("options(apesens.se) and options(apesens.se_binary) must be ",
         "\"full\" or \"coefficient\".")
  }
  v
}

## n x p matrix of influence values of the coefficients of a probit glm:
## row i is n V s_i, with s_i the score of observation i and V the
## model-based covariance (inverse information). NULL when not available.
.probit_if <- function(fit) {
  if (!inherits(fit, "glm") || !identical(fit$family$link, "probit")) {
    return(NULL)
  }
  X <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  y <- fit$y
  eta <- fit$linear.predictors
  if (is.null(X) || is.null(y) || is.null(eta) || nrow(X) != length(y)) {
    return(NULL)
  }
  Vm <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  if (is.null(Vm) || !all(colnames(X) %in% colnames(Vm))) return(NULL)
  eta <- as.numeric(eta)
  y <- as.numeric(y)
  p <- pmin(pmax(stats::pnorm(eta), 1e-12), 1 - 1e-12)
  sw <- (y - p) * stats::dnorm(eta) / (p * (1 - p))
  out <- length(y) * ((X * sw) %*% Vm[colnames(X), colnames(X), drop = FALSE])
  colnames(out) <- colnames(X)
  out
}

## After 1.1.0: cluster-robust covariance of the coefficients of a probit glm,
##   V = B (sum_g s_g s_g') B * G / (G - 1),
## with B the model-based covariance, s_g the score summed over the rows of
## cluster g and G the number of clusters. This is the convention of the
## fixed-correlation fits for a binary treatment (.fit_biprobit_fixed_r) and
## the default of sandwich::vcovCL() for a glm. `cluster` has one entry per
## row of the fit, in the order of its rows. Returned in the layout of
## stats::vcov(fit).
.vcov_probit_cluster <- function(fit, cluster) {
  if (!inherits(fit, "glm") || !identical(fit$family$link, "probit")) {
    stop("Cluster-robust standard errors from `cluster` need a probit glm.",
         call. = FALSE)
  }
  X <- stats::model.matrix(fit)
  eta <- as.numeric(fit$linear.predictors)
  y <- fit$y
  if (is.null(y)) {                       # a fit stored with y = FALSE
    y <- fit$fitted.values + fit$residuals * fit$family$mu.eta(eta)
  }
  y <- as.numeric(y)
  if (length(y) != nrow(X) || length(eta) != nrow(X) ||
      length(cluster) != nrow(X)) {
    stop("`cluster` must have one entry per observation used in the fit ",
         "(n = ", nrow(X), "); got length ", length(cluster), ".",
         call. = FALSE)
  }
  id <- .check_cluster_ids(cluster)
  G <- length(unique(id))
  if (G < 2L) {
    stop("`cluster` holds one cluster only; cluster-robust standard errors ",
         "need at least two.", call. = FALSE)
  }
  B0 <- stats::vcov(fit)
  ok <- !is.na(stats::coef(fit))
  B <- if (nrow(B0) == length(ok)) B0[ok, ok, drop = FALSE] else B0
  p <- pmin(pmax(stats::pnorm(eta), 1e-12), 1 - 1e-12)
  sw <- (y - p) * stats::dnorm(eta) / (p * (1 - p))
  S <- rowsum(X[, ok, drop = FALSE] * sw, id, reorder = FALSE)
  V <- B %*% crossprod(S) %*% B * (G / (G - 1))
  if (nrow(B0) == length(ok) && !all(ok)) {
    out <- B0
    out[] <- NA_real_
    out[ok, ok] <- V
    return(out)
  }
  dimnames(V) <- dimnames(B)
  V
}
## The covariance function that `cluster` stands for when no `vcov_fun` is
## given.
.cluster_vcov_fun <- function(cluster) {
  force(cluster)
  function(f) .vcov_probit_cluster(f, cluster)
}

## Standard error from the coefficient part (var_coef = g' V g), the
## projected coefficient influence d_i = g' IF_i and the added terms e_i.
.full_se <- function(var_coef, d, e) {
  n <- length(e)
  if (length(d) != n || n < 2L || anyNA(d) || anyNA(e)) return(NA_real_)
  v <- var_coef + stats::var(e) / n + 2 * stats::cov(d, e) / n
  if (!is.finite(v)) return(NA_real_)
  sqrt(max(v, 0))
}

ape_delta_method_se <- function(fit, T_vec, X_design, U = NULL,
                                 T_name = "T_", U_name = "U",
                                 vcov_fun = stats::vcov,
                                 treatment_type = c("auto", "continuous",
                                                     "binary")) {
  ## Delta-method SE for the APE.
  ##
  ## `treatment_type = "auto"` detects binary T from the data (exactly two
  ## unique values both in {0, 1}). Override with "continuous" or "binary".
  ##
  ## For continuous T:  theta = mean( beta_T * phi(eta) )
  ## For binary T:      theta = mean( Phi(beta_T + base) - Phi(base) )
  ##   where eta = beta_T*T + X'gamma + delta*U
  ##         base = X'gamma + delta*U
  ##
  ## `vcov_fun(fit)` returns the covariance matrix of the coefficient vector.
  ## Pass `sandwich::vcovHC` for HC1/HC3, `sandwich::vcovCL` for cluster.
  treatment_type <- match.arg(treatment_type)
  if (treatment_type == "auto") {
    treatment_type <- if (.is_binary_T(T_vec)) "binary" else "continuous"
  }

  cf <- coef(fit)
  bT <- cf[[T_name]]
  is_T <- names(cf) == T_name
  is_U <- if (!is.null(U)) names(cf) == U_name else rep(FALSE, length(cf))
  gamma_idx <- which(!is_T & !is_U)
  gamma_names <- names(cf)[gamma_idx]
  gamma <- cf[gamma_idx]
  ## After 0.9.3: a design without a column of the fit (most often the
  ## intercept column) stopped here with "subscript out of bounds".
  ix_gamma <- match(gamma_names, colnames(X_design))
  if (anyNA(ix_gamma)) {
    stop("`X_design` has no column named ",
         paste(sQuote(gamma_names[is.na(ix_gamma)]), collapse = ", "),
         ". It must hold every regressor of the fit except the treatment, ",
         "with column names, including the intercept column ",
         "\"(Intercept)\": e.g. cbind(`(Intercept)` = 1, x1 = x1), or ",
         "model.matrix(fit) without the treatment column.", call. = FALSE)
  }
  X_for_gamma <- X_design[, ix_gamma, drop = FALSE]
  if (!is.null(U)) {
    delta <- cf[[U_name]]
    base  <- as.numeric(X_for_gamma %*% gamma + delta * U)
  } else {
    delta <- NA_real_
    base  <- as.numeric(X_for_gamma %*% gamma)
  }

  g <- numeric(length(cf))
  names(g) <- names(cf)

  if (treatment_type == "continuous") {
    eta <- bT * T_vec + base
    phi_eta <- dnorm(eta)
    neg_eta_phi <- -eta * phi_eta  ## phi'(eta) = -eta phi(eta)

    ape <- mean(bT * phi_eta)

    g[T_name] <- mean(phi_eta + bT * neg_eta_phi * T_vec)
    for (gn in gamma_names) {
      xj <- X_for_gamma[, gn]
      g[gn] <- mean(bT * neg_eta_phi * xj)
    }
    if (!is.null(U)) g[U_name] <- mean(bT * neg_eta_phi * U)

    eta_out <- eta
    eta_1_out <- NULL
    eta_0_out <- NULL
  } else {
    ## Binary T: discrete change Phi(beta_T + base) - Phi(base)
    eta_1 <- bT + base
    eta_0 <- base
    phi_1 <- dnorm(eta_1)
    phi_0 <- dnorm(eta_0)

    ape <- mean(pnorm(eta_1) - pnorm(eta_0))

    g[T_name] <- mean(phi_1)
    for (gn in gamma_names) {
      xj <- X_for_gamma[, gn]
      g[gn] <- mean((phi_1 - phi_0) * xj)
    }
    if (!is.null(U)) g[U_name] <- mean((phi_1 - phi_0) * U)

    eta_out <- NULL
    eta_1_out <- eta_1
    eta_0_out <- eta_0
  }

  V <- vcov_fun(fit)
  var_ape <- as.numeric(t(g) %*% V %*% g)
  se_coef <- sqrt(var_ape)
  ## v0.9.3: full variance for the population APE (see .se_type). Not for an
  ## augmented fit (U supplied): that standard error is conditional on the
  ## constructed U by design.
  se_full <- NA_real_
  if (is.null(U)) {
    IFm <- .probit_if(fit)
    if (!is.null(IFm) && nrow(IFm) == length(T_vec) &&
        all(names(g) %in% colnames(IFm))) {
      d_i <- as.numeric(IFm[, names(g), drop = FALSE] %*% g)
      e_i <- if (treatment_type == "continuous") {
        bT * (phi_eta - mean(phi_eta))
      } else {
        (pnorm(eta_1) - pnorm(eta_0)) - ape
      }
      se_full <- .full_se(var_ape, d_i, e_i)
    }
  }
  use_full <- is.finite(se_full) &&
    identical(.se_type(binary = treatment_type == "binary"), "full")
  se <- if (use_full) se_full else se_coef
  list(ape = ape, se = se, t = ape / se,
       se_coef = se_coef, se_full = se_full,
       beta_T = bT, gamma = gamma, delta = delta,
       eta = eta_out, eta_1 = eta_1_out, eta_0 = eta_0_out,
       treatment_type = treatment_type)
}

## ============================================================================
## §7.1 — achieved sensitivity parameters
## ============================================================================

achieved_r2 <- function(fit, T_vec, X_design, U) {
  cf <- coef(fit)
  delta_aug <- cf[["U"]]
  TX_design <- cbind(X_design, T_vec)
  var_T_X    <- var(.residualize(T_vec, X_design))
  var_T_XU   <- var(.residualize(T_vec, cbind(X_design, U)))
  var_U_TX   <- var(.residualize(U, TX_design))
  list(
    r2_T_ach = 1 - var_T_XU / var_T_X,
    r2_Y_ach = (delta_aug^2 * var_U_TX) /
               (delta_aug^2 * var_U_TX + 1),
    delta_aug = delta_aug
  )
}

## ============================================================================
## §7.2 + §9 — single grid point evaluation, with optional root-find on b
## ============================================================================

.eval_at_b <- function(b, basis, a, s_T, s_Y, Y, T_vec, X_design) {
  ## Lean: returns just achieved R^2_Y. Used inside the root-finder.
  ## Returns NA if the augmented probit fails to converge or errors out.
  U <- construct_U(basis, a, b, s_T, s_Y)
  fit <- tryCatch(
    suppressWarnings(fit_augmented_probit(Y, T_vec, X_design, U)),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$converged)) return(NA_real_)
  ar <- achieved_r2(fit, T_vec, X_design, U)
  if (!is.finite(ar$r2_Y_ach)) return(NA_real_)
  ar$r2_Y_ach
}

solve_target_b <- function(basis, a, b_star_achieved, s_T, s_Y,
                           Y, T_vec, X_design,
                           b_lower = 1e-4,
                           b_upper_probes = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                                              0.6, 0.7, 0.8, 0.85),
                           tol = 1e-3) {
  ## Root-find b such that achieved R^2_Y == b_star_achieved.
  ## Probit fits become quasi-separated for b near 1, so we probe upward to
  ## find the largest feasible b that brackets the target.
  if (b_star_achieved <= 0) return(0)

  f_lo <- .eval_at_b(b_lower, basis, a, s_T, s_Y, Y, T_vec, X_design) -
          b_star_achieved
  if (is.na(f_lo)) return(NA_real_)
  ## If f_lo > 0 the target is below the achievable minimum — unlikely.
  if (f_lo > 0) return(NA_real_)

  ## Probe upward; find the lowest b such that achieved >= b_star.
  b_hi <- NA_real_
  for (b_try in b_upper_probes) {
    val <- .eval_at_b(b_try, basis, a, s_T, s_Y, Y, T_vec, X_design)
    if (is.na(val)) {
      ## Probit broke at this b — assume infeasibility from here up.
      break
    }
    if (val >= b_star_achieved) {
      b_hi <- b_try
      break
    }
  }
  if (is.na(b_hi)) return(NA_real_)

  obj <- function(b) .eval_at_b(b, basis, a, s_T, s_Y, Y, T_vec, X_design) -
                     b_star_achieved
  out <- tryCatch(
    uniroot(obj, lower = b_lower, upper = b_hi, tol = tol,
            extendInt = "no")$root,
    error = function(e) NA_real_
  )
  out
}

eval_grid_point <- function(basis, a, b, s_T, s_Y,
                            Y, T_vec, X_design,
                            vcov_fun = stats::vcov) {
  U <- construct_U(basis, a, b, s_T, s_Y)
  fit <- suppressWarnings(fit_augmented_probit(Y, T_vec, X_design, U))
  ape_info <- ape_delta_method_se(fit, T_vec, X_design, U,
                                   vcov_fun = vcov_fun)
  r2 <- achieved_r2(fit, T_vec, X_design, U)
  list(
    a = a, b = b, s_T = s_T, s_Y = s_Y,
    ape = ape_info$ape, se = ape_info$se, t = ape_info$t,
    delta_aug = r2$delta_aug,
    r2_T_ach = r2$r2_T_ach, r2_Y_ach = r2$r2_Y_ach,
    converged = fit$converged
  )
}

## ============================================================================
## Internal: evaluate one (a, b_star, s_T, s_Y) query
## ============================================================================
##
## Returns a 1-row data.frame with columns:
##   a, b_star, b_target, s_T, s_Y, ape, se, t, delta_aug,
##   r2_T_ach, r2_Y_ach, converged
## Used by sensitivity_sweep(), benchmark_sensitivity(),
## benchmark_structural_range(), breakdown_k(), apesens_rv(), and
## apesens_aggregate().
##
## Two engines (v0.8.0):
##
##   "closed_form" (default for continuous T) — evaluates the implied APE
##     analytically from the naive fit, with no synthetic-U construction,
##     no augmented refit and no root-finding. Under the procedure's own
##     maintained assumptions (scalar U orthogonal to X in sample, U
##     conditionally Gaussian given (T, X) — exactly the conditions under
##     which the constructed U is asymptotically equivalent to a real
##     confounder), the pseudo-true map between the naive and full probit
##     coefficients is
##         psi_naive = (psi_full + gamma_U * b) / sigma_c,
##     which inverts at any (R2_T, R2_Y, s_T, s_Y):
##         b_T      = s_T sqrt(R2_T) / sd(T | X)
##         gamma_U  = s_Y sqrt( R2_Y / ((1 - R2_Y)(1 - R2_T)) )
##         sigma_c  = sqrt(1 + gamma_U^2 (1 - R2_T))
##         beta_full = sigma_c * beta_T_naive - gamma_U * b_T,
##     and the Gaussian smoothing identity
##         E[ phi(c + gamma_U U) | T, X ] = phi(eta_naive) / sigma_c
##     collapses the implied APE to
##         theta = (beta_full / sigma_c) * mean( phi(eta_hat_naive) ).
##     Verified to match the construction-based evaluation to within its
##     Monte Carlo tolerance, at ~100x the speed, and to be exactly
##     scale-invariant.
##
##   "construction" — the original synthetic-confounder construction +
##     augmented probit + achieved-R2 root-finder. Retained as a
##     cross-check (agreement between the engines is itself a diagnostic
##     of the conditional-Gaussianity assumption) and as the only engine
##     for binary T, where the pseudo-true map is not available in closed
##     form. Binary T silently falls back to this engine.

.eval_one_query_closed_form <- function(a, b_star, s_T, s_Y,
                                        Y, T_vec, X_design,
                                        naive_fit,
                                        vcov_fun = stats::vcov,
                                        clamp = 0.999) {
  cf <- coef(naive_fit)
  bT_naive <- cf[["T_"]]
  eta_naive <- as.numeric(predict(naive_fit, type = "link"))
  xi_T <- .residualize(T_vec, X_design)
  w <- stats::sd(xi_T)

  ## `clamp` guards the divisions below against a coordinate at or above one.
  ## Stipulated grids keep the historical 0.999. An exact structural solution
  ## (v0.9.3) is evaluated at its own coordinate, which can lie above 0.999,
  ## so those callers pass a clamp just below one.
  a_c <- min(max(a, 0), clamp)
  b_c <- min(max(b_star, 0), clamp)
  gamma_U <- if (b_c <= 0) 0 else
    s_Y * sqrt(b_c / ((1 - b_c) * (1 - a_c)))
  b_T <- if (a_c <= 0) 0 else s_T * sqrt(a_c) / w
  sigma_c <- sqrt(1 + gamma_U^2 * (1 - a_c))
  beta_full <- sigma_c * bT_naive - gamma_U * b_T

  phi_eta <- dnorm(eta_naive)
  m_phi <- mean(phi_eta)
  scale_f <- beta_full / sigma_c
  ape <- scale_f * m_phi

  ## Delta-method SE over the naive coefficients (conditional on the
  ## stipulated sensitivity coordinate, mirroring the construction
  ## engine's conditional-on-U semantics):
  ##   d theta / d beta_T = m_phi + scale_f * mean(phi'(eta) T)
  ##   d theta / d gamma_j =        scale_f * mean(phi'(eta) X_j)
  ## with phi'(eta) = -eta phi(eta).
  g <- numeric(length(cf))
  names(g) <- names(cf)
  neg_eta_phi <- -eta_naive * phi_eta
  g[["T_"]] <- m_phi + scale_f * mean(neg_eta_phi * T_vec)
  for (nm in setdiff(names(cf), "T_")) {
    g[[nm]] <- scale_f * mean(neg_eta_phi * X_design[, nm])
  }
  V <- vcov_fun(naive_fit)
  var_ape <- as.numeric(t(g) %*% V %*% g)
  se_coef <- sqrt(max(0, var_ape))

  ## v0.9.3: full delta method for the population APE at this coordinate.
  ##   theta = (beta_T - kappa / w) M,  kappa / w = gamma_U b_T / sigma_c,
  ##   IF_i  = g' IF_coef,i + (kappa M / (2 w^3)) (xi_i^2 - w^2)
  ##           + (beta_T - kappa / w) (phi_i - M).
  se_full <- NA_real_
  IFm <- .probit_if(naive_fit)
  if (!is.null(IFm) && nrow(IFm) == length(T_vec) &&
      all(names(g) %in% colnames(IFm))) {
    kappa_w <- gamma_U * b_T / sigma_c
    d_i <- as.numeric(IFm[, names(g), drop = FALSE] %*% g)
    e_i <- (kappa_w * m_phi / (2 * w^2)) * (xi_T^2 - w^2) +
      scale_f * (phi_eta - m_phi)
    se_full <- .full_se(var_ape, d_i, e_i)
  }
  se <- if (is.finite(se_full) && identical(.se_type(), "full")) se_full
        else se_coef

  data.frame(
    a = a, b_star = b_star, b_target = NA_real_,
    s_T = s_T, s_Y = s_Y,
    ape = ape, se = se, t = if (se > 0) ape / se else NA_real_,
    delta_aug = gamma_U,
    r2_T_ach = a, r2_Y_ach = b_star,
    converged = TRUE,
    se_coef = se_coef, se_full = se_full
  )
}

.eval_one_query <- function(basis, a, b_star, s_T, s_Y,
                            Y, T_vec, X_design,
                            vcov_fun = stats::vcov,
                            engine = c("closed_form", "construction"),
                            naive_fit = NULL,
                            clamp = 0.999) {
  engine <- match.arg(engine)
  ## Binary T (v0.9.0): the fixed-correlation bivariate probit is the exact
  ## evaluator at the coordinate. engine = "construction" remains available as
  ## an explicit cross-check, but it over-corrects (Cor(U, U_true) ~ 0.44).
  if (engine == "closed_form" && .is_binary_T(T_vec)) {
    return(.eval_one_query_binary(a, b_star, s_T, s_Y, Y, T_vec, X_design))
  }
  ## Closed form requires the naive fit and a continuous treatment; in all
  ## other cases fall back to the construction engine.
  if (engine == "closed_form" && !is.null(naive_fit) &&
      !.is_binary_T(T_vec)) {
    return(.eval_one_query_closed_form(a, b_star, s_T, s_Y,
                                       Y, T_vec, X_design,
                                       naive_fit = naive_fit,
                                       vcov_fun = vcov_fun,
                                       clamp = clamp))
  }
  if (b_star <= 0) {
    b_target <- 0
  } else {
    b_target <- solve_target_b(basis, a, b_star, s_T, s_Y,
                               Y, T_vec, X_design)
  }
  if (is.na(b_target)) {
    return(data.frame(
      a = a, b_star = b_star, b_target = NA_real_,
      s_T = s_T, s_Y = s_Y,
      ape = NA_real_, se = NA_real_, t = NA_real_,
      delta_aug = NA_real_,
      r2_T_ach = NA_real_, r2_Y_ach = NA_real_,
      converged = NA,
      se_coef = NA_real_, se_full = NA_real_
    ))
  }
  res <- eval_grid_point(basis, a, b_target, s_T, s_Y,
                          Y, T_vec, X_design,
                          vcov_fun = vcov_fun)
  data.frame(
    a = a, b_star = b_star, b_target = b_target,
    s_T = s_T, s_Y = s_Y,
    ape = res$ape, se = res$se, t = res$t,
    delta_aug = res$delta_aug,
    r2_T_ach = res$r2_T_ach, r2_Y_ach = res$r2_Y_ach,
    converged = res$converged,
    ## construction engine: conditional on the constructed U by design
    se_coef = res$se, se_full = NA_real_
  )
}

## ============================================================================
## §9 — top-level driver: grid in *achieved* (r_T, r_Y) space
## ============================================================================

sensitivity_sweep <- function(Y, T_vec, X_design,
                              naive_fit,
                              r2_T_grid,
                              r2_Y_ach_grid,
                              signs = list(c( 1L,  1L),
                                           c( 1L, -1L),
                                           c(-1L,  1L),
                                           c(-1L, -1L)),
                              seed = 1L,
                              vcov_fun = stats::vcov,
                              engine = c("closed_form", "construction"),
                              verbose = FALSE) {
  engine <- match.arg(engine)
  Y_tilde_star <- pseudo_latent_outcome(naive_fit, Y)
  basis <- build_orthogonal_basis(Y_tilde_star, T_vec, X_design, seed = seed)
  rows <- list()
  k <- 0L
  for (a in r2_T_grid) {
    for (b_star in r2_Y_ach_grid) {
      for (sg in signs) {
        k <- k + 1L
        rows[[k]] <- .eval_one_query(basis, a, b_star, sg[[1L]], sg[[2L]],
                                      Y, T_vec, X_design,
                                      vcov_fun = vcov_fun,
                                      engine = engine,
                                      naive_fit = naive_fit)
        if (verbose) {
          message(sprintf("  a=%.3f b_star=%.3f s=(%+d,%+d) ape=%s",
                          a, b_star, sg[[1L]], sg[[2L]],
                          format(rows[[k]]$ape, digits = 4)))
        }
      }
    }
  }
  do.call(rbind, rows)
}

## ============================================================================
## §12.5 — sensemakr-style benchmark queries
##
## Given a benchmark covariate X_j, evaluate the implied APE at confounder
## strengths k * (R^2_T_bench(j), R^2_Y_bench(j)) for several k. This answers
## "a confounder as strong (or k times as strong) as X_j gives adjusted APE x".
##
## Inputs:
##   benchmark_table: from benchmark_covariates(); or NULL to compute.
##   benchmarks:      character vector of covariate names to use as anchors;
##                    default = every row of benchmark_table.
##   k:               vector of strength multipliers, applied to partial R^2
##                    on BOTH legs (treatment & outcome). Default 1, 2, 3.
##                    For asymmetric multipliers pass list(c(kT, kY), ...).
##   cap_r2:          upper bound on k * R^2_bench; values above are capped
##                    and flagged in the output.
## ============================================================================

## After 1.0.2: the rows of benchmark_covariates() for the benchmarks asked
## for (every covariate when NULL). The table used to be computed for every
## covariate, each with its own refit, and again in every bootstrap resample.
## A name that is not a column falls back to the full table, so that the
## caller's own message on an unknown benchmark is unchanged.
.benchmark_table_for <- function(benchmarks, Y, T_vec, X_design, vcov_fun) {
  if (!is.null(benchmarks) &&
      !all(benchmarks %in% colnames(X_design)[-1L])) benchmarks <- NULL
  benchmark_covariates(Y, T_vec, X_design, X_names = unique(benchmarks),
                       vcov_fun = vcov_fun)
}

benchmark_sensitivity <- function(Y, T_vec, X_design, naive_fit,
                                  benchmark_table = NULL,
                                  benchmarks = NULL,
                                  k = c(1, 2, 3),
                                  signs = list(c( 1L,  1L),
                                               c( 1L, -1L),
                                               c(-1L,  1L),
                                               c(-1L, -1L)),
                                  seed = 1L,
                                  cap_r2 = 0.95,
                                  vcov_fun = stats::vcov,
                                  engine = c("closed_form", "construction"),
                                  verbose = FALSE) {
  engine <- match.arg(engine)
  if (is.null(benchmark_table)) {
    benchmark_table <- .benchmark_table_for(benchmarks, Y, T_vec, X_design,
                                            vcov_fun)
  }
  if (is.null(benchmarks)) benchmarks <- as.character(benchmark_table$covariate)

  ## Normalize k: a list of c(kT, kY) pairs.
  if (is.numeric(k)) k <- lapply(k, function(kv) c(kv, kv))
  ## (allow list input too, where each element is c(kT, kY))

  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_vec, X_design, seed = seed)

  rows <- list()
  idx <- 0L
  for (bn in benchmarks) {
    bt_row <- benchmark_table[benchmark_table$covariate == bn, , drop = FALSE]
    if (nrow(bt_row) != 1L) {
      stop("Benchmark covariate '", bn, "' not found in benchmark_table.")
    }
    r2_T_b <- bt_row$r2_T_bench
    r2_Y_b <- bt_row$r2_Y_bench
    for (kv in k) {
      kT <- kv[[1L]]; kY <- kv[[2L]]
      a_raw      <- kT * r2_T_b
      b_star_raw <- kY * r2_Y_b
      a_capped      <- min(a_raw, cap_r2)
      b_star_capped <- min(b_star_raw, cap_r2)
      capped <- (a_raw > cap_r2) || (b_star_raw > cap_r2)
      ## After 1.0.0: when k times a partial R2 of the benchmark reaches one,
      ## no omitted variable has that strength (both scaled partial R2s must
      ## be strictly below one). The row is kept, flagged as capped, without
      ## a value; it used to show the value at cap_r2. A product between
      ## cap_r2 and one is evaluated at cap_r2 and flagged, as before.
      inadmissible <- isTRUE(a_raw >= 1) || isTRUE(b_star_raw >= 1)
      for (sg in signs) {
        idx <- idx + 1L
        res <- .eval_one_query(basis, a_capped, b_star_capped,
                                sg[[1L]], sg[[2L]],
                                Y, T_vec, X_design,
                                vcov_fun = vcov_fun,
                                engine = engine,
                                naive_fit = naive_fit)
        if (inadmissible) {
          for (cl in intersect(c("ape", "se", "t", "delta_aug", "se_coef",
                                 "se_full"), names(res))) {
            res[[cl]] <- NA_real_
          }
        }
        rows[[idx]] <- cbind(
          data.frame(
            benchmark = bn,
            kT = kT, kY = kY, k_label = if (kT == kY) as.character(kT) else
                                          sprintf("(%.2f,%.2f)", kT, kY),
            capped = capped,
            r2_T_bench = r2_T_b,
            r2_Y_bench = r2_Y_b,
            stringsAsFactors = FALSE
          ),
          res
        )
        if (verbose) {
          message(sprintf("  %s @ k=(%.2f,%.2f) s=(%+d,%+d) ape=%s",
                          bn, kT, kY, sg[[1L]], sg[[2L]],
                          format(res$ape, digits = 4)))
        }
      }
    }
  }
  do.call(rbind, rows)
}

## ============================================================================
## §12.9 — STRUCTURAL benchmark via iterative fixed point  [EXPERIMENTAL]
##
## **Known instability.** Empirically this iteration diverges
## when the structural-equivalent b_star approaches a region where the
## constructed U becomes near-collinear with X in the augmented model.
## Each iteration over-strengthens U because the augmented gamma_hat_X
## inflates spuriously under that near-collinearity, which inflates the
## next b target, etc.
##
## Kept here for reference / future investigation. **For structural-identity
## queries, use `implied_structural_identity_targets()` (§12.10) plus a
## direct sensitivity_sweep at those targets — that path works and is
## algebraically transparent under the X ⊥ U + linear-additive + sole-
## confounder assumptions.**
## ============================================================================

benchmark_structural <- function(Y, T_vec, X_design, naive_fit,
                                 benchmarks = NULL,
                                 benchmark_table = NULL,
                                 k = c(1, 2, 3),
                                 signs = list(c( 1L,  1L),
                                              c( 1L, -1L),
                                              c(-1L,  1L),
                                              c(-1L, -1L)),
                                 seed = 1L,
                                 max_iter = 25,
                                 tol = 1e-4,
                                 cap_r2 = 0.95,
                                 vcov_fun = stats::vcov,
                                 verbose = FALSE) {
  ## v0.8.1: formally deprecated. The iterative fixed point is
  ## underdetermined and can diverge (see the design note above); the
  ## closed-form structural-identity path supersedes it.
  .Deprecated("implied_structural_identity_targets",
              msg = paste0(
    "benchmark_structural() is deprecated and will be removed in a ",
    "future release: its iterative target search can diverge (see ",
    "?benchmark_structural_range_mc, section 'Experimental'). Use ",
    "implied_structural_identity_targets() + sensitivity_sweep(), or ",
    "the apesens(mode = \"structural_range\") wrapper, instead."))
  if (is.null(benchmark_table)) {
    benchmark_table <- benchmark_covariates(Y, T_vec, X_design,
                                             vcov_fun = vcov_fun)
  }
  if (is.null(benchmarks)) benchmarks <- as.character(benchmark_table$covariate)
  if (is.numeric(k)) k <- lapply(k, function(kv) c(kv, kv))

  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_vec, X_design, seed = seed)

  rows <- list()
  idx <- 0L
  for (bn in benchmarks) {
    bt_row <- benchmark_table[benchmark_table$covariate == bn, , drop = FALSE]
    if (nrow(bt_row) != 1L) {
      stop("Benchmark '", bn, "' not found in benchmark_table.")
    }
    xj_col <- X_design[, bn]
    X_minus_j_design <- X_design[, setdiff(colnames(X_design), bn),
                                 drop = FALSE]
    if (ncol(X_minus_j_design) < 1L) {
      X_minus_j_design <- matrix(1, nrow = length(Y), ncol = 1,
                                  dimnames = list(NULL, "(Intercept)"))
    }

    for (kv in k) {
      kT <- kv[[1L]]; kY <- kv[[2L]]
      for (sg in signs) {
        idx <- idx + 1L
        s_T <- sg[[1L]]; s_Y <- sg[[2L]]

        ## Warm start at the observable-strength targets
        a <- min(kT * bt_row$r2_T_bench, cap_r2)
        b <- min(kY * bt_row$r2_Y_bench, cap_r2)
        converged_flag <- FALSE
        n_iter_used <- 0L

        for (iter in seq_len(max_iter)) {
          n_iter_used <- iter
          U_c <- construct_U(basis, a, b, s_T, s_Y)
          fit_aug <- tryCatch(
            suppressWarnings(fit_augmented_probit(Y, T_vec, X_design, U_c)),
            error = function(e) NULL
          )
          if (is.null(fit_aug) || !isTRUE(fit_aug$converged)) break
          gamma_X_aug <- coef(fit_aug)[[bn]]

          ## R^2_T(X_j | X_{-j}, U) — partial R^2 of T on X_j given other Xs and U
          X_minus_j_U <- cbind(X_minus_j_design, U = U_c)
          X_all_U     <- cbind(X_design, U = U_c)
          varT_minus_X <- var(.residualize(T_vec, X_minus_j_U))
          varT_all     <- var(.residualize(T_vec, X_all_U))
          r2_T_X_aug   <- 1 - varT_all / varT_minus_X

          ## R^2_Y(X_j | T, X_{-j}, U) — latent-scale, via gamma_X_aug
          TX_minus_j_U <- cbind(X_minus_j_design, T = T_vec, U = U_c)
          var_X_TXmU <- var(.residualize(xj_col, TX_minus_j_U))
          r2_Y_X_aug <- (gamma_X_aug^2 * var_X_TXmU) /
                        (gamma_X_aug^2 * var_X_TXmU + 1)

          a_new <- min(kT * r2_T_X_aug, cap_r2)
          b_new <- min(kY * r2_Y_X_aug, cap_r2)

          if (verbose) {
            message(sprintf("  %s k=(%.2f,%.2f) s=(%+d,%+d) iter=%d (a,b)=(%.4f,%.4f) -> X_aug R2s=(%.4f,%.4f) -> next=(%.4f,%.4f)",
                            bn, kT, kY, s_T, s_Y, iter, a, b,
                            r2_T_X_aug, r2_Y_X_aug, a_new, b_new))
          }
          if (abs(a_new - a) < tol && abs(b_new - b) < tol) {
            converged_flag <- TRUE
            a <- a_new; b <- b_new
            break
          }
          a <- a_new; b <- b_new
        }

        cap_active <- (a >= cap_r2 - 1e-9) || (b >= cap_r2 - 1e-9)

        res <- .eval_one_query(basis, a, b, s_T, s_Y,
                                Y, T_vec, X_design, vcov_fun = vcov_fun)
        rows[[idx]] <- cbind(
          data.frame(
            benchmark = bn,
            kT = kT, kY = kY,
            k_label = if (kT == kY) as.character(kT) else
                      sprintf("(%.2f,%.2f)", kT, kY),
            iter_converged = converged_flag,
            n_iter = n_iter_used,
            cap_active = cap_active,
            stringsAsFactors = FALSE
          ),
          res[, !(names(res) %in% c("s_T", "s_Y")), drop = FALSE],
          data.frame(s_T = res$s_T, s_Y = res$s_Y)
        )
      }
    }
  }
  do.call(rbind, rows)
}

## ============================================================================
## §12.10 — Analytical structural-equivalence targets
##
## Under the assumptions
##   (i)   X_j ⊥ U (independence),
##   (ii)  U is the only omitted variable,
##   (iii) linear-additive index in the latent equation,
## the naive probit's gamma_hat_X relates to the structural gamma by
##
##   gamma_hat_X = gamma / sqrt((pi^2 + 1) * (gamma^2 + pi^2 + 1)),
##
## where pi is the loading of X_j (or equivalently U, under structural
## identity) on T. pi is identified by an OLS regression of T on X_j
## (unbiased under X_j ⊥ U). Solving for gamma yields a single numeric
## root in (0, gamma_max). Given gamma and pi, the *structural* partial
## R^2 of a hypothetical U identical-to-X_j is
##
##   R^2_T = pi^2 / (pi^2 + 1),
##   R^2_Y = gamma^2 / (gamma^2 + pi^2 + 1).
##
## Querying the procedure at these (R^2_T, R^2_Y) recovers the true APE in
## the structural-identity case to MC tolerance.
##
## **Scope statement (important).** This is the answer to a *conditional*
## question: "If a confounder structurally identical to X_j existed under
## assumptions (i)-(iii), what would the APE be?" When the user's actual
## situation departs from these assumptions, the implied targets are off
## and the procedure does not deliver structural-equivalence semantics.
## ============================================================================

## Continuous-T inversion (closed form; corrected in v0.8.0).
.implied_structural_identity_targets_continuous <- function(benchmark_name,
                                                            Y, T_vec, X_design,
                                                            naive_fit = NULL,
                                                            cor_XU = 0,
                                                            k = 1,
                                                            gamma_max = Inf) {
  ## Generalized analytical inversion under structural identity
  ## (gamma_U = k * gamma, pi_U = k * pi) and Cor(V_j, U) = cor_XU, where
  ## V_j is the RESIDUALIZED-AND-STANDARDIZED benchmark (the paper's
  ## Assumption "structural identity" (ii)) and (pi, gamma) are the
  ## benchmark's structural loadings PER SD of V_j.
  ##
  ## v0.8.0 corrections:
  ##   B1 — the benchmark is standardized internally (s_x = sd of the
  ##        residualized benchmark; raw coefficients are converted to the
  ##        per-SD scale before the inversion). Previously the raw-scale
  ##        coefficients were fed into unit-variance formulas, making the
  ##        whole Mode 2/3 chain depend on the benchmark's units.
  ##   B2 — the latent treatment-equation error variance s2 = Var(T|X,U)
  ##        is no longer hardcoded to 1. It is identified from the
  ##        OBSERVED Var(T|X) = w2 under the k = 1 identity hypothesis:
  ##        s2 = w2 - pi^2 (1 - rho^2). Previously w2 = 1 + pi^2(1-rho^2)
  ##        was implicitly assumed, which silently mis-scales every target
  ##        whenever T's conditional variance differs from that value.
  ##
  ## Corrected derivation (exact Gaussian algebra):
  ##   pi_hat_OLS_std(T ~ V_j | X_{-j}) = pi (1 + rho)
  ##     -> pi = pi_hat_std / (1 + rho)
  ##   s2 = w2 - pi^2 (1 - rho^2),  w2 = observed Var(T | X)
  ##   gamma_hat_std = gamma s2 (1 + rho) /
  ##                   ( w * sqrt(gamma^2 (1-rho^2) s2 + w2) )
  ##     -> closed-form solve:
  ##        gamma^2 = t^2 w2^2 /
  ##                  ( s2 [ s2 (1+rho)^2 - t^2 w2 (1-rho^2) ] ),
  ##        t = |gamma_hat_std|; ceiling t < sqrt(s2)(1+rho)/(w sqrt(1-rho^2)).
  ##   The display above is the k = 1 case. Since v0.9.3 the loadings are
  ##   recovered under the proposed k (see the block below); versions
  ##   <= 0.9.2 used the k = 1 recovery for every k and scaled it holding
  ##   s2 fixed.
  ## At s2 = 1 and unit benchmark variance these reduce exactly to the
  ## pre-v0.8.0 formulas.

  if (is.null(naive_fit)) {
    naive_fit <- fit_naive_probit(Y, T_vec, X_design)
  }
  if (!(benchmark_name %in% colnames(X_design))) {
    stop("Benchmark '", benchmark_name, "' not in X_design.")
  }
  rho <- cor_XU
  if (abs(rho) >= 1) stop("cor_XU must be in (-1, 1).")
  one_m_rho2 <- 1 - rho^2

  X_minus <- X_design[, setdiff(colnames(X_design), benchmark_name),
                      drop = FALSE]
  ## Residualized benchmark and its SD (B1: internal standardization).
  X_resid <- .residualize(X_design[, benchmark_name], X_minus)
  s_x <- stats::sd(X_resid)
  if (!is.finite(s_x) || s_x < 1e-10) {
    return(list(pi = NA_real_, cor_XU = rho, k = k,
                gamma_struct = NA_real_,
                gamma_hat_naive = NA_real_,
                r2_T = NA_real_, r2_Y = NA_real_,
                treatment_type = "continuous",
                status = "benchmark_degenerate"))
  }
  T_resid <- .residualize(T_vec, X_minus)
  pi_hat_raw <- sum(T_resid * X_resid) / sum(X_resid * X_resid)
  pi_hat_std <- pi_hat_raw * s_x          # per SD of the residualized benchmark

  ## v0.9.3: inversion under k. The hypothesis "U is k times the benchmark"
  ## is (pi_U, gamma_U) = k (pi, gamma), with (pi, gamma) the benchmark's own
  ## loadings per SD of V_j in the SAME full model, so both are recovered
  ## under the proposed k. The observed treatment regression, w2 and the
  ## naive probit are the same fits at every k:
  ##   pi_hat_std    = (1 + k rho) pi
  ##   R2_T          = (1 - rho^2) (k pi)^2 / w2
  ##   v             = Var(U | T, X) = (1 - rho^2)(1 - R2_T)
  ##   A             = (1 + k rho)(1 - R2_T)
  ##   gamma_hat_std = A gamma / sqrt(1 + k^2 v gamma^2)
  ##     -> gamma    = sign(A) gamma_hat_std /
  ##                   sqrt(A^2 - k^2 v gamma_hat_std^2)
  ##   R2_Y          = k^2 gamma^2 v / (1 + k^2 gamma^2 v)
  ## At k = 1 these are the v0.8.0 formulas. Scaling the k = 1 loadings
  ## (versions <= 0.9.2) does not return the true APE when the confounder is
  ## k times the benchmark. Statuses:
  ##   "k_rho_singular"        1 + k rho = 0: the treatment regression does
  ##                           not identify pi;
  ##   "t_residual_infeasible" R2_T >= 1;
  ##   "ceiling_exceeded"      no finite real outcome loading (R2_Y would
  ##                           reach one).
  w2 <- stats::var(.residualize(T_vec, X_design))
  gamma_hat_naive <- coef(naive_fit)[[benchmark_name]]
  gamma_hat_std <- gamma_hat_naive * s_x  # per SD of the residualized benchmark
  .fail <- function(status, pi = NA_real_, s2 = NA_real_) {
    list(pi = pi, cor_XU = rho, k = k,
         gamma_struct = NA_real_,
         gamma_hat_naive = gamma_hat_naive,
         r2_T = NA_real_, r2_Y = NA_real_,
         s_x = s_x, w2 = w2, s2 = s2,
         sign_product = NA_real_,
         treatment_type = "continuous",
         status = status)
  }
  one_p_krho <- 1 + k * rho
  if (abs(one_p_krho) < 1e-10) {
    return(.fail("k_rho_singular"))
  }
  pi <- pi_hat_std / one_p_krho           # the benchmark's own loading under k
  r2_T <- one_m_rho2 * (k * pi)^2 / w2
  s2 <- w2 * (1 - r2_T)                   # implied structural T-error variance
  ## After 0.9.3: the feasibility test is on the SHARE 1 - R2_T, not on the
  ## variance s2 itself. The earlier test `s2 <= 1e-10` was in the squared
  ## units of the treatment, so a treatment measured in small units (a
  ## residual variance below 1e-10) was reported as infeasible throughout.
  if (!is.finite(s2) || (1 - r2_T) <= 1e-10) {
    warning("Implied Var(T | X, U) <= 0 at cor_XU = ", round(rho, 3),
            ", k = ", k,
            ": the confounder's T-side strength under the structural-identity ",
            "hypothesis exceeds the observed Var(T | X). Assumption ",
            "inconsistent with data.")
    return(.fail("t_residual_infeasible", pi = pi, s2 = s2))
  }
  v_U <- one_m_rho2 * (1 - r2_T)
  A <- one_p_krho * (1 - r2_T)
  disc <- A^2 - k^2 * v_U * gamma_hat_std^2
  if (!is.finite(disc) || disc <= 0) {
    warning("Naive |gamma_hat| (per-SD) exceeds the structural-identity ",
            "ceiling at cor_XU = ", round(rho, 3), ", k = ", k,
            "; assumption inconsistent with data.")
    return(.fail("ceiling_exceeded", pi = pi, s2 = s2))
  }
  gamma_struct <- sign(A) * gamma_hat_std / sqrt(disc)
  if (!is.finite(gamma_struct) || abs(gamma_struct) > gamma_max) {
    return(.fail("gamma_exceeds_gamma_max", pi = pi, s2 = s2))
  }
  r2_Y <- k^2 * gamma_struct^2 * v_U / (k^2 * gamma_struct^2 * v_U + 1)

  list(pi = pi, cor_XU = rho, k = k,
       gamma_struct = gamma_struct,
       gamma_hat_naive = gamma_hat_naive,
       pi_hat_obs = pi_hat_raw,
       s_x = s_x, w2 = w2, s2 = s2,
       r2_T = r2_T,
       r2_Y = r2_Y,
       ## sign product of the hypothesis itself: the confounder is oriented
       ## like the benchmark, so s_T * s_Y = sign(pi * gamma).
       sign_product = sign(pi * gamma_struct),
       treatment_type = "continuous",
       status = "ok")
}

## ============================================================================
## §12.14 — Binary-T structural inversion (simulation-based).
##
## When T is binary (T = 1{pi*X + pi*U + xi > 0}), the OLS-on-X coefficient
## is the linear-probability projection, NOT the structural pi; and the
## naive probit's gamma_X has a more complex attenuation than the
## continuous-T formula captures. We handle this in two steps:
##
##   (a) pi from a probit of T on X (with X_{-j} as controls). Under
##       structural identity with Cor(X_j, U) = rho:
##         coef = pi(1+rho) / sqrt(pi^2 (1-rho^2) + 1)
##       Solve in closed form.
##
##   (b) Given pi, simulate the binary-T structural-identity DGP at candidate
##       (gamma, beta_T) and fit the naive probit. Find (gamma, beta_T) that
##       match the observed naive (gamma_X_naive, beta_T_naive) via optim().
##
## The implied (R^2_T, R^2_Y) targets are then computed via the same latent
## formulas used for continuous T — an approximation (LPM vs latent scale
## mismatch on the treatment side), but checked empirically in the
## accompanying test. The procedure's downstream construction is unchanged.
## ============================================================================

.implied_structural_identity_targets_binary <- function(benchmark_name,
                                                       Y, T_vec, X_design,
                                                       naive_fit = NULL,
                                                       cor_XU = 0,
                                                       k = 1,
                                                       gamma_max = 20,
                                                       n_sim = 20000,
                                                       sim_seed = 42L,
                                                       optim_maxit = 100,
                                                       optim_reltol = 1e-5,
                                                       treatment_name = "T_") {
  ## treatment_name (v0.8.0): the treatment coefficient's name in
  ## `naive_fit`. Internal refits use "T_"; user-supplied fits (e.g. via
  ## binary_structural_simulation()) carry the user's own column name.
  ## Pre-v0.8.0 this was hardcoded to "T_", which made the function error
  ## with "subscript out of bounds" on any direct-user-fit call whose
  ## treatment was not literally named "T_".
  if (is.null(naive_fit)) naive_fit <- fit_naive_probit(Y, T_vec, X_design)
  if (!(benchmark_name %in% colnames(X_design))) {
    stop("Benchmark '", benchmark_name, "' not in X_design.")
  }
  rho <- cor_XU
  if (abs(rho) >= 1) stop("cor_XU must be in (-1, 1).")

  ## v0.8.0 (B1 fix): the closed-form pi solve and the simulation-matching
  ## step below are exact for a UNIT-conditional-variance benchmark (the
  ## inner simulation draws X_s ~ N(0, 1)). Standardize internally: convert
  ## the raw-scale coefficients to the per-SD scale of the residualized
  ## benchmark before inverting. (The T-side latent error is unit-variance
  ## by probit normalization, so binary T needs no B2-style correction.)
  X_minus_b <- X_design[, setdiff(colnames(X_design), benchmark_name),
                        drop = FALSE]
  s_x <- stats::sd(.residualize(X_design[, benchmark_name], X_minus_b))
  if (!is.finite(s_x) || s_x < 1e-10) {
    return(list(pi = NA_real_, cor_XU = rho, k = k,
                gamma_struct = NA_real_, beta_T_struct = NA_real_,
                gamma_hat_naive = NA_real_, beta_T_hat_naive = NA_real_,
                r2_T = NA_real_, r2_Y = NA_real_,
                treatment_type = "binary",
                status = "benchmark_degenerate"))
  }

  ## --- (a) Recover pi from a probit of T on X (controls included).
  X_no_int <- .make_X_no_int(X_design)
  df_T <- .assemble_df(T_vec, T_vec = T_vec, X_no_int = X_no_int)
  ## We just want T ~ X regressors. Drop the response column "Y" we used as T_vec.
  df_T$Y <- NULL
  df_T$T_ <- NULL
  df_T$T_response <- as.integer(T_vec)
  ## v0.7.7: .safe_glm_fit so non-syntactic X colnames survive.
  T_probit <- suppressWarnings(
    .safe_glm_fit("T_response", colnames(X_no_int), df_T,
                  stats::binomial("probit"))
  )
  obs_a <- coef(T_probit)[[benchmark_name]] * s_x   # per-SD scale (v0.8.0)

  ## Solve a = pi(1+rho)/sqrt(pi^2(1-rho^2) + 1)  for pi > 0:
  ## a^2 (pi^2(1-rho^2) + 1) = pi^2 (1+rho)^2
  ## pi^2 [(1+rho)^2 - a^2(1-rho^2)] = a^2
  denom <- (1 + rho)^2 - obs_a^2 * (1 - rho^2)
  if (denom <= 0) {
    warning("Cannot solve for pi: probit-of-T-on-X coefficient too large for ",
            "the supplied cor_XU. Returning NA targets.")
    return(list(pi = NA_real_, cor_XU = rho, k = k,
                gamma_struct = NA_real_, beta_T_struct = NA_real_,
                gamma_hat_naive = NA_real_, beta_T_hat_naive = NA_real_,
                r2_T = NA_real_, r2_Y = NA_real_,
                treatment_type = "binary",
                status = "pi_infeasible"))
  }
  pi_struct <- abs(obs_a) / sqrt(denom)

  ## --- (b) Recover (gamma, beta_T) by simulating the binary-T DGP and
  ##         matching the naive probit's two attenuated coefficients.
  ##         gamma is matched on the per-SD scale (B1 fix, v0.8.0), so the
  ##         recovered gamma_struct is the loading PER SD of the
  ##         residualized benchmark — consistent with X_s ~ N(0, 1) below.
  if (!(treatment_name %in% names(coef(naive_fit)))) {
    stop("Treatment coefficient '", treatment_name,
         "' not found in naive_fit. Pass treatment_name = <column name>.")
  }
  obs_beta_T <- coef(naive_fit)[[treatment_name]]
  obs_gamma_X <- coef(naive_fit)[[benchmark_name]] * s_x

  ## PERFORMANCE OPTIMIZATION: hoist the deterministic parts
  ## of the simulation out of the optim loop. Only (gamma, beta_T) change
  ## per iteration; X_s, U_s, T_s, and the Y noise vector are constant
  ## given sim_seed and the recovered pi_struct.
  ##
  ## v0.8.1 (audit A1 — WORST): save / restore the caller's RNG state,
  ## same pattern as .binary_grouped_inversion(). The bare set.seed()
  ## here used to reset the GLOBAL RNG to a fixed state on every call,
  ## which (a) silently coupled the caller's downstream random numbers
  ## to sim_seed, and (b) made bootstrap_binary_structural_simulation()'s
  ## in-loop resampling draw IDENTICAL indices for replicates 2..n_boot.
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  }
  set.seed(sim_seed)
  Z1 <- rnorm(n_sim); Z2 <- rnorm(n_sim)
  X_s <- Z1
  U_s <- rho * Z1 + sqrt(1 - rho^2) * Z2
  T_lat <- pi_struct * X_s + pi_struct * U_s + rnorm(n_sim)
  T_s <- as.integer(T_lat > 0)
  Y_noise <- rnorm(n_sim)
  X_mat_template <- cbind(`(Intercept)` = 1, T_s = T_s, X_s = X_s)

  sim_family <- binomial("probit")
  sim_naive_coefs <- function(gamma_val, beta_T_val) {
    ## Only Y_lat and Y_s depend on (gamma_val, beta_T_val).
    Y_lat <- beta_T_val * T_s + gamma_val * X_s + gamma_val * U_s + Y_noise
    Y_s <- as.integer(Y_lat > 0)
    fit_s <- tryCatch(
      suppressWarnings(glm.fit(X_mat_template, Y_s, family = sim_family)),
      error = function(e) NULL
    )
    if (is.null(fit_s) || !isTRUE(fit_s$converged)) {
      return(c(beta_T = NA_real_, gamma_X = NA_real_))
    }
    cf <- fit_s$coefficients
    c(beta_T = unname(cf[["T_s"]]), gamma_X = unname(cf[["X_s"]]))
  }

  objective <- function(pars) {
    g <- pars[1L]; b <- pars[2L]
    sim <- sim_naive_coefs(g, b)
    if (any(is.na(sim))) return(1e6)
    (sim[["beta_T"]] - obs_beta_T)^2 + (sim[["gamma_X"]] - obs_gamma_X)^2
  }

  ## Initial guess: naive estimates inflated by typical attenuation
  init <- c(gamma = 1.5 * obs_gamma_X, beta_T = 1.5 * obs_beta_T)
  opt <- tryCatch(
    optim(init, objective, method = "Nelder-Mead",
          control = list(maxit = optim_maxit, reltol = optim_reltol)),
    error = function(e) NULL
  )
  if (is.null(opt) || opt$convergence != 0L) {
    status <- if (is.null(opt)) "optim_error" else "optim_did_not_converge"
  } else {
    status <- "ok"
  }
  gamma_struct  <- if (!is.null(opt)) opt$par[1L] else NA_real_
  beta_T_struct <- if (!is.null(opt)) opt$par[2L] else NA_real_

  ## Implied (R^2_T, R^2_Y) using latent-space formulas with recovered
  ## structural parameters. Same form as continuous-T case.
  one_m_rho2 <- 1 - rho^2
  r2_T <- pi_struct^2 * k^2 * one_m_rho2 /
          (1 + pi_struct^2 * k^2 * one_m_rho2)
  r2_Y <- gamma_struct^2 * k^2 * one_m_rho2 /
          (1 + k^2 * one_m_rho2 * (pi_struct^2 + gamma_struct^2))

  list(pi = pi_struct, cor_XU = rho, k = k,
       gamma_struct = gamma_struct,
       beta_T_struct = beta_T_struct,
       gamma_hat_naive = obs_gamma_X,
       beta_T_hat_naive = obs_beta_T,
       obs_a_probit_T_on_X = obs_a,
       s_x = s_x,
       r2_T = r2_T, r2_Y = r2_Y,
       treatment_type = "binary",
       optim_value = if (!is.null(opt)) opt$value else NA_real_,
       status = status)
}

## ============================================================================
## §12.15 — Bivariate-probit-style structural sensitivity for binary T
##
## Sidesteps the orthogonal-construction bottleneck (which caps Cor(U_constructed,
## U_true) at ~0.44 for binary T DGPs). Instead:
##
##   1. Recover structural (pi, gamma, beta_T) via the binary-T inversion.
##   2. For each (rho, k, sign), simulate U conditional on the observed
##      benchmark X_j with Cor(X_j, U) = rho.
##   3. Compute the implied APE directly:
##         theta = mean( Phi(beta_T + X'gamma + s_Y * k*gamma * U) -
##                       Phi(X'gamma + s_Y * k*gamma * U) )
##      over the observed sample of (X, U_sim).
##
## This is the principled structural-equivalence answer for binary T. No
## augmented probit fit, no orthogonal construction approximation. The
## recovery is limited only by the inversion's accuracy (within 5% in
## development tests).
##
## Assumptions:
##   - X_j perpendicular to U beyond the supplied rho.
##   - X_{-j} perpendicular to U (other controls don't correlate with U).
##   - Linear-additive latent index, structural identity (gamma_U = k*gamma,
##     pi_U = s_T * k*pi).
##
## Caveat: the naive probit's coefficients on X_{-j} are assumed approximately
## unbiased (justified when X_{-j} perp U). For X_{-j} correlated with U, a
## more elaborate inversion would be needed.
## ============================================================================

## After 0.9.3: implied_structural_identity_targets(), benchmark_structural_range(),
## benchmark_structural_range_mc() and bootstrap_structural_range() still use
## the simulation-based structural inversion when the treatment is binary.
## apesens() replaced it in 0.9.0 (it anchors a binary treatment at the
## benchmark's latent partial R2s). Say so once per call of an exported
## function; the option keeps nested calls quiet.
.binary_inversion_retired <- function() {
  if (isTRUE(getOption("apesens.internal.quiet_binary_inversion"))) {
    return(invisible(FALSE))
  }
  warning("Binary treatment: this function uses the simulation-based ",
          "structural inversion, which apesens() does not use. ",
          "apesens() anchors a binary treatment at the benchmark's latent ",
          "partial R2s (latent_benchmark_r2()) and evaluates it with ",
          "binary_fixed_r(); its results differ from this function's. ",
          "See ?apesens, section 'Binary treatments'.", call. = FALSE)
  invisible(TRUE)
}

.binary_sim_deprecation <- function() {
  paste0("The binary simulation path is deprecated. It ",
         "recovers beta_T at k = 1 only, so its rows at k != 1 omit the ",
         "coefficient channel and are returned as NA unless legacy_k = TRUE. ",
         "Use apesens(), or binary_fixed_r() at a stipulated coordinate.")
}

binary_structural_simulation <- function(fit, treatment, benchmark,
                                        cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                        k = c(1, 2, 3),
                                        signs = list(c( 1L,  1L),
                                                     c( 1L, -1L),
                                                     c(-1L,  1L),
                                                     c(-1L, -1L)),
                                        sim_seed = 42L,
                                        inversion_n_sim = 20000L,
                                        legacy_k = FALSE,
                                        verbose = FALSE) {
  .Deprecated("apesens", msg = .binary_sim_deprecation())
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object.")
  }
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  if (!(benchmark %in% colnames(mm))) {
    stop("Benchmark '", benchmark, "' not in model.matrix(fit).")
  }
  ## v0.8.1: shared fit / response validation + treatment-linearity guard.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  Y <- chk$Y

  if (!.is_binary_T(T_)) {
    stop("This function is for BINARY treatment only. For continuous T use ",
         "apesens() with mode = 'structural_range'.")
  }

  ## Naive coefficients (used for intercept and other-X gammas under
  ## the assumption that X_{-j} ⊥ U).
  cf <- coef(fit)
  intercept_naive <- if ("(Intercept)" %in% names(cf)) cf[["(Intercept)"]] else 0
  other_X_names <- setdiff(colnames(X_design), c("(Intercept)", benchmark))
  other_gammas <- if (length(other_X_names) > 0L) cf[other_X_names] else numeric(0)

  bench_col_X <- as.numeric(X_design[, benchmark])
  n_obs <- length(T_)

  ## v0.8.0 (B1 fix): the inversion returns gamma_struct PER SD of the
  ## residualized benchmark V_j. Use V_j (not the raw column) for the
  ## structural index contribution and for the U | V_j conditioning.
  X_minus_bench <- X_design[, setdiff(colnames(X_design), benchmark),
                            drop = FALSE]
  bench_res <- .residualize(bench_col_X, X_minus_bench)
  bench_res_sd <- stats::sd(bench_res)
  if (!is.finite(bench_res_sd) || bench_res_sd < 1e-10) {
    stop("Benchmark '", benchmark, "' is degenerate after residualizing ",
         "on the other controls.")
  }
  V_bench <- bench_res / bench_res_sd

  rows <- list()
  idx <- 0L
  for (rho in cor_XU_grid) {
    if (verbose) message(sprintf("  cor_XU = %.2f: running binary inversion ...",
                                  rho))
    tgt <- .implied_structural_identity_targets_binary(
      benchmark, Y, T_, X_design,
      naive_fit = fit, cor_XU = rho, k = 1,
      n_sim = inversion_n_sim,
      treatment_name = treatment
    )
    if (tgt$status != "ok") {
      for (kv in k) for (sg in signs) {
        idx <- idx + 1L
        rows[[idx]] <- data.frame(
          benchmark = benchmark, k = kv, cor_XU = rho,
          s_T = sg[[1L]], s_Y = sg[[2L]],
          pi_struct = NA_real_, gamma_struct = NA_real_,
          beta_T_struct = NA_real_, gamma_U = NA_real_,
          ape = NA_real_, status = tgt$status,
          stringsAsFactors = FALSE
        )
      }
      next
    }
    pi_struct     <- as.numeric(tgt$pi)
    gamma_struct  <- as.numeric(tgt$gamma_struct)
    beta_T_struct <- as.numeric(tgt$beta_T_struct)

    ## "Fixed" part of the structural index (excluding T and the
    ## confounder term). gamma_struct is per SD of V_bench (v0.8.0).
    if (length(other_X_names) > 0L) {
      other_X_mat <- X_design[, other_X_names, drop = FALSE]
      fixed_index <- intercept_naive +
                     gamma_struct * V_bench +
                     as.numeric(other_X_mat %*% other_gammas)
    } else {
      fixed_index <- intercept_naive + gamma_struct * V_bench
    }

    for (kv in k) {
      for (sg in signs) {
        idx <- idx + 1L
        s_T <- sg[[1L]]; s_Y <- sg[[2L]]
        gamma_U <- s_Y * kv * gamma_struct

        ## v0.8.0: integrate U | V_j out in CLOSED FORM instead of Monte
        ## Carlo. With U | V_j ~ N(rho * V_j, 1 - rho^2) (Gaussian
        ## assumption (iii)), the smoothing identity
        ##   E[ Phi(c + gamma_U U) | V_j ] =
        ##     Phi( (c + gamma_U rho V_j) / sqrt(1 + gamma_U^2 (1 - rho^2)) )
        ## gives the implied APE exactly (no simulation noise).
        denom_sd <- sqrt(1 + gamma_U^2 * (1 - rho^2))
        mu_term <- gamma_U * rho * V_bench
        eta_T1 <- (beta_T_struct + fixed_index + mu_term) / denom_sd
        eta_T0 <- (fixed_index + mu_term) / denom_sd
        ape <- mean(pnorm(eta_T1) - pnorm(eta_T0))
        ## v0.9.0: beta_T was recovered at k = 1, so rows at k != 1 omit the
        ## coefficient channel. Retired unless explicitly requested.
        retired <- kv != 1 && !isTRUE(legacy_k)
        if (retired) ape <- NA_real_

        rows[[idx]] <- data.frame(
          benchmark = benchmark, k = kv, cor_XU = rho,
          s_T = s_T, s_Y = s_Y,
          pi_struct = pi_struct,
          gamma_struct = gamma_struct,
          beta_T_struct = beta_T_struct,
          gamma_U = gamma_U,
          ape = ape, status = if (retired) "retired_k_ne_1" else "ok",
          stringsAsFactors = FALSE
        )
        if (verbose) {
          message(sprintf("    k=%g s=(%+d,%+d) gamma_U=%.3f -> APE=%.4f",
                          kv, s_T, s_Y, gamma_U, ape))
        }
      }
    }
  }

  do.call(rbind, rows)
}

## ============================================================================
## §12.15a — Internal: full multivariate binary inversion (v0.6.2)
##
## Given (pi_U_struct, rho_vec) and the observed bundle's joint naive
## probit gammas and beta_T_naive, solves for the structural bundle gamma
## vector and beta_T via (K+1)-dim optim. Uses synthetic-data simulation:
## generate X_bundle ~ N(0, Sigma_T), U with target correlation rho_vec,
## T from probit at recovered pi_OLS_struct, Y at candidate (gamma_G, beta_T).
## Fit naive probit on synthetic data, compare to observed.
##
## Replaces v0.6.1's "scale-mixed" approximation (which used naive bundle
## gammas for the index and structural gamma_U for the U term — a known
## inconsistency). The (K+1)-dim optim is slower (~5-30s per inversion
## depending on K) but eliminates the mixed-scale bias.
##
## Returns:
##   - gamma_G_struct: K-vector of recovered structural bundle gammas
##     (standardized-residual-on-(T, X_minus) scale).
##   - beta_T_struct: recovered structural beta_T.
##   - gamma_U_struct: derived from gamma_G_struct via structural identity.
##   - V_U_sim: empirical Var(U | T, X) from the simulation.
##   - status, optim_value.
## ============================================================================

.binary_grouped_inversion <- function(pi_U_struct, pi_OLS_struct_vec, rho_vec,
                                      Sigma_T, gamma_naive_tilde_vec,
                                      beta_T_naive,
                                      n_sim = 20000L, sim_seed = 42L,
                                      optim_maxit = 200L,
                                      optim_reltol = 1e-5,
                                      init_inflation = 1.3,
                                      gamma_U_target = NULL) {
  ## When gamma_U_target is non-NULL, it OVERRIDES the structural-identity
  ## derivation gamma_U^2 V_U = q_g, fixing gamma_U_sim to this value
  ## throughout the optim. Used for apesens_rv_sim() where (pi_U, gamma_U)
  ## are directly pinned by the diagonal r.
  K <- length(gamma_naive_tilde_vec)
  stopifnot(length(rho_vec) == K, length(pi_OLS_struct_vec) == K,
            identical(dim(Sigma_T), c(K, K)))

  ## --- Pre-compute deterministic simulation pieces (hoisted out of optim) ---
  ## Save / restore RNG.
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  }
  set.seed(sim_seed)

  ## 1. X_bundle_std ~ N(0, Sigma_T) via Cholesky
  Sigma_T_chol <- chol(Sigma_T)
  X_std <- matrix(rnorm(n_sim * K), n_sim, K) %*% Sigma_T_chol

  ## 2. U with Cor(U, X_i) = rho_i and Var(U) = 1
  Sigma_T_inv <- solve(Sigma_T)
  a_T_vec <- as.numeric(Sigma_T_inv %*% rho_vec)
  V_X <- max(1e-9, 1 - as.numeric(t(rho_vec) %*% a_T_vec))
  eps_U <- rnorm(n_sim)
  U_sim <- as.numeric(X_std %*% a_T_vec + sqrt(V_X) * eps_U)

  ## 3. T (binary) from probit at recovered pi_OLS_struct + pi_U.
  T_lat <- as.numeric(X_std %*% pi_OLS_struct_vec +
                       pi_U_struct * U_sim) + rnorm(n_sim)
  T_s <- as.integer(T_lat > 0)

  ## 4. Y_noise (constant across optim iterations)
  Y_noise <- rnorm(n_sim)

  ## 5. Empirical V_U for the simulated data (depends on T_s, X_std, U_sim;
  ##    constant across optim iterations).
  V_U_sim <- var(.lm_resid(U_sim, cbind(1, T_s, X_std)))

  ## 6. Design matrix for naive probit fit on simulated data.
  X_mat_template <- cbind(`(Intercept)` = 1, T_s = T_s, X_std)
  colnames(X_mat_template) <- c("(Intercept)", "T_s",
                                 paste0("Xb", seq_len(K)))
  sim_family <- binomial("probit")

  ## --- Optim objective: match (beta_T_naive, gamma_naive_vec) on
  ## synthetic data ---
  obj <- function(pars) {
    gamma_G <- pars[seq_len(K)]
    beta_T  <- pars[K + 1L]
    if (is.null(gamma_U_target)) {
      ## Structural identity: gamma_U^2 V_U = gamma_G^T Sigma_T gamma_G
      q_g <- as.numeric(t(gamma_G) %*% Sigma_T %*% gamma_G)
      if (q_g < 0 || V_U_sim <= 0) return(1e6)
      gamma_U_mag <- sqrt(q_g / V_U_sim)
    } else {
      ## Direct gamma_U specified (e.g., from a diagonal-r RV query)
      gamma_U_mag <- gamma_U_target
    }
    Y_lat <- beta_T * T_s + as.numeric(X_std %*% gamma_G) +
             gamma_U_mag * U_sim + Y_noise
    Y_s <- as.integer(Y_lat > 0)
    if (sum(Y_s) < 5 || sum(Y_s) > n_sim - 5) return(1e6)
    fit_s <- tryCatch(
      suppressWarnings(glm.fit(X_mat_template, Y_s, family = sim_family)),
      error = function(e) NULL)
    if (is.null(fit_s) || !isTRUE(fit_s$converged)) return(1e6)
    cf <- fit_s$coefficients
    sim_beta_T <- cf[["T_s"]]
    sim_gamma  <- cf[paste0("Xb", seq_len(K))]
    (sim_beta_T - beta_T_naive)^2 +
      sum((sim_gamma - gamma_naive_tilde_vec)^2)
  }

  init <- c(init_inflation * gamma_naive_tilde_vec,
            init_inflation * beta_T_naive)
  opt <- tryCatch(
    optim(init, obj, method = "Nelder-Mead",
          control = list(maxit = optim_maxit, reltol = optim_reltol)),
    error = function(e) NULL)

  if (is.null(opt)) {
    return(list(status = "optim_failed",
                gamma_G_struct = rep(NA_real_, K),
                beta_T_struct = NA_real_,
                gamma_U_struct = NA_real_,
                q_gamma_struct = NA_real_, V_U_sim = V_U_sim,
                optim_value = NA_real_))
  }

  gamma_G_struct <- opt$par[seq_len(K)]
  beta_T_struct  <- opt$par[K + 1L]
  q_g <- as.numeric(t(gamma_G_struct) %*% Sigma_T %*% gamma_G_struct)
  gamma_U_struct <- if (is.null(gamma_U_target))
                      sqrt(max(0, q_g) / V_U_sim) else gamma_U_target

  list(status = if (opt$convergence == 0L) "ok" else "did_not_converge",
       gamma_G_struct = gamma_G_struct,
       beta_T_struct  = beta_T_struct,
       gamma_U_struct = gamma_U_struct,
       q_gamma_struct = q_g,
       V_U_sim = V_U_sim,
       optim_value = opt$value)
}

## tiny lm.fit-residual helper (avoid lm() overhead)
.lm_resid <- function(y, X) {
  qr_X <- qr(X)
  y - X %*% qr.coef(qr_X, y)
}

## ============================================================================
## §12.15b — Grouped bivariate-probit simulation for binary T (v0.6.1)
##
## Extends binary_structural_simulation() to handle GROUPED benchmarks.
## Given a bundle of observables proxying for one omitted confounder U:
##
##   1. Recover joint structural (q_pi, q_gamma_struct, beta_T_struct).
##      For the T-side, uses a probit-of-T-on-X to get bundle coefficients
##      (latent-T scale); then a multivariate analog of the scalar binary
##      inversion formula to recover joint q_pi.
##   2. For the Y-side, uses the .multirho_recover() machinery
##      with the probit-T-derived q_pi (instead of OLS-T) and the bundle's
##      naive probit gammas.
##   3. Inversion for beta_T_struct via simulation, similar to single-var
##      binary inversion.
##   4. For each (rho, k, sign), simulate U with target correlation to a
##      bundle composite (scalar rho) or per-X correlations (vector rho).
##   5. Compute discrete-change APE directly via the simulation formula.
##
## Caveats:
##   - The inversion is approximate: it uses multirho_recover's r/(1-r)
##     scheme on the Y side (ignoring the cross-OVB-through-T term, same
##     approximation as v0.5.1 continuous-T grouped Mode 3).
##   - "Other gammas" (gammas of non-bundle controls) are assumed
##     approximately unbiased.
##   - Scalar rho is applied as Cor(U, bundle-OLS-projection-on-T); per-X
##     rho is interpreted as per-member correlation with U.
## ============================================================================

binary_structural_simulation_grouped <- function(fit, treatment,
                                                  group_name, group_members,
                                                  cor_XU_grid = c(0, 0.1, 0.2),
                                                  k = c(1, 2, 3),
                                                  signs = list(c( 1L,  1L),
                                                                c( 1L, -1L),
                                                                c(-1L,  1L),
                                                                c(-1L, -1L)),
                                                  sim_seed = 42L,
                                                  inversion_n_sim = 20000L,
                                                  use_full_inversion = TRUE,
                                                  legacy_k = FALSE,
                                                  verbose = FALSE) {
  .Deprecated("apesens", msg = .binary_sim_deprecation())
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  if (!all(group_members %in% colnames(mm))) {
    stop("Group members not in model.matrix(fit): ",
         paste(setdiff(group_members, colnames(mm)), collapse = ", "))
  }
  ## v0.8.1: shared fit / response validation + treatment-linearity guard.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  T_ <- as.numeric(mm[, treatment])
  Y  <- chk$Y
  if (!.is_binary_T(T_)) {
    stop("This function is for BINARY T only. For continuous T use ",
         "apesens(..., mode = 'structural_range') with a grouped benchmark.")
  }
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]

  ## Residualized + standardized bundle observables (T-side & Y-side)
  K <- length(group_members)
  X_minus_G <- X_design[, setdiff(colnames(X_design), group_members),
                         drop = FALSE]
  if (ncol(X_minus_G) < 1L) {
    stop("Group covers every column; need at least an intercept after ",
         "partialling.")
  }

  G_res_T <- vapply(group_members,
                     function(g) .residualize(X_design[, g], X_minus_G),
                     numeric(length(T_)))
  if (!is.matrix(G_res_T)) G_res_T <- matrix(G_res_T, ncol = 1L)
  sd_T <- apply(G_res_T, 2L, sd)
  if (any(sd_T < 1e-9)) {
    stop("Bundle member degenerate after residualizing on X_minus.")
  }
  G_res_T_std <- sweep(G_res_T, 2L, sd_T, "/")
  Sigma_T <- cor(G_res_T)

  ## Probit of T on full X (binary-T native scale, analogous to single-var
  ## inversion's a_obs).
  df_T <- as.data.frame(cbind(T_response = as.integer(T_), X_design),
                        check.names = FALSE)
  ## v0.7.7: .safe_glm_fit so non-syntactic X colnames survive.
  T_probit <- suppressWarnings(
    .safe_glm_fit("T_response",
                  setdiff(colnames(X_design), "(Intercept)"),
                  df_T, stats::binomial("probit")))
  ## Bundle coefficients on probit-T scale, converted to standardized-res scale:
  cf_T <- coef(T_probit)[group_members]
  pi_obs_tilde <- as.numeric(cf_T * sd_T)
  ## Note: this is on the residualized-then-standardized scale.

  ## Y-side naive gammas on the bundle, on the SAME scale as the T-side
  ## bundle space (per SD of the X_minus-residualized members). v0.8.0:
  ## pre-v0.8.0 scaled by the (T, X_minus)-residual sd (sd_Y), which is a
  ## different space than the Sigma_T-space used by the inversion and by
  ## the inner simulation's X_std ~ N(0, Sigma_T).
  gamma_naive_orig <- coef(fit)[group_members]
  gamma_naive_tilde <- as.numeric(gamma_naive_orig * sd_T)

  ## Naive (probit) coefficients for intercept and non-bundle X's (used for
  ## the "fixed index" in the simulation step).
  cf <- coef(fit)
  intercept_naive <- if ("(Intercept)" %in% names(cf)) cf[["(Intercept)"]] else 0
  beta_T_naive    <- cf[[treatment]]
  other_X_names <- setdiff(colnames(X_design),
                            c("(Intercept)", group_members))
  other_gammas <- if (length(other_X_names) > 0L) cf[other_X_names] else
                    numeric(0)

  ## Bundle's projection onto T-axis (for scalar-rho conditional simulation
  ## of U). Note: simple choice — use Var-1-rescaled linear combination
  ## proportional to pi_obs_tilde.
  bundle_T_proj_raw <- as.numeric(G_res_T_std %*%
                                   (pi_obs_tilde / sqrt(sum(pi_obs_tilde^2))))
  bundle_T_proj <- (bundle_T_proj_raw - mean(bundle_T_proj_raw)) /
                    sd(bundle_T_proj_raw)

  ## Normalize cor_XU_grid to list of rho specs
  if (is.numeric(cor_XU_grid)) {
    rho_specs <- as.list(cor_XU_grid)
  } else if (is.list(cor_XU_grid)) {
    rho_specs <- cor_XU_grid
  } else {
    stop("cor_XU_grid must be numeric vector or list.")
  }
  rho_labels <- vapply(rho_specs, function(rs) {
    if (length(rs) == 1L && is.null(names(rs))) {
      formatC(rs, format = "f", digits = 3)
    } else if (!is.null(names(rs))) {
      paste(sprintf("%s=%.3f", names(rs), rs), collapse = ",")
    } else {
      paste(formatC(rs, format = "f", digits = 3), collapse = ",")
    }
  }, character(1L))

  rows <- list()
  idx <- 0L
  for (rs_i in seq_along(rho_specs)) {
    rho_spec  <- rho_specs[[rs_i]]
    rho_label <- rho_labels[[rs_i]]

    if (length(rho_spec) == 1L && is.null(names(rho_spec))) {
      rho_vec <- rep(as.numeric(rho_spec), K)
      names(rho_vec) <- group_members
      rho_scalar <- as.numeric(rho_spec)
    } else if (!is.null(names(rho_spec)) &&
                all(group_members %in% names(rho_spec))) {
      rho_vec <- as.numeric(rho_spec[group_members])
      names(rho_vec) <- group_members
      rho_scalar <- NA_real_
    } else {
      stop("rho spec must be scalar or named vector matching group_members.")
    }

    ## --- (a) Recover joint pi_U_struct via multivariate quadratic.
    ## v0.8.0 (B4 fix): corrected bilinear forms — the population
    ## decomposition is pi_obs = pi_b + pi_U Sigma^{-1} rho, so
    ## b = pi_obs' rho and c = rho' Sigma^{-1} rho (pre-v0.8.0 used
    ## Sigma-weighted forms, exact only at Sigma_T = I).
    Sigma_T_inv <- solve(Sigma_T)
    Si_rho <- as.numeric(Sigma_T_inv %*% rho_vec)
    a <- as.numeric(t(pi_obs_tilde) %*% Sigma_T %*% pi_obs_tilde)
    b <- sum(pi_obs_tilde * rho_vec)
    c_val <- sum(rho_vec * Si_rho)
    if (1 - c_val <= 1e-9) {
      for (kv in k) for (sg in signs) {
        idx <- idx + 1L
        rows[[idx]] <- data.frame(
          benchmark = group_name, k = kv,
          cor_XU = rho_scalar, rho_label = rho_label,
          s_T = sg[[1L]], s_Y = sg[[2L]],
          q_pi = NA_real_, q_gamma_struct = NA_real_,
          ape = NA_real_, status = "rho_norm_at_unit",
          stringsAsFactors = FALSE)
      }
      next
    }
    disc_T <- b^2 + a * (1 - c_val)
    ## Root orientation (v0.8.3): single-member group -> U oriented like the
    ## benchmark (sign(pi_U) = sign(pi_obs)); K >= 2 -> nonnegative root.
    ## See .multirho_recover for the rationale.
    root_sgn <- if (length(pi_obs_tilde) == 1L && pi_obs_tilde[1L] < 0) -1 else 1
    pi_U_struct <- (-b + root_sgn * sqrt(max(0, disc_T))) / (1 - c_val)
    pi_OLS_struct_vec <- pi_obs_tilde - Si_rho * pi_U_struct

    ## --- (b) Recover structural (gamma_G_vec, beta_T) via full (K+1)-D
    ## inversion (v0.6.2). When use_full_inversion = FALSE, fall back to
    ## the v0.6.1 r/(1-r)-based approximation for speed.
    if (isTRUE(use_full_inversion)) {
      if (verbose) message(sprintf("  rho=%s: running (K+1)-D inversion ...",
                                    rho_label))
      inv <- .binary_grouped_inversion(
        pi_U_struct = pi_U_struct,
        pi_OLS_struct_vec = pi_OLS_struct_vec,
        rho_vec = rho_vec,
        Sigma_T = Sigma_T,
        gamma_naive_tilde_vec = gamma_naive_tilde,
        beta_T_naive = beta_T_naive,
        n_sim = inversion_n_sim,
        sim_seed = sim_seed + rs_i * 1000L)
      if (inv$status %in% c("optim_failed")) {
        for (kv in k) for (sg in signs) {
          idx <- idx + 1L
          rows[[idx]] <- data.frame(
            benchmark = group_name, k = kv,
            cor_XU = rho_scalar, rho_label = rho_label,
            s_T = sg[[1L]], s_Y = sg[[2L]],
            q_pi = pi_U_struct^2, q_gamma_struct = NA_real_,
            ape = NA_real_, status = inv$status,
            stringsAsFactors = FALSE)
        }
        next
      }
      gamma_G_struct_tilde <- inv$gamma_G_struct
      beta_T_struct        <- inv$beta_T_struct
      gamma_U_struct       <- inv$gamma_U_struct
      q_g_struct           <- inv$q_gamma_struct
    } else {
      ## Fast fallback: corrected multirho recovery (v0.8.0) with the
      ## binary-T normalization s2 = 1; naive bundle gammas retained for
      ## the index (documented approximation).
      rec <- .multirho_recover(pi_OLS = pi_obs_tilde,
                                gamma_naive = gamma_naive_tilde,
                                Sigma_T = Sigma_T,
                                rho_vec = rho_vec,
                                s2_fixed = 1)
      q_g_struct     <- rec$q_gamma_struct
      gamma_U_struct <- if (identical(rec$status, "ok")) rec$gamma_U
                        else NA_real_
      ## Use naive gammas (mixed-scale approximation)
      gamma_G_struct_tilde <- gamma_naive_tilde
      beta_T_struct        <- beta_T_naive
    }
    q_pi <- pi_U_struct^2

    ## --- (c) Integrate U | bundle out in CLOSED FORM (v0.8.0; replaces
    ## the Monte Carlo U draw). Conditional mean / variance of U given
    ## the bundle:
    ##   scalar rho : Cor(U, bundle-T-composite) = rho
    ##                -> mu_U = rho * composite, var = 1 - rho^2
    ##   vector rho : Cor(U, X_i) = rho_i
    ##                -> mu_U = X' Sigma^{-1} rho, var = 1 - rho' Sigma^{-1} rho
    ## Smoothing identity: E[Phi(c + g U)] = Phi((c + g mu)/sqrt(1 + g^2 var)).
    if (!is.na(rho_scalar)) {
      mu_U_vec <- rho_scalar * bundle_T_proj
      var_U_cond <- max(0, 1 - rho_scalar^2)
    } else {
      mu_U_vec <- as.numeric(G_res_T_std %*% Si_rho)
      var_U_cond <- 1 - c_val
      if (var_U_cond <= 0) {
        stop("rho vector implies Var(U | bundle) <= 0; reduce rho magnitudes.")
      }
    }

    ## Fixed index: intercept + other_X + bundle (using STRUCTURAL gammas)
    if (length(other_X_names) > 0L) {
      other_X_mat <- X_design[, other_X_names, drop = FALSE]
      fixed_other <- intercept_naive +
                      as.numeric(other_X_mat %*% other_gammas)
    } else {
      fixed_other <- rep(intercept_naive, length(T_))
    }
    ## Bundle contribution: gamma_G_struct_tilde lives in the
    ## Sigma_T space (per SD of the X_minus-residualized bundle), so it
    ## multiplies G_res_T_std (v0.8.0; pre-v0.8.0 mixed spaces).
    bundle_contrib <- as.numeric(G_res_T_std %*% gamma_G_struct_tilde)
    fixed_index <- fixed_other + bundle_contrib

    for (kv in k) {
      for (sg in signs) {
        idx <- idx + 1L
        s_T <- sg[[1L]]; s_Y <- sg[[2L]]
        gamma_U_term <- s_Y * kv * gamma_U_struct

        denom_sd <- sqrt(1 + gamma_U_term^2 * var_U_cond)
        mu_term <- gamma_U_term * mu_U_vec
        eta_T1 <- (beta_T_struct + fixed_index + mu_term) / denom_sd
        eta_T0 <- (fixed_index + mu_term) / denom_sd
        ape <- mean(pnorm(eta_T1) - pnorm(eta_T0))
        ## v0.9.0: see binary_structural_simulation().
        retired <- kv != 1 && !isTRUE(legacy_k)
        if (retired) ape <- NA_real_

        rows[[idx]] <- data.frame(
          benchmark = group_name, k = kv,
          cor_XU = rho_scalar, rho_label = rho_label,
          s_T = s_T, s_Y = s_Y,
          q_pi = q_pi, q_gamma_struct = q_g_struct,
          pi_U_struct = pi_U_struct, gamma_U_struct = gamma_U_struct,
          beta_T_struct = beta_T_struct,
          ape = ape, status = if (retired) "retired_k_ne_1" else "ok",
          stringsAsFactors = FALSE
        )
        if (verbose) {
          message(sprintf("  k=%g rho=%s s=(%+d,%+d) ape=%.4f",
                          kv, rho_label, s_T, s_Y, ape))
        }
      }
    }
  }

  do.call(rbind, rows)
}

## ============================================================================
## Internal: cluster ids as character, or a stop when some are missing.
## After 1.0.2: split() drops rows without an id, so the bootstrap used to
## resample the other rows only, without saying so.
.check_cluster_ids <- function(cluster) {
  id <- as.character(cluster)
  n_na <- sum(is.na(cluster) | is.na(id))
  if (n_na > 0L) {
    stop("`cluster` is missing for ", n_na, " of ", length(id), " rows, and ",
         "a row without an id belongs to no cluster. Give every row an id, ",
         "or refit the model on the rows that have one.", call. = FALSE)
  }
  id
}

## Internal: run bootstrap replicates serially or on a PSOCK cluster, with an
## optional text progress bar (added v0.7.9). Centralises the serial/parallel
## dispatch shared by the bootstrap_* wrappers.
##
##   boot_idx_list : list of pre-generated resample-index vectors (one per
##                   replicate; pre-generation keeps results deterministic
##                   regardless of worker order).
##   run_one_rep   : function(idx) -> data.frame (or NULL on a failed rep).
##   n_cores       : > 1 opens a PSOCK cluster of min(n_cores, n_boot) workers.
##   progress      : show a progress bar. The serial path uses
##                   utils::txtProgressBar (base R, always available). The
##                   parallel path uses pbapply::pblapply when the Suggested
##                   'pbapply' package is installed; otherwise it falls back to
##                   a plain parallel::parLapply (no live bar) and notes how to
##                   enable one.
##   verbose       : emit the high-level "on N cores" message.
##
## Returns the list of per-replicate results in input order.
## ============================================================================

.run_boot_reps <- function(boot_idx_list, run_one_rep,
                           n_cores = 1L, progress = TRUE, verbose = FALSE) {
  n_boot <- length(boot_idx_list)

  if (n_cores > 1L) {
    n_workers <- min(n_cores, n_boot)
    cl <- parallel::makePSOCKcluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    pkg_path <- find.package("apesens")
    parallel::clusterCall(cl, function(p) {
      suppressPackageStartupMessages(library(apesens, lib.loc = dirname(p)))
    }, p = pkg_path)
    if (verbose) {
      message(sprintf("  bootstrap on %d cores, n_boot=%d", n_workers, n_boot))
    }
    if (progress && requireNamespace("pbapply", quietly = TRUE)) {
      ## Force a text bar even in non-interactive runs (pbapply defaults to
      ## type = "none" when !interactive()); restore the user's setting after.
      op <- pbapply::pboptions(type = "txt")
      on.exit(pbapply::pboptions(op), add = TRUE)
      return(pbapply::pblapply(boot_idx_list, run_one_rep, cl = cl))
    }
    if (progress) {
      message(sprintf(
        paste0("  bootstrapping %d replicates on %d cores ",
               "(install the 'pbapply' package for a live progress bar) ..."),
        n_boot, n_workers))
    }
    return(parallel::parLapply(cl, boot_idx_list, run_one_rep))
  }

  ## Serial path: a base-R text progress bar, one tick per replicate.
  per_boot <- vector("list", n_boot)
  pb <- if (progress) {
    utils::txtProgressBar(min = 0, max = n_boot, style = 3)
  } else {
    NULL
  }
  if (!is.null(pb)) on.exit(close(pb), add = TRUE)
  for (b in seq_len(n_boot)) {
    per_boot[[b]] <- run_one_rep(boot_idx_list[[b]])
    if (!is.null(pb)) utils::setTxtProgressBar(pb, b)
  }
  per_boot
}

## ============================================================================
## §12.16 — Bootstrap wrapper for binary_structural_simulation
##
## Same case- or cluster-bootstrap structure as bootstrap_structural_range,
## but wrapped around binary_structural_simulation (which produces APE point
## estimates only — no per-rep delta-method SE). Aggregates per-cell APE
## distribution across resampled replicates.
## ============================================================================

bootstrap_binary_structural_simulation <- function(fit, treatment, benchmark,
                                                   cor_XU_grid =
                                                     c(0, 0.1, 0.2, 0.3),
                                                   k = c(1, 2, 3),
                                                   signs = list(c( 1L,  1L),
                                                                c( 1L, -1L),
                                                                c(-1L,  1L),
                                                                c(-1L, -1L)),
                                                   n_boot = 100,
                                                   alpha = 0.05,
                                                   cluster = NULL,
                                                   ## Keep 20000 default: smaller
                                                   ## values bias the bootstrap
                                                   ## mean downward and break
                                                   ## coverage.
                                                   ## Users with strict time
                                                   ## budgets can override.
                                                   inversion_n_sim = 20000L,
                                                   sim_seed = 42L,
                                                   boot_seed = 20260516,
                                                   progress = TRUE,
                                                   legacy_k = FALSE,
                                                   verbose = FALSE) {
  .Deprecated("apesens", msg = .binary_sim_deprecation())
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  ## v0.8.1 (audit B6): validate names before indexing, instead of the
  ## opaque "subscript out of bounds".
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit). ",
         "Available: ", paste(colnames(mm), collapse = ", "))
  }
  if (!(benchmark %in% colnames(mm))) {
    stop("Benchmark '", benchmark, "' not in model.matrix(fit). ",
         "Available: ", paste(colnames(mm), collapse = ", "))
  }
  ## v0.8.1: shared fit / response validation + treatment-linearity guard.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  .check_alpha(alpha)
  .check_n_boot(n_boot)
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  Y <- chk$Y
  if (!.is_binary_T(T_)) {
    stop("`bootstrap_binary_structural_simulation()` is for binary T only.")
  }
  n <- length(Y)

  ## Resampling strategy (same logic as bootstrap_structural_range).
  if (is.null(cluster)) {
    sample_idx_fun <- function() sample.int(n, replace = TRUE)
    boot_kind <- "case"
  } else {
    if (length(cluster) != n) {
      stop("`cluster` must have length n; got length ", length(cluster), ".")
    }
    cluster_chr <- .check_cluster_ids(cluster)
    cluster_idx_list <- split(seq_len(n), cluster_chr)
    unique_clusters <- names(cluster_idx_list)
    G <- length(unique_clusters)
    sample_idx_fun <- function() {
      drawn <- sample(unique_clusters, G, replace = TRUE)
      unlist(cluster_idx_list[drawn], use.names = FALSE)
    }
    boot_kind <- sprintf("cluster (%d clusters)", G)
  }
  if (verbose) message(sprintf("  bootstrap kind: %s", boot_kind))

  ## v0.8.1 (audit A1): pre-generate ALL bootstrap indices BEFORE the
  ## replicate loop (mirrors the other bootstrap functions). Pre-v0.8.1
  ## the indices were drawn IN-LOOP, after the binary inversion inside
  ## binary_structural_simulation() had reset the global RNG to a fixed
  ## post-set.seed(sim_seed) state — so replicates 2..n_boot drew
  ## IDENTICAL indices and the bootstrap distribution collapsed.
  .keep_callers_rng()
  set.seed(boot_seed)
  boot_idx_list <- lapply(seq_len(n_boot), function(b) sample_idx_fun())

  per_boot <- vector("list", n_boot)
  n_fail <- 0L
  first_err_msg <- NULL
  pb <- if (progress) utils::txtProgressBar(min = 0, max = n_boot, style = 3)
        else NULL
  if (!is.null(pb)) on.exit(close(pb), add = TRUE)
  for (b in seq_len(n_boot)) {
    ## Tick at the top so the bar still advances on replicates that `next`.
    if (!is.null(pb)) utils::setTxtProgressBar(pb, b)
    if (verbose && !progress && (b %% 10 == 0))
      message(sprintf("  boot %d/%d", b, n_boot))
    idx <- boot_idx_list[[b]]
    Y_b <- Y[idx]; T_b <- T_[idx]
    X_b <- X_design[idx, , drop = FALSE]

    naive_fit_b <- tryCatch(
      suppressWarnings(fit_naive_probit(Y_b, T_b, X_b)),
      error = function(e) NULL
    )
    if (is.null(naive_fit_b) || !isTRUE(naive_fit_b$converged)) {
      n_fail <- n_fail + 1L; next
    }

    ## Map user-supplied benchmark to the fit_naive_probit column name.
    ## fit_naive_probit preserves column names from X_design, so benchmark
    ## should work directly. The treatment is renamed "T_".
    sim_b <- tryCatch(
      suppressWarnings(binary_structural_simulation(
        fit = naive_fit_b,
        treatment = "T_",
        benchmark = benchmark,
        cor_XU_grid = cor_XU_grid, k = k, signs = signs,
        sim_seed = sim_seed,
        inversion_n_sim = inversion_n_sim,
        legacy_k = legacy_k,
        verbose = FALSE
      )),
      error = function(e) .boot_fail(e)
    )
    if (.boot_failed(sim_b)) {
      ## v0.8.1 (audit A2): keep the first underlying error message so
      ## the all-failed stop() below is diagnosable.
      if (is.null(first_err_msg) && inherits(sim_b, "apesens_boot_err")) {
        first_err_msg <- sim_b$msg
      }
      n_fail <- n_fail + 1L; next
    }
    sim_b$boot_rep <- b
    per_boot[[b]] <- sim_b
  }
  per_boot <- per_boot[!vapply(per_boot, is.null, logical(1L))]
  if (length(per_boot) == 0L) {
    stop("All bootstrap replicates failed.",
         if (!is.null(first_err_msg))
           paste0(" First underlying error: ", first_err_msg) else "")
  }
  all_boot <- do.call(rbind, per_boot)

  ## Aggregate.
  key_cols <- c("benchmark", "k", "cor_XU", "s_T", "s_Y")
  key_id <- do.call(paste, c(all_boot[, key_cols], list(sep = "|")))
  groups <- split(seq_len(nrow(all_boot)), key_id, drop = TRUE)
  agg_rows <- lapply(groups, function(idx) {
    sub <- all_boot[idx, , drop = FALSE]
    ape_vec <- sub$ape[!is.na(sub$ape)]
    if (length(ape_vec) == 0L) {
      ape_mean <- ape_sd <- ape_lo <- ape_hi <- NA_real_
    } else {
      ape_mean <- mean(ape_vec)
      ape_sd <- if (length(ape_vec) > 1L) sd(ape_vec) else NA_real_
      ape_lo <- as.numeric(quantile(ape_vec, alpha / 2, names = FALSE))
      ape_hi <- as.numeric(quantile(ape_vec, 1 - alpha / 2, names = FALSE))
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      cor_XU = sub$cor_XU[1L],
      s_T = sub$s_T[1L],
      s_Y = sub$s_Y[1L],
      n_boot_ok = length(ape_vec),
      ape_mean = ape_mean, ape_sd = ape_sd,
      ape_lo = ape_lo, ape_hi = ape_hi,
      stringsAsFactors = FALSE
    )
  })
  agg <- do.call(rbind, agg_rows)
  rownames(agg) <- NULL
  attr(agg, "per_boot")          <- all_boot
  attr(agg, "n_boot")            <- n_boot
  attr(agg, "n_boot_successful") <- n_boot - n_fail
  attr(agg, "alpha")             <- alpha
  attr(agg, "boot_kind")         <- boot_kind
  agg
}

## ============================================================================
## §12.16b — Bootstrap wrapper for binary_structural_simulation_grouped (v0.6.3)
##
## Same case/cluster bootstrap pattern as bootstrap_binary_structural_simulation,
## but wrapped around binary_structural_simulation_grouped (which uses the
## full (K+1)-D inversion by default — v0.6.2). Aggregates per-cell APE
## distribution across resampled replicates.
##
## Cost: each replicate runs a full (K+1)-D inversion (~5-30s) per cor_XU
## value. For n_boot = 100 with 3 cor_XU values, that's 100 * 3 * ~15s = ~75
## min serial. Use n_cores > 1 to parallelize the replicate loop.
##
## For faster bootstrapping at the cost of accuracy, pass
## `use_full_inversion = FALSE` to fall back to the v0.6.1 mixed-scale
## approximation per replicate (~10x faster).
## ============================================================================

bootstrap_binary_structural_simulation_grouped <- function(fit, treatment,
                                                            group_name,
                                                            group_members,
                                                            cor_XU_grid =
                                                              c(0, 0.1, 0.2),
                                                            k = c(1, 2, 3),
                                                            signs = list(
                                                              c( 1L,  1L),
                                                              c( 1L, -1L),
                                                              c(-1L,  1L),
                                                              c(-1L, -1L)),
                                                            n_boot = 100,
                                                            alpha = 0.05,
                                                            cluster = NULL,
                                                            use_full_inversion =
                                                              TRUE,
                                                            inversion_n_sim =
                                                              20000L,
                                                            sim_seed = 42L,
                                                            boot_seed =
                                                              20260518,
                                                            n_cores = 1L,
                                                            progress = TRUE,
                                                            legacy_k = FALSE,
                                                            verbose = FALSE) {
  .Deprecated("apesens", msg = .binary_sim_deprecation())
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  ## v0.8.1 (audit B6): validate names before indexing.
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit). ",
         "Available: ", paste(colnames(mm), collapse = ", "))
  }
  if (!all(group_members %in% colnames(mm))) {
    stop("Group members not in model.matrix(fit): ",
         paste(setdiff(group_members, colnames(mm)), collapse = ", "))
  }
  ## v0.8.1: shared fit / response validation + treatment-linearity guard.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  .check_alpha(alpha)
  .check_n_boot(n_boot)
  ## v0.8.1 (audit A2): force every formal referenced first inside the
  ## worker-shipped run_one_rep() closure. Unforced promises ship as
  ## unevaluated expressions and are re-evaluated on the PSOCK worker,
  ## where the caller's local variables do not exist ("object '...' not
  ## found"). Forcing here makes the closure carry values instead.
  ## (Same pattern as apesens_rv_sim, v0.8.1.)
  force(group_name); force(cor_XU_grid); force(k); force(signs)
  force(sim_seed); force(inversion_n_sim); force(use_full_inversion)
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  Y <- chk$Y
  if (!.is_binary_T(T_)) {
    stop("bootstrap_binary_structural_simulation_grouped() is for binary T only.")
  }
  n <- length(Y)

  ## Resampling strategy
  if (is.null(cluster)) {
    sample_idx_fun <- function() sample.int(n, replace = TRUE)
    boot_kind <- "case"
  } else {
    if (length(cluster) != n) {
      stop("`cluster` must have length n; got length ", length(cluster), ".")
    }
    cluster_chr <- .check_cluster_ids(cluster)
    cluster_idx_list <- split(seq_len(n), cluster_chr)
    unique_clusters <- names(cluster_idx_list)
    G <- length(unique_clusters)
    sample_idx_fun <- function() {
      drawn <- sample(unique_clusters, G, replace = TRUE)
      unlist(cluster_idx_list[drawn], use.names = FALSE)
    }
    boot_kind <- sprintf("cluster (%d clusters)", G)
  }
  if (verbose) message(sprintf("  bootstrap kind: %s", boot_kind))

  ## Pre-generate bootstrap indices (so parallel workers get deterministic
  ## resamples without RNG-state coupling).
  .keep_callers_rng()
  set.seed(boot_seed)
  boot_idx_list <- lapply(seq_len(n_boot), function(b) sample_idx_fun())

  ## Worker function: one replicate.
  run_one_rep <- function(idx) {
    Y_b <- Y[idx]; T_b <- T_[idx]
    X_b <- X_design[idx, , drop = FALSE]
    naive_fit_b <- tryCatch(
      suppressWarnings(fit_naive_probit(Y_b, T_b, X_b)),
      error = function(e) NULL)
    if (is.null(naive_fit_b) || !isTRUE(naive_fit_b$converged)) {
      return(NULL)
    }
    tryCatch(
      suppressWarnings(binary_structural_simulation_grouped(
        fit = naive_fit_b,
        treatment = "T_",
        group_name = group_name,
        group_members = group_members,
        cor_XU_grid = cor_XU_grid, k = k, signs = signs,
        sim_seed = sim_seed,
        inversion_n_sim = inversion_n_sim,
        use_full_inversion = use_full_inversion,
        legacy_k = legacy_k,
        verbose = FALSE)),
      error = function(e) .boot_fail(e))
  }

  per_boot <- .run_boot_reps(boot_idx_list, run_one_rep,
                             n_cores = n_cores, progress = progress,
                             verbose = verbose)

  per_boot_raw <- per_boot
  for (b in seq_along(per_boot)) {
    if (!.boot_failed(per_boot[[b]])) per_boot[[b]]$boot_rep <- b
  }
  per_boot <- per_boot[!vapply(per_boot, .boot_failed, logical(1L))]
  n_fail <- n_boot - length(per_boot)
  if (length(per_boot) == 0L) {
    .boot_all_failed_stop(per_boot_raw)
  }
  .warn_boot_failures(n_fail, n_boot, per_boot_raw)
  all_boot <- do.call(rbind, per_boot)

  ## Aggregate per (benchmark, k, rho_label, s_T, s_Y)
  rho_key <- if (!is.null(all_boot$rho_label)) all_boot$rho_label
              else as.character(all_boot$cor_XU)
  key_id <- do.call(paste, c(list(all_boot$benchmark, all_boot$k, rho_key,
                                   all_boot$s_T, all_boot$s_Y),
                              list(sep = "|")))
  groups <- split(seq_len(nrow(all_boot)), key_id, drop = TRUE)
  agg_rows <- lapply(groups, function(idx) {
    sub <- all_boot[idx, , drop = FALSE]
    ape_vec <- sub$ape[!is.na(sub$ape)]
    if (length(ape_vec) == 0L) {
      ape_mean <- ape_sd <- ape_lo <- ape_hi <- NA_real_
    } else {
      ape_mean <- mean(ape_vec)
      ape_sd <- if (length(ape_vec) > 1L) sd(ape_vec) else NA_real_
      ape_lo <- as.numeric(quantile(ape_vec, alpha / 2, names = FALSE))
      ape_hi <- as.numeric(quantile(ape_vec, 1 - alpha / 2, names = FALSE))
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      cor_XU = sub$cor_XU[1L],
      rho_label = if (!is.null(sub$rho_label)) sub$rho_label[1L]
                   else as.character(sub$cor_XU[1L]),
      s_T = sub$s_T[1L],
      s_Y = sub$s_Y[1L],
      n_boot_ok = length(ape_vec),
      ape_mean = ape_mean, ape_sd = ape_sd,
      ape_lo = ape_lo, ape_hi = ape_hi,
      stringsAsFactors = FALSE)
  })
  agg <- do.call(rbind, agg_rows)
  rownames(agg) <- NULL
  attr(agg, "per_boot")          <- all_boot
  attr(agg, "n_boot")            <- n_boot
  attr(agg, "n_boot_successful") <- n_boot - n_fail
  attr(agg, "alpha")             <- alpha
  attr(agg, "boot_kind")         <- boot_kind
  agg
}

## ============================================================================
## §12.17 — Grouped-benchmark structural inversion (continuous T)
##
## For a group of observed controls, treat them as proxies for a single latent
## factor and invert the group's joint observable R^2s into structural
## parameters (pi_eq, gamma_eq) of a hypothetical single confounder.
##
## Under structural identity with Cor(group, U) = rho:
##   r2_T_group = pi_eq^2 (1-rho^2) / (1 + pi_eq^2 (1-rho^2))
##   r2_Y_group = gamma_eq^2 (1-rho^2) / (1 + (1-rho^2)(pi_eq^2 + gamma_eq^2))
##
## Closed-form inversion:
##   pi_eq^2  = r2_T_group / [(1 - r2_T_group) (1 - rho^2)]
##   gamma_eq^2 = r2_Y_group (1 + (1-rho^2) pi_eq^2) /
##                [(1 - rho^2)(1 - r2_Y_group)]
##
## For multiplier k, scale (pi_U = k*pi_eq, gamma_U = k*gamma_eq) and compute
## implied (R^2_T, R^2_Y) targets via the standard structural-identity formulas.
##
## Caveat: r2_Y_group is computed from the naive (attenuated) probit
## coefficients on group members. Treating it as a structural quantity is
## an approximation. The single-variable Mode 2/3 inversion explicitly
## handles the attenuation via gamma_hat_naive; the group version absorbs it
## into the equivalent-factor parameters. In practice this is the price of
## reducing a vector-valued group to a single equivalent confounder. Users
## who object can supply their own (pi_eq, gamma_eq) priors and query
## sensitivity_sweep() directly at the implied targets.
## ============================================================================

## ============================================================================
## §12.10c — Grouped structural-identity inversion
##
## Inverts a group's JOINT observable (R^2_T, R^2_Y) into the implied
## sensitivity-grid targets (R^2_T_target, R^2_Y_target) under the
## structural-identity assumption that U has the bundle's structural
## strength.
##
## Closed-form formulas (continuous T):
##   pi_eq^2     = r2_T_group / [(1 - r2_T_group)(1 - rho^2)]
##   gamma_eq^2  = r2_Y_group (1 + (1-rho^2) pi_eq^2) /
##                 [(1-rho^2)(1 - r2_Y_group)]
##   r2_T_target = k^2 r2_T_group / [1 + (k^2 - 1) r2_T_group]   (rho-invariant)
##   r2_Y_target = k^2 r2_Y_group (1 + (1-rho^2) pi_eq^2) / D
##              where D involves k and rho-canceling combinations.
##
## Methodological note: because joint partial R^2s already condition on the
## other controls (sufficient-statistic property), the implied targets are
## RHO-INVARIANT. The cor_XU prior only redistributes how the structural
## (pi_eq, gamma_eq) decompose, not how the augmented probit is queried.
## A non-trivial cor_XU envelope for grouped benchmarks would require
## additional structural assumptions about how U correlates with each
## bundle member separately (multivariate prior, not a scalar rho).
##
## For applied users this means: at k = 1 the grouped Mode 3 point estimate
## is what you'd expect from the bundle's observable partial R^2s; the
## envelope widens only via k > 1 or via the bootstrap.
## ============================================================================
## ============================================================================
## §12.11b — Multivariate-rho recovery for grouped Mode 3 (v0.5.3 / v0.6.0)
##
## Internal helper. Given the bundle's joint observables (pi_OLS, gamma_naive,
## Sigma_T, Sigma_Y), recovers structural q_pi and q_gamma_struct under a
## user-supplied per-X correlation prior vec(rho).
##
## Returns list with q_pi, q_gamma_struct, V_X, V_U, status. Used by
## implied_structural_identity_targets_group() when cor_XU is supplied
## as a named numeric vector matching group_members.
##
## (The derivation is in the project's development notes, not in the package.)
## ============================================================================

## Convenience wrapper: extract standardized residualized observables for
## the bundle and call .multirho_recover to get the structural q's. Returns
## the same result schema as implied_structural_identity_targets_group()'s
## "structural" branch, with the multivariate-rho-correct targets.
## Moments that the grouped inversion needs, in the space of the bundle
## residualized on the other controls and standardized: the OLS coefficients
## of T (p), the naive probit coefficients per SD (g), the correlation matrix
## of the bundle (Sigma) and the observed Var(T | X) (w2).
.group_moments <- function(group_members, Y, T_vec, X_design, naive_fit) {
  K <- length(group_members)
  X_minus_G <- X_design[, setdiff(colnames(X_design), group_members),
                         drop = FALSE]
  if (ncol(X_minus_G) < 1L) {
    stop("Group covers every column; need at least an intercept after ",
         "partialling.")
  }

  ## --- Residualize bundle on X_minus, standardize ---
  G_res_T <- vapply(group_members,
                     function(g) .residualize(X_design[, g], X_minus_G),
                     numeric(length(T_vec)))
  if (!is.matrix(G_res_T)) G_res_T <- matrix(G_res_T, ncol = 1L)
  sd_T <- apply(G_res_T, 2L, sd)
  if (any(sd_T < 1e-9)) {
    stop("Group member becomes degenerate after residualizing on X_minus.")
  }
  G_res_T_std <- sweep(G_res_T, 2L, sd_T, "/")
  Sigma_T <- cor(G_res_T)

  ## OLS of T (residualized on X_minus) on standardized bundle residuals,
  ## plus the residual variance of T given (X_minus, bundle) for the B2 fix.
  T_res <- .residualize(T_vec, X_minus_G)
  fit_T_on_G <- lm(T_res ~ G_res_T_std - 1)
  pi_tilde <- as.numeric(coef(fit_T_on_G)[seq_len(K)])
  w2_obs <- stats::var(stats::residuals(fit_T_on_G))

  ## Naive probit's coefficients on the bundle, converted to the
  ## standardized X_minus-residual scale (per SD of G_res_T columns).
  gamma_naive_orig <- coef(naive_fit)[group_members]
  gamma_naive_tilde <- as.numeric(gamma_naive_orig * sd_T)
  list(p = pi_tilde, g = gamma_naive_tilde, Sigma = Sigma_T, w2 = w2_obs)
}

.implied_structural_group_multirho <- function(group_name, group_members,
                                                rho_vec, k,
                                                Y, T_vec, X_design,
                                                naive_fit, vcov_fun) {
  ## v0.8.0 REWRITE. Inputs to .multirho_recover now all live in the
  ## T-side space (bundle residualized on X_minus, standardized):
  ##   - gamma_naive is scaled by sd_T (pre-v0.8.0 used sd_Y, the
  ##     (T, X_minus)-residual sd — a different space than Sigma_T).
  ##   - the observed Var(T | X_minus, bundle) identifies the structural
  ##     T-error variance s2 (B2 fix) instead of assuming s2 = 1.
  ##   - v0.9.3: the inversion is done under the proposed k (the group's
  ##     loadings are recovered in the model in which U is k times as strong
  ##     as the group), with the observed Var(T | X) held fixed. Versions
  ##     <= 0.9.2 inverted at k = 1 and scaled, holding s2 fixed.
  K <- length(group_members)
  mo <- .group_moments(group_members, Y, T_vec, X_design, naive_fit)

  ## v0.9.3: a group of one follows the signed scalar rule: U is oriented
  ## like the benchmark and (pi_U, gamma_U) = k (pi_j, gamma_j). Matching
  ## magnitudes, as below, would add at k > 1 a second solution in which the
  ## benchmark's own coefficient has the opposite sign of the confounder's.
  if (K == 1L) {
    rho1 <- as.numeric(rho_vec[[1L]])
    sc <- suppressWarnings(.implied_structural_identity_targets_continuous(
      group_members[[1L]], Y, T_vec, X_design, naive_fit = naive_fit,
      cor_XU = rho1, k = k, gamma_max = Inf))
    ok <- identical(sc$status, "ok")
    return(list(
      pi = sc$pi, cor_XU = rho_vec, k = k,
      gamma_struct = sc$gamma_struct,
      gamma_struct_opp = sc$gamma_struct,
      r2_T_group_obs = NA_real_, r2_Y_group_obs = NA_real_,
      q_pi = if (ok) sc$pi^2 else NA_real_,
      q_gamma_naive = NA_real_,
      q_gamma_struct = if (ok) sc$gamma_struct^2 else NA_real_,
      V_X = 1 - rho1^2,
      V_U = if (ok) (1 - rho1^2) * (1 - sc$r2_T) else NA_real_,
      s2 = sc$s2,
      r2_T = sc$r2_T, r2_Y = sc$r2_Y, r2_Y_opp = sc$r2_Y,
      sign_product = sc$sign_product,
      group_members = group_members, n_vars = K,
      treatment_type = "continuous",
      interpretation = "structural_multirho",
      status = sc$status, status_opp = sc$status))
  }

  ## Two or more members: every solution of the two magnitude restrictions
  ## under the proposed k (see .group_recover_under_k). `solutions` holds
  ## them all; the top-level fields describe the first solution of each
  ## orientation (smallest treatment loading, then smallest outcome loading),
  ## which is the only one in the regular case.
  rec <- .group_recover_under_k(pi_OLS = mo$p, gamma_naive = mo$g,
                                Sigma_T = mo$Sigma, rho_vec = rho_vec,
                                var_T_resid = mo$w2, k = k)
  sol <- rec$solutions
  pick <- function(o) {
    if (is.null(sol) || nrow(sol) == 0L) return(NULL)
    s <- sol[sol$orientation == o | sol$orientation == 0, , drop = FALSE]
    if (nrow(s) == 0L) NULL else s[1L, , drop = FALSE]
  }
  main <- pick(1)
  opp  <- pick(-1)
  first <- if (!is.null(main)) main else opp
  nz <- function(s, col) if (is.null(s)) NA_real_ else s[[col]]

  list(
    ## loadings are reported per unit of the group's own strength (x / k and
    ## y / k), so that at k = 1 they are the confounder's loadings as before
    pi = nz(first, "x") / k,
    cor_XU = rho_vec, k = k,
    gamma_struct = nz(main, "y") / k,
    gamma_struct_opp = nz(opp, "y") / k,
    r2_T_group_obs = NA_real_,  ## not directly comparable
    r2_Y_group_obs = NA_real_,
    q_pi = (nz(first, "x") / k)^2,
    q_gamma_naive = NA_real_,
    q_gamma_struct = (nz(main, "y") / k)^2,
    V_X = rec$V_X,
    V_U = nz(first, "v"),
    s2 = nz(first, "s2"),
    r2_T = nz(first, "r2_T"),
    r2_T_opp = nz(opp, "r2_T"),
    r2_Y = nz(main, "r2_Y"),
    r2_Y_opp = nz(opp, "r2_Y"),
    solutions = sol,
    n_solutions = if (is.null(sol)) 0L else nrow(sol),
    group_members = group_members,
    n_vars = K,
    treatment_type = "continuous",
    interpretation = "structural_multirho",
    status = rec$status,
    status_opp = rec$status_opp
  )
}

## ---------------------------------------------------------------------------
## After 1.0.3: one number for the correlation of U with a group of two or
## more variables.
##
## The inversion needs the vector of correlations of U with the members. One
## number given to every member (the rule up to 1.0.3) describes a different
## confounder for every coding of the group: U's correlations with x and x^2,
## with x centred and its square, or with two orthogonal polynomials are
## different numbers for the same U. |r| is therefore the multiple correlation
## of U with the group, sqrt(rho' Sigma^-1 rho), which no recoding changes,
## and the solution is taken over all vectors rho with a multiple correlation
## of at most |r|:
##   r < 0 : the strongest confounding among them (largest shift of the APE),
##   r > 0 : the weakest.
## For one variable the vectors are the numbers in [-|r|, |r|], and the two
## ends are the solutions at -|r| and at |r| (U oriented like the benchmark).
##
## In coordinates in which Sigma is the identity the restrictions depend on
## rho through three numbers: its component along the group's treatment index
## (a), its component across it in the plane of the two indices (b), and its
## length. A group of three or more variables needs one more axis, orthogonal
## to both indices.
## ---------------------------------------------------------------------------
.group_axes <- function(mo) {
  L <- tryCatch(chol(mo$Sigma), error = function(e) NULL)
  if (is.null(L)) return(NULL)
  p <- as.numeric(L %*% mo$p)
  g <- as.numeric(L %*% mo$g)
  P <- sqrt(sum(p^2)); G <- sqrt(sum(g^2))
  if (!is.finite(P) || !is.finite(G) || P < 1e-12 || G < 1e-12) return(NULL)
  u1 <- p / P
  g1 <- sum(g * u1)
  rest <- g - g1 * u1
  g2 <- sqrt(sum(rest^2))
  u2 <- if (g2 > 1e-10 * G) rest / g2 else
    qr.Q(qr(cbind(u1)), complete = TRUE)[, 2L]
  axes <- cbind(u1, u2)
  if (length(p) > 2L) {
    axes <- cbind(axes, qr.Q(qr(axes), complete = TRUE)[, 3L])
  }
  ## to_rho %*% point = the correlations with the standardized members
  list(P = P, G = G, g1 = g1, g2 = g2, w2 = mo$w2,
       to_rho = crossprod(L, axes))
}

## Starting points of the search: the unit ball in two or three dimensions.
.ball_points <- function(d) {
  ang <- seq(0, 2 * pi, length.out = 73L)[-73L]
  el <- if (d > 2L) seq(0, pi / 2, length.out = 7L) else 0
  one <- cbind(as.numeric(outer(cos(ang), cos(el))),
               as.numeric(outer(sin(ang), cos(el))))
  if (d > 2L) one <- cbind(one, rep(sin(el), each = length(ang)))
  rbind(one, one * 2 / 3, one / 3, 0)
}

## The points tried around the best one so far, in units of the step.
.ball_box <- function(d) {
  s <- c(-1, -0.5, 0, 0.5, 1)
  cbind(s[rep(1:5, times = 5L^(d - 1L))],
        s[rep(rep(1:5, each = 5L), times = 5L^(d - 2L))],
        if (d > 2L) s[rep(1:5, each = 25L)])
}

## The algebra of .group_recover_under_k() for one orientation `sp`, at many
## correlation vectors at once (rows of `pts`, in the axes above).
##   hi, lo : the largest and the smallest b_T * |z| among the solutions (up to
##            four; NA = none); the implied APE is (beta_T - sp * b_T |z|) M.
##   margin : positive where a solution exists, falling through zero where the
##            last one disappears.
.group_shift <- function(ax, pts, k, sp) {
  a <- pts[, 1L]; b <- pts[, 2L]
  off2 <- b * b
  if (ncol(pts) > 2L) off2 <- off2 + pts[, 3L]^2
  len2 <- a * a + off2
  kk <- 1 / k^2
  q <- 1 - len2
  ## positive roots of A t^2 + 2 h t - S2 = 0; `fold` is negative without one
  pos <- function(A, h, S2) {
    disc <- h * h + A * S2
    s <- sqrt(abs(disc))
    up <- !is.na(h) & h > 0
    one <- (s - h) / A
    one[up] <- (S2 / (h + s))[up]
    fold <- disc / (h * h)
    fold[A <= 0 & !up] <- -1
    fold[A > 0] <- 1
    one[fold < 0] <- NA_real_
    two <- NULL
    twice <- which(A < 0 & up & disc >= 0)
    if (length(twice) > 0L) {
      two <- rep(NA_real_, length(A))
      two[twice] <- ((h + s) / -A)[twice]
    }
    list(one, two, fold = fold)
  }
  tr <- pos(kk - len2, ax$P * a, ax$P^2)
  hi <- lo <- rep(NA_real_, length(a))
  margin <- rep(-Inf, length(a))
  for (i in 1:2) {
    x <- tr[[i]]
    if (is.null(x)) next
    m_T <- 1 - q * x * x / ax$w2
    none <- is.na(x)
    x[m_T <= 1e-12] <- NA_real_
    b_T <- x * q / ax$w2
    v <- q * m_T
    e1 <- a - b_T * ax$P
    yr <- pos(kk - e1 * e1 - off2, sp * (ax$g1 * e1 + ax$g2 * b), ax$G^2)
    for (j in 1:2) {
      z <- yr[[j]]
      if (is.null(z)) next
      z[v * z * z >= 1 - 1e-12] <- NA_real_
      hi <- pmax(hi, b_T * z, na.rm = TRUE)
      lo <- pmin(lo, b_T * z, na.rm = TRUE)
    }
    m <- pmin(tr$fold, m_T, yr$fold, 1 - v * yr[[1L]]^2, na.rm = TRUE)
    if (i == 2L) m[none] <- -Inf
    margin <- pmax(margin, m)
  }
  list(hi = hi, lo = lo, margin = margin)
}

## The solution at the correlation number r (see above) for one multiple k and
## one orientation sp = s_T * s_Y. `start` is an optional further starting
## point (the `point` of an earlier result).
## r < 0 has a value only when every correlation vector has a solution
## (status "partly_infeasible" otherwise): the strongest confounding among
## those that have one lies at the edge of what is feasible. r > 0 has a value
## as soon as one vector has a solution.
.group_extreme <- function(mo, r, k, sp, start = NULL, axes = .group_axes(mo)) {
  R <- abs(r)
  at <- function(point) {
    rho <- as.numeric(axes$to_rho %*% point)
    rec <- .group_recover_under_k(pi_OLS = mo$p, gamma_naive = mo$g,
                                  Sigma_T = mo$Sigma, rho_vec = rho,
                                  var_T_resid = mo$w2, k = k)
    s <- rec$solutions
    if (!is.null(s)) s <- s[s$orientation == sp, , drop = FALSE]
    list(rho = rho, status = if (sp > 0) rec$status else rec$status_opp,
         sol = if (is.null(s) || nrow(s) == 0L) NULL else s)
  }
  pts <- rbind(R * .ball_points(ncol(axes$to_rho)), start)
  ev <- .group_shift(axes, pts, k, sp)
  big <- function(e) {                        # Inf where there is no solution
    m <- e$hi
    m[is.na(m)] <- Inf
    m
  }
  small <- function(e) {                      # -Inf where there is none
    m <- -e$lo
    m[is.na(m)] <- -Inf
    m
  }
  box <- .ball_box(ncol(pts))
  climb <- function(f) {
    val <- f(ev)
    x <- pts[which.max(val), ]; best <- max(val)
    h <- R / 3
    while (h > 1e-8 * R && is.finite(best)) {
      cand <- h * box + rep(x, each = nrow(box))
      len <- sqrt(rowSums(cand^2))
      far <- len > R
      cand[far, ] <- cand[far, , drop = FALSE] * (R / len[far])
      val <- f(.group_shift(axes, cand, k, sp))
      if (max(val) > best) { best <- max(val); x <- cand[which.max(val), ] }
      h <- 0.4 * h
    }
    list(point = x, value = best)
  }
  none <- function(point, status = NULL) {
    lim <- at(point)$status
    list(status = if (is.null(status)) lim else status, limit = lim,
         sol = NULL, rho = NULL, point = NULL)
  }
  exists <- !is.na(ev$hi)
  if (r < 0) {
    if (!any(exists)) return(none(pts[which.min(ev$margin), ]))
    edge <- climb(function(e) -e$margin)
    if (edge$value >= 0) return(none(edge$point, "partly_infeasible"))
    end <- climb(big)
    if (!is.finite(end$value)) return(none(end$point, "partly_infeasible"))
    value <- end$value
  } else {
    if (!any(exists)) {
      near <- climb(function(e) e$margin)
      if (near$value <= 0) return(none(near$point))
      pts <- rbind(pts, near$point)
      ev <- .group_shift(axes, pts, k, sp)
    }
    end <- climb(small)
    if (!is.finite(end$value)) return(none(end$point))
    value <- -end$value
  }
  res <- at(end$point)
  if (is.null(res$sol)) return(none(end$point))
  i <- which.min(abs(res$sol$b_T * abs(res$sol$z) - value))
  list(status = "ok", limit = NA_character_, sol = res$sol[i, , drop = FALSE],
       rho = res$rho, point = end$point)
}

## Target object of a group of two or more variables at the correlation number
## r: like .implied_structural_group_multirho(), with one solution per
## orientation and the member correlations behind each (`rho`, `rho_opp`).
.implied_structural_group_ball <- function(group_members, r, k, Y, T_vec,
                                           X_design, naive_fit) {
  mo <- .group_moments(group_members, Y, T_vec, X_design, naive_fit)
  axes <- .group_axes(mo)
  if (is.null(axes)) return(NULL)
  main <- .group_extreme(mo, r, k, 1, axes = axes)
  opp  <- .group_extreme(mo, r, k, -1, axes = axes)
  sol <- rbind(main$sol, opp$sol)
  first <- if (!is.null(main$sol)) main$sol else opp$sol
  nz <- function(s, col) if (is.null(s)) NA_real_ else s[[col]]
  nm <- function(v) if (is.null(v)) NULL else stats::setNames(v, group_members)
  list(
    pi = nz(first, "x") / k,
    cor_XU = r, k = k,
    gamma_struct = nz(main$sol, "y") / k,
    gamma_struct_opp = nz(opp$sol, "y") / k,
    r2_T_group_obs = NA_real_, r2_Y_group_obs = NA_real_,
    q_pi = (nz(first, "x") / k)^2,
    q_gamma_naive = NA_real_,
    q_gamma_struct = (nz(main$sol, "y") / k)^2,
    V_X = NA_real_,
    V_U = nz(first, "v"), s2 = nz(first, "s2"),
    r2_T = nz(first, "r2_T"), r2_T_opp = nz(opp$sol, "r2_T"),
    r2_Y = nz(main$sol, "r2_Y"), r2_Y_opp = nz(opp$sol, "r2_Y"),
    solutions = sol,
    n_solutions = if (is.null(sol)) 0L else nrow(sol),
    rho = nm(main$rho), rho_opp = nm(opp$rho),
    group_members = group_members, n_vars = length(group_members),
    treatment_type = "continuous",
    interpretation = "structural_multiple_correlation",
    status = main$status, status_opp = opp$status,
    limit = main$limit, limit_opp = opp$limit
  )
}

.multirho_recover <- function(pi_OLS, gamma_naive,
                              Sigma_T, rho_vec,
                              var_T_resid = NULL, s2_fixed = NULL,
                              Sigma_Y = NULL) {
  ## v0.8.0 REWRITE (B4 fix).
  ##
  ## All inputs live in ONE space: the bundle residualized on X_minus and
  ## standardized per column (correlation matrix Sigma_T, diag = 1).
  ##   pi_OLS      : OLS coefficients of T on the standardized bundle.
  ##   gamma_naive : naive probit coefficients on the bundle, PER SD of the
  ##                 X_minus-residualized bundle (gamma_raw * sd_T).
  ##   rho_vec     : Cor(U, X_i) for the standardized bundle members.
  ##   var_T_resid : observed Var(T | X_minus, bundle); identifies the
  ##                 structural T-error variance s2 (continuous T; B2 fix).
  ##   s2_fixed    : set s2 directly. Binary T passes 1 (exact under the
  ##                 latent-probit normalization).
  ##   Sigma_Y     : DEPRECATED, ignored (pre-v0.8.0 signature kept so old
  ##                 scripts fail soft rather than positionally misbind).
  ##
  ## Model: T = X' pi_b + pi_U U + xi (Var xi = s2);
  ##        Y* = beta T + X' gamma_b + gamma_U U + ... + eps(1).
  ## Exact Gaussian population identities:
  ##   pi_OLS = pi_b + pi_U Sigma^{-1} rho
  ##   g := gamma_naive = (gamma_b + gamma_U b_X) / sigma_c, with
  ##     b_X = Sigma^{-1} rho (1 - a_T pi_U) - a_T pi_b,
  ##     a_T = pi_U V_X / w2,  V_X = 1 - rho' Sigma^{-1} rho,
  ##     w2  = pi_U^2 V_X + s2,  V_U = Var(U|T,X) = V_X s2 / w2,
  ##     sigma_c^2 = 1 + gamma_U^2 V_U.
  ## Structural identity ("U as strong as the bundle"):
  ##   pi_U^2    = pi_b'    Sigma pi_b      (T side)
  ##   gamma_U^2 = gamma_b' Sigma gamma_b   (Y side)
  ##
  ## T side: substituting pi_b = pi_OLS - pi_U Sigma^{-1} rho yields
  ##   pi_U^2 (1 - c) + 2 b pi_U - a = 0,
  ##   a = pi_OLS' Sigma pi_OLS,  b = pi_OLS' rho,  c = rho' Sigma^{-1} rho.
  ## (Pre-v0.8.0 used b = pi'Sigma rho and c = rho'Sigma rho — exact only
  ## at Sigma = I.)
  ##
  ## Y side: substituting gamma_b = sigma_c g - gamma_U b_X into the
  ## identity, with u = gamma_U^2, P = g'Sigma g, Q = g'Sigma b_X,
  ## R = b_X'Sigma b_X, alpha = 1 - R - V_U P and s = sign(gamma_U):
  ##   u alpha - P = -2 s sqrt(u (1 + u V_U)) Q                  (*)
  ## Squaring gives (alpha^2 - 4 Q^2 V_U) u^2 - (2 alpha P + 4 Q^2) u
  ## + P^2 = 0. Every nonnegative root of the squared equation satisfies
  ## (*) for one sign s (for both when Q = 0), so each root belongs to one
  ## orientation of the outcome loading relative to the orientation of U
  ## fixed on the T side.
  ##
  ## v0.9.1: roots are classified by that sign and returned per
  ## orientation. The identity fixes gamma_U^2 only, so both orientations
  ## are solutions:
  ##   K >= 2 : `gamma_U` (and the other top-level Y-side fields) is the
  ##            gamma_U > 0 solution, for sign branches with
  ##            s_T * s_Y = +1; `opp` holds the gamma_U < 0 solution, for
  ##            branches with s_T * s_Y = -1.
  ##   K == 1 : U is oriented like the benchmark, so gamma_U takes the sign
  ##            of the benchmark's naive coefficient and that one solution
  ##            serves every branch (`opp` repeats it). This reproduces the
  ##            single-variable inversion for either sign of either loading.
  ## A sign with no root gets status "ceiling_exceeded", never the other
  ## sign's root.
  ## Versions 0.8.0-0.9.0 kept the root with the smallest residual in (*)
  ## written for s = +1 and returned gamma_U = +sqrt(u). That is the
  ## gamma_U < 0 root relabelled whenever no gamma_U > 0 root exists, it is
  ## the wrong root for a one-member group that loads negatively on Y, and
  ## it made every grouped result depend on the coding of Y.
  ## (Pre-v0.8.0 took min(root) unconditionally, and computed a_T/b_X with
  ## incorrect formulas — see the verification report.)
  K <- length(rho_vec)
  rho <- as.numeric(rho_vec)
  if (!is.numeric(rho) || length(pi_OLS) != K ||
      length(gamma_naive) != K ||
      !identical(dim(Sigma_T), c(K, K))) {
    stop(".multirho_recover: dim mismatch.")
  }
  .fail <- function(status, q_pi = NA_real_, V_X = NA_real_,
                    V_U = NA_real_, s2 = NA_real_, pi_U = NA_real_) {
    list(status = status, q_pi = q_pi, q_gamma_struct = NA_real_,
         V_X = V_X, V_U = V_U, s2 = s2,
         pi_U = pi_U, gamma_U = NA_real_)
  }
  if (any(abs(rho) >= 1)) return(.fail("rho_out_of_range"))
  Sigma_inv <- tryCatch(solve(Sigma_T), error = function(e) NULL)
  if (is.null(Sigma_inv)) return(.fail("Sigma_T_singular"))
  Si_rho <- as.numeric(Sigma_inv %*% rho)
  c_val <- sum(rho * Si_rho)
  if (1 - c_val <= 1e-9) return(.fail("rho_norm_at_unit"))
  V_X <- 1 - c_val

  ## --- T side ---
  a <- as.numeric(t(pi_OLS) %*% Sigma_T %*% pi_OLS)
  b <- sum(pi_OLS * rho)
  disc_T <- b^2 + a * (1 - c_val)
  if (disc_T < 0) return(.fail("T_discriminant_negative", V_X = V_X))
  ## Root orientation (v0.8.3). Both roots satisfy the structural identity:
  ## they are the two orientations of U at the stated rho (the model is
  ## invariant under (U, pi_U, gamma_U, rho) -> (-U, -pi_U, -gamma_U, -rho),
  ## so the other root at rho equals this root at -rho). For a SINGLE-member
  ## group orient U like the benchmark itself (sign(pi_U) = sign(pi_OLS)),
  ## which reproduces the single-variable inversion pi = pi_OLS/(1 + rho)
  ## for either sign of the loading; pre-0.8.3 took the nonnegative root
  ## unconditionally, giving magnitude |pi_OLS|/(1 - rho) when pi_OLS < 0.
  ## For K >= 2 the nonnegative root is kept: U is oriented to load
  ## nonnegatively on T and rho is read relative to that orientation (use a
  ## cor_XU grid symmetric about zero for bundles with mixed-sign loadings).
  root_sgn <- if (K == 1L && pi_OLS[1L] < 0) -1 else 1
  pi_U <- (-b + root_sgn * sqrt(disc_T)) / (1 - c_val)
  if (K > 1L && pi_U < 0) pi_U <- 0   # cannot occur for a >= 0; numerical guard
  q_pi <- pi_U^2
  pi_b_struct <- pi_OLS - pi_U * Si_rho

  ## --- structural T-error variance s2 (B2 fix) ---
  if (!is.null(s2_fixed)) {
    s2 <- s2_fixed
  } else {
    if (is.null(var_T_resid)) {
      stop(".multirho_recover: supply var_T_resid (continuous T) or ",
           "s2_fixed (binary T).")
    }
    s2 <- var_T_resid - q_pi * V_X
    if (!is.finite(s2) || s2 <= 1e-9) {
      return(.fail("t_residual_infeasible", q_pi = q_pi, V_X = V_X,
                   s2 = s2, pi_U = pi_U))
    }
  }
  w2 <- q_pi * V_X + s2
  a_T <- pi_U * V_X / w2
  V_U <- V_X * s2 / w2

  ## --- Y side ---
  g <- as.numeric(gamma_naive)
  b_X <- Si_rho * (1 - a_T * pi_U) - a_T * pi_b_struct
  P <- as.numeric(t(g) %*% Sigma_T %*% g)
  Q <- as.numeric(t(g) %*% Sigma_T %*% b_X)
  R <- as.numeric(t(b_X) %*% Sigma_T %*% b_X)
  alpha_q <- 1 - R - V_U * P
  A <- alpha_q^2 - 4 * Q^2 * V_U
  B <- -(2 * alpha_q * P + 4 * Q^2)
  C <- P^2

  if (abs(A) < 1e-12) {
    candidates <- if (abs(B) > 1e-12) -C / B else numeric(0)
  } else {
    disc_Y <- B^2 - 4 * A * C
    if (disc_Y < 0) {
      return(.fail("Y_discriminant_negative", q_pi = q_pi, V_X = V_X,
                   V_U = V_U, s2 = s2, pi_U = pi_U))
    }
    candidates <- c((-B + sqrt(disc_Y)) / (2 * A),
                    (-B - sqrt(disc_Y)) / (2 * A))
  }
  candidates <- candidates[is.finite(candidates) & candidates >= 0]
  if (length(candidates) == 0L) {
    return(.fail("Y_no_nonneg_root", q_pi = q_pi, V_X = V_X,
                 V_U = V_U, s2 = s2, pi_U = pi_U))
  }
  ## Orientation of each root (v0.9.1). At a root of the squared equation
  ## the two sides of (*) have equal magnitude, so (*) holds for
  ## s = -sign((u alpha - P) * Q). A root at which both sides vanish
  ## (Q = 0) serves both orientations.
  lin <- candidates * alpha_q - P
  rhs <- 2 * sqrt(candidates * (1 + candidates * V_U)) * Q
  tol_r <- 1e-9 * pmax(abs(candidates * alpha_q), P, 1e-300)
  s_root <- ifelse(abs(lin) <= tol_r & abs(rhs) <= tol_r, 0,
                   -sign(lin) * sign(rhs))
  .solve_side <- function(s) {
    ok <- candidates[s_root == s | s_root == 0]
    if (length(ok) == 0L) {
      ## No solution with this orientation: the bundle's naive outcome
      ## coefficients exceed what a confounder of equal strength and this
      ## orientation can produce (the grouped form of the single-variable
      ## feasibility ceiling).
      return(list(status = "ceiling_exceeded",
                  q_gamma_struct = NA_real_, gamma_U = NA_real_,
                  gamma_b_struct = rep(NA_real_, K)))
    }
    ## Two roots of one sign can occur; the smaller one continues the
    ## regular single-root case.
    u <- min(ok)
    gamma_U <- s * sqrt(u)
    list(status = "ok",
         q_gamma_struct = u,      # = gamma_U^2 (bundle joint norm; v0.8.0)
         gamma_U = gamma_U,
         gamma_b_struct = sqrt(1 + u * V_U) * g - gamma_U * b_X)
  }
  if (K == 1L) {
    main <- .solve_side(if (g[1L] < 0) -1 else 1)
    opp <- main
  } else {
    main <- .solve_side(1)
    opp  <- .solve_side(-1)
  }

  list(status = main$status,
       q_pi = q_pi,
       q_gamma_struct = main$q_gamma_struct,
       V_X = V_X, V_U = V_U, s2 = s2, w2 = w2,
       pi_U = pi_U, gamma_U = main$gamma_U,
       pi_b_struct = pi_b_struct,
       gamma_b_struct = main$gamma_b_struct,
       b_X = b_X,
       opp = opp)
}

## ---------------------------------------------------------------------------
## v0.9.3: grouped structural inversion under the proposed multiplier k.
##
## Inputs live in the space of the bundle residualized on the remaining
## controls and standardized per column (correlation matrix Sigma), exactly
## as for .multirho_recover():
##   p = pi_OLS      OLS coefficients of T on the standardized bundle,
##   g = gamma_naive naive probit coefficients per SD of the bundle,
##   rho             Cor(U, bundle member),  d = Sigma^{-1} rho,
##   q = 1 - rho' d  Var(U | X),             w2 = observed Var(T | X).
## Strength is the standard deviation of the group's contribution to each
## structural index. With x = pi_U and y = gamma_U the hypothesis at k is
##   x^2 = k^2 pi_b' Sigma pi_b,     y^2 = k^2 gamma_b' Sigma gamma_b,
## where (pi_b, gamma_b) are the group's coefficients in the same full model.
##   T side:  pi_b = p - x d  gives
##     (k^-2 - rho' d) x^2 + 2 (p' rho) x - p' Sigma p = 0.
##   For each real root with q x^2 < w2:
##     b_T = x q / w2,  v = Var(U | T, X) = q (1 - q x^2 / w2),  e = d - b_T p,
##     g = (gamma_b + y e) / S,  S = sqrt(1 + v y^2),  z = y / S, and
##     (k^-2 - e' Sigma e) z^2 + 2 (g' Sigma e) z - g' Sigma g = 0.
##   Each real root with v z^2 < 1 gives y = z / sqrt(1 - v z^2),
##   R2_T = q x^2 / w2 and R2_Y = v z^2.
## Orientation: U is oriented to load nonnegatively on T (x >= 0; read rho
## relative to that orientation, as before). The sign of z is then the sign
## product s_T * s_Y of the solution. At k = 1 each orientation has at most
## one solution in the regular case and the result equals .multirho_recover().
## At k > 1 several solutions of one orientation can exist; ALL are returned,
## ordered by x and then |z|.
## Statuses (per orientation): "ok"; "ceiling_exceeded" (no outcome root of
## that orientation with R2_Y < 1); for both orientations at once
## "T_no_admissible_root" and "t_residual_infeasible" (every treatment root
## has R2_T >= 1), plus the input checks of .multirho_recover().
## ---------------------------------------------------------------------------
.group_recover_under_k <- function(pi_OLS, gamma_naive, Sigma_T, rho_vec,
                                   var_T_resid, k = 1) {
  K <- length(rho_vec)
  rho <- as.numeric(rho_vec)
  p <- as.numeric(pi_OLS)
  g <- as.numeric(gamma_naive)
  if (length(p) != K || length(g) != K ||
      !identical(dim(Sigma_T), c(K, K))) {
    stop(".group_recover_under_k: dim mismatch.")
  }
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k <= 0) {
    stop(".group_recover_under_k: k must be a positive number.")
  }
  w2 <- var_T_resid
  if (!is.finite(w2) || w2 <= 0) {
    stop(".group_recover_under_k: var_T_resid must be positive.")
  }
  .none <- function(status, V_X = NA_real_, n_x = 0L) {
    list(status = status, status_opp = status, solutions = NULL,
         V_X = V_X, w2 = w2, n_x_roots = n_x)
  }
  if (any(abs(rho) >= 1)) return(.none("rho_out_of_range"))
  Sigma_inv <- tryCatch(solve(Sigma_T), error = function(e) NULL)
  if (is.null(Sigma_inv)) return(.none("Sigma_T_singular"))
  d <- as.numeric(Sigma_inv %*% rho)
  c_val <- sum(rho * d)
  if (1 - c_val <= 1e-9) return(.none("rho_norm_at_unit"))
  q <- 1 - c_val

  ## real roots of a2 t^2 + a1 t + a0 = 0 (a linear equation when a2 = 0)
  quad <- function(a2, a1, a0) {
    scale <- max(abs(a2), abs(a1), abs(a0))
    if (!is.finite(scale) || scale == 0) return(numeric(0))
    if (abs(a2) <= 1e-12 * scale) {
      if (abs(a1) <= 1e-12 * scale) return(numeric(0))
      return(-a0 / a1)
    }
    disc <- a1^2 - 4 * a2 * a0
    if (disc < 0) return(numeric(0))
    unique(c((-a1 + sqrt(disc)) / (2 * a2), (-a1 - sqrt(disc)) / (2 * a2)))
  }

  ## --- T side ---
  a_pp <- as.numeric(t(p) %*% Sigma_T %*% p)
  xs <- quad(k^-2 - c_val, 2 * sum(p * rho), -a_pp)
  xs <- xs[is.finite(xs) & xs >= 0]
  if (length(xs) == 0L) return(.none("T_no_admissible_root", V_X = q))
  xs <- sort(xs[q * xs^2 < w2 * (1 - 1e-12)])
  if (length(xs) == 0L) return(.none("t_residual_infeasible", V_X = q))

  ## --- Y side, for every admissible treatment root ---
  P <- as.numeric(t(g) %*% Sigma_T %*% g)
  rows <- list()
  for (ix in seq_along(xs)) {
    x <- xs[ix]
    b_T <- x * q / w2
    v <- q * (1 - q * x^2 / w2)
    e <- d - b_T * p
    Qe <- as.numeric(t(g) %*% Sigma_T %*% e)
    Re <- as.numeric(t(e) %*% Sigma_T %*% e)
    zs <- quad(k^-2 - Re, 2 * Qe, -P)
    zs <- zs[is.finite(zs) & v * zs^2 < 1 - 1e-12]
    for (z in zs) {
      rows[[length(rows) + 1L]] <- data.frame(
        root_T = ix, x = x, z = z, y = z / sqrt(1 - v * z^2),
        orientation = if (abs(z) <= 1e-12 * max(1, sqrt(P))) 0 else sign(z),
        r2_T = q * x^2 / w2, r2_Y = v * z^2,
        b_T = b_T, v = v, s2 = w2 - q * x^2)
    }
  }
  if (length(rows) == 0L) {
    return(.none("ceiling_exceeded", V_X = q, n_x = length(xs)))
  }
  sol <- do.call(rbind, rows)
  sol <- sol[order(sol$x, abs(sol$z)), , drop = FALSE]
  rownames(sol) <- NULL
  has <- function(o) any(sol$orientation == o | sol$orientation == 0)
  list(status = if (has(1)) "ok" else "ceiling_exceeded",
       status_opp = if (has(-1)) "ok" else "ceiling_exceeded",
       solutions = sol, V_X = q, w2 = w2, n_x_roots = length(xs))
}

## Solutions of a structural-target object that belong to one sign product
## sp = s_T * s_Y, as a data frame (root, r2_T, r2_Y, gamma, pi, own), or
## NULL with the status that explains why there is none.
##   - Grouped inversion with two or more members: the solutions whose
##     orientation is sp. Each is the hypothesis's own branch (own = TRUE).
##   - Single benchmark and group of one: one coordinate, used for every
##     sign branch as in earlier versions. Only the branch with
##     sp = sign(pi * gamma) is the hypothesis "U = k times the benchmark";
##     `own` marks it.
.structural_branch_solutions <- function(tgt, sp) {
  if (is.null(tgt)) return(list(status = "tgt_failed", sols = NULL))
  if (!is.null(tgt$solutions) || identical(tgt$n_solutions, 0L)) {
    s <- tgt$solutions
    if (!is.null(s)) {
      s <- s[s$orientation == sp | s$orientation == 0, , drop = FALSE]
    }
    if (is.null(s) || nrow(s) == 0L) {
      return(list(status = if (sp > 0) tgt$status else tgt$status_opp,
                  sols = NULL))
    }
    return(list(status = "ok",
                sols = data.frame(root = seq_len(nrow(s)),
                                  r2_T = s$r2_T, r2_Y = s$r2_Y,
                                  gamma = s$y / tgt$k, pi = s$x / tgt$k,
                                  own = TRUE)))
  }
  use_opp <- !is.null(tgt$status_opp) && sp < 0
  status_b <- if (use_opp) tgt$status_opp else tgt$status
  if (!identical(status_b, "ok")) return(list(status = status_b, sols = NULL))
  spn <- tgt$sign_product
  own <- if (is.null(spn) || !is.finite(spn) || spn == 0) NA else (sp == spn)
  list(status = "ok",
       sols = data.frame(
         root = 1L, r2_T = tgt$r2_T,
         r2_Y = if (use_opp) tgt$r2_Y_opp else tgt$r2_Y,
         gamma = if (use_opp) tgt$gamma_struct_opp else tgt$gamma_struct,
         pi = tgt$pi, own = own))
}

implied_structural_identity_targets_group <- function(group_name,
                                                      group_members,
                                                      Y, T_vec, X_design,
                                                      naive_fit = NULL,
                                                      cor_XU = 0,
                                                      k = 1,
                                                      vcov_fun = stats::vcov,
                                                      benchmark_table = NULL,
                                                      interpretation = c(
                                                        "structural",
                                                        "observable")) {
  ## Two interpretations of "U as strong as the bundle":
  ##
  ##   "structural" (default; new in v0.5.1): U has structural joint norm
  ##     equal to the bundle's joint structural norm (q_pi and q_gamma_struct
  ##     after latent-attenuation correction). This is the analog of the
  ##     single-variable structural inversion. Targets the joint
  ##     pi^T Sigma pi and gamma_struct^T Sigma gamma_struct directly,
  ##     using the r/(1-r) transformation from observable joint R^2.
  ##     This is an approximation: it captures the leading attenuation
  ##     factor (probit latent normalization) but ignores the multivariate
  ##     OVB-through-T cross term. Exact for single-variable bundles;
  ##     approximate (typically within MC noise) for multi-variable groups.
  ##
  ##   "observable" (= grouped Mode 1 at k=1): U has partial R^2 equal to
  ##     the bundle's observable joint partial R^2, with no attenuation
  ##     correction. Reproduces v0.5.0 behavior.
  ##
  ## The methodological case for "structural" as default: it matches the
  ## semantics of `implied_structural_identity_targets()` (single-variable
  ## Mode 3, the analytical inversion). Under that semantics,
  ## the recovered (q_pi, q_gamma_struct) define a hypothetical confounder
  ## with the SAME LATENT-MODEL structural strength as the bundle, which
  ## is the question Mode 3 is supposed to answer.
  interpretation <- match.arg(interpretation)
  if (is.null(naive_fit)) naive_fit <- fit_naive_probit(Y, T_vec, X_design)

  ## Multivariate-rho detection: cor_XU as a named numeric vector with
  ## names matching group_members triggers the per-X correlation prior path.
  is_multirho <- is.numeric(cor_XU) && length(cor_XU) > 1L &&
                  !is.null(names(cor_XU)) &&
                  all(group_members %in% names(cor_XU))
  if (is_multirho) {
    rho_vec <- cor_XU[group_members]   # ensure correct order
    if (any(abs(rho_vec) >= 1)) {
      stop("All cor_XU entries must be in (-1, 1).")
    }
    if (interpretation != "structural") {
      stop("Multivariate cor_XU requires interpretation = 'structural'.")
    }
    return(.implied_structural_group_multirho(
      group_name, group_members, rho_vec, k,
      Y, T_vec, X_design, naive_fit, vcov_fun))
  }

  ## Scalar cor_XU path (possibly length-0 / length-1)
  if (length(cor_XU) != 1L) {
    stop("cor_XU must be either a scalar OR a named numeric vector ",
         "with one entry per group member.")
  }
  rho <- cor_XU
  if (abs(rho) >= 1) stop("cor_XU must be in (-1, 1).")
  one_m_rho2 <- 1 - rho^2

  if (interpretation == "structural") {
    ## v0.8.0 (B3 fix): the scalar-rho "structural" chain
    ## (q = r/(1-r), q_struct = q/(1-q); v0.5.1-v0.7.11) is replaced by
    ## the corrected joint inversion — the same .multirho_recover engine
    ## with a uniform per-member rho. The old chain ignored
    ## OVB-through-T on both legs and applied no de-dilution on the T
    ## side; on a single-member bundle it disagreed with the (exact)
    ## single-variable inversion by ~2x on the Y-side target.
    ## With this change,
    ## grouped scalar-rho structural == grouped multirho at uniform rho,
    ## and a single-member group reproduces the single-variable Mode 3
    ## inversion exactly (population algebra; verified in the test
    ## suite).
    ## After 1.0.3: with two or more members a scalar other than zero is a
    ## statement about U's multiple correlation with the group, not one
    ## correlation for every member (see .group_extreme).
    if (length(group_members) > 1L && rho != 0) {
      tgt <- .implied_structural_group_ball(group_members, as.numeric(rho), k,
                                            Y, T_vec, X_design, naive_fit)
      if (!is.null(tgt)) return(tgt)
      ## (a singular group, or one without any relation to T or Y)
      rho <- 0
    }
    rho_vec_uniform <- stats::setNames(rep(rho, length(group_members)),
                                       group_members)
    return(.implied_structural_group_multirho(
      group_name, group_members, rho_vec_uniform, k,
      Y, T_vec, X_design, naive_fit, vcov_fun))
  }

  ## Get joint observable R^2s, either from a precomputed table or fresh.
  if (!is.null(benchmark_table) &&
      group_name %in% benchmark_table$covariate) {
    row <- benchmark_table[benchmark_table$covariate == group_name, ,
                            drop = FALSE]
    r2_T_group <- row$r2_T_bench
    r2_Y_group <- row$r2_Y_bench
  } else {
    ape_full <- ape_delta_method_se(naive_fit, T_vec, X_design,
                                     vcov_fun = vcov_fun)$ape
    bench_row <- .benchmark_row_group(group_name, group_members,
                                       naive_fit, Y, T_vec, X_design,
                                       ape_full = ape_full,
                                       vcov_fun = vcov_fun)
    r2_T_group <- bench_row$r2_T_bench
    r2_Y_group <- bench_row$r2_Y_bench
  }

  if (!is.finite(r2_T_group) || r2_T_group <= 0 || r2_T_group >= 1) {
    return(list(status = "r2_T_group_invalid",
                pi = NA_real_, gamma_struct = NA_real_,
                r2_T = NA_real_, r2_Y = NA_real_,
                cor_XU = rho, k = k,
                r2_T_group_obs = r2_T_group, r2_Y_group_obs = r2_Y_group,
                treatment_type = "continuous", n_vars = length(group_members),
                interpretation = interpretation))
  }
  if (!is.finite(r2_Y_group) || r2_Y_group <= 0 || r2_Y_group >= 1) {
    return(list(status = "r2_Y_group_invalid",
                pi = NA_real_, gamma_struct = NA_real_,
                r2_T = NA_real_, r2_Y = NA_real_,
                cor_XU = rho, k = k,
                r2_T_group_obs = r2_T_group, r2_Y_group_obs = r2_Y_group,
                treatment_type = "continuous", n_vars = length(group_members),
                interpretation = interpretation))
  }

  ## observable: replicates v0.5.0 behavior. r2_target = r2_group at k=1.
  ## (The "structural" interpretation returned above via the corrected
  ## joint inversion; this branch is reached for "observable" only.)
  pi_eq_sq <- r2_T_group / ((1 - r2_T_group) * one_m_rho2)
  pi_eq <- sqrt(pi_eq_sq)
  gamma_eq_sq <- r2_Y_group * (1 + one_m_rho2 * pi_eq_sq) /
                 (one_m_rho2 * (1 - r2_Y_group))
  gamma_eq <- sqrt(gamma_eq_sq)

  r2_T_target <- (k * pi_eq)^2 * one_m_rho2 /
                 (1 + (k * pi_eq)^2 * one_m_rho2)
  r2_Y_target <- (k * gamma_eq)^2 * one_m_rho2 /
                 (1 + k^2 * one_m_rho2 * (pi_eq_sq + gamma_eq_sq))

  list(
    pi = pi_eq,
    cor_XU = rho, k = k,
    gamma_struct = gamma_eq,
    r2_T_group_obs = r2_T_group,
    r2_Y_group_obs = r2_Y_group,
    r2_T = r2_T_target,
    r2_Y = r2_Y_target,
    group_members = group_members,
    n_vars = length(group_members),
    treatment_type = "continuous",
    interpretation = "observable",
    status = "ok"
  )
}

## Dispatching wrapper. Auto-detect from T_vec; user can override.
implied_structural_identity_targets <- function(benchmark_name,
                                                Y, T_vec, X_design,
                                                naive_fit = NULL,
                                                cor_XU = 0,
                                                k = 1,
                                                gamma_max = NULL,
                                                treatment_type = c("auto",
                                                                    "continuous",
                                                                    "binary"),
                                                ...) {
  treatment_type <- match.arg(treatment_type)
  if (treatment_type == "auto") {
    treatment_type <- if (.is_binary_T(T_vec)) "binary" else "continuous"
  }
  ## v0.9.3: gamma_max is the root-finder bound of the binary path (default
  ## 20). The continuous-treatment inversion is a closed form whose
  ## feasibility condition is R2_Y < 1, so by default it is not truncated;
  ## a finite gamma_max still gives status "gamma_exceeds_gamma_max" beyond
  ## it. (Up to 0.9.2 the default 20 applied to both.)
  if (is.null(gamma_max)) {
    gamma_max <- if (treatment_type == "continuous") Inf else 20
  }
  if (treatment_type == "continuous") {
    return(.implied_structural_identity_targets_continuous(
      benchmark_name, Y, T_vec, X_design,
      naive_fit = naive_fit, cor_XU = cor_XU, k = k, gamma_max = gamma_max
    ))
  }
  .binary_inversion_retired()
  .implied_structural_identity_targets_binary(
    benchmark_name, Y, T_vec, X_design,
    naive_fit = naive_fit, cor_XU = cor_XU, k = k,
    gamma_max = gamma_max, ...
  )
}

## ============================================================================
## §12.11 — Sweep over Cor(X, U) and k for the structural-equivalence query.
##
## Reports the implied APE as a function of (cor_XU, k) for a chosen
## benchmark. Output: data.frame indexed by (cor_XU, k, s_T, s_Y) with
## (a, b_star, ape, se, t, gamma_struct, pi).
## ============================================================================

benchmark_structural_range <- function(Y, T_vec, X_design, naive_fit = NULL,
                                       benchmarks = NULL,
                                       groups = NULL,
                                       cor_XU_grid = seq(0, 0.4, by = 0.1),
                                       k = c(1, 2, 3),
                                       signs = list(c( 1L,  1L),
                                                    c( 1L, -1L),
                                                    c(-1L,  1L),
                                                    c(-1L, -1L)),
                                       seed = 1L,
                                       cap_r2 = 0.95,
                                       vcov_fun = stats::vcov,
                                       gamma_max = NULL,
                                       group_interpretation = c("structural",
                                                                  "observable"),
                                       engine = c("closed_form",
                                                   "construction"),
                                       verbose = FALSE) {
  group_interpretation <- match.arg(group_interpretation)
  engine <- match.arg(engine)
  if (.is_binary_T(T_vec)) {
    .binary_inversion_retired()
    old_note <- options(apesens.internal.quiet_binary_inversion = TRUE)
    on.exit(options(old_note), add = TRUE)
  }
  if (is.null(naive_fit)) naive_fit <- fit_naive_probit(Y, T_vec, X_design)
  if (is.null(benchmarks) && is.null(groups)) {
    benchmarks <- setdiff(colnames(X_design), "(Intercept)")
  }
  if (!is.null(groups) && .is_binary_T(T_vec)) {
    stop("Grouped structural inversion is continuous-T algebra. For a binary ",
         "treatment use apesens(), which anchors at the group's latent ",
         "partial R2s.")
  }
  if (!is.null(groups)) {
    if (!is.list(groups) || is.null(names(groups)) || any(names(groups) == "")) {
      stop("`groups` must be a named list, e.g. ",
           "list(ses = c('X1','X2')).")
    }
    overlap <- intersect(names(groups), benchmarks)
    if (length(overlap) > 0L) {
      stop("Group names overlap single benchmarks: ",
           paste(overlap, collapse = ", "))
    }
  }

  ## Normalize cor_XU_grid. Accept:
  ##   - numeric vector: each element = scalar rho (for a group of two or
  ##     more variables a multiple correlation, see .group_extreme)
  ##   - list of numeric vectors: each element = a rho_spec
  ##     (scalar as above; named vector = one correlation per member)
  if (is.numeric(cor_XU_grid)) {
    rho_specs <- as.list(cor_XU_grid)
  } else if (is.list(cor_XU_grid)) {
    rho_specs <- cor_XU_grid
  } else {
    stop("cor_XU_grid must be numeric vector or list of numeric vectors.")
  }
  ## Generate a label for each rho_spec (for output)
  rho_labels <- vapply(rho_specs, function(rs) {
    if (length(rs) == 1L && is.null(names(rs))) {
      formatC(rs, format = "f", digits = 3)
    } else if (!is.null(names(rs))) {
      paste(sprintf("%s=%.3f", names(rs), rs), collapse = ",")
    } else {
      paste(formatC(rs, format = "f", digits = 3), collapse = ",")
    }
  }, character(1L))

  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_vec, X_design, seed = seed)

  ## Iterate over single-variable benchmarks and groups in a unified loop.
  ## Each entry: list(name, is_group, members [for groups only]).
  bn_specs <- c(
    if (length(benchmarks) > 0L) {
      lapply(benchmarks, function(bn) list(name = bn, is_group = FALSE))
    } else NULL,
    if (!is.null(groups)) {
      lapply(names(groups),
             function(gn) list(name = gn, is_group = TRUE,
                                members = groups[[gn]]))
    } else NULL
  )

  rows <- list()
  idx <- 0L
  member_cor <- list()
  for (spec in bn_specs) {
    bn <- spec$name
    for (kv in k) {
      for (rs_i in seq_along(rho_specs)) {
        rho_spec  <- rho_specs[[rs_i]]
        rho_label <- rho_labels[[rs_i]]
        ## For backward compat: cor_XU column is the scalar value if rho_spec
        ## is scalar; NA if rho_spec is a vector.
        rho_scalar <- if (length(rho_spec) == 1L && is.null(names(rho_spec)))
                        as.numeric(rho_spec) else NA_real_

        ## Validate: single-var benchmarks require scalar rho
        if (!isTRUE(spec$is_group) && length(rho_spec) > 1L) {
          stop("Single-variable benchmark '", bn, "' requires scalar rho ",
               "but got a vector. Use a grouped benchmark for per-X priors.")
        }

        tgt <- if (isTRUE(spec$is_group)) {
          implied_structural_identity_targets_group(
            group_name = bn,
            group_members = spec$members,
            Y = Y, T_vec = T_vec, X_design = X_design,
            naive_fit = naive_fit,
            cor_XU = rho_spec, k = kv,
            vcov_fun = vcov_fun,
            interpretation = group_interpretation
          )
        } else {
          ## v0.9.3: an infeasible cell is recorded in `status`; the
          ## per-cell warning of the inversion is not repeated here.
          suppressWarnings(implied_structural_identity_targets(
            bn, Y, T_vec, X_design,
            naive_fit = naive_fit,
            cor_XU = rho_scalar, k = kv,
            gamma_max = gamma_max
          ))
        }
        ## v0.9.1: targets are taken per sign branch. A grouped structural
        ## inversion with two or more members solves the outcome side once
        ## per orientation of the confounder's outcome loading; branches
        ## with s_T * s_Y < 0 take the opposite-orientation solution
        ## (`_opp` fields). Single benchmarks, one-member groups and the
        ## "observable" group interpretation have one solution for all
        ## branches.
        ##
        ## v0.9.3: a branch can have several solutions (grouped inversion
        ## at k > 1); each gets its own row, labelled by `root`. An exact
        ## structural solution is evaluated at its own coordinate: cap_r2 is
        ## not applied to it under the closed-form engine (a solution with a
        ## partial R2 between cap_r2 and one would otherwise be evaluated at
        ## the wrong coordinate under status "ok"). `own_branch` marks the
        ## sign branch that is the hypothesis itself (see
        ## .structural_branch_solutions).
        exact <- identical(engine, "closed_form") && !.is_binary_T(T_vec) &&
          !identical(tgt$interpretation, "observable")
        ## After 1.0.3: the member correlations behind a scalar prior.
        for (sp in c(1L, -1L)) {
          rho_m <- if (sp > 0) tgt$rho else tgt$rho_opp
          if (!is.null(rho_m)) {
            member_cor[[length(member_cor) + 1L]] <- data.frame(
              benchmark = bn, k = kv, cor_XU = rho_scalar, sign_prod = sp,
              member = names(rho_m), cor = as.numeric(rho_m),
              stringsAsFactors = FALSE)
          }
        }
        for (sg in signs) {
          s_T <- sg[[1L]]; s_Y <- sg[[2L]]
          brs <- .structural_branch_solutions(tgt, s_T * s_Y)
          if (is.null(brs$sols)) {
            idx <- idx + 1L
            ## Record a row with NAs for diagnostic purposes.
            ## Schema MUST match the "ok" branch below exactly.
            rows[[idx]] <- data.frame(
              benchmark = bn, k = kv,
              cor_XU = rho_scalar, rho_label = rho_label,
              s_T = s_T, s_Y = s_Y,
              r2_T_target = NA_real_, r2_Y_target = NA_real_,
              gamma_struct = NA_real_, pi_struct = NA_real_,
              ape = NA_real_, se = NA_real_, t = NA_real_,
              b_target_construction = NA_real_,
              r2_T_ach = NA_real_, r2_Y_ach = NA_real_,
              cap_active = NA, converged = NA,
              status = brs$status,
              root = 1L, own_branch = NA,
              se_coef = NA_real_, se_full = NA_real_,
              stringsAsFactors = FALSE
            )
            next
          }
          for (ri in seq_len(nrow(brs$sols))) {
            idx <- idx + 1L
            r2_T_s <- brs$sols$r2_T[ri]
            r2_Y_s <- brs$sols$r2_Y[ri]
            if (exact) {
              a_target <- r2_T_s
              b_target <- r2_Y_s
              cap_active <- FALSE
              clamp_s <- 1 - 1e-12
            } else {
              a_target <- min(r2_T_s, cap_r2)
              b_target <- min(r2_Y_s, cap_r2)
              cap_active <- (r2_T_s > cap_r2) || (r2_Y_s > cap_r2)
              clamp_s <- 0.999
            }
            res <- .eval_one_query(basis, a_target, b_target, s_T, s_Y,
                                    Y, T_vec, X_design, vcov_fun = vcov_fun,
                                    engine = engine, naive_fit = naive_fit,
                                    clamp = clamp_s)
            rows[[idx]] <- data.frame(
              benchmark = bn, k = kv,
              cor_XU = rho_scalar, rho_label = rho_label,
              s_T = s_T, s_Y = s_Y,
              r2_T_target = r2_T_s,
              r2_Y_target = r2_Y_s,
              gamma_struct = brs$sols$gamma[ri],
              pi_struct = brs$sols$pi[ri],
              ape = res$ape, se = res$se, t = res$t,
              b_target_construction = res$b_target,
              r2_T_ach = res$r2_T_ach, r2_Y_ach = res$r2_Y_ach,
              cap_active = cap_active, converged = res$converged,
              status = "ok",
              root = brs$sols$root[ri], own_branch = brs$sols$own[ri],
              se_coef = if (is.null(res$se_coef)) NA_real_ else res$se_coef,
              se_full = if (is.null(res$se_full)) NA_real_ else res$se_full,
              stringsAsFactors = FALSE
            )
            if (verbose) {
              message(sprintf("  %s k=%.2f rho=%s s=(%+d,%+d) root=%d ape=%s",
                              bn, kv, rho_label, s_T, s_Y,
                              brs$sols$root[ri],
                              format(res$ape, digits = 5)))
            }
          }
        }
      }
    }
  }
  out <- do.call(rbind, rows)
  if (length(member_cor) > 0L) {
    attr(out, "member_cor") <- do.call(rbind, member_cor)
  }
  out
}

## ============================================================================
## §12.12 — Multi-seed Monte Carlo wrapper for structural-range queries
##
## The procedure has one irreducible source of stochastic variability: the
## fresh noise vector Z (= z_0 component) used in the orthogonal-basis
## construction. Different `seed` values give different constructed U's and
## therefore slightly different augmented-probit fits and APE recoveries.
##
## benchmark_structural_range_mc(): runs benchmark_structural_range() with
## `n_seeds` different seeds and aggregates the per-cell APE distribution
## into mean / sd / empirical [alpha/2, 1-alpha/2] quantiles. Returns a
## data.frame indexed by (benchmark, k, cor_XU, s_T, s_Y).
##
## SCOPE — important. This averages over the procedure's *construction
## noise* only (the z_0 random component). Empirically this
## yields VERY TIGHT MC envelopes (per-cell sd ~ 0.001), confirming the
## procedure is internally stable given the data. It does NOT average over
## data-sampling variability: a different sample from the same DGP would
## have its own (slightly different) point estimate, with spread on the
## order of a few percent of the APE. For data-side inference, use a
## bootstrap wrapper around the whole pipeline; that is a separate task.
##
## Use this function for "how stable is the procedure given my data?"
## (answered: very). Use bootstrap for "how stable would the APE be if I
## re-collected the data?" (more expensive, planned for v0.2.0).
##
## Computational cost: roughly n_seeds * cost-of-benchmark_structural_range().
## With default 30 seeds and a small cor_XU grid, expect ~3-5 minutes per
## benchmark on n=10000.
## ============================================================================

benchmark_structural_range_mc <- function(Y, T_vec, X_design,
                                          naive_fit = NULL,
                                          benchmarks = NULL,
                                          cor_XU_grid = seq(0, 0.3, by = 0.1),
                                          k = c(1),
                                          signs = list(c( 1L,  1L),
                                                       c( 1L, -1L),
                                                       c(-1L,  1L),
                                                       c(-1L, -1L)),
                                          n_seeds = 30,
                                          seed_start = 1L,
                                          alpha = 0.05,
                                          cap_r2 = 0.95,
                                          vcov_fun = stats::vcov,
                                          verbose = FALSE) {
  ## NOTE (v0.8.0): this wrapper quantifies CONSTRUCTION noise (the z_0
  ## random draw), which only exists under engine = "construction". The
  ## closed-form engine is deterministic given the data, so the MC wrapper
  ## pins engine = "construction" internally.
  .check_alpha(alpha)                       # v0.8.1 (audit B7)
  if (.is_binary_T(T_vec)) {
    .binary_inversion_retired()
    old_note <- options(apesens.internal.quiet_binary_inversion = TRUE)
    on.exit(options(old_note), add = TRUE)
  }
  if (is.null(naive_fit)) naive_fit <- fit_naive_probit(Y, T_vec, X_design)
  seeds <- seq.int(from = seed_start, length.out = n_seeds)

  per_seed_list <- lapply(seq_along(seeds), function(i) {
    s <- seeds[[i]]
    if (verbose) message(sprintf("  MC seed %d/%d (=%d)",
                                  i, n_seeds, s))
    res <- benchmark_structural_range(
      Y, T_vec, X_design, naive_fit = naive_fit,
      benchmarks = benchmarks,
      cor_XU_grid = cor_XU_grid,
      k = k, signs = signs,
      seed = s, cap_r2 = cap_r2,
      vcov_fun = vcov_fun,
      engine = "construction",
      verbose = FALSE
    )
    res$seed <- s
    res
  })
  all_seeds <- do.call(rbind, per_seed_list)

  ## Aggregate by (benchmark, k, cor_XU, s_T, s_Y)
  key_cols <- c("benchmark", "k", "cor_XU", "s_T", "s_Y")
  ## v0.9.3: keep two solutions of one sign branch apart (root label).
  if (!is.null(all_seeds$root)) key_cols <- c(key_cols, "root")
  key_id <- do.call(paste, c(all_seeds[, key_cols], list(sep = "|")))
  groups <- split(seq_len(nrow(all_seeds)), key_id, drop = TRUE)

  agg_rows <- lapply(groups, function(idx) {
    sub <- all_seeds[idx, , drop = FALSE]
    ape_vec <- sub$ape[!is.na(sub$ape)]
    se_vec  <- sub$se[!is.na(sub$se)]
    if (length(ape_vec) == 0L) {
      ape_mean <- NA_real_; ape_sd <- NA_real_
      ape_lo   <- NA_real_; ape_hi <- NA_real_
      se_mean  <- NA_real_
    } else {
      ape_mean <- mean(ape_vec)
      ape_sd   <- if (length(ape_vec) > 1L) sd(ape_vec) else NA_real_
      ape_lo   <- as.numeric(quantile(ape_vec, alpha / 2, names = FALSE))
      ape_hi   <- as.numeric(quantile(ape_vec, 1 - alpha / 2, names = FALSE))
      se_mean  <- mean(se_vec, na.rm = TRUE)
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      cor_XU = sub$cor_XU[1L],
      s_T = sub$s_T[1L],
      s_Y = sub$s_Y[1L],
      n_seeds_ok = length(ape_vec),
      ape_mean = ape_mean,
      ape_sd = ape_sd,
      ape_lo = ape_lo,
      ape_hi = ape_hi,
      se_mean = se_mean,
      r2_T_target_mean = mean(sub$r2_T_target, na.rm = TRUE),
      r2_Y_target_mean = mean(sub$r2_Y_target, na.rm = TRUE),
      gamma_struct_mean = mean(sub$gamma_struct, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  agg <- do.call(rbind, agg_rows)
  rownames(agg) <- NULL
  attr(agg, "per_seed") <- all_seeds
  attr(agg, "n_seeds")  <- n_seeds
  attr(agg, "alpha")    <- alpha
  agg
}

## Helper: collapse the multi-seed aggregate over cor_XU range (and either
## over all signs or filtered to one) to give the outer envelope — what the
## applied user actually reports.

mc_outer_envelope <- function(mc_agg, sign_filter = NULL,
                              collapse_signs_via = c("worst_min", "mean")) {
  collapse_signs_via <- match.arg(collapse_signs_via)
  if (!is.null(sign_filter)) {
    mc_agg <- mc_agg[mc_agg$s_T == sign_filter[1L] &
                      mc_agg$s_Y == sign_filter[2L], , drop = FALSE]
  }
  by_grp <- split(seq_len(nrow(mc_agg)),
                  list(mc_agg$benchmark, mc_agg$k), drop = TRUE)
  do.call(rbind, lapply(by_grp, function(idx) {
    sub <- mc_agg[idx, , drop = FALSE]
    if (collapse_signs_via == "worst_min") {
      lo <- min(sub$ape_lo, na.rm = TRUE)
      hi <- max(sub$ape_hi, na.rm = TRUE)
    } else {
      lo <- mean(sub$ape_lo, na.rm = TRUE)
      hi <- mean(sub$ape_hi, na.rm = TRUE)
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      ape_envelope_lo = lo,
      ape_envelope_hi = hi,
      width = hi - lo,
      stringsAsFactors = FALSE
    )
  }))
}

## ============================================================================
## §12.13 — Bootstrap wrapper for structural-range queries
##
## Resamples the data with replacement (case/pairs bootstrap) and re-runs
## benchmark_structural_range() on each replicate. Aggregates per-cell into
## mean / sd / empirical [alpha/2, 1-alpha/2] quantiles. Returns a
## data.frame indexed by (benchmark, k, cor_XU, s_T, s_Y).
##
## This is the principled answer to "where would the APE land if I
## re-collected my data?" — it captures data-sampling variability, which
## the construction-noise MC wrapper does NOT. Use this when you need a
## defensible coverage claim on the implied APE.
##
## construction_seed is held FIXED across bootstrap reps so the only source
## of variability across reps is the resampled data — clean attribution.
##
## Cost: roughly n_boot * benchmark_structural_range() cost. With default
## n_boot = 200 and the default cor_XU grid (4 points) × signs (4), expect
## ~10-15 minutes on n = 5000. Reduce n_boot for exploration; bump it up
## for final reporting.
## ============================================================================

bootstrap_structural_range <- function(Y, T_vec, X_design,
                                       benchmarks = NULL,
                                       groups = NULL,
                                       cor_XU_grid = seq(0, 0.3, by = 0.1),
                                       k = c(1),
                                       signs = list(c( 1L,  1L),
                                                    c( 1L, -1L),
                                                    c(-1L,  1L),
                                                    c(-1L, -1L)),
                                       n_boot = 200,
                                       alpha = 0.05,
                                       construction_seed = 1L,
                                       cap_r2 = 0.95,
                                       vcov_fun = stats::vcov,
                                       cluster = NULL,
                                       boot_seed = 20260516,
                                       group_interpretation = c("structural",
                                                                  "observable"),
                                       engine = c("closed_form",
                                                   "construction"),
                                       n_cores = 1L,
                                       progress = TRUE,
                                       verbose = FALSE) {
  group_interpretation <- match.arg(group_interpretation)
  engine <- match.arg(engine)
  .check_alpha(alpha)
  .check_n_boot(n_boot)
  if (.is_binary_T(T_vec)) {
    .binary_inversion_retired()
    old_note <- options(apesens.internal.quiet_binary_inversion = TRUE)
    on.exit(options(old_note), add = TRUE)
  }
  ## v0.8.1 (audit A2): force every formal referenced first inside the
  ## worker-shipped run_one_rep() closure. Unforced promises ship as
  ## unevaluated expressions and are re-evaluated on the PSOCK worker,
  ## where the caller's local variables do not exist ("object '...' not
  ## found"). Forcing here makes the closure carry values instead.
  ## (Same pattern as apesens_rv_sim, v0.8.1. Note X_design was
  ## previously forced only on the benchmarks = NULL path.)
  force(T_vec); force(X_design); force(k); force(signs)
  force(cor_XU_grid); force(construction_seed); force(cap_r2)
  force(vcov_fun)
  n <- length(Y)
  if (is.null(benchmarks) && is.null(groups)) {
    benchmarks <- setdiff(colnames(X_design), "(Intercept)")
  }

  ## Choose resampling strategy. If `cluster` is supplied (length-n vector of
  ## cluster IDs), resample CLUSTERS with replacement so within-cluster
  ## correlation is preserved. Otherwise use case (row) bootstrap.
  if (is.null(cluster)) {
    sample_idx_fun <- function() sample.int(n, replace = TRUE)
    boot_kind <- "case"
  } else {
    if (length(cluster) != n) {
      stop("`cluster` must have length n (=", n, "); got length ",
           length(cluster), ".")
    }
    cluster_chr <- .check_cluster_ids(cluster)
    cluster_idx_list <- split(seq_len(n), cluster_chr)
    unique_clusters <- names(cluster_idx_list)
    G <- length(unique_clusters)
    sample_idx_fun <- function() {
      drawn <- sample(unique_clusters, G, replace = TRUE)
      unlist(cluster_idx_list[drawn], use.names = FALSE)
    }
    boot_kind <- sprintf("cluster (%d clusters)", G)
  }
  if (verbose) message(sprintf("  bootstrap kind: %s", boot_kind))

  ## Pre-generate bootstrap indices for deterministic results regardless of
  ## worker order (mirrors bootstrap_binary_structural_simulation_grouped).
  .keep_callers_rng()
  set.seed(boot_seed)
  boot_idx_list <- lapply(seq_len(n_boot), function(b) sample_idx_fun())

  ## Worker function: one replicate.
  run_one_rep <- function(idx) {
    Y_b <- Y[idx]; T_b <- T_vec[idx]
    X_b <- X_design[idx, , drop = FALSE]
    naive_fit_b <- tryCatch(
      suppressWarnings(fit_naive_probit(Y_b, T_b, X_b)),
      error = function(e) NULL)
    if (is.null(naive_fit_b) || !isTRUE(naive_fit_b$converged)) {
      return(NULL)
    }
    tryCatch(
      benchmark_structural_range(
        Y_b, T_b, X_b, naive_fit = naive_fit_b,
        benchmarks = benchmarks,
        groups = groups,
        cor_XU_grid = cor_XU_grid,
        k = k, signs = signs,
        seed = construction_seed,
        ## After 1.1.0: `vcov_fun` is not applied in the resamples. Only
        ## their values are used, and a covariance function that carries
        ## the full sample's cluster ids does not fit a resample's rows.
        cap_r2 = cap_r2, vcov_fun = stats::vcov,
        group_interpretation = group_interpretation,
        engine = engine),
      error = function(e) .boot_fail(e))
  }

  per_boot <- .run_boot_reps(boot_idx_list, run_one_rep,
                             n_cores = n_cores, progress = progress,
                             verbose = verbose)

  per_boot_raw <- per_boot
  for (b in seq_along(per_boot)) {
    if (!.boot_failed(per_boot[[b]])) per_boot[[b]]$boot_rep <- b
  }
  per_boot <- per_boot[!vapply(per_boot, .boot_failed, logical(1L))]
  n_fail <- n_boot - length(per_boot)
  if (verbose) message(sprintf("  bootstrap complete (%d/%d successful)",
                                n_boot - n_fail, n_boot))

  if (length(per_boot) == 0L) {
    .boot_all_failed_stop(per_boot_raw)
  }
  .warn_boot_failures(n_fail, n_boot, per_boot_raw)
  all_boot <- do.call(rbind, per_boot)

  ## Use rho_label if present (v0.6.0+; safely handles vector cor_XU),
  ## otherwise fall back to cor_XU stringified.
  rho_key <- if (!is.null(all_boot$rho_label)) all_boot$rho_label
              else as.character(all_boot$cor_XU)
  ## v0.9.3: the root label is part of the cell key, so that two solutions
  ## of one sign branch are never pooled.
  root_key <- if (!is.null(all_boot$root)) all_boot$root else 1L
  key_id <- do.call(paste,
                     c(list(all_boot$benchmark, all_boot$k, rho_key,
                            all_boot$s_T, all_boot$s_Y, root_key),
                       list(sep = "|")))
  groups <- split(seq_len(nrow(all_boot)), key_id, drop = TRUE)

  agg_rows <- lapply(groups, function(idx) {
    sub <- all_boot[idx, , drop = FALSE]
    ape_vec <- sub$ape[!is.na(sub$ape)]
    if (length(ape_vec) == 0L) {
      ape_mean <- ape_sd <- ape_lo <- ape_hi <- NA_real_
    } else {
      ape_mean <- mean(ape_vec)
      ape_sd <- if (length(ape_vec) > 1L) sd(ape_vec) else NA_real_
      ape_lo <- as.numeric(quantile(ape_vec, alpha / 2, names = FALSE))
      ape_hi <- as.numeric(quantile(ape_vec, 1 - alpha / 2, names = FALSE))
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      cor_XU = sub$cor_XU[1L],
      rho_label = if (!is.null(sub$rho_label)) sub$rho_label[1L]
                   else as.character(sub$cor_XU[1L]),
      s_T = sub$s_T[1L],
      s_Y = sub$s_Y[1L],
      n_boot_ok = length(ape_vec),
      ape_mean = ape_mean,
      ape_sd = ape_sd,
      ape_lo = ape_lo,
      ape_hi = ape_hi,
      root = if (!is.null(sub$root)) sub$root[1L] else 1L,
      stringsAsFactors = FALSE
    )
  })
  agg <- do.call(rbind, agg_rows)
  rownames(agg) <- NULL
  attr(agg, "per_boot")          <- all_boot
  attr(agg, "n_boot")            <- n_boot
  attr(agg, "n_boot_successful") <- n_boot - n_fail
  attr(agg, "alpha")             <- alpha
  attr(agg, "boot_kind")         <- boot_kind
  agg
}

bootstrap_outer_envelope <- function(boot_agg, sign_filter = NULL,
                                     collapse_signs_via =
                                       c("worst_min", "mean")) {
  collapse_signs_via <- match.arg(collapse_signs_via)
  if (!is.null(sign_filter)) {
    boot_agg <- boot_agg[boot_agg$s_T == sign_filter[1L] &
                          boot_agg$s_Y == sign_filter[2L], , drop = FALSE]
  }
  by_grp <- split(seq_len(nrow(boot_agg)),
                  list(boot_agg$benchmark, boot_agg$k), drop = TRUE)
  do.call(rbind, lapply(by_grp, function(idx) {
    sub <- boot_agg[idx, , drop = FALSE]
    if (collapse_signs_via == "worst_min") {
      lo <- min(sub$ape_lo, na.rm = TRUE)
      hi <- max(sub$ape_hi, na.rm = TRUE)
    } else {
      lo <- mean(sub$ape_lo, na.rm = TRUE)
      hi <- mean(sub$ape_hi, na.rm = TRUE)
    }
    data.frame(
      benchmark = sub$benchmark[1L],
      k = sub$k[1L],
      ape_envelope_lo = lo,
      ape_envelope_hi = hi,
      width = hi - lo,
      stringsAsFactors = FALSE
    )
  }))
}

benchmark_worst_case <- function(bench_sens, naive_ape) {
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1
  metric <- -direction * bench_sens$ape
  by_grp <- split(seq_len(nrow(bench_sens)),
                  list(bench_sens$benchmark, bench_sens$kT, bench_sens$kY),
                  drop = TRUE)
  idx <- unlist(lapply(by_grp, function(rows) {
    m <- metric[rows]
    if (all(is.na(m))) return(rows[1L])
    rows[which.max(m)]
  }))
  out <- bench_sens[idx, , drop = FALSE]
  rownames(out) <- NULL
  out
}

## ============================================================================
## §12.7 — breakdown_k: smallest k where worst-case APE crosses a threshold
##
## Given a benchmark covariate X_j, find the smallest scalar k such that a
## confounder k times as strong as X_j on both legs would either (i) drive
## the worst-case-toward-zero APE to zero, or (ii) drive its |t|-statistic
## below the significance threshold.
##
## Algorithm:
##   1. Probe upward through k_probes to bracket the crossing.
##   2. Bisect via uniroot() within the bracket.
##   3. Worst-case APE is monotonically decreasing in k (more confounding
##      allows more adversarial bias), so a unique crossing exists in [0, k_hi]
##      if the criterion can be reached at all.
##
## Returns a list with k, status, criterion-evaluation, and the implied
## (a, b_star, APE, SE) at the breakdown.
## ============================================================================

breakdown_k <- function(benchmark_name,
                       Y, T_vec, X_design, naive_fit,
                       benchmark_table = NULL,
                       criterion = c("zero", "signif"),
                       alpha = 0.05,
                       signs = list(c( 1L,  1L),
                                    c( 1L, -1L),
                                    c(-1L,  1L),
                                    c(-1L, -1L)),
                       seed = 1L,
                       k_max = 10,
                       k_probes = c(0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 7, 10),
                       cap_r2 = 0.95,
                       tol = 0.02,
                       vcov_fun = stats::vcov,
                       engine = c("closed_form", "construction")) {
  criterion <- match.arg(criterion)
  engine <- match.arg(engine)
  .check_alpha(alpha)                       # v0.8.1 (audit B7)
  z_crit <- qnorm(1 - alpha / 2)
  if (!inherits(naive_fit, "glm") ||
      !("T_" %in% names(stats::coef(naive_fit)))) {
    stop("`naive_fit` must be the probit returned by fit_naive_probit(Y, ",
         "T_vec, X_design) (it uses internal column names); a glm fitted ",
         "by the user is not accepted here.")
  }

  if (is.null(benchmark_table)) {
    benchmark_table <- .benchmark_table_for(benchmark_name, Y, T_vec, X_design,
                                            vcov_fun)
  }
  bt_row <- benchmark_table[benchmark_table$covariate == benchmark_name, ,
                            drop = FALSE]
  if (nrow(bt_row) != 1L) {
    stop("Benchmark '", benchmark_name, "' not found in benchmark_table.")
  }
  r2_T_b <- bt_row$r2_T_bench
  r2_Y_b <- bt_row$r2_Y_bench

  naive_info <- ape_delta_method_se(naive_fit, T_vec, X_design,
                                     vcov_fun = vcov_fun)
  ape_naive  <- naive_info$ape
  se_naive   <- naive_info$se
  direction  <- sign(ape_naive); if (direction == 0) direction <- 1

  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_vec, X_design, seed = seed)

  eval_at_k <- function(kv) {
    a_raw      <- kv * r2_T_b
    b_star_raw <- kv * r2_Y_b
    a      <- min(a_raw, cap_r2)
    b_star <- min(b_star_raw, cap_r2)
    cap_active <- (a_raw > cap_r2) || (b_star_raw > cap_r2)
    ## After 1.0.0: no value where k times a partial R2 of the benchmark
    ## reaches one (see benchmark_sensitivity()).
    if (isTRUE(a_raw >= 1) || isTRUE(b_star_raw >= 1)) {
      return(list(ape = NA_real_, se = NA_real_, a = a, b_star = b_star,
                  s_T = NA_integer_, s_Y = NA_integer_,
                  cap_active = cap_active))
    }
    apes <- numeric(length(signs))
    ses  <- numeric(length(signs))
    for (j in seq_along(signs)) {
      sg  <- signs[[j]]
      res <- .eval_one_query(basis, a, b_star, sg[[1L]], sg[[2L]],
                              Y, T_vec, X_design,
                              vcov_fun = vcov_fun,
                              engine = engine, naive_fit = naive_fit)
      apes[j] <- res$ape
      ses[j]  <- res$se
    }
    if (all(is.na(apes))) {
      return(list(ape = NA_real_, se = NA_real_, a = a, b_star = b_star,
                  s_T = NA_integer_, s_Y = NA_integer_,
                  cap_active = cap_active))
    }
    metric <- -direction * apes
    wc <- which.max(metric)
    list(ape = apes[wc], se = ses[wc], a = a, b_star = b_star,
         s_T = signs[[wc]][[1L]], s_Y = signs[[wc]][[2L]],
         cap_active = cap_active)
  }

  ## Both criteria use a monotonically-decreasing-in-k objective:
  ##   "zero":   obj(k) = direction * APE(k)
  ##             positive while APE has the naive sign, zero when APE crosses 0.
  ##   "signif": obj(k) = direction * APE(k) - z_crit * SE(k)
  ##             positive while the lower CI bound has the naive sign;
  ##             zero when the CI first overlaps 0 (i.e. significance is lost).
  ## Using |t| - z_crit directly is *non-monotonic* in k: as APE moves from
  ## the naive direction toward zero and then past it, |t| dips below z_crit
  ## near APE = 0 and climbs again as |APE| grows. The lower-CI-bound
  ## formulation is monotonic in k whenever APE is, and recovers the natural
  ## "smallest k at which the result first becomes statistically insignificant".
  obj <- function(kv) {
    if (kv <= 0) {
      if (criterion == "zero") return(direction * ape_naive)
      return(direction * ape_naive - z_crit * se_naive)
    }
    res <- eval_at_k(kv)
    if (is.na(res$ape) || is.na(res$se)) return(NA_real_)
    if (criterion == "zero") {
      direction * res$ape
    } else {
      direction * res$ape - z_crit * res$se
    }
  }

  f0 <- obj(0)
  if (is.na(f0)) {
    return(list(k = NA_real_, status = "naive_eval_failed",
                criterion = criterion, alpha = alpha,
                naive_ape = ape_naive, naive_se = se_naive))
  }
  if (f0 <= 0) {
    return(list(k = 0, status = "already_broken",
                criterion = criterion, alpha = alpha,
                naive_ape = ape_naive, naive_se = se_naive))
  }

  ## Probe to find bracket [k_lo, k_hi] with obj(k_lo) > 0, obj(k_hi) <= 0.
  ## After 0.9.3: k_max itself is always probed. With the default probes
  ## (largest 10) and a larger k_max, the multiples between 10 and k_max
  ## were never examined and a breakdown there came back as
  ## "not_broken_within_k_max".
  k_probes <- sort(unique(c(k_probes[k_probes > 0 & k_probes <= k_max],
                            k_max)))
  ## After 1.0.0: multiples at which k times a partial R2 of the benchmark
  ## reaches one are not examined (no omitted variable has that strength);
  ## the largest admissible multiple is probed in their place. A search that
  ## ends there without a breakdown has its own status.
  k_adm <- 1 / max(r2_T_b, r2_Y_b, 0)
  hit_adm <- is.finite(k_adm) && any(k_probes >= k_adm)
  if (hit_adm) {
    k_probes <- sort(unique(c(k_probes[k_probes < k_adm],
                              k_adm * (1 - 1e-8))))
  }
  k_lo <- 0
  k_hi <- NA_real_
  for (k_try in k_probes) {
    val <- obj(k_try)
    if (is.na(val)) {
      ## probit broke; treat as max k we'll trust
      break
    }
    if (val > 0) {
      k_lo <- k_try
    } else {
      k_hi <- k_try
      break
    }
  }
  if (is.na(k_hi)) {
    return(list(k = Inf,
                status = if (hit_adm) "not_broken_below_inadmissible"
                         else "not_broken_within_k_max",
                criterion = criterion, alpha = alpha, k_max = k_max,
                k_inadmissible = k_adm,
                naive_ape = ape_naive, naive_se = se_naive))
  }

  ## Bisect.
  result <- tryCatch(
    uniroot(obj, lower = max(k_lo, 1e-3), upper = k_hi, tol = tol)$root,
    error = function(e) NA_real_
  )
  if (is.na(result)) {
    return(list(k = NA_real_, status = "uniroot_failed",
                criterion = criterion, alpha = alpha,
                naive_ape = ape_naive, naive_se = se_naive))
  }

  final <- eval_at_k(result)
  list(
    k = result,
    status = if (isTRUE(final$cap_active)) "ok_cap_active" else "ok",
    cap_active = isTRUE(final$cap_active),
    criterion = criterion, alpha = alpha,
    naive_ape = ape_naive, naive_se = se_naive,
    final_ape = final$ape, final_se = final$se,
    final_t = if (!is.na(final$se) && final$se > 0) final$ape / final$se else NA_real_,
    final_a = final$a, final_b_star = final$b_star,
    final_sign = c(final$s_T, final$s_Y),
    r2_T_bench = r2_T_b, r2_Y_bench = r2_Y_b
  )
}

## ============================================================================
## Internal: generic case/cluster bootstrap-and-aggregate engine for apesens()
## (v0.7.11). Resamples the data, refits the naive probit, runs a
## per-replicate cell-computer for the chosen mode, and aggregates per cell
## into mean / SD / percentile CI. Shared bootstrap path for the observable
## and structural_strict modes (the structural_range mode keeps its own
## wrapper, bootstrap_structural_range(), which already produces the same
## contract). Reuses .run_boot_reps() for the serial/parallel + progress-bar
## dispatch.
##
##   compute_cells(Y_b, T_b, X_b, naive_fit_b) must return a data frame with
##   an `ape` column plus every column named in `key_cols`.
##
## Returns the per-cell aggregate carrying per_boot / n_boot /
## n_boot_successful / alpha / boot_kind attributes, matching
## bootstrap_structural_range().
## ============================================================================

.bootstrap_apesens_cells <- function(Y, T_vec, X_design, compute_cells,
                                     key_cols, n_boot = 200, alpha = 0.05,
                                     cluster = NULL, boot_seed = 20260516,
                                     n_cores = 1L, progress = TRUE,
                                     verbose = FALSE) {
  .check_alpha(alpha)
  .check_n_boot(n_boot)
  ## v0.8.1 (audit A2): force the formals the worker-shipped closure
  ## touches before any cluster is created (v0.8.1 pattern).
  force(T_vec); force(X_design); force(compute_cells)
  n <- length(Y)
  if (is.null(cluster)) {
    sample_idx_fun <- function() sample.int(n, replace = TRUE)
    boot_kind <- "case"
  } else {
    if (length(cluster) != n) {
      stop("`cluster` must have length n (=", n, "); got length ",
           length(cluster), ".")
    }
    cluster_chr <- .check_cluster_ids(cluster)
    cluster_idx_list <- split(seq_len(n), cluster_chr)
    unique_clusters <- names(cluster_idx_list)
    G <- length(unique_clusters)
    sample_idx_fun <- function() {
      drawn <- sample(unique_clusters, G, replace = TRUE)
      unlist(cluster_idx_list[drawn], use.names = FALSE)
    }
    boot_kind <- sprintf("cluster (%d clusters)", G)
  }
  if (verbose) message(sprintf("  bootstrap kind: %s", boot_kind))

  ## Pre-generate indices for determinism regardless of worker order.
  .keep_callers_rng()
  set.seed(boot_seed)
  boot_idx_list <- lapply(seq_len(n_boot), function(b) sample_idx_fun())

  run_one_rep <- function(idx) {
    Y_b <- Y[idx]; T_b <- T_vec[idx]
    X_b <- X_design[idx, , drop = FALSE]
    naive_fit_b <- tryCatch(
      suppressWarnings(fit_naive_probit(Y_b, T_b, X_b)),
      error = function(e) NULL)
    if (is.null(naive_fit_b) || !isTRUE(naive_fit_b$converged)) return(NULL)
    tryCatch(suppressWarnings(compute_cells(Y_b, T_b, X_b, naive_fit_b)),
             error = function(e) .boot_fail(e))
  }

  per_boot <- .run_boot_reps(boot_idx_list, run_one_rep, n_cores = n_cores,
                             progress = progress, verbose = verbose)
  per_boot_raw <- per_boot
  for (b in seq_along(per_boot)) {
    if (!.boot_failed(per_boot[[b]])) per_boot[[b]]$boot_rep <- b
  }
  per_boot <- per_boot[!vapply(per_boot, .boot_failed, logical(1L))]
  n_fail <- n_boot - length(per_boot)
  if (verbose) message(sprintf("  bootstrap complete (%d/%d successful)",
                                n_boot - n_fail, n_boot))
  if (length(per_boot) == 0L) .boot_all_failed_stop(per_boot_raw)
  .warn_boot_failures(n_fail, n_boot, per_boot_raw)
  all_boot <- do.call(rbind, per_boot)

  key_id <- do.call(paste, c(all_boot[, key_cols, drop = FALSE],
                             list(sep = "|")))
  grps <- split(seq_len(nrow(all_boot)), key_id, drop = TRUE)
  agg <- do.call(rbind, lapply(grps, function(ix) {
    sub <- all_boot[ix, , drop = FALSE]
    av <- sub$ape[!is.na(sub$ape)]
    base <- sub[1L, key_cols, drop = FALSE]
    rownames(base) <- NULL
    if (length(av) == 0L) {
      cbind(base, data.frame(n_boot_ok = 0L, ape_mean = NA_real_,
                             ape_sd = NA_real_, ape_lo = NA_real_,
                             ape_hi = NA_real_))
    } else {
      cbind(base, data.frame(
        n_boot_ok = length(av),
        ape_mean  = mean(av),
        ape_sd    = if (length(av) > 1L) sd(av) else NA_real_,
        ape_lo    = as.numeric(quantile(av, alpha / 2, names = FALSE)),
        ape_hi    = as.numeric(quantile(av, 1 - alpha / 2, names = FALSE))))
    }
  }))
  rownames(agg) <- NULL
  attr(agg, "per_boot")          <- all_boot
  attr(agg, "n_boot")            <- n_boot
  attr(agg, "n_boot_successful") <- n_boot - n_fail
  attr(agg, "alpha")             <- alpha
  attr(agg, "boot_kind")         <- boot_kind
  agg
}

## ============================================================================
## §12.17 — Binary treatment: recursive bivariate probit at a fixed correlation
## (v0.9.0; paper Prop. binary-closed-form)
##
## Model, with U independent of X:
##   Y* = beta_T T + X'g + g_U U + e,   T* = X'p + p_U U + xi,   e, xi ~ N(0,1).
## Writing nu = g_U U + e and zeta = p_U U + xi gives a recursive bivariate
## probit in the normalized coefficients b = (beta_T, g)/sqrt(1 + g_U^2) and
## a = p/sqrt(1 + p_U^2), with Cor(nu, zeta) = r. At latent partial R2s
## (a2 = R2_T, b2 = R2_Y):
##   r^2 = a2 b2 / (1 - a2 + a2 b2),    sign(r) = s_T s_Y.
## Integrating U out of Phi(.) gives the APE from the normalized coefficients:
##   APE = mean( Phi(b_T + X'b_X) - Phi(X'b_X) ).
## So no structural parameter is simulated, nothing depends on the covariate
## distribution, and only the sign PRODUCT matters.
##
## Replaces binary_structural_simulation() and its relatives, which recovered
## beta_T at k = 1 only and therefore omitted the coefficient channel at k > 1,
## and apesens_rv_sim(), which plugged in the naive SE and assumed Gaussian X
## in its inversion.
##
## Phi2(a, b; r) = Phi(a)Phi(b) + int_0^r phi2(a, b; t) dt, by 32-point
## Gauss-Legendre quadrature (vectorized, no dependency).
## ============================================================================

.gl_nodes <- local({
  n <- 32L
  i <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  bb <- i / sqrt(4 * i^2 - 1)
  J[cbind(i, i + 1L)] <- bb
  J[cbind(i + 1L, i)] <- bb
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1L, ]^2)
})

.pbvn <- function(a, b, r) {
  r <- rep_len(r, length(a))
  out <- stats::pnorm(a) * stats::pnorm(b)
  for (j in seq_along(.gl_nodes$x)) {
    t <- r * (.gl_nodes$x[j] + 1) / 2
    s2 <- 1 - t^2
    out <- out + (r / 2) * .gl_nodes$w[j] *
      exp(-(a^2 - 2 * t * a * b + b^2) / (2 * s2)) / (2 * pi * sqrt(s2))
  }
  pmin(pmax(out, 1e-300), 1)
}

.r_from_coordinate <- function(a2, b2, sign_prod = 1L) {
  sign_prod * sqrt(a2 * b2 / (1 - a2 + a2 * b2))
}

## Moore-Penrose inverse of a symmetric matrix (no MASS dependency).
.ginv_sym <- function(H, tol = 1e-10) {
  e <- eigen(H, symmetric = TRUE)
  keep <- abs(e$values) > tol * max(abs(e$values))
  e$vectors[, keep, drop = FALSE] %*%
    (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

## Drop aliased columns so the likelihood is identified.
.fixed_r_design <- function(T_, X) {
  q <- qr(X)
  if (q$rank < ncol(X)) {
    X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  }
  X
}

.fixed_r_start <- function(Y, T_, X) {
  Z <- cbind(T_ = T_, X)
  fam <- stats::binomial("probit")
  c(stats::coef(suppressWarnings(stats::glm.fit(Z, Y, family = fam))),
    stats::coef(suppressWarnings(stats::glm.fit(X, T_, family = fam))))
}

## After 1.0.0: linear maps th = A u under which the columns of Z A_Z and
## X A_X are orthogonal with mean square one (from the QR decompositions).
## The fixed-correlation likelihood is maximised over u, so the search and its
## convergence checks do not depend on the units and locations of the
## regressors. Identity when a design is not of full column rank.
.fixed_r_precondition <- function(Z, X) {
  one <- function(M) {
    k <- ncol(M)
    q <- qr(M)
    R <- if (q$rank == k && all(q$pivot == seq_len(k))) {
      qr.R(q) / sqrt(nrow(M))
    } else NULL
    Ri <- if (is.null(R)) NULL
          else tryCatch(backsolve(R, diag(k)), error = function(e) NULL)
    if (is.null(Ri) || !all(is.finite(Ri))) {
      return(list(A = diag(k), Ai = diag(k)))
    }
    list(A = Ri, Ai = R)
  }
  z <- one(Z); x <- one(X)
  list(AZ = z$A, AZi = z$Ai, AX = x$A, AXi = x$Ai)
}

## Y, T_ binary; X includes the intercept if the user's model has one.
.fit_biprobit_fixed_r <- function(Y, T_, X, r, start = NULL, se = TRUE,
                                  cluster = NULL) {
  p <- ncol(X)
  q1 <- 2 * Y - 1; q2 <- 2 * T_ - 1
  Z <- cbind(T_ = T_, X)
  rr <- q1 * q2 * r
  s <- sqrt(1 - r^2)
  if (is.null(start)) start <- .fixed_r_start(Y, T_, X)
  idx1 <- seq_len(p + 1L); idx2 <- (p + 2L):(2L * p + 1L)
  nll <- function(th) {
    a <- q1 * drop(Z %*% th[idx1]); b <- q2 * drop(X %*% th[idx2])
    -sum(log(.pbvn(a, b, rr)))
  }
  score_i <- function(th) {
    a <- q1 * drop(Z %*% th[idx1]); b <- q2 * drop(X %*% th[idx2])
    P <- .pbvn(a, b, rr)
    ga <- stats::dnorm(a) * stats::pnorm((b - rr * a) / s) / P
    gb <- stats::dnorm(b) * stats::pnorm((a - rr * b) / s) / P
    cbind(Z * (q1 * ga), X * (q2 * gb))
  }
  gr <- function(th) -colSums(score_i(th))
  ## After 1.0.0: the search runs over u, with th = A u (see
  ## .fixed_r_precondition()). The maximum is the same. On regressors in raw
  ## units (one around 130, say) BFGS over th could return its start values
  ## or stop short of the maximum with convergence code 0, and the score
  ## threshold below, which was applied to th, did not see it: the cell then
  ## showed a value up to a few thousandths away from the maximum-likelihood
  ## APE.
  pre <- .fixed_r_precondition(Z, X)
  to_th <- function(u) c(drop(pre$AZ %*% u[idx1]), drop(pre$AX %*% u[idx2]))
  to_u <- function(th) c(drop(pre$AZi %*% th[idx1]), drop(pre$AXi %*% th[idx2]))
  nll_u <- function(u) nll(to_th(u))
  score_u <- function(u) {
    S <- score_i(to_th(u))
    cbind(S[, idx1, drop = FALSE] %*% pre$AZ, S[, idx2, drop = FALSE] %*% pre$AX)
  }
  gr_u <- function(u) {
    g <- gr(to_th(u))
    c(drop(crossprod(pre$AZ, g[idx1])), drop(crossprod(pre$AX, g[idx2])))
  }
  ## The objective is scaled by the number of observations: its Hessian in u
  ## is then of order one, which is what BFGS starts from (it needs about a
  ## fifth of the evaluations it needed over th).
  n_obs <- length(Y)
  fit_from <- function(st) {
    stats::optim(st, nll_u, gr_u, method = "BFGS",
                 control = list(maxit = 2000L, reltol = 1e-12,
                                fnscale = n_obs))
  }
  ## After 0.9.3: is the returned point a stationary point of the likelihood?
  ## Two things were found to go wrong without a signal (convergence code 0):
  ## (a) At a large |r| the start values (the two probits at r = 0) can put
  ##     observations where the bivariate probability is below the floor of
  ##     .pbvn(); the score is then meaningless, the line search finds no
  ##     descent, and optim() returns the START VALUES. The cell showed the
  ##     naive APE with status "ok".
  ## (b) BFGS can stop a few iterations short of the maximum (seen at small
  ##     |r| in small samples: largest score component per observation of
  ##     1e-3 to 7e-3, implied APE off by up to 0.002).
  ## An ordinary optimum has a largest score component per observation of
  ## 1e-4 or less. A fit above 1e-3 is finished with Newton steps (b); if
  ## that fails it is repeated by continuation in r (a); if that fails too,
  ## it is reported as stalled, without a value. After 1.0.0 the score is
  ## the one with respect to u, so the threshold has the same meaning
  ## whatever the units of the regressors.
  score_max <- function(u) {
    g <- tryCatch(gr_u(u), error = function(e) NA_real_)
    if (all(is.finite(g))) max(abs(g)) else Inf
  }
  stationary <- function(u) score_max(u) <= 1e-3 * n_obs
  num_hess <- function(u) {
    d <- length(u); H <- matrix(0, d, d); h <- 1e-5 * pmax(abs(u), 1e-2)
    for (j in seq_len(d)) {
      e <- rep(0, d); e[j] <- h[j]
      H[j, ] <- (gr_u(u + e) - gr_u(u - e)) / (2 * h[j])
    }
    (H + t(H)) / 2
  }
  ## Newton steps with step halving; never accepts an increase of the
  ## negative log-likelihood. Stops when the Newton decrement g' H^{-1} g is
  ## at most 1e-10 (a distance of 1e-5 standard errors). Where the Hessian
  ## gives no descent direction the outer product of the scores is used.
  polish <- function(u) {
    f_cur <- nll_u(u)
    if (!is.finite(f_cur)) return(list(par = u, value = f_cur))
    for (it in seq_len(10L)) {
      g <- tryCatch(gr_u(u), error = function(e) NA_real_)
      if (!all(is.finite(g)) || max(abs(g)) <= 1e-7 * n_obs) break
      H <- tryCatch(num_hess(u), error = function(e) NULL)
      stp <- if (is.null(H) || !all(is.finite(H))) NULL
             else tryCatch(solve(H, g), error = function(e) NULL)
      if (!is.null(stp) && all(is.finite(stp)) && sum(g * stp) > 0 &&
          sum(g * stp) <= 1e-10) break
      if (is.null(stp) || !all(is.finite(stp)) || sum(g * stp) <= 0) {
        S <- tryCatch(score_u(u), error = function(e) NULL)
        stp <- if (is.null(S) || !all(is.finite(S))) NULL
               else tryCatch(solve(crossprod(S), g), error = function(e) NULL)
      }
      if (is.null(stp) || !all(is.finite(stp))) break
      lam <- 1; moved <- FALSE
      for (hh in seq_len(12L)) {
        u_new <- u - lam * stp
        f_new <- tryCatch(nll_u(u_new), error = function(e) NA_real_)
        if (is.finite(f_new) && f_new <= f_cur) {
          u <- u_new; f_cur <- f_new; moved <- TRUE; break
        }
        lam <- lam / 2
      }
      if (!moved) break
    }
    list(par = u, value = f_cur)
  }
  ## optim() result at the current r, finished by Newton steps if needed;
  ## NULL when no stationary point is reached.
  finish <- function(o) {
    if (is.null(o)) return(NULL)
    if (stationary(o$par)) return(o)
    pol <- polish(o$par)
    if (!stationary(pol$par)) return(NULL)
    o$par <- pol$par; o$value <- pol$value
    o
  }
  opt <- fit_from(to_u(start))
  stalled <- FALSE
  if (opt$convergence == 0L && !stationary(opt$par)) {
    fin <- finish(opt)
    if (!is.null(fin)) {
      opt <- fin
    } else {
      ## Continuation: walk r from 0 to its value in steps of at most 0.1,
      ## each fit started at the previous one.
      r_target <- r
      m_steps <- max(2L, as.integer(ceiling(abs(r_target) / 0.1)))
      th_c <- to_u(.fixed_r_start(Y, T_, X))
      ok_path <- TRUE
      for (j in seq_len(m_steps)) {
        r_j <- r_target * j / m_steps
        rr <- q1 * q2 * r_j; s <- sqrt(1 - r_j^2)
        o_j <- finish(tryCatch(fit_from(th_c), error = function(e) NULL))
        if (is.null(o_j)) { ok_path <- FALSE; break }
        th_c <- o_j$par
      }
      rr <- q1 * q2 * r_target; s <- sqrt(1 - r_target^2)
      if (ok_path) opt <- o_j else stalled <- TRUE
    }
  }
  ## After 1.0.0: every fit that is kept is brought to the maximum. The
  ## distance from it is measured by g' B^{-1} g, with B the outer product of
  ## the scores: about the squared distance in standard errors, whatever the
  ## parametrisation. While it exceeds 1e-8 (1e-4 standard errors) a step
  ## B^{-1} g is taken (one pass over the data each); a fit these steps do
  ## not finish goes to the Newton steps of polish(). No step can lower the
  ## log-likelihood.
  if (!stalled && is.finite(opt$value)) {
    u_cur <- opt$par; f_cur <- opt$value; d2 <- Inf
    for (it in seq_len(6L)) {
      S <- tryCatch(score_u(u_cur), error = function(e) NULL)
      if (is.null(S) || !all(is.finite(S))) break
      g <- -colSums(S)
      stp <- tryCatch(solve(crossprod(S), g), error = function(e) NULL)
      if (is.null(stp) || !all(is.finite(stp))) break
      d2 <- sum(g * stp)
      if (d2 <= 1e-8) break
      lam <- 1; moved <- FALSE
      for (hh in seq_len(8L)) {
        u_new <- u_cur - lam * stp
        f_new <- tryCatch(nll_u(u_new), error = function(e) NA_real_)
        if (is.finite(f_new) && f_new <= f_cur) {
          u_cur <- u_new; f_cur <- f_new; moved <- TRUE; break
        }
        lam <- lam / 2
      }
      if (!moved) break
    }
    if (d2 > 1e-8) {
      pol <- polish(u_cur)
      if (is.finite(pol$value) && pol$value <= f_cur) {
        u_cur <- pol$par; f_cur <- pol$value
      }
    }
    opt$par <- u_cur; opt$value <- f_cur
  }
  u_hat <- opt$par
  th <- to_th(u_hat)
  names(th) <- c(colnames(Z), paste0("T:", colnames(X)))
  bT <- th[1L]; bX <- th[2L:(p + 1L)]
  xb <- drop(X %*% bX)
  ape <- mean(stats::pnorm(xb + bT) - stats::pnorm(xb))
  out <- list(r = r, ape = ape, se = NA_real_, coef = th,
              convergence = opt$convergence, logLik = -opt$value,
              status = if (opt$convergence == 0L) "ok"
                       else "optim_did_not_converge")
  if (stalled) {
    ## No estimate: the returned parameters are not a maximum.
    out$ape <- NA_real_
    out$convergence <- 98L
    out$logLik <- NA_real_
    out$status <- "optim_stalled"
    if (se) out$se_coef <- out$se_full <- NA_real_
    return(out)
  }
  if (se) {
    ## Sandwich vcov; Hessian by central differences of the analytic score.
    ## After 1.0.0 scores, Hessian and the gradient of the APE are all taken
    ## with respect to u: the standard error is the same function of the
    ## data, but it no longer loses digits (or a direction, through the
    ## generalised inverse) when the regressors are on very different scales.
    S <- score_u(u_hat)
    d <- length(th)
    H <- num_hess(u_hat)
    Hi <- tryCatch(solve(H), error = function(e) .ginv_sym(H))
    meat <- if (is.null(cluster)) {
      crossprod(S)
    } else {
      G <- length(unique(cluster))
      crossprod(rowsum(S, as.character(cluster))) * G / (G - 1)
    }
    V <- Hi %*% meat %*% Hi
    g <- rep(0, d)
    d1 <- stats::dnorm(xb + bT); d0 <- stats::dnorm(xb)
    g[1L] <- mean(d1)
    g[2L:(p + 1L)] <- colMeans(X * (d1 - d0))
    g <- c(drop(crossprod(pre$AZ, g[idx1])), drop(crossprod(pre$AX, g[idx2])))
    out$se_coef <- sqrt(drop(t(g) %*% V %*% g))
    ## v0.9.3: add the sampling error of the average over the regressors
    ## (population APE). theta_hat - theta = sum_i { g' H^{-1} s_i +
    ## (Delta_i - theta) / n }; cluster sums as for the coefficient part.
    tot <- drop(S %*% (Hi %*% g)) +
      ((stats::pnorm(xb + bT) - stats::pnorm(xb)) - ape) / length(xb)
    out$se_full <- if (is.null(cluster)) {
      sqrt(sum(tot^2))
    } else {
      G <- length(unique(cluster))
      sqrt(sum(rowsum(tot, as.character(cluster))^2) * G / (G - 1))
    }
    ## After 0.9.3: no full standard error without a finite coefficient part
    ## (a non-finite coefficient SE means the information matrix is not
    ## usable at the returned point).
    if (!is.finite(out$se_coef)) out$se_full <- NA_real_
    out$se <- if (is.finite(out$se_full) &&
                  identical(.se_type(binary = TRUE), "full")) out$se_full
              else out$se_coef
  }
  out
}

## Latent partial R2s of a benchmark or a group, from the probit of T on X and
## the naive outcome probit. Both quadratic forms use the benchmark's residual
## covariance on the remaining regressors of that equation.
.latent_benchmark_r2 <- function(Y, T_, X, members) {
  Z <- cbind(T_ = T_, X)
  fam <- stats::binomial("probit")
  fT <- suppressWarnings(stats::glm.fit(X, T_, family = fam))
  fY <- suppressWarnings(stats::glm.fit(Z, Y, family = fam))
  G <- X[, members, drop = FALSE]
  rest <- X[, setdiff(colnames(X), members), drop = FALSE]
  if (ncol(rest) < 1L) {
    stop("A benchmark may not cover every column of the design: at least ",
         "the intercept must remain after partialling out.")
  }
  res_T <- as.matrix(stats::lm.fit(rest, G)$residuals)
  res_Y <- as.matrix(stats::lm.fit(cbind(T_ = T_, rest), G)$residuals)
  bT <- stats::coef(fT)[members]; bY <- stats::coef(fY)[members]
  qT <- drop(t(bT) %*% stats::cov(res_T) %*% bT)
  qY <- drop(t(bY) %*% stats::cov(res_Y) %*% bY)
  c(r2_T = qT / (1 + qT), r2_Y = qY / (1 + qY))
}

## One row per (k, sign product). A coordinate whose implied partial R2 reaches
## one is inadmissible and is reported as such, never truncated.
.binary_fixed_r_grid <- function(Y, T_, X, members, label, k = c(1, 2, 3),
                                 sign_prods = c(1L, -1L), alpha = 0.05,
                                 cluster = NULL, se = TRUE) {
  b <- .latent_benchmark_r2(Y, T_, X, members)
  start <- .fixed_r_start(Y, T_, X)
  z <- stats::qnorm(1 - alpha / 2)
  rows <- vector("list", length(k) * length(sign_prods))
  idx <- 0L
  for (kv in k) for (sp in sign_prods) {
    idx <- idx + 1L
    a2 <- kv * b[["r2_T"]]; b2 <- kv * b[["r2_Y"]]
    if (a2 >= 1 || b2 >= 1) {
      rows[[idx]] <- data.frame(
        benchmark = label, k = kv, sign_prod = sp, r2_T = a2, r2_Y = b2,
        r = NA_real_, ape = NA_real_, se = NA_real_, t = NA_real_,
        ci_lo = NA_real_, ci_hi = NA_real_, status = "inadmissible",
        stringsAsFactors = FALSE)
      next
    }
    r <- .r_from_coordinate(a2, b2, sp)
    f <- .fit_biprobit_fixed_r(Y, T_, X, r, start = start, se = se,
                               cluster = cluster)
    rows[[idx]] <- data.frame(
      benchmark = label, k = kv, sign_prod = sp, r2_T = a2, r2_Y = b2,
      r = r, ape = f$ape, se = f$se, t = f$ape / f$se,
      ci_lo = f$ape - z * f$se, ci_hi = f$ape + z * f$se,
      status = f$status,
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

## Robustness values on the diagonal R2_T = R2_Y = x: the smallest x at which
## the worst-case APE reaches zero (rv_q) and at which its confidence interval
## first touches zero (rv_qa). The correction toward zero has
## sign_prod = sign(APE at r = 0).
.binary_rv_diag <- function(Y, T_, X, alpha = 0.05, cap_r2 = 0.95,
                            n_grid = 30, cluster = NULL) {
  start <- .fixed_r_start(Y, T_, X)
  f0 <- .fit_biprobit_fixed_r(Y, T_, X, 0, start = start, cluster = cluster)
  dirn <- sign(f0$ape); if (dirn == 0) dirn <- 1
  z <- stats::qnorm(1 - alpha / 2)
  ev <- function(x, what) {
    r <- .r_from_coordinate(x, x, dirn)
    f <- .fit_biprobit_fixed_r(Y, T_, X, r, start = start,
                               se = what == "signif", cluster = cluster)
    if (what == "zero") dirn * f$ape else dirn * f$ape - z * f$se
  }
  brackets <- c(0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, cap_r2)
  brackets <- sort(unique(brackets[brackets <= cap_r2]))
  root <- function(what) {
    lo <- 1e-4
    v_lo <- ev(lo, what)
    if (is.na(v_lo)) return(NA_real_)
    if (v_lo <= 0) return(0)
    for (hi in brackets) {
      v_hi <- ev(hi, what)
      ## After 0.9.3: a point whose fit is not usable (status other than "ok")
      ## has no value; it neither brackets a root nor moves the bracket.
      if (is.na(v_hi)) next
      if (v_hi < 0) {
        return(tryCatch(
          stats::uniroot(ev, c(lo, hi), what = what, tol = 1e-3)$root,
          error = function(e) NA_real_))
      }
      lo <- hi
    }
    NA_real_
  }
  r_grid <- seq(0.001, min(cap_r2, 0.99), length.out = n_grid)
  fits <- lapply(r_grid, function(x) {
    .fit_biprobit_fixed_r(Y, T_, X, .r_from_coordinate(x, x, dirn),
                          start = start, cluster = cluster)
  })
  apes <- vapply(fits, function(f) f$ape, numeric(1L))
  ses  <- vapply(fits, function(f) f$se, numeric(1L))
  list(rv_q = root("zero"), rv_qa = root("signif"), ape0 = f0$ape, se0 = f0$se,
       grid = data.frame(r = r_grid, ape = apes, se = ses,
                         t_abs = abs(apes) / ses))
}

## Shared coercion for the user-facing binary functions.
.binary_fit_parts <- function(fit, treatment, cluster = NULL) {
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  T_ <- as.numeric(mm[, treatment])
  if (!.is_binary_T(T_)) {
    stop("This function is for binary T only. For continuous T use apesens().")
  }
  if (!is.null(cluster) && length(cluster) != length(T_)) {
    stop("`cluster` must have length n (=", length(T_), "); got length ",
         length(cluster), ".")
  }
  if (!is.null(cluster)) .check_cluster_ids(cluster)
  list(Y = chk$Y, T_ = T_,
       X = .fixed_r_design(T_, mm[, setdiff(colnames(mm), treatment),
                                  drop = FALSE]))
}

## Implied APE at stipulated coordinates. r2_T and r2_Y are recycled against
## each other; each pair is evaluated at each sign product.
binary_fixed_r <- function(fit, treatment, r2_T, r2_Y,
                           sign_prod = c(1L, -1L), alpha = 0.05,
                           cluster = NULL) {
  .check_alpha(alpha)
  parts <- .binary_fit_parts(fit, treatment, cluster)
  if (!all(sign_prod %in% c(-1L, 1L))) stop("`sign_prod` must be -1 or 1.")
  n_pt <- max(length(r2_T), length(r2_Y))
  r2_T <- rep_len(r2_T, n_pt); r2_Y <- rep_len(r2_Y, n_pt)
  if (any(r2_T < 0 | r2_Y < 0)) stop("`r2_T` and `r2_Y` must be nonnegative.")
  start <- .fixed_r_start(parts$Y, parts$T_, parts$X)
  z <- stats::qnorm(1 - alpha / 2)
  rows <- list()
  for (i in seq_len(n_pt)) for (sp in sign_prod) {
    if (r2_T[i] >= 1 || r2_Y[i] >= 1) {
      rows[[length(rows) + 1L]] <- data.frame(
        r2_T = r2_T[i], r2_Y = r2_Y[i], sign_prod = sp, r = NA_real_,
        ape = NA_real_, se = NA_real_, t = NA_real_, ci_lo = NA_real_,
        ci_hi = NA_real_, status = "inadmissible", stringsAsFactors = FALSE)
      next
    }
    r <- .r_from_coordinate(r2_T[i], r2_Y[i], sp)
    f <- .fit_biprobit_fixed_r(parts$Y, parts$T_, parts$X, r, start = start,
                               cluster = cluster)
    rows[[length(rows) + 1L]] <- data.frame(
      r2_T = r2_T[i], r2_Y = r2_Y[i], sign_prod = sp, r = r,
      ape = f$ape, se = f$se, t = f$ape / f$se,
      ci_lo = f$ape - z * f$se, ci_hi = f$ape + z * f$se,
      status = f$status,
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

## Latent partial R2s of a benchmark (one name) or a group (several names).
latent_benchmark_r2 <- function(fit, treatment, benchmark) {
  parts <- .binary_fit_parts(fit, treatment)
  miss <- setdiff(benchmark, colnames(parts$X))
  if (length(miss) > 0L) {
    stop("Benchmark not in the design (or aliased): ",
         paste(miss, collapse = ", "))
  }
  .latent_benchmark_r2(parts$Y, parts$T_, parts$X, benchmark)
}

## The shared query engine's binary branch, used by sensitivity_sweep(),
## benchmark_sensitivity() and breakdown_k().
.eval_one_query_binary <- function(a, b_star, s_T, s_Y, Y, T_vec, X_design) {
  admissible <- a < 1 && b_star < 1
  res <- if (admissible) {
    .fit_biprobit_fixed_r(Y, T_vec, .fixed_r_design(T_vec, X_design),
                          .r_from_coordinate(a, b_star, s_T * s_Y))
  } else {
    list(ape = NA_real_, se = NA_real_, convergence = NA_integer_)
  }
  gamma_U <- if (admissible) {
    s_Y * sqrt(b_star / ((1 - b_star) * (1 - a)))
  } else NA_real_
  na0 <- function(v) if (is.null(v)) NA_real_ else v
  data.frame(
    a = a, b_star = b_star, b_target = NA_real_,
    s_T = s_T, s_Y = s_Y,
    ape = res$ape, se = res$se, t = res$ape / res$se,
    delta_aug = gamma_U,
    r2_T_ach = a, r2_Y_ach = b_star,
    converged = identical(res$convergence, 0L),
    se_coef = na0(res$se_coef), se_full = na0(res$se_full)
  )
}

## After 0.9.3: sign pair for mode = "structural_strict". The hypothesis is a
## confounder oriented like the benchmark, so the branch to evaluate has
## s_T * s_Y = sign(pi * gamma) of the benchmark's recovered loadings
## (`sign_product` of the inversion). Up to 0.9.3 the branch (+1, +1) was
## evaluated whatever the benchmark's signs, which moves the APE the wrong
## way when the benchmark loads with opposite signs on treatment and
## outcome. With same-signed loadings nothing changes.
.strict_signs <- function(tgt) {
  sp <- tgt$sign_product
  if (!is.null(sp) && length(sp) == 1L && is.finite(sp) && sp < 0) {
    c(1L, -1L)
  } else {
    c(1L, 1L)
  }
}

## ============================================================================
## §14 — apesens() top-level wrapper
##
## Single entry point for typical applied use. Takes a fitted glm probit
## object, the names of the treatment and the benchmark covariate, and a
## prior range over Cor(U, X_j). Returns an apesens_result with a print
## method.
##
## Default mode is "structural_range" (Mode 3 in the project's terminology)
## — the recommended applied interface. Other modes are accessible via
## `mode = "observable"` or `mode = "structural_strict"`. Set
## `bootstrap = TRUE` for an honest sample-distribution CI (slow).
##
## Robust SEs via `vcov_fun`, e.g.:
##   vcov_fun = function(f) sandwich::vcovHC(f, type = "HC3")
##   vcov_fun = function(f) sandwich::vcovCL(f, cluster = df$cluster_id)
## (the cluster as a vector: `vcov_fun` is applied to an internal refit, in
## which a formula finds no such column). After 1.1.0 `cluster` alone gives
## the same covariance; see .vcov_probit_cluster().
## ============================================================================

apesens <- function(fit, treatment, benchmark,
                    cor_XU = c(0, 0.1, 0.2, 0.3),
                    k = c(1, 2, 3),
                    signs = list(c( 1L,  1L),
                                 c( 1L, -1L),
                                 c(-1L,  1L),
                                 c(-1L, -1L)),
                    mode = c("structural_range",
                              "observable",
                              "structural_strict"),
                    bootstrap = FALSE,
                    n_boot = 200,
                    alpha = 0.05,
                    vcov_fun = stats::vcov,
                    cluster = NULL,
                    construction_seed = 1L,
                    cap_r2 = 0.95,
                    group_interpretation = c("structural", "observable"),
                    engine = c("closed_form", "construction"),
                    n_cores = 1L,
                    progress = TRUE,
                    verbose = FALSE) {
  mode_given <- !missing(mode)
  vcov_given <- !missing(vcov_fun)
  mode <- match.arg(mode)
  group_interpretation <- match.arg(group_interpretation)
  engine <- match.arg(engine)
  .check_alpha(alpha)
  .check_treatment_name(treatment)
  .check_vcov_fun(vcov_fun)
  ## `signs` is not read in mode = "structural_strict" (the branch is the
  ## benchmark's own), so it is not checked there.
  if (!identical(mode, "structural_strict")) .check_signs(signs)
  if (isTRUE(bootstrap)) {
    .check_n_boot(n_boot)
    ## After 1.0.1: the bootstrap branches also evaluate the full sample;
    ## the caller's random-number stream is restored for the whole call.
    .keep_callers_rng()
  }
  .check_cor_grid(cor_XU, "cor_XU")
  .check_k(k, allow_pairs = identical(mode, "observable"))
  ## v0.8.1 (audit A2): force the formals that the bootstrap paths'
  ## worker-shipped closures touch (compute_obs / compute_strict are
  ## created in THIS frame and serialized to PSOCK workers together
  ## with it; unforced promises would be re-evaluated on the worker,
  ## where the caller's local variables do not exist).
  force(k); force(signs); force(vcov_fun); force(cluster)
  force(construction_seed); force(cap_r2)

  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object ",
         "(e.g., glm(Y ~ T + X, family = binomial('probit'))).")
  }
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment,
         "' not found in model.matrix(fit). Available: ",
         paste(colnames(mm), collapse = ", "))
  }
  .check_design_estimable(fit, mm, treatment)
  ## benchmark may be a single string OR a named list of character vectors
  ## (grouped-benchmark spec, sensemakr style).
  is_grouped <- is.list(benchmark)
  if (is_grouped) {
    if (is.null(names(benchmark)) || any(names(benchmark) == "")) {
      stop("Grouped benchmark must be a named list, e.g. ",
           "list(ses = c('X1', 'X2'), edu = c('X3', 'X4')).")
    }
    all_members <- unique(unlist(benchmark, use.names = FALSE))
    missing_members <- setdiff(all_members, colnames(mm))
    if (length(missing_members) > 0L) {
      stop("Group members not in model.matrix(fit): ",
           paste(missing_members, collapse = ", "))
    }
    if (treatment %in% all_members) {
      stop("treatment '", treatment,
           "' may not appear inside a benchmark group.")
    }
    ## After 0.9.3: a named numeric vector is read as several scalar priors and
    ## its names are not used; a per-member prior is a LIST of named
    ## vectors. Say so when the names are those of group members.
    if (is.numeric(cor_XU) && !is.null(names(cor_XU)) &&
        any(names(cor_XU) %in% all_members)) {
      warning("`cor_XU` is a named numeric vector: the names are ignored ",
              "and each entry is used as one scalar prior for the group ",
              "as a whole. For a per-member prior pass a list of named ",
              "vectors, e.g. cor_XU = list(c(",
              paste(sprintf("%s = %s", names(cor_XU),
                            format(unname(cor_XU))), collapse = ", "),
              ")).", call. = FALSE)
    }
  } else {
    if (!is.character(benchmark) || length(benchmark) != 1L) {
      stop("`benchmark` must be one column name of model.matrix(fit), or ",
           "a named list of character vectors for a grouped benchmark, ",
           "e.g. list(ses = c('X1', 'X2')).")
    }
    if (!(benchmark %in% colnames(mm))) {
      stop("Benchmark '", benchmark,
           "' not found in model.matrix(fit). Available: ",
           paste(colnames(mm), collapse = ", "))
    }
    if (treatment == benchmark) {
      stop("treatment and benchmark must be different.")
    }
  }
  ## v0.8.1: shared fit / family / response validation (binomial family
  ## required; non-probit links re-fit as probit with a message; prior
  ## weights and offsets rejected; reserved internal names rejected;
  ## factor / logical / strictly-0-1-numeric responses handled) plus the
  ## treatment-linearity guard.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  Y <- chk$Y
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]

  ## After 1.1.0: `cluster` is checked before anything is computed, for both
  ## treatment types. Without a `vcov_fun` it stands for the cluster-robust
  ## covariance of the probit coefficients (.vcov_probit_cluster) wherever
  ## this call computes an analytic standard error: the naive one and, for a
  ## continuous treatment, the cells. (For a binary treatment the cells have
  ## had their own clustered sandwich since 0.9.0.) A `vcov_fun` that is
  ## given keeps precedence. The ids are checked wherever this call uses
  ## them; with a `vcov_fun`, a continuous treatment and no bootstrap it
  ## does not (a warning says so below).
  cluster_used <- !is.null(cluster) &&
    (!vcov_given || isTRUE(bootstrap) || .is_binary_T(T_))
  n_clusters <- if (!cluster_used) NA_integer_
                else .check_cluster_arg(cluster, length(Y),
                                        lists = !.is_binary_T(T_))
  cluster_se <- !is.null(cluster) && !vcov_given
  if (cluster_se) vcov_fun <- .cluster_vcov_fun(cluster)
  if (vcov_given) .warn_vcov_fun_formula(vcov_fun, colnames(X_design))

  ## Re-fit with our canonical column names so internal functions work.
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  naive_info <- ape_delta_method_se(naive_fit, T_, X_design,
                                     vcov_fun = vcov_fun)

  is_binary_T <- .is_binary_T(T_)

  ## Grouped + structural is supported for continuous T (v0.5.0): a grouped
  ## structural equivalence treats the group's joint observable (R^2_T, R^2_Y)
  ## as the partial-R^2 fingerprint of a hypothetical single confounder U,
  ## with closed-form inversion to (pi_eq, gamma_eq). Binary T + grouped +
  ## structural is not yet implemented (requires a multivariate-probit
  ## extension of binary_structural_simulation).
  if (is_grouped && mode == "structural_strict" && !is_binary_T) {
    stop("Grouped benchmarks with mode = 'structural_strict' not implemented. ",
         "Use mode = 'structural_range' with cor_XU = 0 for the same query, ",
         "or mode = 'observable' for the assumption-light interpretation.")
  }
  ## Grouped + binary T + structural_range: full inversion (v0.6.2) for
  ## point estimate; bootstrap (v0.6.3) for sample-distribution CIs.
  ## v0.8.1 (audit B7): the binary-treatment grouped path handles ONE
  ## group; pre-v0.8.1 a longer list was silently truncated to its
  ## first element.
  if (is_grouped && is_binary_T && length(benchmark) > 1L) {
    stop("The binary-treatment grouped path supports one group; got ",
         length(benchmark), " (", paste(names(benchmark), collapse = ", "),
         "). Call apesens() once per group.")
  }

  ## Binary T (v0.9.0): one evaluator and one anchoring for every mode. The
  ## coordinate is k times the benchmark's latent partial R2s, with U
  ## independent of X, so there is no correlation prior to sweep.
  if (is_binary_T) {
    if (is.list(k)) {
      stop("For a binary treatment `k` must be a numeric vector; ",
           "c(kT, kY) pairs are available for continuous treatments in ",
           "mode = 'observable' only.")
    }
    ## After 0.9.3: also say so when a structural mode was asked for by name
    ## (it used to be replaced by "observable" without a word).
    ign <- c(if (mode_given && !identical(mode, "observable"))
               sprintf("mode = \"%s\" is not available", mode),
             if (!missing(cor_XU)) "cor_XU is not used")
    if (length(ign) > 0L) {
      message("Binary treatment: ", paste(ign, collapse = " and "),
              ". apesens() anchors at the ",
              "benchmark's observable latent strength with U independent of X ",
              "(see ?apesens).")
    }
    if (vcov_given) {
      message("Binary treatment: `vcov_fun` is used for the naive standard ",
              "error only. The sensitivity cells use the sandwich variance ",
              "of the constrained bivariate likelihood (clustered when ",
              "`cluster` is given).")
    }
    ## After 1.1.0: with `cluster` and no `vcov_fun` the naive standard error
    ## is clustered as well, so the message that it was not is gone.
    mode <- "observable"
    group_interpretation <- NA
    cor_XU <- NA_real_
  } else if (!is.null(cluster) && !isTRUE(bootstrap)) {
    ## After 0.9.3: `cluster` used to be ignored here without a word. After
    ## 1.1.0 it is used unless a `vcov_fun` was given.
    if (vcov_given) {
      warning("Continuous treatment: `vcov_fun` is given, so `cluster` is ",
              "not used in this call. Leave `vcov_fun` out for ",
              "cluster-robust standard errors from `cluster`, or use ",
              "bootstrap = TRUE, where `cluster` sets what is resampled.",
              call. = FALSE)
    } else {
      message("Continuous treatment: with `cluster` the standard errors use ",
              "a cluster-robust covariance of the probit coefficients. ",
              "Their two other terms (residual treatment variance, average ",
              "over the regressors) treat rows as independent; for ",
              "intervals prefer bootstrap = TRUE with `cluster`.")
    }
  }

  result <- list(
    call           = match.call(),
    mode           = mode,
    bootstrap      = bootstrap,
    treatment      = treatment,
    benchmark      = benchmark,
    grouped        = is_grouped,
    group_interpretation = if (is_grouped) group_interpretation else NA,
    engine         = if (is_binary_T) "biprobit_fixed_r" else engine,
    treatment_type = if (is_binary_T) "binary" else "continuous",
    n_obs          = length(Y),
    cor_XU_grid    = cor_XU,
    k_grid         = k,
    naive          = list(ape = naive_info$ape,
                           se  = naive_info$se,
                           t   = naive_info$ape / naive_info$se)
  )
  ## After 1.1.0 (only then, so that other results keep their layout; and
  ## not inside `naive`, which stays three numbers).
  if (cluster_se) {
    result$naive_vcov <- "cluster"
    result$n_clusters <- n_clusters
  }

  if (is_binary_T) {
    bin_members <- if (is_grouped) benchmark[[1L]] else benchmark
    bin_label   <- if (is_grouped) names(benchmark)[1L] else benchmark
    bin_X <- .fixed_r_design(T_, X_design)
    missing_bin <- setdiff(bin_members, colnames(bin_X))
    if (length(missing_bin) > 0L) {
      stop("Benchmark column(s) aliased in the design: ",
           paste(missing_bin, collapse = ", "))
    }
    sign_prods <- sort(unique(vapply(signs, function(sg) {
      as.integer(sg[[1L]] * sg[[2L]])
    }, integer(1L))), decreasing = TRUE)
    direction <- sign(naive_info$ape)
    if (direction == 0) direction <- 1
    if (bootstrap) {
      compute_bin <- function(Y_b, T_b, X_b, naive_fit_b) {
        X_b <- .fixed_r_design(T_b, X_b)
        .binary_fixed_r_grid(Y_b, T_b, X_b, bin_members, bin_label, k = k,
                             sign_prods = sign_prods, alpha = alpha, se = FALSE)
      }
      boot_agg <- .bootstrap_apesens_cells(
        Y, T_, X_design, compute_bin,
        key_cols = c("benchmark", "k", "sign_prod"),
        n_boot = n_boot, alpha = alpha, cluster = cluster,
        n_cores = n_cores, progress = progress, verbose = verbose)
      result$details <- boot_agg
      ## After 1.0.1: the range rests on the sign products that have a value
      ## in the full sample (the call below is the one made without
      ## bootstrap); a multiple without one has no interval.
      grid_full <- .quiet(
        .binary_fixed_r_grid(Y, T_, bin_X, bin_members, bin_label, k = k,
                             sign_prods = sign_prods, alpha = alpha,
                             cluster = cluster))
      ok_full <- paste(grid_full$k, grid_full$sign_prod)[!is.na(grid_full$ape)]
      by_k <- split(seq_len(nrow(boot_agg)), boot_agg$k)
      result$envelope <- do.call(rbind, lapply(by_k, function(ix) {
        sub <- boot_agg[ix, , drop = FALSE]
        use <- paste(sub$k, sub$sign_prod) %in% ok_full
        row <- .envelope_row(bin_label, sub$k[1L], lo_vec = sub$ape_lo[use],
                             hi_vec = sub$ape_hi[use])
        row$n_boot_min <- if (is.na(row$ape_lo)) 0L
                          else as.integer(min(sub$n_boot_ok[use]))
        row$n_boot <- as.integer(n_boot)
        st <- grid_full$status[grid_full$k == sub$k[1L]]
        row$status <- paste(unique(as.character(st)), collapse = "; ")
        row
      }))
    } else {
      grid <- .binary_fixed_r_grid(Y, T_, bin_X, bin_members, bin_label, k = k,
                                   sign_prods = sign_prods, alpha = alpha,
                                   cluster = cluster)
      result$details <- grid
      by_k <- split(seq_len(nrow(grid)), grid$k)
      result$envelope <- do.call(rbind, lapply(by_k, function(ix) {
        sub <- grid[ix, , drop = FALSE]
        row <- .envelope_row(bin_label, sub$k[1L], lo_vec = sub$ape)
        metric <- -direction * sub$ape
        wc <- if (all(is.na(metric))) NA_integer_ else which.max(metric)
        ## After 0.9.3: the implied APE falls in r, so the sign product that
        ## moves it toward zero is sign(naive APE). If that cell is not
        ## evaluable there is no worst case; do not report the other sign
        ## product in its place.
        toward <- sub$sign_prod == direction
        if (any(toward) && all(is.na(metric[toward]))) wc <- NA_integer_
        row$ape_wc <- if (is.na(wc)) NA_real_ else sub$ape[wc]
        row$t_wc   <- if (is.na(wc)) NA_real_ else sub$t[wc]
        row$r2_T   <- sub$r2_T[1L]
        row$r2_Y   <- sub$r2_Y[1L]
        ## After 0.9.3: every status of the row's cells, not the first one only.
        row$status <- paste(unique(as.character(sub$status)), collapse = "; ")
        row
      }))
    }
    rownames(result$envelope) <- NULL
  } else if (mode == "structural_range") {
    ## Continuous T path; dispatch single vs grouped benchmark.
    bench_arg <- if (is_grouped) NULL else benchmark
    grp_arg   <- if (is_grouped) benchmark else NULL
    full_range <- function() {
      benchmark_structural_range(
          Y, T_, X_design, naive_fit,
          benchmarks = bench_arg,
          groups = grp_arg,
          cor_XU_grid = cor_XU, k = k, signs = signs,
          seed = construction_seed,
          cap_r2 = cap_r2, vcov_fun = vcov_fun,
          group_interpretation = group_interpretation,
          engine = engine,
          verbose = verbose
        )
    }
    if (bootstrap) {
      boot_agg <- bootstrap_structural_range(
        Y, T_, X_design,
        benchmarks = bench_arg,
        groups = grp_arg,
        cor_XU_grid = cor_XU, k = k, signs = signs,
        n_boot = n_boot, alpha = alpha,
        construction_seed = construction_seed,
        cap_r2 = cap_r2, vcov_fun = vcov_fun,
        cluster = cluster,
        group_interpretation = group_interpretation,
        engine = engine,
        n_cores = n_cores,
        progress = progress,
        verbose = verbose
      )
      result$details  <- boot_agg
      ## After 1.0.1: the range rests on the cells that have a value in the
      ## full sample; a multiple without one has no interval. See
      ## .boot_range_envelope().
      br_full <- .quiet(full_range())
      result$envelope <- .boot_range_envelope(
        boot_agg, br_full,
        .structural_range_envelope(br_full, naive_info$ape), naive_info$ape)
    } else {
      br <- full_range()
      result$details <- br
      result$envelope <- .structural_range_envelope(br, naive_info$ape)
    }
  } else if (mode == "observable") {
    benchmarks_to_use <- if (is_grouped) names(benchmark) else benchmark
    ## The full-sample table of the call without bootstrap. After 1.0.1 the
    ## bootstrap branch evaluates it too.
    obs_full <- function() {
      bench_table <- if (is_grouped)
        benchmark_covariates(Y, T_, X_design, X_names = character(0),
                             groups = benchmark, vcov_fun = vcov_fun)
      else NULL
      benchmark_sensitivity(
        Y, T_, X_design, naive_fit,
        benchmark_table = bench_table,
        benchmarks = benchmarks_to_use,
        k = k, signs = signs,
        seed = construction_seed,
        cap_r2 = cap_r2, vcov_fun = vcov_fun, engine = engine,
        verbose = verbose
      )
    }
    if (bootstrap) {
      ## v0.7.11: observable mode now honours bootstrap = TRUE. Previously
      ## the flag was silently ignored and the analytical (delta-method) SE
      ## was returned with no per_boot / CI. Each replicate re-fits the
      ## naive probit on the resampled data and re-runs benchmark_sensitivity.
      compute_obs <- function(Y_b, T_b, X_b, naive_fit_b) {
        ## After 1.1.0: `vcov_fun` is not applied in the resamples. Only
        ## their values are used, and a covariance function that carries
        ## the full sample's cluster ids does not fit a resample's rows.
        bt_b <- if (is_grouped)
          benchmark_covariates(Y_b, T_b, X_b, X_names = character(0),
                               groups = benchmark, vcov_fun = stats::vcov)
        else NULL
        benchmark_sensitivity(Y_b, T_b, X_b, naive_fit_b,
                              benchmark_table = bt_b,
                              benchmarks = benchmarks_to_use,
                              k = k, signs = signs,
                              seed = construction_seed, cap_r2 = cap_r2,
                              vcov_fun = stats::vcov, engine = engine,
                              verbose = FALSE)
      }
      boot_agg <- .bootstrap_apesens_cells(
        Y, T_, X_design, compute_obs,
        key_cols = c("benchmark", "kT", "kY", "s_T", "s_Y"),
        n_boot = n_boot, alpha = alpha, cluster = cluster,
        n_cores = n_cores, progress = progress, verbose = verbose)
      result$details <- boot_agg
      ## Worst-case-toward-zero sign per (benchmark, kT, kY), carrying that
      ## cell's bootstrap CI + SD (the bootstrap analog of
      ## benchmark_worst_case()).
      direction <- sign(naive_info$ape); if (direction == 0) direction <- 1
      full_wc <- benchmark_worst_case(.quiet(obs_full()),
                                      naive_ape = naive_info$ape)
      by_grp <- split(seq_len(nrow(boot_agg)),
                       list(boot_agg$benchmark, boot_agg$kT, boot_agg$kY),
                       drop = TRUE)
      result$envelope <- do.call(rbind, lapply(by_grp, function(ix) {
        sub <- boot_agg[ix, , drop = FALSE]
        metric <- -direction * sub$ape_mean
        pick <- if (all(is.na(metric))) 1L else which.max(metric)
        row <- data.frame(benchmark = sub$benchmark[pick],
                   kT = sub$kT[pick], kY = sub$kY[pick],
                   s_T = sub$s_T[pick], s_Y = sub$s_Y[pick],
                   ape = sub$ape_mean[pick], se = sub$ape_sd[pick],
                   ape_lo = sub$ape_lo[pick], ape_hi = sub$ape_hi[pick],
                   stringsAsFactors = FALSE)
        ## After 1.0.1: no value where the call without bootstrap has none
        ## (a multiple at which k times a partial R2 reaches one).
        j <- which(full_wc$benchmark == row$benchmark &
                     full_wc$kT == row$kT & full_wc$kY == row$kY)
        if (length(j) != 1L || is.na(full_wc$ape[j])) {
          row$ape <- row$se <- row$ape_lo <- row$ape_hi <- NA_real_
        }
        row$n_boot_ok <- sub$n_boot_ok[pick]
        row$n_boot <- as.integer(n_boot)
        if (!is.null(full_wc$capped)) {
          row$capped <- if (length(j) == 1L) full_wc$capped[j] else NA
        }
        row
      }))
      rownames(result$envelope) <- NULL
    } else {
      bs <- obs_full()
      result$details  <- bs
      result$envelope <- benchmark_worst_case(bs, naive_ape = naive_info$ape)
    }
  } else { # structural_strict
    if (bootstrap) {
      ## v0.7.11: structural_strict mode now honours bootstrap = TRUE
      ## (previously the flag was silently ignored). cor_XU is fixed at 0
      ## and the single positive sign branch is used, per Mode 2.
      compute_strict <- function(Y_b, T_b, X_b, naive_fit_b) {
        do.call(rbind, lapply(k, function(kv) {
          tgt <- suppressWarnings(implied_structural_identity_targets(
            benchmark, Y_b, T_b, X_b, naive_fit = naive_fit_b,
            cor_XU = 0, k = kv))
          if (tgt$status != "ok") {
            data.frame(benchmark = benchmark, k = kv, ape = NA_real_,
                       status = tgt$status, sign_product = NA_integer_,
                       stringsAsFactors = FALSE)
          } else {
            sg <- .strict_signs(tgt)
            ## After 1.1.0: not the user's `vcov_fun` (see compute_obs).
            sw <- sensitivity_sweep(Y_b, T_b, X_b, naive_fit_b,
                                    r2_T_grid = c(tgt$r2_T),
                                    r2_Y_ach_grid = c(tgt$r2_Y),
                                    signs = list(sg),
                                    vcov_fun = stats::vcov,
                                    engine = engine)
            data.frame(benchmark = benchmark, k = kv, ape = sw$ape[1L],
                       status = "ok",
                       sign_product = as.integer(sg[[1L]] * sg[[2L]]),
                       stringsAsFactors = FALSE)
          }
        }))
      }
      boot_agg <- .bootstrap_apesens_cells(
        Y, T_, X_design, compute_strict,
        key_cols = c("benchmark", "k"),
        n_boot = n_boot, alpha = alpha, cluster = cluster,
        n_cores = n_cores, progress = progress, verbose = verbose)
      result$details  <- boot_agg
      ## After 1.0.1: no value at a multiple that the full sample cannot
      ## evaluate (compute_strict() on the full sample makes the calls of
      ## the branch without bootstrap).
      full_strict <- .quiet(compute_strict(Y, T_, X_design, naive_fit))
      jf <- match(boot_agg$k, full_strict$k)
      has_full <- !is.na(jf) & !is.na(full_strict$ape[jf])
      na_if <- function(v) ifelse(has_full, v, NA_real_)
      result$envelope <- data.frame(
        benchmark = boot_agg$benchmark, k = boot_agg$k,
        ape = na_if(boot_agg$ape_mean), se = na_if(boot_agg$ape_sd),
        ape_lo = na_if(boot_agg$ape_lo), ape_hi = na_if(boot_agg$ape_hi),
        n_boot_ok = boot_agg$n_boot_ok, n_boot = as.integer(n_boot),
        status = as.character(full_strict$status[jf]),
        stringsAsFactors = FALSE)
      rownames(result$envelope) <- NULL
    } else {
      rows <- list()
      for (i in seq_along(k)) {
        tgt <- suppressWarnings(implied_structural_identity_targets(
          benchmark, Y, T_, X_design,
          naive_fit = naive_fit,
          cor_XU = 0, k = k[i]
        ))
        if (tgt$status != "ok") {
          rows[[i]] <- data.frame(k = k[i],
                                   r2_T = NA, r2_Y = NA,
                                   gamma_struct = NA,
                                   ape = NA, se = NA, t = NA,
                                   status = tgt$status,
                                   sign_product = NA_integer_)
        } else {
          sg <- .strict_signs(tgt)
          sw <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                                   r2_T_grid = c(tgt$r2_T),
                                   r2_Y_ach_grid = c(tgt$r2_Y),
                                   signs = list(sg),
                                   vcov_fun = vcov_fun,
                                   engine = engine)
          rows[[i]] <- data.frame(
            k = k[i],
            r2_T = tgt$r2_T, r2_Y = tgt$r2_Y,
            gamma_struct = tgt$gamma_struct,
            ape = sw$ape[1L], se = sw$se[1L], t = sw$t[1L],
            status = "ok",
            sign_product = as.integer(sg[[1L]] * sg[[2L]])
          )
        }
      }
      result$details <- do.call(rbind, rows)
    }
  }

  class(result) <- "apesens_result"
  result
}

## After 1.0.2: what the standard errors, or the columns of a bootstrap table
## with one row per cell, stand for.
.print_se_note <- function(bootstrap, what) {
  if (isTRUE(bootstrap)) {
    cat("\n  ape and se are the mean and the standard deviation over the resamples;\n",
        "  the estimate itself is in the same call without bootstrap.\n", sep = "")
  } else {
    cat("\n  ", what, " the benchmark's estimated strength as given;\n",
        "  bootstrap = TRUE estimates it again in every resample.\n", sep = "")
  }
}

print.apesens_result <- function(x, digits = 4, ...) {
  cat("\napesens \u2014 sensitivity analysis for the APE\n")
  cat(strrep("=", 50), "\n", sep = "")
  cat(sprintf("  n         : %d\n", x$n_obs))
  cat(sprintf("  treatment : %s (%s)\n", x$treatment,
              if (!is.null(x$treatment_type)) x$treatment_type else "?"))
  bench_label <- if (isTRUE(x$grouped)) {
    paste0(vapply(seq_along(x$benchmark), function(i) {
      sprintf("%s = {%s}", names(x$benchmark)[i],
              paste(x$benchmark[[i]], collapse = ", "))
    }, character(1L)), collapse = "; ")
  } else x$benchmark
  cat(sprintf("  benchmark : %s%s\n", bench_label,
              if (isTRUE(x$grouped)) "  [grouped]" else ""))
  cat(sprintf("  mode      : %s%s\n", x$mode,
              if (isTRUE(x$bootstrap)) " (bootstrap)" else ""))
  if (!is.null(x$engine)) {
    cat(sprintf("  engine    : %s\n", x$engine))
  }
  if (identical(x$treatment_type, "binary")) {
    cat("              [binary T -> bivariate probit at the implied ",
        "correlation]\n", sep = "")
  }
  cat(sprintf("  naive APE : %.*f  (SE %.*f, t %.2f)\n",
              digits, x$naive$ape, digits, x$naive$se, x$naive$t))
  ## After 1.1.0: say so when `cluster` made this standard error.
  if (identical(x$naive_vcov, "cluster")) {
    cat(sprintf("              [SE cluster-robust, %d clusters]\n",
                x$n_clusters))
  }
  cat("\n")

  if (identical(x$treatment_type, "binary")) {
    cat("  Implied APE at k times the benchmark's latent partial R2s,\n")
    cat("  U independent of X; range over the two sign products")
    cat(if (isTRUE(x$bootstrap)) " (bootstrap CIs):\n\n" else ":\n\n")
    print(x$envelope, row.names = FALSE, digits = digits)
    ## After 1.0.1: a bootstrap result carries the full sample's statuses in
    ## its envelope (`$details` of a bootstrap result has none).
    bin_status <- c(as.character(x$details$status),
                    unlist(strsplit(as.character(x$envelope$status), "; ",
                                    fixed = TRUE)))
    if (any(bin_status == "inadmissible", na.rm = TRUE)) {
      cat("\n  NA rows are inadmissible: the implied partial R2 reaches one.\n")
    }
    if (any(bin_status == "optim_stalled", na.rm = TRUE)) {
      cat("\n  Note: at some cells the bivariate probit did not reach a maximum\n",
          "  (status optim_stalled, usually a latent correlation close to one).\n",
          "  They have no value and are left out of the range; see $details.\n",
          sep = "")
    }
    if (any(bin_status == "optim_did_not_converge", na.rm = TRUE)) {
      cat("\n  Note: at some cells the optimizer stopped at its iteration limit\n",
          "  (status optim_did_not_converge); their values are unreliable.\n",
          sep = "")
    }
    if (!isTRUE(x$bootstrap)) .print_se_note(FALSE, "t_wc takes")
  } else if (x$mode == "structural_range") {
    cor_label <- if (isTRUE(x$grouped))
      sprintf("group {%s}",
              paste(names(x$benchmark), collapse = ", "))
    else x$benchmark
    ## Handle scalar vector and list-valued cor_XU_grid uniformly
    ## After 1.0.3: for a group of two or more variables a scalar prior is a
    ## multiple correlation (see .group_extreme).
    several <- isTRUE(x$grouped) &&
      any(lengths(lapply(x$benchmark, unique)) > 1L) &&
      !identical(x$group_interpretation, "observable")
    if (is.list(x$cor_XU_grid)) {
      cat(sprintf("  Implied APE across %d cor_XU prior(s):\n",
                  length(x$cor_XU_grid)))
    } else if (several) {
      cat(sprintf(paste0("  Implied APE for cor_XU in [%g, %g]; |cor_XU| = the ",
                         "largest multiple\n  correlation of U with %s ",
                         "(< 0 strongest, > 0 weakest confounding):\n"),
                  min(x$cor_XU_grid), max(x$cor_XU_grid), cor_label))
    } else {
      cat(sprintf("  Implied APE under Cor(U, residual of %s) in [%g, %g]:\n",
                  cor_label, min(x$cor_XU_grid), max(x$cor_XU_grid)))
    }
    if (isTRUE(x$bootstrap)) {
      cat("  (bootstrap CIs over data resampling)\n\n")
      boot_cols <- intersect(c("benchmark", "k", "ape_lo", "ape_hi", "width",
                               "cells_ok", "cells", "n_boot_min", "n_boot"),
                             colnames(x$envelope))
      print(x$envelope[, boot_cols], row.names = FALSE, digits = digits)
    } else {
      cat("  (worst-case-toward-zero across sign branches, range across cor_XU)\n\n")
      print(x$envelope, row.names = FALSE, digits = digits)
      if (isTRUE(x$grouped)) {
        interp <- if (!is.null(x$group_interpretation) &&
                       !is.na(x$group_interpretation))
                    x$group_interpretation else "structural"
        if (identical(interp, "observable")) {
          cat("\n  Note: grouped 'observable' interpretation gives zero-width\n")
          cat("  envelopes across cor_XU (joint partial R^2 is sufficient).\n")
          cat("  For non-trivial cor_XU envelope, set group_interpretation =\n")
          cat("  'structural' (the default).\n")
        }
      }
    }
  } else if (x$mode == "observable") {
    if (isTRUE(x$bootstrap)) {
      cat("  Observable-strength benchmark (worst-case sign per (k);\n")
      cat("  bootstrap CIs over data resampling):\n\n")
    } else {
      cat("  Observable-strength benchmark (worst-case sign per (k)):\n\n")
    }
    cols <- c("benchmark", "kT", "kY", "ape", "se", "ape_lo", "ape_hi", "t",
              "r2_T_ach", "r2_Y_ach", "capped", "n_boot_ok", "n_boot")
    cols <- intersect(cols, colnames(x$envelope))
    print(x$envelope[, cols], row.names = FALSE, digits = digits)
    ## After 1.0.0: say why a multiple has no value.
    if (!is.null(x$envelope$capped) && !is.null(x$envelope$ape) &&
        any(x$envelope$capped & is.na(x$envelope$ape))) {
      cat("\n  No value (NA): at that multiple k times the benchmark's partial R2\n")
      cat("  with the treatment or with the outcome reaches one, so no omitted\n")
      cat("  variable has that strength.\n")
    }
    .print_se_note(x$bootstrap, "se and t take")
  } else {
    if (isTRUE(x$bootstrap)) {
      cat("  Strict structural identity (assumes X \u22a5 U;\n")
      cat("  bootstrap CIs over data resampling):\n\n")
      print(x$envelope, row.names = FALSE, digits = digits)
    } else {
      cat("  Strict structural identity (assumes X \u22a5 U):\n\n")
      print(x$details, row.names = FALSE, digits = digits)
    }
    .print_se_note(x$bootstrap, "se and t take")
  }

  ## v0.8.1 (audit B5): flag non-evaluable cells behind NA envelope bounds.
  ## v0.9.1: for a continuous treatment also when the bounds are finite,
  ## because such cells are left out of the range (an infeasible cor_XU
  ## value, or one orientation of a grouped benchmark without a solution).
  if (!is.null(x$envelope) && !is.null(x$envelope$ape_lo) &&
      (any(is.na(x$envelope$ape_lo)) ||
         !identical(x$treatment_type, "binary")) &&
      !is.null(x$details) && !is.null(x$details$status)) {
    bad <- setdiff(unique(as.character(x$details$status)), "ok")
    if (length(bad) > 0L) {
      cat(sprintf(
        "\n  Note: some cells were not evaluable (status: %s) and are left\n  out of the range above; an NA bound means that no cell was evaluable.\n  See $details$status.\n",
        paste(bad, collapse = ", ")))
      if ("partly_infeasible" %in% bad) {
        cat("  partly_infeasible: some correlations of U with the group up to that size\n",
            "  have no solution, so the strongest confounding is not defined there.\n",
            sep = "")
      }
    }
    ## After 0.9.3: name the rows that rest on part of the cor_XU grid.
    if (!is.null(x$envelope$cells_ok) && !is.null(x$envelope$cells)) {
      part <- which(x$envelope$cells_ok > 0L &
                      x$envelope$cells_ok < x$envelope$cells)
      if (length(part) > 0L) {
        cat(sprintf(
          "  Rows with cells_ok < cells (k = %s) are ranges over part of the\n  cor_XU grid only; do not compare them with rows that cover the whole grid.\n  structural_multiples() gives the largest feasible multiple per prior.\n",
          paste(unique(format(x$envelope$k[part])), collapse = ", ")))
      }
    }
  }

  ## After 1.0.1: what the rows of a bootstrap table rest on. Printed only
  ## when a row has no interval, covers part of the cor_XU grid, or has
  ## resamples without a value.
  if (isTRUE(x$bootstrap) && !is.null(x$envelope) &&
      !is.null(x$envelope$ape_lo) && !is.null(x$envelope$n_boot)) {
    env <- x$envelope
    kvec <- if (!is.null(env$k)) env$k else env$kT
    klab <- function(ix) paste(unique(format(kvec[ix])), collapse = ", ")
    cnt_name <- if (!is.null(env$n_boot_min)) "n_boot_min" else "n_boot_ok"
    cnt <- env[[cnt_name]]
    none <- which(is.na(env$ape_lo))
    part <- if (!is.null(env$cells_ok) && !is.null(env$cells))
      which(!is.na(env$ape_lo) & env$cells_ok < env$cells) else integer(0)
    thin <- which(!is.na(env$ape_lo) & !is.na(cnt) & cnt < env$n_boot)
    structural <- !identical(x$treatment_type, "binary") &&
      x$mode %in% c("structural_range", "structural_strict")
    if (structural && length(none) > 0L) {
      cat(sprintf(
        "\n  No interval (NA) at k = %s: the multiple has no value in the full\n  sample, so the resamples in which it happens to have one are not\n  summarised. The same call without bootstrap shows the reason.\n",
        klab(none)))
    }
    if (length(part) > 0L) {
      cat(sprintf(
        "\n  Rows with cells_ok < cells (k = %s): only part of the cor_XU priors has a\n  value on the branch toward zero in the full sample. The range uses the\n  cells (prior and sign branch) that have a value in the full sample.\n",
        klab(part)))
    }
    if (length(thin) > 0L) {
      cat(sprintf(
        "\n  Rows with %s < n_boot (k = %s): some resamples have no value there;\n  the interval uses the resamples that have one.\n",
        cnt_name, klab(thin)))
    }
  }

  cat(sprintf("\n  See ?apesens for the three modes and bootstrap option.\n"))
  invisible(x)
}

summary.apesens_result <- function(object, ...) {
  print(object, ...)
}

## ============================================================================
## §12.15 — Multi-confounder aggregation (v0.6.0-preview)
##
## The single-U procedure assumes one omitted latent factor. Development
## simulations showed that under multi-confounder DGPs, single-variable
## Mode 3 (and grouped Mode 1) under-state risk. apesens_aggregate() lets
## the user explicitly specify multiple INDEPENDENT latent factors, each
## proxied by an observed benchmark (single covariate or group).
##
## Each entry in `confounder_list` is treated as one distinct confounder
## direction. For each, the procedure runs the single-confounder Mode 3
## inversion to get (pi_j, gamma_j_struct) — per SD of the residualized
## benchmark (v0.8.0). The implied APE is then evaluated by constructing
## a synthetic scalar U whose joint strength equals the SUM of the
## individual factors' strengths:
##
##   Pi2_tot  = sum_j pi_j^2,   Gam2_tot = sum_j gamma_j_struct^2
##
## Construction targets (v0.8.0; observed w2 = Var(T | X) identifies the
## structural T-error variance s2 = w2 - Pi2_tot (1 - rho^2)):
##   r2_T_target = k^2 Pi2_tot (1-rho^2) / (k^2 Pi2_tot (1-rho^2) + s2)
##   r2_Y_target = k^2 Gam2_tot V / (k^2 Gam2_tot V + 1),
##     V = Var(U|T,X) = (1-rho^2) s2 / (k^2 Pi2_tot (1-rho^2) + s2)
##
## INTERPRETATION: this is the implied APE under "there are J distinct
## omitted confounders, the j-th of which is k_j x as strong as benchmark_j
## in structural terms (under each spec's single-confounder inversion)."
##
## CAVEATS:
##   - Each entry in confounder_list must represent a DIFFERENT latent
##     factor. Correlated proxies for the SAME factor should be bundled
##     into a single grouped entry (character vector), not split across
##     entries.
##   - Continuous T only (binary T + multi-U deferred to v0.6.0).
##   - cor_XU prior is applied uniformly across factors (scalar). A
##     multivariate-rho version is v0.6.0 future work.
## ============================================================================

apesens_aggregate <- function(fit, treatment,
                              confounder_list,
                              k = c(1),
                              cor_XU = c(0),
                              signs = list(c( 1L,  1L), c( 1L, -1L),
                                            c(-1L,  1L), c(-1L, -1L)),
                              vcov_fun = stats::vcov,
                              construction_seed = 1L,
                              cap_r2 = 0.95,
                              group_interpretation = c("structural",
                                                         "observable"),
                              engine = c("closed_form", "construction"),
                              verbose = FALSE) {
  group_interpretation <- match.arg(group_interpretation)
  engine <- match.arg(engine)
  .check_k(k)
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object.")
  }
  if (!is.list(confounder_list) || length(confounder_list) < 1L) {
    stop("`confounder_list` must be a non-empty list. Each element is ",
         "either a single string (single-variable benchmark) or a ",
         "character vector (grouped benchmark) representing ONE ",
         "independent confounder.")
  }
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  ## v0.8.1: shared fit / response validation, treatment-linearity
  ## guard, and cor_XU range validation (audit B7: entries were
  ## previously unchecked here).
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  .check_cor_grid(cor_XU, "cor_XU")
  Y  <- chk$Y
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  if (.is_binary_T(T_)) {
    stop("Multi-confounder aggregation is currently continuous-T only.")
  }
  ## Check all confounder members are in the design
  all_members <- unique(unlist(confounder_list, use.names = FALSE))
  missing <- setdiff(all_members, colnames(mm))
  if (length(missing) > 0L) {
    stop("Confounder benchmarks not in model.matrix(fit): ",
         paste(missing, collapse = ", "))
  }

  naive_fit <- fit_naive_probit(Y, T_, X_design)
  naive_info <- ape_delta_method_se(naive_fit, T_, X_design,
                                     vcov_fun = vcov_fun)
  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_, X_design,
                                     seed = construction_seed)

  ## For each confounder spec, get (pi, gamma_struct) at k=1, rho=0
  spec_strengths <- lapply(confounder_list, function(spec) {
    if (is.character(spec) && length(spec) == 1L) {
      tgt <- implied_structural_identity_targets(
        spec, Y, T_, X_design, naive_fit = naive_fit,
        cor_XU = 0, k = 1)
    } else if (is.character(spec) && length(spec) > 1L) {
      tgt <- implied_structural_identity_targets_group(
        group_name = paste(spec, collapse = "+"),
        group_members = spec,
        Y = Y, T_vec = T_, X_design = X_design,
        naive_fit = naive_fit, cor_XU = 0, k = 1,
        vcov_fun = vcov_fun,
        interpretation = group_interpretation
      )
    } else {
      stop("Each confounder_list entry must be a character vector.")
    }
    if (tgt$status != "ok") {
      stop("Spec inversion failed: ",
           paste(spec, collapse = "+"), " status: ", tgt$status)
    }
    list(pi = tgt$pi, gamma_struct = tgt$gamma_struct,
         spec = spec)
  })

  ## Loop over (k, cor_XU, sign): aggregate strengths, build construction,
  ## evaluate APE.
  ## v0.8.0 (B2 fix): targets use the OBSERVED Var(T | X) to identify the
  ## structural T-error variance instead of assuming it equals 1. Each
  ## spec's (pi_j, gamma_j) is per SD of its residualized benchmark
  ## (B1 fix upstream), so the joint norms are scale-invariant.
  w2_agg <- stats::var(.residualize(T_, X_design))
  rows <- list(); idx <- 0L
  for (kv in k) {
    for (rho in cor_XU) {
      one_m_rho2 <- 1 - rho^2
      Pi2_tot  <- sum(vapply(spec_strengths,
                             function(s) s$pi^2, numeric(1L)))
      Gam2_tot <- sum(vapply(spec_strengths,
                             function(s) s$gamma_struct^2, numeric(1L)))
      s2_agg <- w2_agg - Pi2_tot * one_m_rho2
      if (!is.finite(s2_agg) || s2_agg <= 1e-8) {
        warning("Aggregate confounder T-side strength implies ",
                "Var(T | X, U) <= 0 at cor_XU = ", round(rho, 3),
                "; clipping. Interpret these cells with caution.")
        s2_agg <- 1e-8
      }
      q_pi_total <- kv^2 * Pi2_tot * one_m_rho2
      var_U_TX_k <- one_m_rho2 * s2_agg / (q_pi_total + s2_agg)
      q_gamma_total <- kv^2 * Gam2_tot * var_U_TX_k
      r2_T_target <- q_pi_total / (q_pi_total + s2_agg)
      r2_Y_target <- q_gamma_total / (q_gamma_total + 1)
      cap_active <- (r2_T_target > cap_r2) || (r2_Y_target > cap_r2)
      r2_T_target <- min(r2_T_target, cap_r2)
      r2_Y_target <- min(r2_Y_target, cap_r2)
      for (sg in signs) {
        idx <- idx + 1L
        s_T <- sg[[1L]]; s_Y <- sg[[2L]]
        res <- .eval_one_query(basis, r2_T_target, r2_Y_target,
                                s_T, s_Y, Y, T_, X_design,
                                vcov_fun = vcov_fun,
                                engine = engine, naive_fit = naive_fit)
        rows[[idx]] <- data.frame(
          n_confounders = length(confounder_list),
          k = kv, cor_XU = rho,
          s_T = s_T, s_Y = s_Y,
          q_pi_total = q_pi_total, q_gamma_total = q_gamma_total,
          r2_T_target = r2_T_target, r2_Y_target = r2_Y_target,
          ape = res$ape, se = res$se, t = res$t,
          cap_active = cap_active,
          stringsAsFactors = FALSE
        )
        if (verbose) message(sprintf(
          "  k=%.2f rho=%.2f s=(%+d,%+d) q_pi_tot=%.3f q_ga_tot=%.3f ape=%.4f",
          kv, rho, s_T, s_Y, q_pi_total, q_gamma_total, res$ape))
      }
    }
  }
  details <- do.call(rbind, rows)

  ## Envelope: worst-case-toward-zero per (k, cor_XU) over signs, then
  ## span across cor_XU per k.
  direction <- sign(naive_info$ape)
  if (direction == 0) direction <- 1
  by_grp <- split(seq_len(nrow(details)),
                   list(details$k, details$cor_XU), drop = TRUE)
  wc_rows <- lapply(by_grp, function(ix) {
    sub <- details[ix, , drop = FALSE]
    metric <- -direction * sub$ape
    if (all(is.na(metric))) return(sub[1L, , drop = FALSE])
    sub[which.max(metric), , drop = FALSE]
  })
  wc <- do.call(rbind, wc_rows)
  envelope <- do.call(rbind, lapply(split(wc, wc$k), function(sub) {
    ## v0.8.1 (audit B5): NA bounds instead of Inf/-Inf on all-NA cells.
    av <- sub$ape[!is.na(sub$ape)]
    if (length(av) == 0L) {
      data.frame(k = sub$k[1L], ape_lo = NA_real_, ape_hi = NA_real_,
                 width = NA_real_)
    } else {
      data.frame(k = sub$k[1L], ape_lo = min(av), ape_hi = max(av),
                 width = max(av) - min(av))
    }
  }))

  result <- list(
    call = match.call(),
    n_obs = length(Y),
    treatment = treatment,
    confounder_list = confounder_list,
    spec_strengths = spec_strengths,
    naive = list(ape = naive_info$ape, se = naive_info$se,
                  t = naive_info$ape / naive_info$se),
    cor_XU_grid = cor_XU,
    k_grid = k,
    details = details,
    envelope = envelope
  )
  class(result) <- c("apesens_aggregate_result", "apesens_result")
  result
}

## ============================================================================
## §12.16 — Robustness Value (benchmark-FREE)
##
## Computes the smallest r in (0, cap_r2] on the diagonal R^2_T = R^2_Y = r
## such that the worst-case-toward-zero APE crosses zero (RV_q) or such
## that the lower CI bound first crosses zero (RV_qa).
##
## Analog of Cinelli & Hazlett (2020) Robustness Value, but on the probit
## latent scale rather than the LPM coefficient scale. Bridges to the
## ML-OVB / Chernozhukov-style benchmark-free sensitivity framework.
##
## Continuous T only (binary T would require many bivariate-probit
## simulations on the grid, deferred to v0.6.0).
##
## OPEN METHODOLOGICAL ITEM: a full multivariate-rho
## extension for grouped Mode 3 is still needed. Currently group_interpretation
## uses scalar rho; per-X correlation priors would give non-trivial
## envelope widths beyond the (1-rho^2) scaling.
## ============================================================================

apesens_rv <- function(fit, treatment,
                       alpha = 0.05,
                       vcov_fun = stats::vcov,
                       construction_seed = 1L,
                       cap_r2 = 0.95,
                       n_grid = 30,
                       signs = list(c( 1L,  1L), c( 1L, -1L),
                                     c(-1L,  1L), c(-1L, -1L)),
                       engine = c("closed_form", "construction"),
                       cluster = NULL) {
  vcov_given <- !missing(vcov_fun)
  engine <- match.arg(engine)
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object.")
  }
  .check_treatment_name(treatment)
  .check_vcov_fun(vcov_fun)
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  .check_design_estimable(fit, mm, treatment,
                          na_coef = !.is_binary_T(mm[, treatment]))
  ## v0.8.1: shared fit / response validation + treatment-linearity
  ## guard + alpha check.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  .check_alpha(alpha)
  Y  <- chk$Y
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]

  ## Continuous and binary T both supported (since v0.6.1). For binary T,
  ## `build_orthogonal_basis()` uses pseudo-latent T for z_T,
  ## and `ape_delta_method_se()` auto-detects discrete-change APE formula
  ## for it. The returned RV is on the LATENT scale (Y* unit variance);
  ## sensemakr's LPM RV on the same data will typically be smaller.
  T_type <- if (.is_binary_T(T_)) "binary" else "continuous"

  ## After 1.1.0: `cluster` is checked for both treatment types (for a
  ## continuous treatment it used to be ignored without a word). Without a
  ## `vcov_fun` it gives the cluster-robust covariance of the probit
  ## coefficients: the naive standard error and, for a continuous
  ## treatment, the standard errors behind rv_qa. As in apesens().
  cluster_used <- !is.null(cluster) && (!vcov_given || T_type == "binary")
  n_clusters <- if (!cluster_used) NA_integer_
                else .check_cluster_arg(cluster, length(Y), lists = TRUE)
  cluster_se <- !is.null(cluster) && !vcov_given
  if (cluster_se) vcov_fun <- .cluster_vcov_fun(cluster)
  if (vcov_given) .warn_vcov_fun_formula(vcov_fun, colnames(X_design))
  if (!is.null(cluster) && vcov_given && T_type == "continuous") {
    warning("Continuous treatment: `vcov_fun` is given, so `cluster` is ",
            "not used. Leave `vcov_fun` out for cluster-robust standard ",
            "errors from `cluster`.", call. = FALSE)
  }

  naive_fit  <- fit_naive_probit(Y, T_, X_design)
  naive_info <- ape_delta_method_se(naive_fit, T_, X_design,
                                     vcov_fun = vcov_fun)
  ## v0.9.0: for binary T the fixed-correlation bivariate probit replaces the
  ## construction (which over-corrects). engine = "construction" keeps the old
  ## path as an explicit cross-check.
  if (T_type == "binary" && engine == "closed_form") {
    rv <- .binary_rv_diag(Y, T_, .fixed_r_design(T_, X_design), alpha = alpha,
                          cap_r2 = cap_r2, n_grid = n_grid, cluster = cluster)
    result <- list(rv_q = rv$rv_q, rv_qa = rv$rv_qa, alpha = alpha,
                   naive_ape = naive_info$ape, naive_se = naive_info$se,
                   naive_t = naive_info$ape / naive_info$se,
                   treatment_type = T_type, cap_r2 = cap_r2,
                   method = "biprobit_fixed_r", grid = rv$grid)
    if (cluster_se) {
      result$naive_vcov <- "cluster"
      result$n_clusters <- n_clusters
    }
    class(result) <- "apesens_rv_result"
    return(result)
  }
  naive_ape  <- naive_info$ape
  naive_se   <- naive_info$se
  z_crit     <- qnorm(1 - alpha / 2)
  direction  <- sign(naive_ape)
  if (direction == 0) direction <- 1

  Y_tilde <- pseudo_latent_outcome(naive_fit, Y)
  basis   <- build_orthogonal_basis(Y_tilde, T_, X_design,
                                     seed = construction_seed)

  ## Worst-case-toward-zero APE and SE at (r, r) on the diagonal
  wc_diag <- function(r) {
    res_signs <- lapply(signs, function(sg) {
      .eval_one_query(basis, r, r, sg[[1]], sg[[2]],
                       Y, T_, X_design, vcov_fun = vcov_fun,
                       engine = engine, naive_fit = naive_fit)
    })
    apes <- vapply(res_signs, function(x) x$ape, numeric(1L))
    ses  <- vapply(res_signs, function(x) x$se,  numeric(1L))
    ## v0.8.1 (audit B9): guard all-NA sign branches — which.max() on an
    ## all-NA metric returns integer(0) and the numeric(0) cell crashed
    ## the grid assembly. (Same guard as breakdown_k's eval_at_k.)
    if (all(is.na(apes))) {
      return(list(ape = NA_real_, se = NA_real_))
    }
    metric <- -direction * apes
    idx <- which.max(metric)
    list(ape = apes[idx], se = ses[idx])
  }

  r_grid <- seq(0.001, min(cap_r2, 0.99), length.out = n_grid)
  out_list <- lapply(r_grid, wc_diag)
  apes <- vapply(out_list, function(x) x$ape, numeric(1L))
  ses  <- vapply(out_list, function(x) x$se,  numeric(1L))
  ts_abs <- abs(apes) / ses

  ## RV_q: smallest r where worst-case APE crosses zero
  signs_apes <- sign(apes) * direction
  ix_zero <- which(signs_apes <= 0)[1L]
  rv_q <- if (is.na(ix_zero)) NA_real_
          else if (ix_zero == 1L) r_grid[1L]
          else {
            lo <- r_grid[ix_zero - 1L]; hi <- r_grid[ix_zero]
            f <- function(r) direction * wc_diag(r)$ape
            tryCatch(stats::uniroot(f, lower = lo, upper = hi,
                                      tol = 1e-4)$root,
                      error = function(e) (lo + hi) / 2)
          }

  ## RV_qa: smallest r where the lower CI bound crosses zero
  ## i.e., direction * ape - z_crit * se <= 0
  signif_lhs <- direction * apes - z_crit * ses
  ix_signif <- which(signif_lhs <= 0)[1L]
  ## After 0.9.3: an estimate whose interval already contains zero needs no
  ## confounding to lose significance, so rv_qa is 0 (as for a binary
  ## treatment, and as in sensemakr). It used to be the first grid point,
  ## 0.001.
  already_insig <- isTRUE((direction * naive_ape - z_crit * naive_se) <= 0)
  rv_qa <- if (already_insig) 0
           else if (is.na(ix_signif)) NA_real_
           else if (ix_signif == 1L) r_grid[1L]
           else {
             lo <- r_grid[ix_signif - 1L]; hi <- r_grid[ix_signif]
             f <- function(r) {
               o <- wc_diag(r)
               direction * o$ape - z_crit * o$se
             }
             tryCatch(stats::uniroot(f, lower = lo, upper = hi,
                                      tol = 1e-4)$root,
                       error = function(e) (lo + hi) / 2)
           }

  result <- list(
    rv_q  = rv_q,
    rv_qa = rv_qa,
    alpha = alpha,
    naive_ape = naive_ape,
    naive_se  = naive_se,
    naive_t   = naive_ape / naive_se,
    treatment_type = T_type,
    cap_r2 = cap_r2,
    grid = data.frame(
      r  = r_grid,
      ape = apes,
      se  = ses,
      t_abs = ts_abs
    )
  )
  if (cluster_se) {
    result$naive_vcov <- "cluster"
    result$n_clusters <- n_clusters
  }
  class(result) <- "apesens_rv_result"
  result
}

print.apesens_rv_result <- function(x, digits = 4, ...) {
  cat("\napesens \u2014 robustness values (benchmark-free)\n")
  cat(strrep("=", 50), "\n", sep = "")
  if (!is.null(x$treatment_type)) {
    cat(sprintf("  Treatment: %s\n", x$treatment_type))
  }
  cat(sprintf("  Naive APE: %.*f (SE %.*f, t %.2f)\n",
              digits, x$naive_ape, digits, x$naive_se, x$naive_t))
  if (identical(x$naive_vcov, "cluster")) {
    cat(sprintf("             [SE cluster-robust, %d clusters]\n",
                x$n_clusters))
  }
  cat(sprintf("  Grid cap : R^2 in [0.001, %.2f]\n\n", x$cap_r2))
  if (!is.na(x$rv_q)) {
    cat(sprintf("  RV_q  (point-to-zero):       %.4f\n", x$rv_q))
  } else {
    cat(sprintf("  RV_q  (point-to-zero):       > %.2f (not reached)\n",
                x$cap_r2))
  }
  if (!is.na(x$rv_qa) && x$rv_qa == 0) {
    cat(sprintf("  RV_qa (alpha=%.2f signif): 0 (already insignificant)\n",
                x$alpha))
  } else if (!is.na(x$rv_qa)) {
    cat(sprintf("  RV_qa (alpha=%.2f signif): %.4f\n", x$alpha, x$rv_qa))
  } else {
    cat(sprintf("  RV_qa (alpha=%.2f signif): > %.2f (not reached)\n",
                x$alpha, x$cap_r2))
  }
  cat("\n  Interpretation:\n")
  if (!is.na(x$rv_q)) {
    cat(sprintf("  A confounder explaining at least %.1f%% of variance in BOTH\n",
                100 * x$rv_q))
    cat("  treatment (T) and latent outcome (Y*) residuals (orthogonal to X)\n")
    cat("  is strong enough to bring the probit APE to zero.\n")
  } else {
    cat("  No confounder within the partial-R^2 cap is strong enough to\n")
    cat("  zero the APE. The point estimate is robust to all such confounders.\n")
  }
  invisible(x)
}

## ============================================================================
## §12.16b — Simulation-based binary-T Robustness Value (v0.6.2)
##
## Alternative to apesens_rv()'s orthogonal-construction approach. Uses the
## bivariate-probit-style simulation (the binary-T path that bypasses the
## ~44% correlation limit of orthogonal construction for binary T).
##
## At each diagonal r:
##   1. Set (pi_U, gamma_U) such that orthogonal U with these strengths
##      gives partial R^2_T(U|X) = R^2_Y(U|T,X) = r.
##         pi_U    = sqrt(r/(1-r))            (so r2_T = pi_U^2/(pi_U^2+1))
##         V_U     = 1 - r                    (Var(U|T,X) at X⊥U with pi_U)
##         gamma_U = sqrt(r/(1-r)) / sqrt(V_U) = sqrt(r) / (1-r)
##   2. Run the (K+1)-D inversion (.binary_grouped_inversion with
##      gamma_U_target supplied) to recover structural (gamma_X_vec, beta_T).
##   3. Compute discrete-change APE directly:
##         APE = mean( Phi(beta_T + X gamma + s_Y gamma_U U) -
##                     Phi(        X gamma + s_Y gamma_U U) )
##   4. Find smallest r at which worst-case-toward-zero APE crosses zero
##      (rv_q) or lower CI bound crosses zero (rv_qa).
##
## Continuous T: would just use the existing apesens_rv() (orthogonal
## construction works cleanly for continuous T). The simulation-based
## alternative is most useful for binary T where construction has the
## 44% correlation cap.
##
## Cost: each grid point runs a (K+1)-D optim. For K = 5 and n_grid = 20:
## ~5-10 minutes on n = 5000 data.
## ============================================================================

## v0.9.0: retired. The old body plugged in the naive SE and assumed Gaussian X
## in the inversion (RV_qa = .001 on the Boston mortgage data at t = 3.5). It is
## kept as .apesens_rv_sim_legacy() for the record; the exported name forwards
## to apesens_rv(), which is exact at each coordinate of the diagonal.
apesens_rv_sim <- function(fit, treatment, alpha = 0.05, cap_r2 = 0.95,
                           n_grid = 20, ...) {
  .Deprecated("apesens_rv", msg = paste0(
    "apesens_rv_sim() is deprecated and now forwards to ",
    "apesens_rv(). Its simulation arguments are ignored."))
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  if (!.is_binary_T(as.numeric(mm[, treatment]))) {
    stop("apesens_rv_sim() is for binary T only. For continuous T, use ",
         "apesens_rv().")
  }
  apesens_rv(fit, treatment, alpha = alpha, cap_r2 = cap_r2, n_grid = n_grid)
}

.apesens_rv_sim_legacy <- function(fit, treatment,
                            alpha = 0.05,
                            vcov_fun = stats::vcov,
                            cap_r2 = 0.95,
                            n_grid = 20,
                            inversion_n_sim = 20000L,
                            sim_seed = 42L,
                            signs = list(c( 1L,  1L), c( 1L, -1L),
                                          c(-1L,  1L), c(-1L, -1L)),
                            n_cores = 1L,
                            verbose = FALSE) {
  if (!inherits(fit, "glm")) stop("`fit` must be a fitted glm object.")
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not in model.matrix(fit).")
  }
  ## v0.8.1: shared fit / response validation + treatment-linearity
  ## guard + alpha check.
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  .check_alpha(alpha)
  Y <- chk$Y
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  if (!.is_binary_T(T_)) {
    stop("apesens_rv_sim() is for binary T only. For continuous T, use ",
         "apesens_rv() (orthogonal construction is accurate there).")
  }

  ## v0.8.1: force (and validate) every formal that is otherwise first
  ## touched inside wc_diag(). wc_diag is serialized to PSOCK workers
  ## when n_cores > 1; an unforced promise in the enclosing frame ships
  ## as an expression that is re-evaluated on the worker, where the
  ## caller's variables do not exist ("object '...' not found" when the
  ## user passes e.g. inversion_n_sim = PARAMS$n_sim). Forcing here makes
  ## the closure carry values instead.
  inversion_n_sim <- as.integer(inversion_n_sim)
  if (length(inversion_n_sim) != 1L || is.na(inversion_n_sim) ||
      inversion_n_sim < 100L) {
    stop("`inversion_n_sim` must be a single integer >= 100.")
  }
  sim_seed <- as.integer(sim_seed)
  signs <- lapply(signs, function(sg) as.integer(sg))
  if (!all(vapply(signs, function(sg)
        length(sg) == 2L && all(sg %in% c(-1L, 1L)), logical(1L)))) {
    stop("`signs` must be a list of length-2 vectors with entries in {-1, 1}.")
  }

  ## Treat ALL non-treatment, non-intercept X's as the "bundle" for the
  ## inversion.
  bundle_members <- setdiff(colnames(X_design), "(Intercept)")
  K <- length(bundle_members)
  X_minus_G <- X_design[, "(Intercept)", drop = FALSE]

  ## Residualized + standardized X observables, same as
  ## binary_structural_simulation_grouped.
  G_res_T <- vapply(bundle_members,
                     function(g) .residualize(X_design[, g], X_minus_G),
                     numeric(length(T_)))
  if (!is.matrix(G_res_T)) G_res_T <- matrix(G_res_T, ncol = 1L)
  sd_T <- apply(G_res_T, 2L, sd)
  if (any(sd_T < 1e-9)) {
    stop("Some X is degenerate after residualizing on the intercept.")
  }
  G_res_T_std <- sweep(G_res_T, 2L, sd_T, "/")
  Sigma_T <- cor(G_res_T)

  ## probit-of-T-on-X coefficients on bundle (latent-T scale)
  ## v0.7.7: .safe_glm_fit so non-syntactic X colnames survive.
  df_T <- as.data.frame(cbind(T_response = as.integer(T_), X_design),
                        check.names = FALSE)
  T_probit <- suppressWarnings(
    .safe_glm_fit("T_response",
                  setdiff(colnames(X_design), "(Intercept)"),
                  df_T, stats::binomial("probit")))
  cf_T <- coef(T_probit)[bundle_members]
  pi_obs_tilde <- as.numeric(cf_T * sd_T)

  ## v0.8.0: naive gammas on the bundle in the Sigma_T space (per SD of
  ## the intercept-residualized members), consistent with the inversion's
  ## X_std ~ N(0, Sigma_T). Pre-v0.8.0 used the (T, X_minus)-residual sd.
  gamma_naive_orig <- coef(fit)[bundle_members]
  gamma_naive_tilde <- as.numeric(gamma_naive_orig * sd_T)

  cf <- coef(fit)
  intercept_naive <- if ("(Intercept)" %in% names(cf)) cf[["(Intercept)"]] else 0
  beta_T_naive <- cf[[treatment]]

  ## Naive APE
  naive_info <- ape_delta_method_se(fit, T_, X_design,
                                     T_name = treatment,
                                     vcov_fun = vcov_fun)
  naive_ape <- naive_info$ape
  naive_se  <- naive_info$se
  z_crit    <- qnorm(1 - alpha / 2)
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1

  ## --- worst-case-toward-zero APE on the diagonal r²_T = r²_Y = r ---
  wc_diag <- function(r) {
    if (r <= 0 || r >= 1) return(list(ape = naive_ape, se = naive_se))
    pi_U_target <- sqrt(r / (1 - r))
    gamma_U_target <- sqrt(r) / (1 - r)
    rho_vec <- rep(0, K)  # orthogonal U: cor(U, X_i) = 0 for all i
    inv <- .binary_grouped_inversion(
      pi_U_struct = pi_U_target,
      pi_OLS_struct_vec = pi_obs_tilde,  # rho_vec = 0 → no OVB adjustment
      rho_vec = rho_vec,
      Sigma_T = Sigma_T,
      gamma_naive_tilde_vec = gamma_naive_tilde,
      beta_T_naive = beta_T_naive,
      n_sim = inversion_n_sim,
      sim_seed = sim_seed,
      gamma_U_target = gamma_U_target)
    if (inv$status == "optim_failed") {
      return(list(ape = NA_real_, se = NA_real_))
    }

    ## Compute APE under each sign and pick worst-case-toward-zero.
    ## v0.8.0: U (orthogonal to X, Var 1) is integrated out in closed form
    ## via E[Phi(c + g U)] = Phi(c / sqrt(1 + g^2)) — replaces the MC draw
    ## (and removes the dead pre-v0.8.0 residualize-then-overwrite code).
    ## The bundle contribution uses the Sigma_T-space structural gammas.
    bundle_contrib <- as.numeric(G_res_T_std %*% inv$gamma_G_struct)
    fixed_index <- intercept_naive + bundle_contrib
    beta_T_struct <- inv$beta_T_struct

    apes <- vapply(signs, function(sg) {
      gamma_U_term <- sg[[2L]] * gamma_U_target
      denom_sd <- sqrt(1 + gamma_U_term^2)
      eta_T1 <- (beta_T_struct + fixed_index) / denom_sd
      eta_T0 <- fixed_index / denom_sd
      mean(pnorm(eta_T1) - pnorm(eta_T0))
    }, numeric(1L))
    ## v0.8.1 (audit B9): guard all-NA sign branches (see apesens_rv).
    if (all(is.na(apes))) {
      return(list(ape = NA_real_, se = NA_real_))
    }
    metric <- -direction * apes
    idx <- which.max(metric)
    ## SE via simple analytic (delta method on the simulation-based APE
    ## is messy; use the naive SE as an approximation).
    list(ape = apes[idx], se = naive_se)
  }

  r_grid <- seq(0.001, min(cap_r2, 0.99), length.out = n_grid)

  ## Parallelize the grid sweep if n_cores > 1. Each grid point is an
  ## independent (K+1)-D optim, so this is embarrassingly parallel.
  if (n_cores > 1L) {
    cl <- parallel::makePSOCKcluster(min(n_cores, n_grid))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    pkg_path <- find.package("apesens")
    parallel::clusterCall(cl, function(p) {
      suppressPackageStartupMessages(library(apesens, lib.loc = dirname(p)))
    }, p = pkg_path)
    if (verbose) message(sprintf(
      "  running %d-point grid in parallel on %d cores...",
      n_grid, min(n_cores, n_grid)))
    out_list <- parallel::parLapply(cl, r_grid, wc_diag)
  } else {
    out_list <- lapply(seq_along(r_grid), function(i) {
      if (verbose && (i %% 5 == 0)) message(sprintf(
        "  grid %d/%d (r = %.3f)", i, n_grid, r_grid[i]))
      wc_diag(r_grid[i])
    })
  }
  apes <- vapply(out_list, function(x) x$ape, numeric(1L))
  ses  <- vapply(out_list, function(x) x$se,  numeric(1L))
  ts_abs <- abs(apes) / ses

  ## RV_q: smallest r at which sign(ape) crosses naive direction.
  signs_apes <- sign(apes) * direction
  ix_zero <- which(signs_apes <= 0)[1L]
  rv_q <- if (is.na(ix_zero)) NA_real_
          else if (ix_zero == 1L) r_grid[1L]
          else r_grid[ix_zero]
  ## (No bisection refinement here; bisection requires re-running optim,
  ## costly. Grid is already fine.)

  signif_lhs <- direction * apes - z_crit * ses
  ix_signif <- which(signif_lhs <= 0)[1L]
  rv_qa <- if (is.na(ix_signif)) NA_real_
           else if (ix_signif == 1L) r_grid[1L]
           else r_grid[ix_signif]

  result <- list(
    rv_q  = rv_q,
    rv_qa = rv_qa,
    alpha = alpha,
    naive_ape = naive_ape,
    naive_se  = naive_se,
    naive_t   = naive_ape / naive_se,
    treatment_type = "binary",
    method = "simulation",
    cap_r2 = cap_r2,
    grid = data.frame(
      r  = r_grid,
      ape = apes,
      se  = ses,
      t_abs = ts_abs
    )
  )
  class(result) <- "apesens_rv_result"
  result
}

print.apesens_aggregate_result <- function(x, digits = 4, ...) {
  cat("\napesens_aggregate \u2014 multi-confounder sensitivity\n")
  cat(strrep("=", 50), "\n", sep = "")
  cat(sprintf("  n            : %d\n", x$n_obs))
  cat(sprintf("  treatment    : %s\n", x$treatment))
  cat(sprintf("  n_confounders: %d\n", length(x$confounder_list)))
  for (i in seq_along(x$confounder_list)) {
    cat(sprintf("    [%d] %s\n", i,
                paste(x$confounder_list[[i]], collapse = " + ")))
  }
  cat(sprintf("  naive APE    : %.*f  (SE %.*f, t %.2f)\n\n",
              digits, x$naive$ape, digits, x$naive$se, x$naive$t))
  cat(sprintf("  Aggregated implied APE under cor_XU in [%g, %g]:\n",
              min(x$cor_XU_grid), max(x$cor_XU_grid)))
  cat("  (worst-case-toward-zero per (k, cor_XU); span across cor_XU)\n\n")
  print(x$envelope, row.names = FALSE, digits = digits)
  cat("\n  Each entry treated as an INDEPENDENT confounder.\n")
  cat("  This is an approximation, not a bound; see ?apesens_aggregate.\n")
  cat("  Recovered structural strengths per spec:\n")
  for (i in seq_along(x$spec_strengths)) {
    s <- x$spec_strengths[[i]]
    cat(sprintf("    [%d] %s: pi=%.4f gamma_struct=%.4f\n",
                i, paste(s$spec, collapse = "+"),
                s$pi, s$gamma_struct))
  }
  invisible(x)
}

## ============================================================================
## §13 — contour plot infrastructure (base R)
##
## Inputs:
##   wc_grid:        worst-case sensitivity sweep (e.g., output of
##                   worst_case_pointwise(sensitivity_sweep(...))).
##                   Must have columns a, b_star, ape, t.
##   bench_table:    optional; benchmark_covariates() output. Drawn as points.
##   benchmark_wc:   optional; benchmark_worst_case() output. k=1,2,3 points
##                   drawn along a line per benchmark.
##   breakdown_pts:  optional; data.frame with columns benchmark, criterion,
##                   a, b_star to overlay as breakdown markers.
##   naive_ape, naive_se, alpha used for the title and the significance contour.
## ============================================================================

plot_sensitivity_contour <- function(wc_grid,
                                      bench_table = NULL,
                                      benchmark_wc = NULL,
                                      breakdown_pts = NULL,
                                      naive_ape, naive_se,
                                      alpha = 0.05,
                                      main = NULL,
                                      xlab = expression(R[T]^2),
                                      ylab = expression(R[Y*"*"]^2),
                                      ape_levels = NULL, ...) {
  .check_alpha(alpha)                       # v0.8.1 (audit B7)
  ## After 0.9.3: the naive values are asked for by name where they are
  ## used (the default title; the direction "toward zero" below). A call
  ## that gives `main` and a collapsed table needs neither, as before.
  if (is.null(main) && (missing(naive_ape) || missing(naive_se))) {
    stop("`naive_ape` and `naive_se` are needed for the default title: the ",
         "naive APE and its standard error, e.g. from ",
         "ape_delta_method_se(). (Or give `main`.)")
  }
  if (!is.data.frame(wc_grid) ||
      !all(c("a", "b_star", "ape", "t") %in% names(wc_grid))) {
    stop("`wc_grid` must be a sensitivity table with columns a, b_star, ape ",
         "and t, as returned by sensitivity_sweep() or ",
         "worst_case_pointwise().")
  }
  ## After 0.9.3: a sweep with one row per sign pair is reduced to its worst
  ## case toward zero here. The matrix used to take the FIRST sign row of
  ## each coordinate, which for a negative estimate is a branch that moves
  ## it away from zero, under the title "Worst-case APE".
  if (anyDuplicated(wc_grid[, c("a", "b_star")]) > 0L) {
    if (missing(naive_ape)) {
      stop("`wc_grid` has one row per sign pair; `naive_ape` is needed to ",
           "reduce it to the worst case toward zero.")
    }
    wc_grid <- worst_case_pointwise(wc_grid, naive_ape)
  }
  breakdown_pts <- .as_breakdown_pts(breakdown_pts)
  z_crit <- qnorm(1 - alpha / 2)
  if (is.null(main)) {
    main <- sprintf("Worst-case APE under omitted confounding\n(naive APE = %.4f, SE = %.4f, t = %.1f)",
                     naive_ape, naive_se, naive_ape / naive_se)
  }

  a_vals <- sort(unique(wc_grid$a))
  b_vals <- sort(unique(wc_grid$b_star))
  ape_mat <- matrix(NA_real_, length(a_vals), length(b_vals))
  t_mat   <- matrix(NA_real_, length(a_vals), length(b_vals))
  for (i in seq_along(a_vals)) for (j in seq_along(b_vals)) {
    r <- wc_grid[wc_grid$a == a_vals[i] & wc_grid$b_star == b_vals[j], ,
                 drop = FALSE]
    if (nrow(r) > 0L) {
      ape_mat[i, j] <- r$ape[1L]
      t_mat[i, j]   <- r$t[1L]
    }
  }

  if (is.null(ape_levels)) {
    rng <- range(ape_mat, na.rm = TRUE)
    ape_levels <- pretty(rng, n = 10)
  }

  contour(a_vals, b_vals, ape_mat,
          levels = ape_levels, main = main, xlab = xlab, ylab = ylab,
          col = "gray50", lty = 1, labcex = 0.7, ...)
  ## zero-APE contour (heavy red)
  if (any(ape_levels <= 0) && any(ape_levels >= 0) ||
      (any(ape_mat <= 0, na.rm = TRUE) && any(ape_mat >= 0, na.rm = TRUE))) {
    contour(a_vals, b_vals, ape_mat, levels = 0,
            lwd = 3, col = "red", add = TRUE, drawlabels = FALSE)
  }
  ## significance breakdown contour (dashed blue)
  if (any(abs(t_mat) <= z_crit, na.rm = TRUE)) {
    contour(a_vals, b_vals, abs(t_mat), levels = z_crit,
            lty = 2, col = "blue", lwd = 2, add = TRUE, drawlabels = FALSE)
  }

  ## observed-covariate benchmarks
  if (!is.null(bench_table)) {
    points(bench_table$r2_T_bench, bench_table$r2_Y_bench,
           pch = 19, col = "black", cex = 1.2)
    text(bench_table$r2_T_bench, bench_table$r2_Y_bench,
         labels = as.character(bench_table$covariate),
         pos = 4, cex = 0.9, offset = 0.4)
  }

  ## k * benchmark extrapolations
  if (!is.null(benchmark_wc)) {
    for (bn in unique(benchmark_wc$benchmark)) {
      sub <- benchmark_wc[benchmark_wc$benchmark == bn, , drop = FALSE]
      sub <- sub[order(sub$kT), , drop = FALSE]
      if (nrow(sub) >= 2L) {
        lines(sub$r2_T_ach, sub$r2_Y_ach,
              lty = 3, col = "darkgray", lwd = 1)
      }
      points(sub$r2_T_ach, sub$r2_Y_ach,
             pch = 4, col = "darkgray", cex = 0.9)
      text(sub$r2_T_ach, sub$r2_Y_ach,
           labels = paste0(sub$kT, "x"), pos = 3, cex = 0.7,
           col = "darkgray", offset = 0.3)
    }
  }

  ## breakdown markers (where worst-case APE crosses zero for a given benchmark)
  if (!is.null(breakdown_pts)) {
    pts <- breakdown_pts[!is.na(breakdown_pts$a) &
                          !is.na(breakdown_pts$b_star) &
                          is.finite(breakdown_pts$a) &
                          is.finite(breakdown_pts$b_star), , drop = FALSE]
    if (nrow(pts) > 0L) {
      pch_map <- c(zero = 8, signif = 15)
      cols_map <- c(zero = "red", signif = "blue")
      pchs <- pch_map[as.character(pts$criterion)]
      cols <- cols_map[as.character(pts$criterion)]
      points(pts$a, pts$b_star, pch = pchs, col = cols, cex = 1.5)
      text(pts$a, pts$b_star,
           labels = sprintf("k=%.1f", pts$k),
           pos = 1, cex = 0.7, col = cols, offset = 0.4)
    }
  }

  legend("topright",
         legend = c("APE contour",
                    "APE = 0 (breakdown)",
                    sprintf("|t| = %.2f (signif. breakdown)", z_crit),
                    "Observed covariate",
                    "k x benchmark",
                    "Breakdown (APE=0)",
                    "Breakdown (signif)"),
         lty = c(1, 1, 2, NA, 3, NA, NA),
         pch = c(NA, NA, NA, 19, 4, 8, 15),
         col = c("gray50", "red", "blue", "black",
                 "darkgray", "red", "blue"),
         lwd = c(1, 3, 2, NA, 1, NA, NA),
         pt.cex = c(NA, NA, NA, 1.2, 0.9, 1.5, 1.5),
         cex = 0.75, bg = "white")

  invisible(list(a_vals = a_vals, b_vals = b_vals,
                 ape_mat = ape_mat, t_mat = t_mat))
}

## After 0.9.3: `breakdown_pts` of plot_sensitivity_contour() may be what
## breakdown_k() returns (one result, or a list of results), besides a data
## frame with columns a, b_star, criterion, k. A result without a breakdown
## (status other than "ok" / "ok_cap_active") has no point to draw.
.as_breakdown_pts <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) {
    need <- c("a", "b_star", "criterion", "k")
    if (!all(need %in% names(x))) {
      stop("`breakdown_pts` as a data frame needs the columns ",
           paste(need, collapse = ", "), ".")
    }
    return(x)
  }
  if (!is.list(x)) {
    stop("`breakdown_pts` must be a result of breakdown_k(), a list of ",
         "such results, or a data frame with columns a, b_star, criterion, k.")
  }
  if (!is.null(x$k) && !is.null(x$criterion)) x <- list(x)
  rows <- lapply(x, function(b) {
    if (!is.list(b) || is.null(b$final_a) || is.null(b$final_b_star)) {
      return(NULL)
    }
    data.frame(a = b$final_a, b_star = b$final_b_star,
               criterion = as.character(b$criterion), k = b$k,
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) return(NULL)
  do.call(rbind, rows)
}

print_benchmark_summary <- function(bench_wc, naive_ape, naive_se, alpha = 0.05) {
  .check_alpha(alpha)                       # v0.8.1 (audit B7)
  z_crit <- qnorm(1 - alpha / 2)
  bench_wc <- bench_wc[order(bench_wc$benchmark,
                              bench_wc$kT, bench_wc$kY), , drop = FALSE]
  cat(sprintf("\nNaive APE = %.5f   (SE %.5f,  t = %.2f)\n",
              naive_ape, naive_se, naive_ape / naive_se))
  cat("Worst-case-toward-zero APE under benchmark-anchored confounding:\n\n")
  cat(sprintf("  %-12s %-6s  %-8s  %-9s  %-9s  %-8s  %-6s  %-7s\n",
              "benchmark", "k", "ape", "SE", "t", "sign", "capped", "achR2"))
  cat(strrep("-", 78), "\n", sep = "")
  for (i in seq_len(nrow(bench_wc))) {
    r <- bench_wc[i, ]
    sig_marker <- if (is.na(r$ape) || is.na(r$se)) "    " else
                    if (abs(r$ape / r$se) >= z_crit) "  * " else "    "
    sign_lab <- sprintf("(%+d,%+d)", r$s_T, r$s_Y)
    cap_lab  <- if (isTRUE(r$capped)) "YES" else "no"
    ach_lab  <- sprintf("(%.2f,%.2f)", r$r2_T_ach, r$r2_Y_ach)
    cat(sprintf("  %-12s %-6s  %+.5f  %.5f  %+7.2f  %s  %-6s  %s%s\n",
                r$benchmark, r$k_label,
                r$ape, r$se, r$ape / r$se,
                sign_lab, cap_lab, ach_lab, sig_marker))
  }
  cat(sprintf("\n  * = |t| >= %.2f (significant at alpha=%.2f)\n",
              z_crit, alpha))
}

## ============================================================================
## §8 — worst-case-toward-zero (pointwise across sign branches)
## ============================================================================

worst_case_pointwise <- function(sens_table, naive_ape) {
  ## Among the four sign combinations at each (a, b_star), pick the one that
  ## moves the APE most in the direction OPPOSITE the naive estimate.
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1   # tie-break
  metric <- -direction * sens_table$ape   # higher = more adversarial
  by_pair <- split(seq_len(nrow(sens_table)),
                   list(sens_table$a, sens_table$b_star), drop = TRUE)
  idx <- unlist(lapply(by_pair, function(rows) {
    m <- metric[rows]
    if (all(is.na(m))) return(rows[1])
    rows[which.max(m)]
  }))
  out <- sens_table[idx, , drop = FALSE]
  rownames(out) <- NULL
  out
}

## ============================================================================
## §12 — observed-covariate benchmarks
## ============================================================================

## ============================================================================
## §12.5b — Per-covariate (or per-group) benchmark table
##
## Default behavior: one row per non-intercept column of X_design (single-
## variable benchmarks). Pass `groups = list(name = c("X1", "X2", ...))` to
## also compute JOINT partial R^2s for each named group (sensemakr-style).
##
## Joint formulas:
##   R^2_T(T ~ G | X_{-G}) = 1 - Var(T | X_{-G}, G) / Var(T | X_{-G})
##   R^2_Y(Y* ~ G | T, X_{-G}) =
##       gamma_G' Sigma_{G|T,X_{-G}} gamma_G /
##       (gamma_G' Sigma_{G|T,X_{-G}} gamma_G + 1)
##
## where gamma_G is the |G|-vector of naive coefficients on the group and
## Sigma_{G|T,X_{-G}} is the sample covariance of the group's residualization
## on (T, X_{-G}). Reduces to the single-variable formula when |G| = 1.
## ============================================================================

.benchmark_row_single <- function(xj_name, naive_fit_full,
                                  Y, T_vec, X_design,
                                  ape_full, vcov_fun) {
  xj_col <- X_design[, xj_name]
  X_minus_j_design <- X_design[, setdiff(colnames(X_design), xj_name),
                               drop = FALSE]
  if (ncol(X_minus_j_design) < 1L) return(NULL)
  ## Binary T (v0.9.0): the coordinate's R2_T is on the latent T* scale.
  if (.is_binary_T(T_vec)) {
    r2_T_bench <- .latent_benchmark_r2(Y, T_vec, X_design, xj_name)[["r2_T"]]
  } else {
    res_T_on_minus <- .residualize(T_vec, X_minus_j_design)
    res_T_on_all   <- .residualize(T_vec, X_design)
    r2_T_bench <- 1 - var(res_T_on_all) / var(res_T_on_minus)
  }
  gamma_j <- coef(naive_fit_full)[[xj_name]]
  TX_minus_j <- cbind(X_minus_j_design, T_vec)
  var_xj_TX_minus <- var(.residualize(xj_col, TX_minus_j))
  r2_Y_bench <- (gamma_j^2 * var_xj_TX_minus) /
                (gamma_j^2 * var_xj_TX_minus + 1)
  fit_drop <- fit_naive_probit(Y, T_vec, X_minus_j_design)
  ape_drop <- ape_delta_method_se(fit_drop, T_vec, X_minus_j_design,
                                   vcov_fun = vcov_fun)$ape
  data.frame(
    covariate = xj_name,
    n_vars = 1L,
    r2_T_bench = r2_T_bench,
    r2_Y_bench = r2_Y_bench,
    ape_with_Xj = ape_full,
    ape_without_Xj = ape_drop,
    delta_ape_j = ape_drop - ape_full,
    stringsAsFactors = FALSE
  )
}

.benchmark_row_group <- function(group_name, group_members,
                                 naive_fit_full,
                                 Y, T_vec, X_design,
                                 ape_full, vcov_fun) {
  ## Joint benchmark over a set of covariate names.
  if (!all(group_members %in% colnames(X_design))) {
    stop("Group '", group_name, "' references variables not in X_design: ",
         paste(setdiff(group_members, colnames(X_design)), collapse = ", "))
  }
  X_minus_G <- X_design[, setdiff(colnames(X_design), group_members),
                        drop = FALSE]
  if (ncol(X_minus_G) < 1L) {
    stop("Group '", group_name, "' covers every column of X_design; ",
         "must leave at least the intercept after partialling out.")
  }

  ## Treatment-side: joint R^2 by residualization.
  ## Binary T (v0.9.0): the coordinate's R2_T is on the latent T* scale.
  if (.is_binary_T(T_vec)) {
    r2_T_bench <- .latent_benchmark_r2(Y, T_vec, X_design,
                                       group_members)[["r2_T"]]
  } else {
    res_T_on_minus <- .residualize(T_vec, X_minus_G)
    res_T_on_all   <- .residualize(T_vec, X_design)
    r2_T_bench <- 1 - var(res_T_on_all) / var(res_T_on_minus)
  }

  ## Outcome-side latent: gamma_G' Sigma_{G|T,X_{-G}} gamma_G / (... + 1).
  gamma_G <- coef(naive_fit_full)[group_members]
  TX_minus_G <- cbind(X_minus_G, T_vec)
  G_resid <- vapply(group_members,
                    function(g) .residualize(X_design[, g], TX_minus_G),
                    numeric(length(T_vec)))
  ## G_resid is a matrix with one column per group member; cov gives the
  ## conditional covariance of residualized group members.
  Sigma_G <- if (is.matrix(G_resid)) cov(G_resid) else var(G_resid)
  if (length(group_members) == 1L) Sigma_G <- matrix(Sigma_G, 1L, 1L)
  quad <- as.numeric(crossprod(gamma_G, Sigma_G) %*% gamma_G)
  r2_Y_bench <- quad / (quad + 1)

  ## APE-shift: drop the entire group from the naive fit.
  fit_drop <- fit_naive_probit(Y, T_vec, X_minus_G)
  ape_drop <- ape_delta_method_se(fit_drop, T_vec, X_minus_G,
                                   vcov_fun = vcov_fun)$ape

  data.frame(
    covariate = group_name,
    n_vars = length(group_members),
    r2_T_bench = r2_T_bench,
    r2_Y_bench = r2_Y_bench,
    ape_with_Xj = ape_full,
    ape_without_Xj = ape_drop,
    delta_ape_j = ape_drop - ape_full,
    stringsAsFactors = FALSE
  )
}

benchmark_covariates <- function(Y, T_vec, X_design, X_names = NULL,
                                  groups = NULL,
                                  vcov_fun = stats::vcov) {
  ## X_design includes intercept; X_names should exclude intercept.
  if (is.null(X_names) && is.null(groups)) {
    X_names <- colnames(X_design)[-1]
  }
  naive_fit_full <- fit_naive_probit(Y, T_vec, X_design)
  ape_full <- ape_delta_method_se(naive_fit_full, T_vec, X_design,
                                   vcov_fun = vcov_fun)$ape

  rows <- list()
  ## Single-variable rows
  if (!is.null(X_names)) {
    for (j in seq_along(X_names)) {
      row <- .benchmark_row_single(X_names[[j]], naive_fit_full,
                                    Y, T_vec, X_design,
                                    ape_full, vcov_fun)
      if (!is.null(row)) rows[[length(rows) + 1L]] <- row
    }
  }
  ## Group rows
  if (!is.null(groups)) {
    if (is.null(names(groups)) || any(names(groups) == "")) {
      stop("`groups` must be a named list, e.g. ",
           "list(ses = c('parental_inc', 'parental_edu')).")
    }
    for (gn in names(groups)) {
      row <- .benchmark_row_group(gn, groups[[gn]], naive_fit_full,
                                   Y, T_vec, X_design,
                                   ape_full, vcov_fun)
      rows[[length(rows) + 1L]] <- row
    }
  }
  do.call(rbind, rows)
}

## Toward-zero solutions of .group_recover_under_k() on a whole vector of
## multiples `k` at the member correlations `rho`: their number and the
## smallest direction * APE among them (NA when there is none). Same algebra,
## vectorised over k; used by structural_multiples() to locate the multiples
## at which solutions enter, leave or cross zero.
.group_scan_k <- function(mo, rho, k, direction, bT, M) {
  if (length(rho) == 1L) rho <- rep(rho, length(mo$p))
  out <- list(n = integer(length(k)), worst = rep(NA_real_, length(k)))
  d <- tryCatch(as.numeric(solve(mo$Sigma, rho)), error = function(e) NULL)
  if (is.null(d) || 1 - sum(rho * d) <= 1e-9) return(out)
  c_val <- sum(rho * d); q <- 1 - c_val; w2 <- mo$w2
  Sp <- as.numeric(mo$Sigma %*% mo$p); Sg <- as.numeric(mo$Sigma %*% mo$g)
  pp <- sum(mo$p * Sp); gg <- sum(mo$g * Sg); gp <- sum(mo$g * Sp)
  pr <- sum(mo$p * rho); gr <- sum(mo$g * rho)
  ## both roots of a2 t^2 + a1 t + a0 = 0, NA when complex
  roots <- function(a2, a1, a0) {
    disc <- a1^2 - 4 * a2 * a0
    disc[!is.na(disc) & disc < 0] <- NA
    h <- -(a1 + ifelse(a1 >= 0, 1, -1) * sqrt(disc)) / 2
    list(h / a2, a0 / h)
  }
  for (x in roots(k^-2 - c_val, rep(2 * pr, length(k)), -pp)) {
    x[!is.finite(x) | x < 0 | q * x^2 >= w2 * (1 - 1e-12)] <- NA
    b_T <- x * q / w2
    v <- q * (1 - q * x^2 / w2)
    Re <- c_val - 2 * b_T * pr + b_T^2 * pp
    for (z in roots(k^-2 - Re, 2 * (gr - b_T * gp), -gg)) {
      ok <- is.finite(z) & v * z^2 < 1 - 1e-12 & sign(z) == direction
      ok[is.na(ok)] <- FALSE
      out$n <- out$n + ok
      out$worst <- pmin(out$worst,
                        ifelse(ok, direction * (bT - b_T * z) * M, NA),
                        na.rm = TRUE)
    }
  }
  out
}

## ============================================================================
## structural_multiples() -- v0.9.3
##
## Under the inversion under k (see .implied_structural_identity_targets_
## continuous and .group_recover_under_k) "U is k times as strong as the
## benchmark" is not feasible for every k: beyond some multiple the implied
## outcome-side (or treatment-side) partial R2 would reach one. For each
## benchmark correlation this function returns
##   k_zero : the smallest multiple at which a solution on the branch that
##            moves the estimate toward zero has an implied APE of zero or
##            beyond (the benchmark-scale counterpart of the point-estimate
##            robustness value), NA when every solution keeps the sign of the
##            naive APE on the whole feasible interval;
##   k_max  : the upper end of the interval of feasible multiples that starts
##            at zero (Inf when every multiple up to `k_upper` is feasible).
## The feasible multiples need not form one interval when cor_XU < 0 (the
## inversion is singular at k = -1 / cor_XU and can be feasible again beyond
## it), and for a group also with a positive correlation; k_max refers to the
## first interval.
## After 1.0.2: a group of two or more variables can have several solutions of
## one orientation at k > 1. All of them count, as in apesens(); the function
## used to follow the one with the smallest loadings.
## Continuous treatment only. Benchmarks are specified as in apesens().
## ============================================================================
structural_multiples <- function(fit, treatment, benchmark,
                                 cor_XU = c(0, 0.1, 0.2, 0.3),
                                 k_upper = 20,
                                 tol = 1e-6,
                                 vcov_fun = stats::vcov) {
  if (!is.numeric(cor_XU) && !is.list(cor_XU)) {
    stop("`cor_XU` must be a numeric vector of benchmark correlations, or for ",
         "a group a list of named vectors with one correlation per member.")
  }
  .check_cor_grid(cor_XU, "cor_XU")
  if (!is.numeric(k_upper) || length(k_upper) != 1L || !is.finite(k_upper) ||
      k_upper <= 0.05) {
    stop("`k_upper` must be a number above 0.05.")
  }
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object ",
         "(e.g., glm(Y ~ T + X, family = binomial('probit'))).")
  }
  mm <- model.matrix(fit)
  if (!(treatment %in% colnames(mm))) {
    stop("Treatment '", treatment, "' not found in model.matrix(fit).")
  }
  .check_design_estimable(fit, mm, treatment, intercept = FALSE)
  is_grouped <- is.list(benchmark)
  if (is_grouped) {
    if (is.null(names(benchmark)) || any(names(benchmark) == "")) {
      stop("Grouped benchmark must be a named list, e.g. ",
           "list(ses = c('X1', 'X2')).")
    }
    members <- unique(unlist(benchmark, use.names = FALSE))
  } else {
    if (!is.character(benchmark)) {
      stop("`benchmark` must be a covariate name or a named list of groups.")
    }
    members <- benchmark
  }
  missing_members <- setdiff(members, colnames(mm))
  if (length(missing_members) > 0L) {
    stop("Benchmark variables not in model.matrix(fit): ",
         paste(missing_members, collapse = ", "))
  }
  if (treatment %in% members) {
    stop("treatment and benchmark must be different.")
  }
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  Y <- chk$Y
  T_ <- as.numeric(mm[, treatment])
  X_design <- mm[, setdiff(colnames(mm), treatment), drop = FALSE]
  if (.is_binary_T(T_)) {
    stop("structural_multiples() needs a continuous treatment: structural ",
         "calibration is continuous-treatment algebra.")
  }
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  naive_ape <- ape_delta_method_se(naive_fit, T_, X_design,
                                   vcov_fun = vcov_fun)$ape
  direction <- sign(naive_ape)
  if (direction == 0) direction <- 1

  specs <- if (is_grouped) {
    lapply(names(benchmark), function(nm) {
      list(name = nm, members = benchmark[[nm]], group = TRUE)
    })
  } else {
    lapply(benchmark, function(b) list(name = b, members = b, group = FALSE))
  }

  ## the toward-zero branch at one (benchmark, correlation, multiple)
  eval_k <- function(spec, rho, kv) {
    tgt <- suppressWarnings(
      if (spec$group) {
        implied_structural_identity_targets_group(
          spec$name, spec$members, Y, T_, X_design, naive_fit = naive_fit,
          cor_XU = rho, k = kv, vcov_fun = vcov_fun)
      } else {
        .implied_structural_identity_targets_continuous(
          spec$name, Y, T_, X_design, naive_fit = naive_fit,
          cor_XU = rho, k = kv, gamma_max = Inf)
      })
    brs <- .structural_branch_solutions(tgt, direction)
    if (is.null(brs$sols)) {
      return(list(k = kv, ape = NA_real_, status = brs$status, n = 0L,
                  own = NA, r2_T = NA_real_, r2_Y = NA_real_))
    }
    ## the solution whose effect lies furthest toward zero, and past it
    apes <- vapply(seq_len(nrow(brs$sols)), function(i) {
      .eval_one_query_closed_form(
        brs$sols$r2_T[i], brs$sols$r2_Y[i], 1L, as.integer(direction),
        Y, T_, X_design, naive_fit = naive_fit, vcov_fun = vcov_fun,
        clamp = 1 - 1e-12)$ape
    }, numeric(1L))
    i <- which.min(direction * apes)
    s <- brs$sols[i, , drop = FALSE]
    list(k = kv, ape = apes[i], status = "ok", n = nrow(brs$sols),
         own = s$own, r2_T = s$r2_T, r2_Y = s$r2_Y)
  }

  ## For a group of two or more variables: a function of the multiple that
  ## gives the number of toward-zero solutions and the smallest
  ## direction * APE among them.
  group_scan <- function(spec, rho) {
    mo <- .group_moments(spec$members, Y, T_, X_design, naive_fit)
    bT <- stats::coef(naive_fit)[["T_"]]
    M <- mean(stats::dnorm(stats::predict(naive_fit, type = "link")))
    function(kv) .group_scan_k(mo, rho, kv, direction, bT, M)
  }

  limit_name <- function(lim) {
    if (is.na(lim)) return(NA_character_)
    switch(lim,
           ceiling_exceeded = "outcome",
           t_residual_infeasible = "treatment",
           T_no_admissible_root = "treatment",
           k_rho_singular = "treatment",
           lim)
  }

  ## `rho` is a number, or for a group the vector of member correlations;
  ## `shown` is the value of the cor_XU column.
  one <- function(spec, rho, shown = rho) {
    ks <- 0.05 * 1.1^(0:ceiling(log(k_upper / 0.05) / log(1.1)))
    ks <- sort(unique(c(ks[ks < k_upper], if (k_upper > 1) 1, k_upper)))
    g <- function(kv) direction * eval_k(spec, rho, kv)$ape
    prev <- NULL
    k_max <- Inf; k_zero <- NA_real_; lim <- NA_character_; n_roots <- 0L
    ## A single benchmark is singular at -1 / rho. With a very weak benchmark
    ## the infeasible interval around that point fits between two grid points.
    singular <- if (length(spec$members) == 1L && rho < 0) -1 / rho else Inf
    for (kv in ks) {
      cur <- eval_k(spec, rho, kv)
      if (identical(cur$status, "ok") && !is.null(prev) &&
          prev$k < singular && singular < kv) {
        kv <- singular
        cur <- eval_k(spec, rho, kv)
      }
      if (!identical(cur$status, "ok")) {
        lim <- cur$status
        if (is.null(prev)) { k_max <- 0; break }
        lo <- prev$k; hi <- kv
        while (hi - lo > tol * max(1, lo)) {
          mid <- (lo + hi) / 2
          m <- eval_k(spec, rho, mid)
          if (identical(m$status, "ok")) lo <- mid else {
            hi <- mid; lim <- m$status
          }
        }
        k_max <- lo
        break
      }
      n_roots <- max(n_roots, cur$n)
      if (is.na(k_zero) && !is.null(prev) &&
          direction * prev$ape > 0 && direction * cur$ape <= 0) {
        ## (a bracket that spans an infeasible interval of a group warns here;
        ## the finer search below settles that case)
        k_zero <- suppressWarnings(
          stats::uniroot(g, c(prev$k, kv), tol = tol * 1e-3)$root)
      }
      prev <- cur
    }
    at_max <- if (is.finite(k_max) && k_max > 0) eval_k(spec, rho, k_max)
              else NULL
    if (is.na(k_zero) && !is.null(at_max) && !is.null(prev) &&
        identical(at_max$status, "ok") && k_max > prev$k &&
        direction * prev$ape > 0 && direction * at_max$ape <= 0) {
      k_zero <- suppressWarnings(
        stats::uniroot(g, c(prev$k, k_max), tol = tol * 1e-3)$root)
    }
    ## A group can gain or lose solutions between two points of the grid
    ## above, so it is searched again on a fine grid. What the search finds
    ## counts only when eval_k() confirms it.
    if (spec$group && length(spec$members) > 1L && k_max > 0) {
      scan <- group_scan(spec, rho)
      top <- min(k_max, k_upper)
      kk <- 0.05 * 1.001^(0:ceiling(log(max(top / 0.05, 1)) / log(1.001)))
      kk <- unique(c(kk[kk < top], top))
      st <- scan(kk)
      ## bisection between a point where `hit` is FALSE and one where it is TRUE
      first_hit <- function(ix, hit, tl) {
        lo <- kk[ix - 1L]; hi <- kk[ix]
        while (hi - lo > tl * max(1, lo)) {
          mid <- (lo + hi) / 2
          if (isTRUE(hit(scan(mid)))) hi <- mid else lo <- mid
        }
        c(lo, hi)
      }
      gap <- which(st$n == 0L)
      if (length(gap) > 0L && gap[1L] > 1L &&
          kk[gap[1L]] < top * (1 - 10 * tol)) {
        b <- first_hit(gap[1L], function(s) s$n == 0L, tol)
        at_gap <- eval_k(spec, rho, b[2L])
        if (!identical(at_gap$status, "ok")) {
          k_max <- b[1L]; lim <- at_gap$status
          at_max <- eval_k(spec, rho, k_max)
          if (is.finite(k_zero) && k_zero > k_max) k_zero <- NA_real_
        }
      }
      inside <- kk <= k_max & st$n > 0L
      n_roots <- max(n_roots, st$n[inside])
      neg <- which(inside & st$worst <= 0)
      if (length(neg) > 0L && neg[1L] > 1L) {
        kz <- first_hit(neg[1L], function(s) s$worst <= 0, tol * 1e-3)[2L]
        ## A crossing already found is kept unless this one comes earlier.
        if ((is.na(k_zero) || kz < k_zero * (1 - 10 * tol)) &&
            isTRUE(direction * eval_k(spec, rho, kz)$ape <= 1e-9)) {
          k_zero <- kz
        }
      }
    }
    at1 <- eval_k(spec, rho, 1)
    data.frame(
      benchmark = spec$name, cor_XU = shown,
      ape_at_1 = at1$ape,
      k_zero = k_zero,
      k_max = k_max,
      limit = limit_name(lim),
      ape_at_k_max = if (is.null(at_max)) NA_real_ else at_max$ape,
      r2_T_at_k_max = if (is.null(at_max)) NA_real_ else at_max$r2_T,
      r2_Y_at_k_max = if (is.null(at_max)) NA_real_ else at_max$r2_Y,
      n_roots = as.integer(n_roots),
      own_branch = at1$own,
      stringsAsFactors = FALSE)
  }

  ## A group of two or more variables at a correlation number r other than
  ## zero: the same two multiples for the strongest (r < 0) or the weakest
  ## (r > 0) confounding among all correlation vectors with a multiple
  ## correlation of at most |r| (see .group_extreme).
  one_ball <- function(spec, r) {
    mo <- .group_moments(spec$members, Y, T_, X_design, naive_fit)
    axes <- .group_axes(mo)
    if (is.null(axes)) {
      return(one(spec, stats::setNames(rep(0, length(spec$members)),
                                       spec$members), r))
    }
    bT <- stats::coef(naive_fit)[["T_"]]
    M <- mean(stats::dnorm(stats::predict(naive_fit, type = "link")))
    ext <- function(kv, start = NULL) {
      e <- .group_extreme(mo, r, kv, direction, start = start, axes = axes)
      e$k <- kv
      e$ape <- if (is.null(e$sol)) NA_real_ else (bT - e$sol$b_T * e$sol$z) * M
      e
    }
    ## bisection between a multiple where `hit` is FALSE and one where it is
    ## TRUE; returns the results at the two ends
    halve <- function(lo, hi, hit, tl) {
      while (hi$k - lo$k > tl * max(1, lo$k)) {
        mid <- ext((lo$k + hi$k) / 2, lo$point)
        if (hit(mid)) hi <- mid else lo <- mid
      }
      list(lo = lo, hi = hi)
    }
    ks <- 0.05 * 1.04^(0:ceiling(log(k_upper / 0.05) / log(1.04)))
    ks <- sort(unique(c(ks[ks < k_upper], k_upper)))
    prev <- NULL
    k_max <- Inf; k_zero <- NA_real_; lim <- NA_character_; at_max <- NULL
    crossed <- function(e) isTRUE(direction * e$ape <= 0)
    for (kv in ks) {
      cur <- ext(kv, prev$point)
      if (!identical(cur$status, "ok")) {
        lim <- cur$limit
        if (is.null(prev)) { k_max <- 0; break }
        b <- halve(prev, cur, function(e) !identical(e$status, "ok"), tol)
        at_max <- b$lo; k_max <- at_max$k; lim <- b$hi$limit
        cur <- at_max
      }
      if (is.na(k_zero) && !is.null(prev) && !crossed(prev) && crossed(cur)) {
        k_zero <- halve(prev, cur, crossed, tol * 1e-3)$hi$k
      }
      if (is.finite(k_max)) break
      prev <- cur
    }
    data.frame(
      benchmark = spec$name, cor_XU = r,
      ape_at_1 = ext(1)$ape,
      k_zero = k_zero, k_max = k_max,
      limit = limit_name(lim),
      ape_at_k_max = if (is.null(at_max)) NA_real_ else at_max$ape,
      r2_T_at_k_max = if (is.null(at_max)) NA_real_ else at_max$sol$r2_T,
      r2_Y_at_k_max = if (is.null(at_max)) NA_real_ else at_max$sol$r2_Y,
      n_roots = 1L,
      own_branch = TRUE,
      stringsAsFactors = FALSE)
  }

  ## One row per benchmark and entry of cor_XU.
  is_vec <- is.list(cor_XU) &
    vapply(cor_XU, function(r) length(r) > 1L || !is.null(names(r)),
           logical(1L))
  out <- do.call(rbind, lapply(specs, function(spec) {
    do.call(rbind, lapply(seq_along(cor_XU), function(i) {
      rho <- cor_XU[[i]]
      if (!is_vec[i]) {
        return(if (length(spec$members) > 1L && rho != 0) one_ball(spec, rho)
               else one(spec, rho))
      }
      if (!spec$group || !all(spec$members %in% names(rho))) {
        stop("A vector in `cor_XU` must name every member of a grouped ",
             "benchmark, e.g. list(c(X1 = 0.3, X2 = 0.1)).")
      }
      one(spec, rho[spec$members], NA_real_)
    }))
  }))
  rownames(out) <- NULL
  if (any(is_vec)) {
    out$rho_label <- rep(vapply(cor_XU, function(r) {
      if (is.null(names(r))) formatC(r, format = "f", digits = 3)
      else paste(sprintf("%s=%.3f", names(r), r), collapse = ",")
    }, character(1L)), times = length(specs))
  }
  attr(out, "naive_ape") <- naive_ape
  attr(out, "k_upper") <- k_upper
  out
}
