## ============================================================================
## apesens 0.9.2 -- two plots for a benchmark-anchored sensitivity analysis
##
##   plot_sensitivity_curve()   the implied APE against the latent-error
##                              correlation r, with a pointwise band, the two
##                              correlations at which the effect and its
##                              interval reach zero, and the benchmark
##                              multiples located on the same axis
##   plot(<apesens_result>)     the naive estimate with its interval and, per
##                              benchmark multiple, the implied range, with a
##                              bootstrap interval where one is supplied
##
## Both use base graphics (as plot_sensitivity_contour() does) and return what
## they drew, so the figure can be redrawn with any other graphics system.
##
## One sensitivity parameter. The implied APE depends on the coordinate
## (R2_T, R2_Y) and the signs only through
##     r = s_T s_Y sqrt( R2_T R2_Y / (1 - R2_T + R2_T R2_Y) ),
## the correlation, given X, between the composite errors of the outcome and
## treatment equations. Continuous treatment (closed form of
## .eval_one_query_closed_form(), rewritten in r):
##     APE(r) = ( b_T - r / (w sqrt(1 - r^2)) ) * mean( phi(eta_naive) ),
## w = sd(T | X). Binary treatment: APE(r) is the average discrete change of
## the recursive bivariate probit with the error correlation fixed at r
## (.fit_biprobit_fixed_r()). APE(r) is decreasing in r, so the estimate moves
## toward zero for r of the same sign as the naive APE.
##
## What the band is, and is not. The band is the sampling error of the
## implied APE at a STIPULATED r. A benchmark multiple is an ESTIMATED
## position on the r axis; its sampling error is not in the band. It is shown
## separately (whiskers on the positions, thin lines in the ranges plot) when
## the user supplies a second apesens() result computed with
## bootstrap = TRUE, which re-estimates the benchmark in every resample.
## ============================================================================

.PLOT_INK <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#8a8984",
               grid = "#e6e5e1")

## Diagonal coordinate x (R2_T = R2_Y = x) with the same r: the scale of the
## robustness values of apesens_rv().
.r_to_diag <- function(r) {
  r2 <- r^2
  out <- (-r2 + sqrt(r2^2 + 4 * r2 * (1 - r2))) / (2 * (1 - r2))
  out[r2 <= 0] <- 0
  out
}

.plot_fit_parts <- function(fit, treatment, cluster = NULL) {
  if (!inherits(fit, "glm")) {
    stop("`fit` must be a fitted glm object ",
         "(e.g., glm(Y ~ T + X, family = binomial('probit'))).")
  }
  mm <- stats::model.matrix(fit)
  if (!is.character(treatment) || length(treatment) != 1L ||
      !(treatment %in% colnames(mm))) {
    stop("Treatment '", paste(treatment, collapse = ", "),
         "' not found in model.matrix(fit). Available: ",
         paste(colnames(mm), collapse = ", "))
  }
  chk <- .check_probit_fit(fit, treatment = treatment)
  .check_treatment_linear(fit, treatment)
  T_ <- as.numeric(mm[, treatment])
  if (!is.null(cluster) && length(cluster) != length(T_)) {
    stop("`cluster` must have length n (=", length(T_), "); got length ",
         length(cluster), ".")
  }
  if (!is.null(cluster) && .is_binary_T(T_)) .check_cluster_ids(cluster)
  list(Y = chk$Y, T_ = T_,
       X_design = mm[, setdiff(colnames(mm), treatment), drop = FALSE],
       binary = .is_binary_T(T_))
}

## ---------------------------------------------------------------------------
## Continuous treatment: the closed form as a function of r
## ---------------------------------------------------------------------------

## Everything that does not depend on r. The delta method runs over the naive
## coefficients with r and w held fixed, exactly as in
## .eval_one_query_closed_form(): the gradient is m_phi e_T + s(r) g0, so the
## variance is a quadratic in s(r) = b_T - r / (w sqrt(1 - r^2)).
.curve_setup_continuous <- function(Y, T_, X_design, vcov_fun) {
  naive_fit <- fit_naive_probit(Y, T_, X_design)
  cf <- stats::coef(naive_fit)
  if (anyNA(cf)) {
    stop("The probit has aliased (NA) coefficients; drop the redundant ",
         "column(s) and re-fit.")
  }
  eta <- as.numeric(stats::predict(naive_fit, type = "link"))
  phi <- stats::dnorm(eta)
  nep <- -eta * phi
  g0 <- numeric(length(cf))
  names(g0) <- names(cf)
  g0[["T_"]] <- mean(nep * T_)
  for (nm in setdiff(names(cf), "T_")) g0[[nm]] <- mean(nep * X_design[, nm])
  V <- vcov_fun(naive_fit)
  Vg0 <- drop(V %*% g0)
  iT <- match("T_", names(cf))
  xi <- .residualize(T_, X_design)
  w <- stats::sd(xi)
  m_phi <- mean(phi)
  ## v0.9.3: the added terms of the full variance (see .se_type in
  ## ape_sens.R), as quadratic forms in s(r) and kappa(r) = r / sqrt(1 - r^2):
  ##   d_i = m_phi dT_i + s d0_i,   e_i = (kappa / w) c_i + s f_i,
  ##   c_i = m_phi (xi_i^2 - w^2) / (2 w^2),   f_i = phi_i - m_phi.
  full <- NULL
  IFm <- .probit_if(naive_fit)
  if (!is.null(IFm) && nrow(IFm) == length(T_) &&
      all(names(cf) %in% colnames(IFm))) {
    IFm <- IFm[, names(cf), drop = FALSE]
    Z <- cbind(dT = IFm[, iT], d0 = drop(IFm %*% g0),
               c = m_phi * (xi^2 - w^2) / (2 * w^2), f = phi - m_phi)
    full <- list(S = stats::cov(Z), n = length(T_))
  }
  list(bT = cf[["T_"]], m_phi = m_phi, w = w,
       A = sum(g0 * Vg0), B = Vg0[[iT]], C = V[iT, iT], full = full)
}

.curve_eval_continuous <- function(p, r) {
  kap_w <- (r / sqrt(1 - r^2)) / p$w
  s <- p$bT - kap_w
  var_coef <- pmax(s^2 * p$A + 2 * s * p$m_phi * p$B + p$m_phi^2 * p$C, 0)
  se_coef <- sqrt(var_coef)
  se_full <- rep(NA_real_, length(r))
  if (!is.null(p$full)) {
    S <- p$full$S; m <- p$m_phi
    var_e <- kap_w^2 * S["c", "c"] + 2 * kap_w * s * S["c", "f"] +
      s^2 * S["f", "f"]
    cov_de <- m * (kap_w * S["dT", "c"] + s * S["dT", "f"]) +
      s * (kap_w * S["d0", "c"] + s * S["d0", "f"])
    se_full <- sqrt(pmax(var_coef + (var_e + 2 * cov_de) / p$full$n, 0))
  }
  use_full <- identical(.se_type(), "full") & is.finite(se_full)
  list(ape = s * p$m_phi, se = ifelse(use_full, se_full, se_coef),
       se_coef = se_coef, se_full = se_full)
}

.curve_continuous <- function(Y, T_, X_design, alpha, vcov_fun) {
  p <- .curve_setup_continuous(Y, T_, X_design, vcov_fun)
  z <- stats::qnorm(1 - alpha / 2)
  dirn <- if (p$bT >= 0) 1 else -1
  nv <- .curve_eval_continuous(p, 0)
  ## effect is zero where r / sqrt(1 - r^2) = b_T w
  tw <- p$bT * p$w
  r_zero <- tw / sqrt(1 + tw^2)
  g_sig <- function(r) {
    e <- .curve_eval_continuous(p, r)
    dirn * e$ape - z * e$se
  }
  if (g_sig(0) <= 0) {
    r_sig <- 0; st_sig <- "at_zero"
  } else {
    r_sig <- stats::uniroot(g_sig, sort(c(0, r_zero)), tol = 1e-12)$root
    st_sig <- "ok"
  }
  list(dirn = dirn, naive = list(ape = nv$ape, se = nv$se),
       eval = function(r) {
         e <- .curve_eval_continuous(p, r)
         data.frame(r = r, ape = e$ape, se = e$se, status = "ok",
                    stringsAsFactors = FALSE)
       },
       crossings = data.frame(what = c("zero", "interval"),
                              r = c(r_zero, r_sig),
                              status = c("ok", st_sig),
                              stringsAsFactors = FALSE))
}

## ---------------------------------------------------------------------------
## Binary treatment: one fixed-correlation bivariate probit per point
## ---------------------------------------------------------------------------

## Each fit starts from the converged fit with the nearest r, working outward
## from r = 0. The crossings are roots of the fitted values themselves (not of
## an interpolation), bracketed on the grid; if the effect has not reached
## zero on the grid, the probes 0.7, 0.8, 0.9 are tried and added to the
## curve.
.curve_binary <- function(Y, T_, X, r_grid, alpha, cluster = NULL,
                          progress = FALSE, probes = c(0.7, 0.8, 0.9)) {
  z <- stats::qnorm(1 - alpha / 2)
  cache_r <- numeric(0)
  cache_coef <- list()
  fit_at <- function(r, se = TRUE) {
    st <- if (length(cache_r) > 0L) {
      cache_coef[[which.min(abs(cache_r - r))]]
    } else NULL
    f <- .fit_biprobit_fixed_r(Y, T_, X, r, start = st, se = se,
                               cluster = cluster)
    if (identical(f$convergence, 0L) && is.finite(f$ape)) {
      cache_r <<- c(cache_r, r)
      cache_coef[[length(cache_coef) + 1L]] <<- f$coef
    }
    f
  }
  as_row <- function(f) {
    data.frame(r = f$r, ape = f$ape, se = f$se,
               status = f$status,
               stringsAsFactors = FALSE)
  }
  f0 <- fit_at(0)
  dirn <- if (f0$ape >= 0) 1 else -1
  rs <- setdiff(r_grid, 0)
  rs <- rs[order(abs(rs))]
  pb <- if (isTRUE(progress) && length(rs) > 0L) {
    utils::txtProgressBar(min = 0, max = length(rs), style = 3)
  } else NULL
  rows <- vector("list", length(rs))
  for (i in seq_along(rs)) {
    rows[[i]] <- as_row(fit_at(rs[i]))
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
  }
  if (!is.null(pb)) close(pb)
  tab <- do.call(rbind, c(list(as_row(f0)), rows))

  toward <- function() {
    s <- tab[dirn * tab$r >= 0 & tab$status == "ok" & is.finite(tab$ape), ,
             drop = FALSE]
    s[order(abs(s$r)), , drop = FALSE]
  }
  ## probe outward if the effect has not reached zero on the grid
  for (pr in probes) {
    s <- toward()
    if (any(dirn * s$ape <= 0) || max(abs(s$r)) >= pr) next
    tab <- rbind(tab, as_row(fit_at(dirn * pr)))
  }
  root <- function(what) {
    s <- toward()
    v <- dirn * s$ape - (if (what == "interval") z * s$se else 0)
    if (!is.finite(v[1L])) return(list(r = NA_real_, status = "not_evaluable"))
    if (v[1L] <= 0) return(list(r = 0, status = "at_zero"))
    i <- which(v <= 0)[1L]
    if (is.na(i)) return(list(r = NA_real_, status = "not_reached"))
    f <- function(r) {
      ft <- fit_at(r, se = what == "interval")
      dirn * ft$ape - (if (what == "interval") z * ft$se else 0)
    }
    out <- tryCatch(
      stats::uniroot(f, lower = min(s$r[i - 1L], s$r[i]),
                     upper = max(s$r[i - 1L], s$r[i]),
                     f.lower = if (dirn > 0) v[i - 1L] else v[i],
                     f.upper = if (dirn > 0) v[i] else v[i - 1L],
                     tol = 1e-4)$root,
      error = function(e) NA_real_)
    list(r = out, status = if (is.na(out)) "not_evaluable" else "ok")
  }
  rz <- root("zero")
  rg <- root("interval")
  list(dirn = dirn, naive = list(ape = f0$ape, se = f0$se),
       table = tab,
       crossings = data.frame(what = c("zero", "interval"),
                              r = c(rz$r, rg$r),
                              status = c(rz$status, rg$status),
                              stringsAsFactors = FALSE))
}

## ---------------------------------------------------------------------------
## apesens() results as one table of cells
## ---------------------------------------------------------------------------

## One row per evaluated cell, whatever the mode: benchmark, multiple, sign
## product, position on the r axis, implied APE. Works on `$details` of a
## full-sample result and on attr(, "per_boot") of a bootstrap result (which
## has the same columns plus boot_rep).
.std_cells <- function(df, res) {
  n <- nrow(df)
  num <- function(v) if (is.null(v)) rep(NA_real_, n) else as.numeric(v)
  rr <- function(a, b) {
    a <- num(a); b <- num(b)
    sqrt(pmax(a * b / (1 - a + a * b), 0))
  }
  klab <- function(k) formatC(as.numeric(k), format = "g")
  if (identical(res$treatment_type, "binary")) {
    out <- data.frame(benchmark = as.character(df$benchmark), k = num(df$k),
                      k_label = klab(df$k), sp = as.integer(df$sign_prod),
                      r = num(df$r), ape = num(df$ape),
                      status = as.character(df$status),
                      stringsAsFactors = FALSE)
  } else if (identical(res$mode, "observable")) {
    sp <- as.integer(df$s_T * df$s_Y)
    out <- data.frame(benchmark = as.character(df$benchmark), k = num(df$kT),
                      k_label = if (!is.null(df$k_label)) {
                        as.character(df$k_label)
                      } else klab(df$kT),
                      sp = sp, r = sp * rr(df$r2_T_ach, df$r2_Y_ach),
                      ape = num(df$ape),
                      status = ifelse(is.finite(num(df$ape)), "ok",
                                      "not_evaluable"),
                      stringsAsFactors = FALSE)
  } else if (identical(res$mode, "structural_range")) {
    sp <- as.integer(df$s_T * df$s_Y)
    out <- data.frame(benchmark = as.character(df$benchmark), k = num(df$k),
                      k_label = klab(df$k), sp = sp,
                      r = sp * rr(df$r2_T_ach, df$r2_Y_ach),
                      ape = num(df$ape), status = as.character(df$status),
                      stringsAsFactors = FALSE)
    ## the cor_XU prior of the cell (and its root when a branch has several
    ## solutions): identifies which cells a range or a resample rests on
    out$cell <- paste(if (!is.null(df$rho_label)) as.character(df$rho_label)
                      else as.character(df$cor_XU),
                      if (!is.null(df$root)) as.character(df$root) else "",
                      sep = "#")
  } else {
    ## structural_strict: the benchmark's own sign branch, cor_XU = 0
    ## (`sign_product`, after 0.9.3; +1 when the column is absent). The
    ## per-resample table of a bootstrap has no coordinate columns.
    bn <- if (!is.null(df$benchmark)) as.character(df$benchmark)
          else rep(as.character(res$benchmark)[1L], n)
    sp <- if (!is.null(df$sign_product)) as.integer(df$sign_product)
          else rep(1L, n)
    sp[is.na(sp) | sp == 0L] <- 1L
    out <- data.frame(benchmark = bn, k = num(df$k), k_label = klab(df$k),
                      sp = sp, r = sp * rr(df$r2_T, df$r2_Y),
                      ape = num(df$ape),
                      status = as.character(df$status),
                      stringsAsFactors = FALSE)
  }
  if (is.null(out$cell)) out$cell <- ""
  out$r[!is.finite(out$ape)] <- NA_real_
  out$boot_rep <- if (!is.null(df$boot_rep)) as.integer(df$boot_rep) else 0L
  out
}

.plot_anchoring <- function(res) {
  if (identical(res$treatment_type, "binary")) return("observable")
  switch(res$mode, observable = "observable",
         structural_range = "structural",
         structural_strict = "structural (strict)", res$mode)
}

.as_result_list <- function(x, arg) {
  if (is.null(x)) return(NULL)
  if (inherits(x, "apesens_result")) return(list(x))
  if (is.list(x) && length(x) > 0L &&
      all(vapply(x, function(z) is.null(z) || inherits(z, "apesens_result"),
                 logical(1L)))) {
    return(unname(x))
  }
  stop("`", arg, "` must be an apesens() result or a list of them.")
}

.check_point_result <- function(res, arg = "x") {
  if (isTRUE(res$bootstrap)) {
    stop("`", arg, "` must be a full-sample result, apesens(..., bootstrap = ",
         "FALSE): a bootstrap result does not carry the full-sample values. ",
         "Pass the bootstrap result as `boot` in addition.")
  }
  invisible(res)
}

## A bootstrap result may only decorate the full-sample result it belongs to.
.check_boot_matches <- function(res, bt) {
  if (!isTRUE(bt$bootstrap)) {
    stop("`boot` must come from apesens(..., bootstrap = TRUE).")
  }
  same <- identical(res$treatment, bt$treatment) &&
    identical(res$benchmark, bt$benchmark) &&
    identical(res$mode, bt$mode) &&
    identical(res$treatment_type, bt$treatment_type) &&
    identical(res$n_obs, bt$n_obs) &&
    isTRUE(all.equal(res$naive$ape, bt$naive$ape)) &&
    isTRUE(all.equal(res$cor_XU_grid, bt$cor_XU_grid))
  if (!same) {
    stop("`boot` is not the bootstrap of the same analysis: treatment, ",
         "benchmark, mode, cor_XU grid and data must be those of the ",
         "full-sample result.")
  }
  if (is.null(attr(bt$details, "per_boot"))) {
    stop("`boot$details` has no per-resample table (attribute 'per_boot').")
  }
  invisible(bt)
}

.plot_dirn <- function(res) {
  d <- sign(res$naive$ape)
  if (d == 0) 1 else d
}

.fmin <- function(z) { z <- z[is.finite(z)]; if (length(z)) min(z) else NA_real_ }
.fmax <- function(z) { z <- z[is.finite(z)]; if (length(z)) max(z) else NA_real_ }
.fq <- function(z, p) {
  z <- z[is.finite(z)]
  if (length(z) < 2L) NA_real_ else as.numeric(stats::quantile(z, p, names = FALSE))
}

## Say so when a bootstrap interval rests on part of the resamples only (the
## multiple was not evaluable in the others: inadmissible, or above the
## structural ceiling). Such an interval is conditional on evaluability.
.note_partial_boot <- function(tab, what) {
  part <- is.finite(tab$n_boot_ok) & is.finite(tab$n_boot) &
    tab$n_boot_ok < tab$n_boot & tab$n_boot_ok > 0L &
    is.finite(if (what == "interval") tab$lo else tab$r_lo)
  if (any(part)) {
    message("apesens: the bootstrap ", what, " of ",
            paste(sprintf("%s k = %s (%d of %d resamples)",
                          tab$benchmark[part], tab$k_label[part],
                          tab$n_boot_ok[part], tab$n_boot[part]),
                  collapse = "; "),
            " uses only the resamples in which the multiple is evaluable.")
  }
  invisible(NULL)
}

## Cells that make up the reported range. Continuous treatment: the sign
## branches that move the estimate toward zero (sign product = sign of the
## naive APE), as in `$envelope`; if the user evaluated none of them, all
## cells. Binary treatment: both sign products.
.range_cells <- function(cells, res) {
  if (identical(res$treatment_type, "binary")) return(cells)
  ## After 1.0.1: mode = "structural_strict" has one cell per multiple, on
  ## the benchmark's own sign branch, so there is no branch to select. The
  ## selection below dropped the multiples with a value when another
  ## multiple was infeasible (its missing sign product counts as +1) and the
  ## own branch moves the estimate away from zero, and it dropped the
  ## resamples in which the own branch has the other sign than `dirn`.
  if (identical(res$mode, "structural_strict")) return(cells)
  tw <- cells$sp == .plot_dirn(res)
  if (any(tw)) cells[tw, , drop = FALSE] else cells
}

## Implied range per (benchmark, multiple), and its bootstrap interval:
## percentile limits of the resampled lower end and of the resampled upper
## end (for a single-valued entry, the percentile interval of that value).
.ranges_table <- function(res, bt = NULL) {
  cells <- .std_cells(res$details, res)
  rc <- .range_cells(cells, res)
  gid <- paste(rc$benchmark, rc$k_label, sep = "\r")
  first <- !duplicated(gid)
  out <- data.frame(benchmark = rc$benchmark[first], k = rc$k[first],
                    k_label = rc$k_label[first], stringsAsFactors = FALSE)
  g <- gid[first]
  out$lo <- as.numeric(tapply(rc$ape, gid, .fmin)[g])
  out$hi <- as.numeric(tapply(rc$ape, gid, .fmax)[g])
  out$status <- vapply(g, function(gg) {
    s <- unique(rc$status[gid == gg])
    if (all(s == "ok")) "ok" else paste(setdiff(s, "ok"), collapse = ", ")
  }, character(1L))
  out$int_lo <- out$int_hi <- NA_real_
  out$n_boot <- out$n_boot_ok <- out$n_boot_same <- NA_integer_
  set_of <- function(cell, ape) {
    paste(sort(unique(cell[is.finite(ape)])), collapse = "|")
  }
  if (!is.null(bt)) {
    pc <- .range_cells(.std_cells(attr(bt$details, "per_boot"), bt), res)
    a <- attr(bt$details, "alpha")
    pg <- paste(pc$benchmark, pc$k_label, sep = "\r")
    lo_m <- tapply(pc$ape, list(pg, pc$boot_rep), .fmin)
    hi_m <- tapply(pc$ape, list(pg, pc$boot_rep), .fmax)
    for (i in seq_along(g)) {
      if (!(g[i] %in% rownames(lo_m))) next
      out$n_boot_ok[i] <- sum(is.finite(lo_m[g[i], ]))
      out$n_boot[i] <- as.integer(attr(bt$details, "n_boot"))
      ## After 0.9.3: resamples whose evaluable cells are those of the full
      ## sample. In the others the range is over another set of cor_XU
      ## priors, so pooling them mixes different quantities.
      ## Only where cells have an identity: mode = "structural_range"
      ## of a continuous treatment. Elsewhere an entry is one value per
      ## sign product and the count stays NA.
      if (any(nzchar(rc$cell))) {
        full_set <- set_of(rc$cell[gid == g[i]], rc$ape[gid == g[i]])
        in_g <- which(pg == g[i])
        rep_sets <- tapply(in_g, pc$boot_rep[in_g], function(ix) {
          set_of(pc$cell[ix], pc$ape[ix])
        })
        out$n_boot_same[i] <- sum(rep_sets == full_set)
      }
      ## no interval for an entry that is not evaluable in the full sample
      ## (the resamples in which it happens to be evaluable are not a sample
      ## of anything that is reported)
      if (!is.finite(out$lo[i])) next
      out$int_lo[i] <- .fq(lo_m[g[i], ], a / 2)
      out$int_hi[i] <- .fq(hi_m[g[i], ], 1 - a / 2)
    }
    .note_partial_boot(out, "interval")
    mixed <- is.finite(out$int_lo) & is.finite(out$n_boot_same) &
      out$n_boot_same < out$n_boot_ok
    if (any(mixed)) {
      message("apesens: the bootstrap interval of ",
              paste(sprintf("%s k = %s (%d of %d resamples)",
                            out$benchmark[mixed], out$k_label[mixed],
                            out$n_boot_same[mixed], out$n_boot_ok[mixed]),
                    collapse = "; "),
              " pools resamples in which another set of cor_XU priors is ",
              "feasible than in the full sample (the count is the resamples ",
              "with the full sample's set). It is not a regular percentile ",
              "interval; see apesens_simultaneous().")
    }
  }
  out <- out[order(match(out$benchmark, unique(cells$benchmark)), out$k), ,
             drop = FALSE]
  rownames(out) <- NULL
  out
}

## Positions of the benchmark multiples on the r axis, one row per
## (benchmark, multiple, sign product). A structural range has a weak and a
## strong end over the cor_XU prior (r_lo, r_hi); every other entry is a
## point. Whiskers: percentile limits over the resamples, from the lower
## limit of the weak end to the upper limit of the strong end.
.positions_table <- function(res, bt = NULL, side = "both") {
  cells <- .std_cells(res$details, res)
  dirn <- .plot_dirn(res)
  if (identical(side, "toward_zero")) {
    cells <- cells[cells$sp == dirn, , drop = FALSE]
  }
  if (nrow(cells) == 0L) return(NULL)
  gid <- paste(cells$benchmark, cells$k_label, cells$sp, sep = "\r")
  first <- !duplicated(gid)
  g <- gid[first]
  out <- data.frame(benchmark = cells$benchmark[first],
                    anchoring = .plot_anchoring(res),
                    k = cells$k[first], k_label = cells$k_label[first],
                    sign_prod = cells$sp[first], stringsAsFactors = FALSE)
  weak <- as.numeric(tapply(abs(cells$r), gid, .fmin)[g])
  strong <- as.numeric(tapply(abs(cells$r), gid, .fmax)[g])
  out$r_lo <- ifelse(out$sign_prod > 0, weak, -strong)
  out$r_hi <- ifelse(out$sign_prod > 0, strong, -weak)
  out$ape_lo <- as.numeric(tapply(cells$ape, gid, .fmin)[g])
  out$ape_hi <- as.numeric(tapply(cells$ape, gid, .fmax)[g])
  out$toward_zero <- out$sign_prod == dirn
  out$status <- vapply(g, function(gg) {
    s <- unique(cells$status[gid == gg])
    if (all(s == "ok")) "ok" else paste(setdiff(s, "ok"), collapse = ", ")
  }, character(1L))
  out$w_lo <- out$w_hi <- NA_real_
  out$n_boot <- out$n_boot_ok <- NA_integer_
  if (!is.null(bt)) {
    pc <- .std_cells(attr(bt$details, "per_boot"), bt)
    a <- attr(bt$details, "alpha")
    pg <- paste(pc$benchmark, pc$k_label, pc$sp, sep = "\r")
    wk <- tapply(abs(pc$r), list(pg, pc$boot_rep), .fmin)
    sg <- tapply(abs(pc$r), list(pg, pc$boot_rep), .fmax)
    for (i in seq_along(g)) {
      if (!(g[i] %in% rownames(wk))) next
      out$n_boot_ok[i] <- sum(is.finite(wk[g[i], ]))
      out$n_boot[i] <- as.integer(attr(bt$details, "n_boot"))
      if (!is.finite(out$r_lo[i])) next     # not evaluable in the full sample
      inner <- .fq(wk[g[i], ], a / 2)
      outer <- .fq(sg[g[i], ], 1 - a / 2)
      out$w_lo[i] <- if (out$sign_prod[i] > 0) inner else -outer
      out$w_hi[i] <- if (out$sign_prod[i] > 0) outer else -inner
    }
    .note_partial_boot(out[out$sign_prod == out$sign_prod[1L], , drop = FALSE],
                       "whisker")
  }
  out <- out[order(match(out$benchmark, unique(cells$benchmark)), out$k,
                   -out$sign_prod), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.curve_positions <- function(results, boots, side, treatment, n_obs,
                             naive_ape, treatment_type) {
  if (is.null(results)) {
    if (!is.null(boots)) {
      stop("`boot` needs the matching full-sample result in `result`.")
    }
    return(NULL)
  }
  if (!is.null(boots) && length(boots) != length(results)) {
    stop("`boot` must have one entry per entry of `result` (use NULL for a ",
         "result without a bootstrap).")
  }
  side <- rep_len(side, length(results))
  if (!all(side %in% c("both", "toward_zero"))) {
    stop("`side` must be \"both\" or \"toward_zero\" (one value, or one per ",
         "result).")
  }
  tabs <- vector("list", length(results))
  for (i in seq_along(results)) {
    res <- results[[i]]
    if (is.null(res)) stop("`result` may not contain NULL entries.")
    .check_point_result(res, "result")
    tol <- 1e-4 * max(1, abs(naive_ape))
    if (!identical(res$treatment, treatment) ||
        !identical(as.integer(res$n_obs), as.integer(n_obs)) ||
        !identical(res$treatment_type, treatment_type) ||
        abs(res$naive$ape - naive_ape) > tol) {
      stop("`result` does not belong to this fit and treatment (treatment ",
           "name, number of observations or naive APE differ).")
    }
    bt <- if (is.null(boots)) NULL else boots[[i]]
    if (!is.null(bt)) .check_boot_matches(res, bt)
    tb <- .positions_table(res, bt, side[i])
    if (!is.null(tb)) tb$series <- i
    tabs[[i]] <- tb
  }
  out <- do.call(rbind, tabs)
  if (!is.null(out)) rownames(out) <- NULL
  out
}

## ---------------------------------------------------------------------------
## plot_sensitivity_curve()
## ---------------------------------------------------------------------------

plot_sensitivity_curve <- function(fit, treatment, result = NULL, boot = NULL,
                                   r = NULL, alpha = 0.05,
                                   vcov_fun = stats::vcov, cluster = NULL,
                                   side = "both", plot = TRUE,
                                   progress = FALSE, ...) {
  vcov_given <- !missing(vcov_fun)
  .check_alpha(alpha)
  parts <- .plot_fit_parts(fit, treatment, cluster)
  ## After 1.1.0: for a continuous treatment `cluster` without a `vcov_fun`
  ## gives the cluster-robust covariance of the probit coefficients, as in
  ## apesens(); it used to be ignored there.
  if (!parts$binary) {
    if (vcov_given) {
      .warn_vcov_fun_formula(vcov_fun, colnames(parts$X_design))
      if (!is.null(cluster)) {
        warning("Continuous treatment: `vcov_fun` is given, so `cluster` is ",
                "not used. Leave `vcov_fun` out for cluster-robust standard ",
                "errors from `cluster`.", call. = FALSE)
      }
    } else if (!is.null(cluster)) {
      .check_cluster_ids(cluster)
      vcov_fun <- .cluster_vcov_fun(cluster)
    }
  }
  results <- .as_result_list(result, "result")
  boots <- .as_result_list(boot, "boot")
  ttype <- if (parts$binary) "binary" else "continuous"
  n_obs <- length(parts$Y)
  if (!is.null(r)) {
    if (!is.numeric(r) || anyNA(r) || length(r) < 1L) {
      stop("`r` must be a numeric vector of correlations.")
    }
    lim <- if (parts$binary) 0.9 else 1
    if (any(abs(r) > lim) || any(abs(r) >= 1)) {
      stop(if (parts$binary) {
        paste0("For a binary treatment `r` must lie in [-0.9, 0.9]: the ",
               "fixed-correlation fit is not reliable beyond that.")
      } else "`r` must lie strictly inside (-1, 1).")
    }
  }

  ## The naive fit fixes the direction and, for a continuous treatment, the
  ## whole curve. Positions are needed before the default grid is chosen.
  if (parts$binary) {
    X <- .fixed_r_design(parts$T_, parts$X_design)
    nv_fit <- suppressWarnings(stats::glm.fit(
      cbind(T_ = parts$T_, X), parts$Y, family = stats::binomial("probit")))
    bT <- stats::coef(nv_fit)[["T_"]]
    xb <- drop(X %*% stats::coef(nv_fit)[-1L])
    naive_ape0 <- mean(stats::pnorm(xb + bT) - stats::pnorm(xb))
    cc <- NULL
  } else {
    cc <- .curve_continuous(parts$Y, parts$T_, parts$X_design, alpha,
                            vcov_fun)
    naive_ape0 <- cc$naive$ape
  }
  dirn <- if (naive_ape0 >= 0) 1 else -1
  pos <- .curve_positions(results, boots, side, treatment, n_obs, naive_ape0,
                          ttype)

  if (is.null(r)) {
    ext <- function(need, base) {
      need <- need[is.finite(need)]
      if (length(need) == 0L) return(base)
      min(0.9, max(base, ceiling((max(need) + 0.05) * 10) / 10))
    }
    ## cover the zero crossing and the smallest benchmark multiple; larger
    ## multiples that fall outside are marked with an arrow at the edge
    need_tz <- if (is.null(cc)) numeric(0) else abs(cc$crossings$r[1L])
    need_aw <- numeric(0)
    if (!is.null(pos)) {
      p1 <- pos[pos$k == min(pos$k), , drop = FALSE]
      pr <- c(p1$r_lo, p1$r_hi)
      need_tz <- c(need_tz, dirn * pr[is.finite(pr) & dirn * pr > 0])
      need_aw <- -dirn * pr[is.finite(pr) & dirn * pr < 0]
    }
    tz <- ext(need_tz, 0.6); aw <- ext(need_aw, 0.4)
    step <- if (parts$binary) 0.05 else 0.01
    r <- if (dirn > 0) seq(-aw, tz, by = step) else seq(-tz, aw, by = step)
    r <- round(r, 8)
  }
  r <- sort(unique(c(r, 0)))

  if (parts$binary) {
    bb <- .curve_binary(parts$Y, parts$T_, X, r, alpha, cluster = cluster,
                        progress = progress)
    curve <- bb$table
    naive <- bb$naive; cross <- bb$crossings; dirn <- bb$dirn
  } else {
    curve <- cc$eval(r)
    naive <- cc$naive; cross <- cc$crossings
  }
  z <- stats::qnorm(1 - alpha / 2)
  curve <- curve[order(curve$r), , drop = FALSE]
  curve$lo <- curve$ape - z * curve$se
  curve$hi <- curve$ape + z * curve$se
  curve <- curve[, c("r", "ape", "se", "lo", "hi", "status")]
  rownames(curve) <- NULL
  cross$rv <- .r_to_diag(cross$r)
  cross <- cross[, c("what", "r", "rv", "status")]

  obj <- structure(list(
    treatment = treatment, treatment_type = ttype, n_obs = n_obs,
    alpha = alpha, direction = dirn,
    naive = naive, curve = curve, crossings = cross, positions = pos),
    class = "apesens_curve")
  if (isTRUE(plot)) plot(obj, ...)
  invisible(obj)
}

print.apesens_curve <- function(x, digits = 4, ...) {
  cat("\napesens \u2014 sensitivity curve (implied APE against the ",
      "latent-error correlation r)\n", sep = "")
  cat(strrep("=", 50), "\n", sep = "")
  cat(sprintf("  treatment : %s (%s), n = %d\n", x$treatment,
              x$treatment_type, x$n_obs))
  cat(sprintf("  naive APE : %.*f  (SE %.*f) at r = 0\n", digits, x$naive$ape,
              digits, x$naive$se))
  cat(sprintf("  curve     : %d points, r in [%.2f, %.2f]; %g%% pointwise band\n",
              nrow(x$curve), min(x$curve$r), max(x$curve$r),
              100 * (1 - x$alpha)))
  lab <- c(zero = "effect is zero",
           interval = sprintf("%g%% interval reaches zero",
                              100 * (1 - x$alpha)))
  for (i in seq_len(nrow(x$crossings))) {
    cr <- x$crossings[i, ]
    txt <- switch(cr$status,
      ok = sprintf("r = %.3f  (robustness value %.4f)", cr$r, cr$rv),
      at_zero = "r = 0 (the naive interval already includes zero)",
      not_reached = "not reached on the grid",
      "not evaluable")
    cat(sprintf("  %-27s: %s\n", lab[[cr$what]], txt))
  }
  if (!is.null(x$positions)) {
    cat("\n  Benchmark multiples on the r axis:\n")
    p <- x$positions
    show <- data.frame(benchmark = p$benchmark, anchoring = p$anchoring,
                       k = p$k_label, sign_prod = p$sign_prod,
                       r_lo = p$r_lo, r_hi = p$r_hi,
                       w_lo = p$w_lo, w_hi = p$w_hi, stringsAsFactors = FALSE)
    if (all(is.na(show$w_lo))) show$w_lo <- show$w_hi <- NULL
    print(show, row.names = FALSE, digits = 3)
  }
  cat("\n  The band is for a stipulated r; a benchmark's position is an\n")
  cat("  estimate whose sampling error the band does not include.\n")
  invisible(x)
}

plot.apesens_curve <- function(x, result = NULL, boot = NULL, side = "both",
                               main = NULL,
                               xlab = "Latent-error correlation r",
                               ylab = "Implied average partial effect",
                               col = "#2a78d6", xlim = NULL, ylim = NULL,
                               annotate = TRUE, ...) {
  pos <- x$positions
  if (!is.null(result) || !is.null(boot)) {
    pos <- .curve_positions(.as_result_list(result, "result"),
                            .as_result_list(boot, "boot"), side, x$treatment,
                            x$n_obs, x$naive$ape, x$treatment_type)
    x$positions <- pos
  }
  ink <- .PLOT_INK
  cv <- x$curve[is.finite(x$curve$ape), , drop = FALSE]
  if (nrow(cv) < 1L) stop("The curve has no evaluable point.")
  if (is.null(xlim)) xlim <- range(cv$r)
  if (diff(xlim) <= 0) xlim <- xlim + c(-0.05, 0.05)
  if (is.null(ylim)) {
    yr <- range(c(cv$lo, cv$hi, cv$ape, 0), finite = TRUE)
    ylim <- yr + c(-1, 1) * 0.04 * diff(yr)
  }
  dirn <- x$direction
  cr <- x$crossings
  cr_ok <- cr[cr$status == "ok" & is.finite(cr$r), , drop = FALSE]
  cr_lty <- c(zero = 2, interval = 3)
  has_strip <- !is.null(pos) && nrow(pos) > 0L
  xt <- pretty(xlim)
  v_lines <- function() {
    if (nrow(cr_ok) > 0L) {
      graphics::abline(v = cr_ok$r, lty = cr_lty[cr_ok$what],
                       col = ink[["muted"]], lwd = 1.2)
    }
  }

  if (has_strip) {
    klabs <- unique(pos$k_label[order(pos$k)])
    nk <- length(klabs)
    op <- graphics::par(no.readonly = TRUE)
    on.exit({ graphics::layout(1); graphics::par(op) }, add = TRUE)
    ## the strip gets a fixed height per row (0.3 in) plus its bottom margin;
    ## the curve takes the rest of the device
    mar <- op$mar
    mar[1L] <- 3.6
    mar[2L] <- max(mar[2L], 5.1)
    strip_in <- (mar[1L] + 0.2) * graphics::par("csi") + (nk + 0.2) * 0.3
    graphics::layout(matrix(1:2, ncol = 1L),
                     heights = c(1, graphics::lcm(2.54 * strip_in)))
    graphics::par(mar = c(0.5, mar[2L], if (is.null(main)) 1 else 2.6, mar[4L]))
  }

  ## ---- the curve
  graphics::plot.new()
  graphics::plot.window(xlim, ylim, yaxs = "i")
  yt <- graphics::axTicks(2)
  graphics::abline(v = xt, h = yt, col = ink[["grid"]], lwd = 0.8)
  graphics::abline(h = 0, col = ink[["secondary"]], lwd = 1)
  v_lines()
  band <- cv[is.finite(cv$lo) & is.finite(cv$hi), , drop = FALSE]
  if (nrow(band) > 1L) {
    graphics::polygon(c(band$r, rev(band$r)), c(band$lo, rev(band$hi)),
                      col = grDevices::adjustcolor(col, alpha.f = 0.16),
                      border = NA)
  }
  graphics::lines(cv$r, cv$ape, col = col, lwd = 2.4)
  graphics::points(0, x$naive$ape, pch = 19, col = ink[["primary"]], cex = 1.1)
  graphics::axis(2, at = yt, las = 1, tick = FALSE, line = -0.6,
                 col.axis = ink[["secondary"]])
  if (!has_strip) {
    graphics::axis(1, at = xt, tick = FALSE, line = -0.6,
                   col.axis = ink[["secondary"]])
    graphics::title(xlab = xlab, col.lab = ink[["secondary"]], line = 2.1)
  }
  graphics::title(ylab = ylab, col.lab = ink[["secondary"]])
  if (!is.null(main)) {
    graphics::title(main = main, adj = 0, font.main = 2, cex.main = 1.05,
                    line = 1)
  }
  if (isTRUE(annotate)) {
    usr <- graphics::par("usr")
    dx <- 0.014 * (usr[2L] - usr[1L]); dy <- 0.02 * (usr[4L] - usr[3L])
    at_top <- dirn > 0
    y_lab <- if (at_top) usr[4L] - dy else usr[3L] + dy
    lab <- c(zero = "effect is zero\nat r = %.2f",
             interval = paste0(format(100 * (1 - x$alpha)),
                               "%% interval\nreaches zero\nat r = %.2f"))
    for (i in seq_len(nrow(cr_ok))) {
      ## the zero crossing is labelled on its outer side, the interval
      ## crossing on its inner side, so the two labels never overlap
      outward <- (cr_ok$what[i] == "zero")
      right <- if (dirn > 0) outward else !outward
      graphics::text(cr_ok$r[i] + if (right) dx else -dx, y_lab,
                     sprintf(lab[[cr_ok$what[i]]], cr_ok$r[i]),
                     adj = c(if (right) 0 else 1, if (at_top) 1 else 0),
                     cex = 0.72, col = ink[["secondary"]])
    }
    lo0 <- cv$lo[which.min(abs(cv$r))]; hi0 <- cv$hi[which.min(abs(cv$r))]
    if (!is.finite(lo0)) lo0 <- hi0 <- x$naive$ape
    ## the curve falls from left to right and the crossings are on the side
    ## of the naive estimate's sign, so the free corner next to the naive
    ## point is below-left for a positive estimate, above-right for a
    ## negative one
    h_lab <- graphics::strheight("naive estimate", cex = 0.72)
    if (dirn > 0) {
      y_nv <- lo0 - dy                    # top of the label
      if (y_nv > 0 && y_nv - h_lab < 0.5 * dy) y_nv <- -0.5 * dy   # clear the zero line
      graphics::text(-2 * dx, y_nv, "naive estimate", adj = c(1, 1),
                     cex = 0.72, col = ink[["secondary"]])
    } else {
      y_nv <- hi0 + dy                    # bottom of the label
      if (y_nv < 0 && y_nv + h_lab > -0.5 * dy) y_nv <- 0.5 * dy
      graphics::text(2 * dx, y_nv, "naive estimate", adj = c(0, 0),
                     cex = 0.72, col = ink[["secondary"]])
    }
  }

  ## ---- the benchmark multiples on the same axis
  if (has_strip) {
    graphics::par(mar = c(mar[1L], mar[2L], 0.2, mar[4L]))
    graphics::plot.new()
    graphics::plot.window(xlim, c(nk + 0.6, 0.4), yaxs = "i")
    graphics::abline(v = xt, col = ink[["grid"]], lwd = 0.8)
    v_lines()
    usr <- graphics::par("usr")
    ser <- unique(pos[, c("series", "benchmark", "anchoring")])
    ns <- nrow(ser)
    off <- if (ns > 1L) seq(-0.19, 0.19, length.out = ns) else 0
    one_bench <- length(unique(ser$benchmark)) == 1L
    for (j in seq_len(ns)) {
      p <- pos[pos$series == ser$series[j] & pos$benchmark == ser$benchmark[j], ,
               drop = FALSE]
      y <- match(p$k_label, klabs) + off[j]
      w <- is.finite(p$w_lo) & is.finite(p$w_hi)
      vis <- w & pmax(p$w_lo, usr[1L]) < pmin(p$w_hi, usr[2L])
      if (any(vis)) {
        graphics::segments(pmax(p$w_lo[vis], usr[1L]), y[vis],
                           pmin(p$w_hi[vis], usr[2L]), y[vis],
                           col = ink[["secondary"]], lwd = 1)
      }
      f <- is.finite(p$r_lo) & is.finite(p$r_hi)
      ## an arrow at the edge where a position or its whisker runs off the axis
      d_arr <- 0.03 * (usr[2L] - usr[1L])
      off_r <- (w & p$w_hi > usr[2L]) | (f & p$r_hi > usr[2L])
      off_l <- (w & p$w_lo < usr[1L]) | (f & p$r_lo < usr[1L])
      if (any(off_r)) {
        graphics::arrows(usr[2L] - d_arr, y[off_r], usr[2L], y[off_r],
                         length = 0.04, angle = 30, col = ink[["secondary"]],
                         lwd = 1)
      }
      if (any(off_l)) {
        graphics::arrows(usr[1L] + d_arr, y[off_l], usr[1L], y[off_l],
                         length = 0.04, angle = 30, col = ink[["secondary"]],
                         lwd = 1)
      }
      bar <- f & (p$r_hi - p$r_lo) > 1e-10
      if (any(bar)) {
        graphics::segments(p$r_lo[bar], y[bar], p$r_hi[bar], y[bar],
                           col = ink[["primary"]], lwd = 5, lend = 1)
      }
      pt <- f & !bar
      if (any(pt)) {
        graphics::points(p$r_lo[pt], y[pt], pch = 19, cex = 0.95,
                         col = ink[["primary"]])
      }
      ## a multiple with no evaluable position: say why, once per row
      for (kl in unique(p$k_label)) {
        q <- p[p$k_label == kl, , drop = FALSE]
        if (!any(is.finite(q$r_lo))) {
          graphics::text(0, match(kl, klabs) + off[j],
                         gsub("_", " ", q$status[1L]), cex = 0.68,
                         col = ink[["muted"]])
        }
      }
      if (ns > 1L) {
        first <- p[p$k_label == klabs[1L], , drop = FALSE]
        x_lab <- suppressWarnings(max(c(cr_ok$r, first$w_hi, first$r_hi),
                                      na.rm = TRUE))
        if (!is.finite(x_lab)) x_lab <- usr[1L]
        s_lab <- if (one_bench) ser$anchoring[j]
                 else paste(ser$benchmark[j], ser$anchoring[j])
        x_lab <- min(x_lab + 0.025 * (usr[2L] - usr[1L]),
                     usr[2L] - graphics::strwidth(s_lab, cex = 0.68))
        graphics::text(x_lab, 1 + off[j], s_lab, adj = c(0, 0.5), cex = 0.68,
                       col = ink[["muted"]])
      }
    }
    graphics::axis(1, at = xt, tick = FALSE, line = -0.6,
                   col.axis = ink[["secondary"]])
    graphics::axis(2, at = seq_len(nk), labels = paste0("k = ", klabs),
                   las = 1, tick = FALSE, line = -0.6,
                   col.axis = ink[["secondary"]])
    graphics::title(xlab = xlab, col.lab = ink[["secondary"]], line = 2.1)
    strip_lab <- if (one_bench) {
      paste0("Multiple of\n", ser$benchmark[1L],
             if (ns == 1L) paste0("\n(", ser$anchoring[1L], ")") else "")
    } else "Benchmark\nmultiple"
    graphics::mtext(strip_lab, side = 2, line = 2.6, cex = 0.8,
                    col = ink[["secondary"]])
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## plot(<apesens_result>): naive estimate and the range per benchmark multiple
## ---------------------------------------------------------------------------

plot.apesens_result <- function(x, boot = NULL, alpha = 0.05, main = NULL,
                                xlab = "Implied average partial effect",
                                col = "#2a78d6", xlim = NULL, legend = TRUE,
                                ...) {
  .check_alpha(alpha)
  .check_point_result(x, "x")
  if (!is.null(boot)) {
    if (!inherits(boot, "apesens_result")) {
      stop("`boot` must be an apesens() result computed with bootstrap = TRUE.")
    }
    .check_boot_matches(x, boot)
  }
  ink <- .PLOT_INK
  rt <- .ranges_table(x, boot)
  z <- stats::qnorm(1 - alpha / 2)
  many <- length(unique(rt$benchmark)) > 1L
  lev <- format(100 * (1 - alpha))
  rows <- rbind(
    data.frame(label = sprintf("Naive (%s%% CI)", lev), kind = "naive",
               benchmark = NA_character_, k = NA_real_,
               k_label = NA_character_,
               lo = x$naive$ape, hi = x$naive$ape, est = x$naive$ape,
               int_lo = x$naive$ape - z * x$naive$se,
               int_hi = x$naive$ape + z * x$naive$se,
               status = "ok", n_boot = NA_integer_, n_boot_ok = NA_integer_,
               n_boot_same = NA_integer_,
               stringsAsFactors = FALSE),
    data.frame(label = if (many) paste0(rt$benchmark, ", k = ", rt$k_label)
                       else paste0("k = ", rt$k_label),
               kind = ifelse(is.finite(rt$lo) & (rt$hi - rt$lo) > 1e-12,
                             "range", "value"),
               benchmark = rt$benchmark, k = rt$k, k_label = rt$k_label,
               lo = rt$lo, hi = rt$hi,
               est = ifelse(is.finite(rt$lo) & (rt$hi - rt$lo) <= 1e-12,
                            rt$lo, NA_real_),
               int_lo = rt$int_lo, int_hi = rt$int_hi, status = rt$status,
               n_boot = rt$n_boot, n_boot_ok = rt$n_boot_ok,
               n_boot_same = rt$n_boot_same,
               stringsAsFactors = FALSE))
  n <- nrow(rows)
  rows$y <- rev(seq_len(n))
  boot_level <- if (is.null(boot)) NA_real_ else 1 - attr(boot$details, "alpha")
  attr(rows, "anchoring") <- .plot_anchoring(x)
  attr(rows, "boot_level") <- boot_level

  if (is.null(xlim)) {
    xr <- range(c(rows$lo, rows$hi, rows$int_lo, rows$int_hi, 0), finite = TRUE)
    xlim <- xr + c(-1, 1) * 0.04 * diff(xr)
  }
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  mai <- op$mai
  mai[1L] <- 3.6 * graphics::par("csi")
  mai[2L] <- max(graphics::strwidth(rows$label, units = "inches")) + 0.35
  mai[3L] <- (if (is.null(main)) 0.25 else 0.55) + if (isTRUE(legend)) 0.3 else 0
  graphics::par(mai = mai, lend = 1)
  graphics::plot.new()
  graphics::plot.window(xlim, c(0.4, n + 0.6), yaxs = "i")
  xt <- pretty(xlim)
  graphics::abline(v = xt, col = ink[["grid"]], lwd = 0.8)
  graphics::abline(v = 0, col = ink[["muted"]], lwd = 1)
  nv <- rows[rows$kind == "naive", ]
  graphics::segments(nv$int_lo, nv$y, nv$int_hi, nv$y,
                     col = ink[["secondary"]], lwd = 1.8)
  graphics::points(nv$est, nv$y, pch = 19, col = ink[["secondary"]], cex = 1.2)
  bm <- rows[rows$kind != "naive", , drop = FALSE]
  has_int <- is.finite(bm$int_lo) & is.finite(bm$int_hi)
  if (any(has_int)) {
    graphics::segments(bm$int_lo[has_int], bm$y[has_int], bm$int_hi[has_int],
                       bm$y[has_int], col = col, lwd = 1.3)
  }
  rg <- bm$kind == "range"
  if (any(rg)) {
    graphics::segments(bm$lo[rg], bm$y[rg], bm$hi[rg], bm$y[rg], col = col,
                       lwd = 7, lend = 1)
  }
  vl <- bm$kind == "value" & is.finite(bm$est)
  if (any(vl)) {
    graphics::points(bm$est[vl], bm$y[vl], pch = 15, col = col, cex = 1.3)
  }
  na <- !is.finite(bm$lo)
  if (any(na)) {
    graphics::text(mean(xlim), bm$y[na], gsub("_", " ", bm$status[na]),
                   cex = 0.8, col = ink[["secondary"]])
  }
  graphics::axis(1, at = xt, tick = FALSE, line = -0.6,
                 col.axis = ink[["secondary"]])
  graphics::axis(2, at = rows$y, labels = rows$label, las = 1, tick = FALSE,
                 line = -0.6, col.axis = ink[["secondary"]])
  graphics::title(xlab = xlab, col.lab = ink[["secondary"]], line = 2.1)
  if (!is.null(main)) {
    graphics::title(main = main, adj = 0, font.main = 2, cex.main = 1.05,
                    line = if (isTRUE(legend)) 2.2 else 1)
  }
  if (isTRUE(legend)) {
    lg <- c("Naive", if (any(rg)) "Implied range" else "Implied APE")
    lg_col <- c(ink[["secondary"]], col)
    lg_lty <- c(1, if (any(rg)) 1 else NA)
    lg_lwd <- c(1.8, if (any(rg)) 7 else NA)
    lg_pch <- c(19, if (any(rg)) NA else 15)
    if (any(has_int)) {
      lg <- c(lg, sprintf("%s%% bootstrap interval",
                          format(100 * boot_level)))
      lg_col <- c(lg_col, col); lg_lty <- c(lg_lty, 1)
      lg_lwd <- c(lg_lwd, 1.3); lg_pch <- c(lg_pch, NA)
    }
    ## one compact row above the panel, left-aligned with it (legend() with
    ## horiz = TRUE gives every entry the width of the longest label)
    cex_l <- 0.85
    usr <- graphics::par("usr")
    em <- graphics::strwidth("M", cex = cex_l)
    y_l <- graphics::grconvertY(
      graphics::grconvertY(usr[4L], "user", "inches") + 0.14, "inches", "user")
    x_l <- usr[1L]
    for (i in seq_along(lg)) {
      if (!is.na(lg_lty[i])) {
        graphics::segments(x_l, y_l, x_l + 2.2 * em, y_l, col = lg_col[i],
                           lwd = lg_lwd[i], xpd = NA)
      }
      if (!is.na(lg_pch[i])) {
        graphics::points(x_l + 1.1 * em, y_l, pch = lg_pch[i], col = lg_col[i],
                         cex = 1.1, xpd = NA)
      }
      graphics::text(x_l + 2.9 * em, y_l, lg[i], adj = c(0, 0.5), cex = cex_l,
                     col = ink[["secondary"]], xpd = NA)
      x_l <- x_l + 2.9 * em + graphics::strwidth(lg[i], cex = cex_l) + 2.2 * em
    }
  }
  invisible(rows)
}
