## simultaneous.R -- v0.9.3
##
## Simultaneous sampling interval for a sensitivity RANGE.
##
## A point range (the smallest and largest implied effect over a set of
## confounding specifications) has no nominal coverage level. An interval for
## it has to account for the joint sampling variation of all the candidate
## effects. Let l = 1, ..., L label the candidates (grid points, sign
## products, roots). In each bootstrap resample every model is refitted and
## every benchmark re-estimated, giving theta*_l for each label. With
##     q = (1 - alpha) quantile of  max_l | theta*_l - theta_hat_l |,
## the interval
##     [ min_l theta_hat_l - q ,  max_l theta_hat_l + q ]
## covers all L candidate effects simultaneously with asymptotic probability
## 1 - alpha, hence the whole population range, and the structural effect
## whenever its specification is one of the candidates. Deviations are taken
## label by label BEFORE the end points are selected, so ties and changing
## extrema are allowed.
##
## The argument is regular only when the same finite set of candidates
## exists in a neighbourhood of the population fit. A resample that loses a
## candidate (a grid point that is infeasible in that resample, a root that
## disappears) cannot supply the joint statistic. Such draws are NOT
## silently dropped: they are counted and reported, and the result carries a
## status that says so.

simultaneous_interval <- function(estimate, draws, alpha = 0.05) {
  .check_alpha(alpha)
  if (!is.numeric(estimate) || length(estimate) < 1L) {
    stop("`estimate` must be a numeric vector of candidate effects.")
  }
  L <- length(estimate)
  if (is.null(dim(draws))) {
    if (L != 1L) stop("`draws` must be a matrix with one column per candidate.")
    draws <- matrix(draws, ncol = 1L)
  }
  draws <- as.matrix(draws)
  if (!is.numeric(draws) || ncol(draws) != L) {
    stop("`draws` must be a numeric matrix with ", L,
         " column(s), one per candidate.")
  }
  if (!is.null(names(estimate)) && !is.null(colnames(draws))) {
    if (!setequal(names(estimate), colnames(draws))) {
      stop("The names of `estimate` and the column names of `draws` differ.")
    }
    draws <- draws[, names(estimate), drop = FALSE]
  }
  labels <- if (!is.null(names(estimate))) names(estimate)
            else paste0("candidate_", seq_len(L))
  B <- nrow(draws)
  miss <- !is.finite(draws)
  complete <- rowSums(miss) == 0L
  n_complete <- sum(complete)
  out <- list(
    lo = NA_real_, hi = NA_real_,
    range_lo = NA_real_, range_hi = NA_real_,
    critical = NA_real_, level = 1 - alpha,
    n_candidates = L, n_draws = B,
    n_complete = n_complete, n_incomplete = B - n_complete,
    missing_by_candidate = stats::setNames(colSums(miss), labels),
    max_dev = NULL, status = "ok")
  if (any(!is.finite(estimate))) {
    out$status <- "estimate_not_evaluable"
    return(out)
  }
  out$range_lo <- min(estimate)
  out$range_hi <- max(estimate)
  if (n_complete < 2L) {
    out$status <- "no_complete_draws"
    return(out)
  }
  dev <- abs(sweep(draws[complete, , drop = FALSE], 2L, estimate, "-"))
  max_dev <- do.call(pmax, as.data.frame(dev))
  q <- as.numeric(stats::quantile(max_dev, 1 - alpha, names = FALSE))
  out$critical <- q
  out$lo <- out$range_lo - q
  out$hi <- out$range_hi + q
  out$max_dev <- max_dev
  if (n_complete < B) out$status <- "incomplete_draws"
  out
}

## Candidate cells of an apesens() result (full sample: $details; bootstrap:
## attr($details, "per_boot")), one row per label.
.sim_cells <- function(df, res) {
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  n <- nrow(df)
  rep_col <- if (!is.null(df$boot_rep)) df$boot_rep else rep(0L, n)
  if (identical(res$treatment_type, "binary")) {
    sp <- as.integer(df$sign_prod)
    out <- data.frame(benchmark = as.character(df$benchmark),
                      k = as.numeric(df$k), sp = sp,
                      label = paste0("sp=", sp),
                      value = as.numeric(df$ape), boot_rep = rep_col,
                      stringsAsFactors = FALSE)
  } else if (identical(res$mode, "structural_range")) {
    sp <- as.integer(df$s_T * df$s_Y)
    rho <- if (!is.null(df$rho_label)) as.character(df$rho_label)
           else as.character(df$cor_XU)
    root <- if (!is.null(df$root)) as.integer(df$root) else rep(1L, n)
    out <- data.frame(benchmark = as.character(df$benchmark),
                      k = as.numeric(df$k), sp = sp,
                      label = paste0("rho=", rho, "|sp=", sp, "|root=", root),
                      value = as.numeric(df$ape), boot_rep = rep_col,
                      stringsAsFactors = FALSE)
  } else if (identical(res$mode, "observable")) {
    sp <- as.integer(df$s_T * df$s_Y)
    out <- data.frame(benchmark = as.character(df$benchmark),
                      k = as.numeric(df$kT), sp = sp,
                      label = paste0("sp=", sp),
                      value = as.numeric(df$ape), boot_rep = rep_col,
                      stringsAsFactors = FALSE)
    ## After 0.9.3: a multiple of observable mode is the PAIR (kT, kY).
    ## Keying on kT alone merged c(1, 1) with c(1, 2) and dropped the latter.
    out$kY <- as.numeric(df$kY)
  } else {
    stop("mode = 'structural_strict' reports one value per multiple; use ",
         "its pointwise interval.")
  }
  if (is.null(out$kY)) out$kY <- out$k
  out$kkey <- paste(out$k, out$kY, sep = "|")
  ## (s_T, s_Y) = (1, 1) and (-1, -1) are the same candidate
  out[!duplicated(out[, c("benchmark", "kkey", "label", "boot_rep")]), ,
      drop = FALSE]
}

apesens_simultaneous <- function(result, boot, alpha = NULL,
                                 branch = NULL) {
  if (!inherits(result, "apesens_result") ||
      !inherits(boot, "apesens_result")) {
    stop("`result` and `boot` must be apesens() results.")
  }
  if (isTRUE(result$bootstrap) || !isTRUE(boot$bootstrap)) {
    stop("`result` must be the full-sample call and `boot` the same call ",
         "with bootstrap = TRUE.")
  }
  same <- identical(result$mode, boot$mode) &&
    identical(result$treatment, boot$treatment) &&
    identical(result$benchmark, boot$benchmark) &&
    isTRUE(all.equal(result$k_grid, boot$k_grid)) &&
    isTRUE(all.equal(result$cor_XU_grid, boot$cor_XU_grid)) &&
    identical(result$n_obs, boot$n_obs)
  if (!same) {
    stop("`boot` is not the bootstrap of the call that produced `result` ",
         "(mode, treatment, benchmark, k, cor_XU or n differ).")
  }
  per_boot <- attr(boot$details, "per_boot")
  if (is.null(per_boot)) {
    stop("`boot$details` has no per-resample table (attribute 'per_boot').")
  }
  n_boot <- as.integer(attr(boot$details, "n_boot"))
  if (is.null(alpha)) alpha <- attr(boot$details, "alpha")
  if (is.null(alpha)) alpha <- 0.05
  .check_alpha(alpha)
  binary <- identical(result$treatment_type, "binary")
  if (is.null(branch)) branch <- if (binary) "both" else "toward_zero"
  branch <- match.arg(branch, c("toward_zero", "both"))
  direction <- sign(result$naive$ape)
  if (direction == 0) direction <- 1

  full <- .sim_cells(result$details, result)
  pb <- .sim_cells(per_boot, boot)
  if (branch == "toward_zero") {
    full <- full[full$sp == direction, , drop = FALSE]
    pb <- pb[pb$sp == direction, , drop = FALSE]
  }
  if (is.null(full) || nrow(full) == 0L) {
    stop("`result` has no cell on the sign branch that moves the estimate ",
         "toward zero: it was computed with `signs` that leave that branch ",
         "out. Use branch = \"both\", or run apesens() with the default ",
         "`signs`.")
  }
  cells <- unique(full[, c("benchmark", "k", "kY", "kkey")])
  pairs <- any(cells$k != cells$kY)
  rows <- lapply(seq_len(nrow(cells)), function(i) {
    f <- full[full$benchmark == cells$benchmark[i] &
                full$kkey == cells$kkey[i], , drop = FALSE]
    b <- pb[pb$benchmark == cells$benchmark[i] & pb$kkey == cells$kkey[i], ,
            drop = FALSE]
    cand <- f[is.finite(f$value), , drop = FALSE]
    n_not_eval <- nrow(f) - nrow(cand)
    base <- data.frame(
      benchmark = cells$benchmark[i], k = cells$k[i],
      range_lo = NA_real_, range_hi = NA_real_,
      int_lo = NA_real_, int_hi = NA_real_, level = 1 - alpha,
      n_candidates = nrow(cand), n_not_evaluable = n_not_eval,
      n_boot = n_boot, n_complete = 0L, n_incomplete = n_boot,
      n_extra = 0L, status = "no_candidate", stringsAsFactors = FALSE)
    if (nrow(cand) == 0L) return(base)
    est <- stats::setNames(cand$value, cand$label)
    draws <- matrix(NA_real_, n_boot, length(est),
                    dimnames = list(NULL, names(est)))
    ok <- b$label %in% names(est) & b$boot_rep >= 1L & b$boot_rep <= n_boot
    draws[cbind(b$boot_rep[ok], match(b$label[ok], names(est)))] <-
      b$value[ok]
    ## resamples with a candidate that the full sample does not have
    extra <- b[!(b$label %in% names(est)) & is.finite(b$value), , drop = FALSE]
    si <- simultaneous_interval(est, draws, alpha = alpha)
    base$range_lo <- si$range_lo; base$range_hi <- si$range_hi
    base$int_lo <- si$lo; base$int_hi <- si$hi
    base$n_complete <- si$n_complete; base$n_incomplete <- si$n_incomplete
    base$n_extra <- length(unique(extra$boot_rep))
    base$status <- if (n_not_eval > 0L && si$status == "ok") {
      "grid_partly_infeasible"
    } else si$status
    base
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  ## the outcome-side multiple, shown only when (kT, kY) pairs were asked for
  ## (`k` is then kT)
  if (pairs) out$kY <- cells$kY
  if (any(out$n_incomplete > 0L & out$n_complete > 0L)) {
    warning("Some resamples lost a candidate (a grid point or root that is ",
            "not evaluable in that resample); they cannot supply the joint ",
            "statistic and are not used. See n_incomplete: the interval is ",
            "regular only when every candidate exists in every resample.",
            call. = FALSE)
  }
  attr(out, "branch") <- branch
  attr(out, "alpha") <- alpha
  class(out) <- c("apesens_simultaneous", "data.frame")
  out
}

print.apesens_simultaneous <- function(x, digits = 4, ...) {
  cat(sprintf("\nSimultaneous %g%% intervals for the sensitivity range (%s)\n\n",
              100 * (1 - attr(x, "alpha")),
              if (identical(attr(x, "branch"), "both")) "both sign products"
              else "branch toward zero"))
  print.data.frame(x, row.names = FALSE, digits = digits)
  if (any(x$status != "ok")) {
    cat("\n  status other than 'ok': the interval is not regular there.\n",
        "  incomplete_draws       some resamples lost a candidate (n_incomplete);\n",
        "                         the interval uses the complete ones only\n",
        "  grid_partly_infeasible some grid points are not evaluable in the full\n",
        "                         sample (n_not_evaluable) and are not candidates\n",
        "  no_candidate / no_complete_draws   no interval\n", sep = "")
  }
  invisible(x)
}
