\name{multi_seed_mc}
\alias{benchmark_structural_range_mc}
\alias{mc_outer_envelope}
\alias{benchmark_structural}
\title{Multi-Seed MC and Experimental Structural-Equivalence Variants}
\description{
  \itemize{
    \item \code{benchmark_structural_range_mc}: runs
      \code{\link{benchmark_structural_range}} with the construction
      engine (\code{engine = "construction"}, fixed inside the function)
      under multiple construction
      seeds and aggregates per-cell APE into mean / SD / empirical quantiles.
      Quantifies the construction-noise stability of that engine given
      the data. The default closed-form engine has no construction and
      no seed dependence, so the diagnostic does not apply to results
      obtained with it. Does NOT account for data-sampling variability
      (for that, use
      \code{\link{bootstrap_structural_range}}). Called on a binary
      treatment it warns that the simulation-based inversion it then
      uses was replaced in \code{\link{apesens}}.
    \item \code{mc_outer_envelope}: collapses a multi-seed aggregate over
      the cor_XU grid into a single envelope per (benchmark, k).
    \item \code{benchmark_structural} [DEPRECATED as of v0.8.1]:
      iterative fixed-point attempt at structural-equivalence
      sensitivity. Empirically diverges in regimes where the
      constructed U becomes near-collinear with X in the augmented
      model. Calling it now emits a formal deprecation warning
      (\code{.Deprecated}); it will be removed in a future release.
      Use the analytical inversion in
      \code{\link{implied_structural_identity_targets}} instead.
  }
}
\usage{
benchmark_structural_range_mc(Y, T_vec, X_design, naive_fit = NULL,
                              benchmarks = NULL,
                              cor_XU_grid = seq(0, 0.3, by = 0.1),
                              k = c(1),
                              signs = list(c(1L, 1L), c(1L, -1L),
                                           c(-1L, 1L), c(-1L, -1L)),
                              n_seeds = 30,
                              seed_start = 1L,
                              alpha = 0.05,
                              cap_r2 = 0.95,
                              vcov_fun = stats::vcov,
                              verbose = FALSE)

mc_outer_envelope(mc_agg, sign_filter = NULL,
                  collapse_signs_via = c("worst_min", "mean"))

benchmark_structural(Y, T_vec, X_design, naive_fit,
                     benchmarks = NULL,
                     benchmark_table = NULL,
                     k = c(1, 2, 3),
                     signs = list(c(1L, 1L), c(1L, -1L),
                                  c(-1L, 1L), c(-1L, -1L)),
                     seed = 1L,
                     max_iter = 25,
                     tol = 1e-4,
                     cap_r2 = 0.95,
                     vcov_fun = stats::vcov,
                     verbose = FALSE)
}
\arguments{
  \item{Y, T_vec, X_design, naive_fit, benchmarks, benchmark_table,
    cor_XU_grid, k, signs, cap_r2, vcov_fun, verbose}{See
    \code{\link{benchmark_structural_range}}.}
  \item{n_seeds, seed_start}{Multi-seed controls.}
  \item{alpha}{Significance level for the empirical quantile CI.}
  \item{mc_agg}{Output of \code{benchmark_structural_range_mc}.}
  \item{sign_filter, collapse_signs_via}{Envelope-construction options.}
  \item{seed}{Construction seed for the experimental iterative variant.}
  \item{max_iter, tol}{Iterative-method controls (rarely converge usefully;
    see Description).}
}
\value{
  \code{benchmark_structural_range_mc}: data frame with one row per
  (benchmark, k, cor_XU, s_T, s_Y) and columns \code{n_seeds_ok},
  \code{ape_mean}, \code{ape_sd}, \code{ape_lo}, \code{ape_hi} (mean, SD
  and empirical \code{alpha/2} and \code{1 - alpha/2} quantiles of the
  APE across seeds), \code{se_mean}, \code{r2_T_target_mean},
  \code{r2_Y_target_mean} and \code{gamma_struct_mean}. Attributes:
  \code{per_seed} (the stacked per-seed tables of
  \code{\link{benchmark_structural_range}}, with \code{seed}),
  \code{n_seeds} and \code{alpha}.

  \code{mc_outer_envelope}: data frame with one row per (benchmark, k)
  and columns \code{ape_envelope_lo}, \code{ape_envelope_hi},
  \code{width}.

  \code{benchmark_structural}: data frame with one row per benchmark,
  multiplier pair and sign pair: \code{kT}, \code{kY}, \code{k_label},
  \code{iter_converged}, \code{n_iter}, \code{cap_active}, the final
  coordinate (\code{a}, \code{b_star}) and the other columns of
  \code{\link{sensitivity_sweep}} evaluated there.
}
\seealso{
  \code{\link{benchmark_structural_range}} for the working continuous-T
  Mode 3 entry. \code{\link{bootstrap_structural_range}} for intervals
  that include the sampling variation of the benchmark's estimated
  strength.
}
\keyword{models}
