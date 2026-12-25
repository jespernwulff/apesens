\name{bootstrap_structural_range}
\alias{bootstrap_structural_range}
\alias{bootstrap_outer_envelope}
\title{Sample-Distribution-Aware Bootstrap CI for Mode 3}
\description{
  Wraps \code{\link{benchmark_structural_range}} in a case (or cluster)
  bootstrap. Resamples the data with replacement \code{n_boot} times,
  re-runs the structural-range query on each replicate, and aggregates
  per-cell APE distributions into mean, SD, and empirical [alpha/2,
  1-alpha/2] quantiles.

  This answers "where would the APE land if I re-collected my data?":
  the naive probit is refitted and the benchmark re-estimated in every
  resample, so the spread reflects data-sampling variability.

  When \code{cluster} is supplied, samples whole clusters with replacement
  (cluster bootstrap), preserving intracluster correlation. Otherwise uses
  case (row) bootstrap.

  Resamples that give no result are left out, and one warning says how
  many. Called on a
  binary treatment the function warns that it uses the simulation-based
  inversion, which \code{\link{apesens}} does not use; use
  \code{apesens(..., bootstrap = TRUE)} there.
}
\usage{
bootstrap_structural_range(Y, T_vec, X_design,
                           benchmarks = NULL,
                           groups = NULL,
                           cor_XU_grid = seq(0, 0.3, by = 0.1),
                           k = c(1),
                           signs = list(c(1L, 1L), c(1L, -1L),
                                        c(-1L, 1L), c(-1L, -1L)),
                           n_boot = 200,
                           alpha = 0.05,
                           construction_seed = 1L,
                           cap_r2 = 0.95,
                           vcov_fun = stats::vcov,
                           cluster = NULL,
                           boot_seed = 20260516,
                           group_interpretation = c("structural", "observable"),
                           engine = c("closed_form", "construction"),
                           n_cores = 1L,
                           progress = TRUE,
                           verbose = FALSE)

bootstrap_outer_envelope(boot_agg, sign_filter = NULL,
                         collapse_signs_via = c("worst_min", "mean"))
}
\arguments{
  \item{Y, T_vec, X_design}{Response, treatment, design (with intercept).}
  \item{benchmarks, groups, cor_XU_grid, k, signs, construction_seed,
    cap_r2}{Passed through to
    \code{\link{benchmark_structural_range}} on each replicate.
    Supply \code{groups = list(name = c("X1", "X2"))} for grouped
    structural-equivalence (continuous treatments only).}
  \item{vcov_fun}{Not applied: the replicates supply values only, and
    their standard errors (model-based, in the per-replicate table) are
    not used.}
  \item{n_boot}{Number of bootstrap replicates. Default 200.}
  \item{alpha}{Significance level for the empirical quantile CI.}
  \item{cluster}{Optional length-n vector of cluster IDs. When supplied,
    cluster bootstrap is used. Missing IDs are an error.}
  \item{boot_seed}{Seed controlling the bootstrap sampling.}
  \item{group_interpretation}{For grouped structural-equivalence:
    \code{"structural"} (default) or \code{"observable"}. Passed
    through to \code{\link{benchmark_structural_range}}.}
  \item{n_cores}{Integer. If \code{> 1}, runs the bootstrap
    replicates on a PSOCK cluster of \code{min(n_cores, n_boot)}
    workers. Resample indices are pre-generated, so results are
    deterministic regardless of worker order.}
  \item{progress}{Logical (default \code{TRUE}). Show a progress bar
    over the bootstrap replicates. Serial runs use a base-R
    \code{utils::txtProgressBar}; parallel runs (\code{n_cores > 1})
    show a bar when the suggested \pkg{pbapply} package is installed
    and otherwise run without one. Set \code{FALSE} for quiet runs.}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). For a binary treatment \code{"closed_form"} evaluates
    each coordinate with the fixed-correlation bivariate probit of
    \code{\link{binary_fixed_r}}.}
  \item{verbose}{Logical. Emit high-level progress messages
    (bootstrap kind, worker count). Independent of \code{progress}.}
  \item{boot_agg}{Output of \code{bootstrap_structural_range}.}
  \item{sign_filter}{Optional \code{c(s_T, s_Y)} to restrict the envelope
    to one sign direction.}
  \item{collapse_signs_via}{How to combine over signs. \code{"worst_min"}
    takes min of ape_lo and max of ape_hi (union); \code{"mean"} averages.}
}
\value{
  \code{bootstrap_structural_range}: data frame indexed by
  (benchmark, k, cor_XU, s_T, s_Y, root) with mean, SD, and empirical CI
  of the APE across bootstrap replicates (\code{ape_mean}, \code{ape_sd},
  \code{ape_lo}, \code{ape_hi}) and the number of replicates with a value
  for the cell (\code{n_boot_ok}). \code{rho_label} is the printed form
  of the correlation prior and is the key actually used (\code{cor_XU} is
  \code{NA} for a per-member prior); \code{root} labels the solutions of
  one sign branch and is part of the key. Attributes:
  \code{per_boot} (the stacked per-replicate tables of
  \code{\link{benchmark_structural_range}}, with \code{boot_rep}),
  \code{n_boot}, \code{n_boot_successful}, \code{alpha} and
  \code{boot_kind}.

  \code{bootstrap_outer_envelope}: data frame with one row per
  (benchmark, k) giving the outer envelope across cor_XU values
  (\code{ape_envelope_lo}, \code{ape_envelope_hi}, \code{width}).
}
\note{
  Cost scales linearly with \code{n_boot}. With the default closed-form
  engine the default settings (200 replicates, one benchmark) took about
  a minute on one core at n = 2000. The construction engine refits an
  augmented probit several times per cell and is considerably slower.
}
\seealso{
  \code{\link{apesens}} with \code{bootstrap = TRUE} is the recommended
  user interface.
  \code{\link{apesens}} with \code{bootstrap = TRUE} for the binary-T
  analog.
}
\keyword{models}
