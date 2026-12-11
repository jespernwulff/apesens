\name{benchmark_sensitivity}
\alias{benchmark_sensitivity}
\alias{benchmark_worst_case}
\alias{print_benchmark_summary}
\title{Observable-Strength Benchmark Sensitivity (Mode 1)}
\description{
  Computes the implied APE for a hypothetical confounder with the same
  observable partial R-squareds as a chosen benchmark covariate
  X_j, multiplied by user-supplied \code{k}. This is the sensemakr-style
  benchmark: "what if an omitted confounder were k times as strong as
  X_j in the naive model?"

  Mode 1 of \code{\link{apesens}} (\code{mode = "observable"} with a
  continuous treatment). Assumption-light: anchors at
  the naive probit's coefficient on X_j. Does NOT deliver structural-
  equivalence semantics -- for that, see
  \code{\link{benchmark_structural_range}} (Mode 3).
}
\usage{
benchmark_sensitivity(Y, T_vec, X_design, naive_fit,
                      benchmark_table = NULL,
                      benchmarks = NULL,
                      k = c(1, 2, 3),
                      signs = list(c(1L, 1L), c(1L, -1L),
                                   c(-1L, 1L), c(-1L, -1L)),
                      seed = 1L,
                      cap_r2 = 0.95,
                      vcov_fun = stats::vcov,
                      engine = c("closed_form", "construction"),
                      verbose = FALSE)

benchmark_worst_case(bench_sens, naive_ape)

print_benchmark_summary(bench_wc, naive_ape, naive_se, alpha = 0.05)
}
\arguments{
  \item{Y, T_vec, X_design}{Response, treatment, and design (with intercept).}
  \item{naive_fit}{Fitted naive probit (Y ~ T + X without U).}
  \item{benchmark_table}{Output of \code{benchmark_covariates}.
    Computed internally if NULL.}
  \item{benchmarks}{Character vector of covariate names to use as anchors.}
  \item{k}{Strength multipliers. Numeric scalar or vector for symmetric
    \code{k_T = k_Y = k}, or a list of \code{c(k_T, k_Y)} for asymmetric.}
  \item{signs}{Sign-pair list.}
  \item{seed}{RNG seed for the construction.}
  \item{cap_r2}{Cap on k * R^2_bench (default 0.95). A product between
    the cap and one is evaluated at the cap and flagged in the column
    \code{capped}. When the product reaches one, on either leg, the row
    is flagged and has \code{NA} values: no omitted variable has that
    strength.}
  \item{vcov_fun}{Covariance-estimator function.}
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
  \item{verbose}{Progress messages.}
  \item{bench_sens}{Output of \code{benchmark_sensitivity}.}
  \item{naive_ape, naive_se}{Naive APE point and SE for reference.}
  \item{bench_wc}{Output of \code{benchmark_worst_case}.}
  \item{alpha}{Significance level for the worst-case table print.}
}
\value{
  \code{benchmark_sensitivity}: data frame with rows per (benchmark, k, sign).

  \code{benchmark_worst_case}: collapses the four sign rows per (benchmark, k)
  to the worst-case-toward-zero (most adversarial relative to the naive
  estimate's sign).

  \code{print_benchmark_summary}: side-effect printing only.
}
\seealso{
  \code{\link{apesens}}, \code{\link{benchmark_structural_range}}.
}
\keyword{models}
