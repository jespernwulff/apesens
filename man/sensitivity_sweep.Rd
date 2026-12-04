\name{sensitivity_sweep}
\alias{sensitivity_sweep}
\alias{eval_grid_point}
\alias{solve_target_b}
\alias{worst_case_pointwise}
\title{Grid Sensitivity Sweep and Helpers}
\description{
  Core grid-evaluation engine. For every cell of a 2D grid in
  \eqn{(R^2_T, R^2_Y)} and each sign pair, evaluates the implied APE of
  a confounder \eqn{U} with those partial \eqn{R^2}s and returns it with
  its delta-method SE (closed form by default; see \code{engine}). With
  \code{engine = "construction"} it constructs a synthetic \eqn{U} with
  those targets and fits the augmented probit; \code{eval_grid_point}
  and \code{solve_target_b} are the building blocks of that engine.
  Most applied users will
  instead call \code{\link{apesens}} or \code{\link{benchmark_structural_range}},
  which wrap this engine.
}
\usage{
sensitivity_sweep(Y, T_vec, X_design, naive_fit,
                  r2_T_grid, r2_Y_ach_grid,
                  signs = list(c(1L, 1L), c(1L, -1L),
                               c(-1L, 1L), c(-1L, -1L)),
                  seed = 1L,
                  vcov_fun = stats::vcov,
                  engine = c("closed_form", "construction"),
                  verbose = FALSE)

eval_grid_point(basis, a, b, s_T, s_Y, Y, T_vec, X_design,
                vcov_fun = stats::vcov)

solve_target_b(basis, a, b_star_achieved, s_T, s_Y, Y, T_vec, X_design,
               b_lower = 1e-4,
               b_upper_probes = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                                  0.6, 0.7, 0.8, 0.85),
               tol = 1e-3)

worst_case_pointwise(sens_table, naive_ape)
}
\arguments{
  \item{Y, T_vec, X_design}{Response, treatment, design matrix (with
    intercept).}
  \item{naive_fit}{Fitted naive probit.}
  \item{r2_T_grid, r2_Y_ach_grid}{Numeric vectors specifying the treatment-
    and outcome-side R^2 grid axes. The outcome side is the achieved
    value: the closed form is evaluated at it directly, and the
    construction engine root-finds the construction target that
    achieves it.}
  \item{signs}{Sign-pair list controlling the direction of U on treatment
    and outcome.}
  \item{seed}{Integer seed for the orthogonal-basis construction. Has no
    effect on the results of the closed-form engine.}
  \item{vcov_fun}{Covariance-estimator function (see \code{\link{apesens}}).}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default; v0.8.0) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). For a binary treatment \code{"closed_form"} evaluates
    each coordinate with the fixed-correlation bivariate probit of
    \code{\link{binary_fixed_r}} (since 0.9.0).}
  \item{verbose}{Progress messages.}
  \item{basis}{An orthogonal basis returned by
    \code{build_orthogonal_basis}.}
  \item{a, b}{Treatment- and outcome-side R^2 targets for a single cell.}
  \item{b_star_achieved}{Target achieved R^2_Y for the root finder.}
  \item{b_lower, b_upper_probes, tol}{Root-finder controls.}
  \item{s_T, s_Y}{Sign-pair components.}
  \item{sens_table}{Output of \code{sensitivity_sweep}.}
  \item{naive_ape}{Naive APE point estimate (sets the "direction toward
    zero").}
}
\value{
  \code{sensitivity_sweep}: data frame with one row per
  (a, b_star, sign) cell. Columns: APE, SE, t, achieved R^2s, convergence
  flag, and (v0.9.3) \code{se_coef} and \code{se_full}, the coefficient-only
  and the full standard error (see \code{\link{apesens}}). Under the
  closed-form engine \code{b_target} is \code{NA} and the achieved
  \eqn{R^2} columns repeat the coordinate.

  \code{worst_case_pointwise}: collapses the four sign rows per
  (a, b_star) to the most-adversarial-toward-zero entry.

  \code{eval_grid_point} (construction engine): a list with the
  construction targets \code{a} and \code{b}, the sign pair \code{s_T},
  \code{s_Y}, \code{ape}, \code{se}, \code{t}, \code{delta_aug} (the
  coefficient on the constructed \eqn{U} in the augmented probit), the
  achieved \code{r2_T_ach} and \code{r2_Y_ach}, and \code{converged}.

  \code{solve_target_b} (construction engine): one number, the
  construction target \code{b} at which the achieved outcome-side
  \eqn{R^2} equals \code{b_star_achieved}; \code{NA} when the probes do
  not bracket such a value, and 0 when \code{b_star_achieved <= 0}.
}
\seealso{
  \code{\link{apesens}}, \code{\link{benchmark_structural_range}},
  \code{\link{bootstrap_structural_range}}.
}
\keyword{models}
