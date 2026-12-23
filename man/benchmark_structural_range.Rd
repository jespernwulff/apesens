\name{benchmark_structural_range}
\alias{benchmark_structural_range}
\title{Structural-Equivalence Sensitivity Over a Cor(U, X) Prior Range (Mode 3)}
\description{
  For each value in the supplied grid of correlations between \eqn{U}
  and the benchmark's residual on the other control variables, and each
  multiplier \code{k}, computes the implied (R^2_T, R^2_Y) targets under
  the structural-identity assumption and evaluates the implied APE
  at those targets (closed form by default; see \code{engine}). Returns
  the implied APE for every
  (benchmark, k, cor_XU, sign) combination.

  This is the computation behind Mode 3 of \code{\link{apesens}}
  (\code{mode = "structural_range"}), which is the recommended
  interface: an APE range conditional on a prior
  belief about how correlated the omitted confounder is with the benchmark.

  For binary T, use \code{\link{apesens}}, which evaluates binary
  treatments with \code{\link{binary_fixed_r}}. Called directly on a
  binary T, this function evaluates each coordinate with the same
  fixed-correlation bivariate probit, at targets from the simulation-based
  structural inversion, whose simulation step treats the benchmark as
  standard normal; grouped
  benchmarks are rejected for binary T. Such a call gives a warning
  that says so.
}
\usage{
benchmark_structural_range(Y, T_vec, X_design, naive_fit = NULL,
                           benchmarks = NULL,
                           groups = NULL,
                           cor_XU_grid = seq(0, 0.4, by = 0.1),
                           k = c(1, 2, 3),
                           signs = list(c(1L, 1L), c(1L, -1L),
                                        c(-1L, 1L), c(-1L, -1L)),
                           seed = 1L,
                           cap_r2 = 0.95,
                           vcov_fun = stats::vcov,
                           gamma_max = NULL,
                           group_interpretation = c("structural", "observable"),
                           engine = c("closed_form", "construction"),
                           verbose = FALSE)
}
\arguments{
  \item{Y}{Binary response vector (0/1).}
  \item{T_vec}{Treatment vector (continuous, or binary coded 0/1; see
    Description for binary treatments).}
  \item{X_design}{Design matrix including the intercept column.}
  \item{naive_fit}{Optional pre-fitted naive probit. If NULL, refit.}
  \item{benchmarks}{Character vector of single-variable benchmark covariate
    names. Default: all non-intercept columns of \code{X_design} if
    \code{groups} is also NULL.}
  \item{groups}{Optional named list of character vectors. Each element is a
    group of covariate names whose joint observable
    (\eqn{R^2_T}, \eqn{R^2_Y}) is inverted via
    \code{\link{implied_structural_identity_targets_group}} to give the
    implied structural targets for a hypothetical single confounder as
    strong as the bundle.}
  \item{cor_XU_grid}{Numeric vector. User-supplied prior range for the
    correlation between \eqn{U} and the residual of \eqn{X_j} from its
    regression on the other control variables (see \code{cor_XU} in
    \code{\link{apesens}}). For a group of two or more variables the size
    of a value is the largest multiple correlation of \eqn{U} with the
    group and its sign selects the strongest (negative) or the weakest
    (positive) confounding. A list of named vectors gives one correlation
    per member.}
  \item{k}{Strength multipliers, applied to both legs. The benchmark's
    loadings are recovered under each \code{k}; infeasible cells
    get \code{NA} and a \code{status}.}
  \item{signs}{List of c(s_T, s_Y) sign pairs.}
  \item{seed}{Seed for the orthogonal-basis construction.}
  \item{cap_r2}{Upper bound on partial-R^2 targets. Not applied to an exact
    structural solution under the closed-form engine.}
  \item{vcov_fun}{Function mapping a glm fit to a covariance matrix.}
  \item{gamma_max}{Bound on the benchmark's structural outcome loading. \code{NULL}
    (default): no bound for a continuous treatment, whose inversion is a closed form
    with feasibility condition \eqn{R^2_Y < 1}; 20 for the root-finder of the binary
    path.}
  \item{group_interpretation}{For grouped benchmarks: \code{"structural"}
    (default) transforms the bundle's joint observable partial
    \eqn{R^2}s into the bundle's joint \emph{structural} strength (the
    latent-attenuation-aware inversion); \code{"observable"} anchors at
    the observable joint \eqn{R^2}s directly (equivalent to grouped
    Mode 1). Ignored for single-variable benchmarks.}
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
}
\value{
  Data frame indexed by (benchmark, k, cor_XU, s_T, s_Y, root) with APE,
  SE, t-statistic, implied targets, recovered structural parameters,
  achieved partial R^2s, and convergence flags. \code{root} labels the
  solutions of one sign branch (more than one can occur for a group at
  \code{k > 1}); \code{own_branch} says whether the sign branch is the
  hypothesis itself; \code{se_coef} and \code{se_full} are the
  coefficient-only and the full standard error (see \code{\link{apesens}}).
  For groups with a scalar prior other than zero the attribute
  \code{member_cor} lists the member correlations behind each cell.
}
\seealso{
  \code{\link{apesens}} for the high-level wrapper.
  \code{\link{implied_structural_identity_targets}} for the analytical
  inversion that computes the implied targets.
  \code{\link{bootstrap_structural_range}} for sample-distribution-aware
  inference.
}
\keyword{models}
