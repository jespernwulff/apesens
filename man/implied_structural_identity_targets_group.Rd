\name{implied_structural_identity_targets_group}
\alias{implied_structural_identity_targets_group}
\title{Structural-Identity Inversion for Grouped Benchmarks}
\description{
  Inversion of a grouped benchmark into the implied (\eqn{R^2_T},
  \eqn{R^2_Y}) targets of a single hypothetical confounder \eqn{U} as
  strong as the bundle.

  With the default \code{interpretation = "structural"} the confounder
  has \eqn{k} times the group's strength in the structural equations,
  where strength is the standard deviation of the group's contribution
  (given the other controls) to the treatment equation and to the latent
  outcome index. The group's loadings are recovered, under the stated
  \code{cor_XU} and \code{k}, from the regression of the treatment on
  the group, the group's naive probit coefficients and the observed
  \code{Var(T | X)}; see the \code{k} argument and the sections below.
  The group's joint observable partial \eqn{R^2}s are not an input on
  this path.

  With \code{interpretation = "observable"} the group's joint partial
  \eqn{R^2_{T,\mathrm{group}}} (treatment side) and joint latent-scale
  \eqn{R^2_{Y,\mathrm{group}}} (outcome side) are treated as the
  observable fingerprint of \eqn{U}. The inversion solves
  \deqn{R^2_{T,\mathrm{group}} = \pi^2 (1-\rho^2) / (1 + \pi^2 (1-\rho^2))}
  \deqn{R^2_{Y,\mathrm{group}} = \gamma^2 (1-\rho^2) /
        (1 + (1-\rho^2)(\pi^2 + \gamma^2))}
  for \eqn{(\pi, \gamma)} under a scalar
  \eqn{\rho = \mathrm{Cor}(X_j, U)}; the targets are the same two
  expressions at \eqn{(k \pi, k \gamma)}, so at \eqn{k = 1} they equal the
  observed joint \eqn{R^2}s.

  Used internally by \code{\link{benchmark_structural_range}} when
  \code{groups} is non-NULL, and via \code{\link{apesens}} when
  \code{benchmark} is a named list and \code{mode = "structural_range"}.

  Continuous treatments only. For a binary treatment use
  \code{\link{apesens}}, which anchors a group at its latent partial
  \eqn{R^2}s.

  Two forms of \code{cor_XU} are supported:
  \itemize{
    \item Scalar: applied uniformly to all bundle members.
    \item Named numeric vector: one correlation per member (requires
      \code{interpretation = "structural"}).
  }
  Under \code{interpretation = "structural"} both forms use the same
  inversion; a scalar is expanded to a uniform per-member correlation.
}
\usage{
implied_structural_identity_targets_group(group_name, group_members,
                                          Y, T_vec, X_design,
                                          naive_fit = NULL,
                                          cor_XU = 0, k = 1,
                                          vcov_fun = stats::vcov,
                                          benchmark_table = NULL,
                                          interpretation = c(
                                            "structural", "observable"))
}
\arguments{
  \item{group_name}{Character. Name of the group (used for labeling).}
  \item{group_members}{Character vector. Variable names in the group.}
  \item{Y, T_vec, X_design}{Response, treatment, design (with intercept).}
  \item{naive_fit}{Optional pre-fitted naive probit. Refit if NULL.}
  \item{cor_XU}{Either a scalar (uniform across bundle members) OR a
    named numeric vector with one entry per group member. Under
    \code{interpretation = "structural"} both forms use the same
    inversion (see the section on the v0.8.0 corrections); the
    named-vector form requires that interpretation.}
  \item{k}{Numeric. Strength multiplier (k = 1 = group-equivalent). Since
    0.9.3 the group's loadings are recovered under this \code{k}: the
    treatment loading \eqn{x} and the normalized outcome loading \eqn{z}
    solve two successive quadratics with \eqn{k} inside, and every
    admissible root is returned in \code{solutions} (see Value). The
    other fields describe the
    first solution of each orientation. A group of one follows the signed
    single-benchmark rule of
    \code{\link{implied_structural_identity_targets}}.}
  \item{vcov_fun}{Covariance estimator (see \code{\link{apesens}}).}
  \item{benchmark_table}{Optional precomputed benchmark table (output of
    \code{\link{benchmark_covariates}}). If supplied and contains a row for
    \code{group_name}, the joint \eqn{R^2}s are read from it; otherwise
    they are computed fresh. Used only with
    \code{interpretation = "observable"}.}
  \item{interpretation}{One of \code{"structural"} (default, attenuation-
    corrected) or \code{"observable"} (= grouped Mode 1 at k=1). The
    multivariate-rho path requires \code{"structural"}.}
}
\section{v0.8.0 corrections (important)}{
The scalar-rho \code{"structural"} interpretation no longer uses the
r/(1-r) heuristic chain (which ignored OVB-through-T on both legs and
applied no de-dilution on the T side); it now routes through the same
corrected joint inversion as the multivariate-rho path, with a uniform
per-member correlation. A single-member group therefore reproduces the
single-variable Mode 3 inversion exactly. The multivariate-rho
recovery itself was rewritten: corrected T-side bilinear forms (exact
for correlated bundles, not only at \code{Sigma_T = I}), corrected
conditional-expectation coefficients on the Y side, sign-consistent
root selection, and the observed \code{Var(T | X)} in place of the
unit normalization. The \code{"observable"} interpretation is
unchanged.
}

\value{
  List with components
  \itemize{
    \item \code{pi}, \code{gamma_struct}: recovered structural parameters
      under the inversion. Under the structural interpretation they are
      the confounder's treatment and outcome loading divided by \code{k}
      (the group's own strength); for a one-member group, the signed
      loadings of \code{\link{implied_structural_identity_targets}}.
    \item \code{r2_T}, \code{r2_Y}: implied partial-\eqn{R^2} targets
      at the supplied \eqn{k}, for use in
      \code{\link{benchmark_structural_range}} /
      \code{\link{sensitivity_sweep}}.
    \item \code{r2_T_group_obs}, \code{r2_Y_group_obs}: the observed joint
      \eqn{R^2}s used as the inversion input (only for
      \code{interpretation = "observable"}; \code{NA} otherwise).
    \item \code{cor_XU}, \code{k}, \code{group_members}, \code{n_vars},
      \code{treatment_type}, \code{interpretation}
      (\code{"structural_multirho"} or \code{"observable"}): bookkeeping.
    \item \code{status}: \code{"ok"} if successful, else a diagnostic flag.
    \item \code{r2_Y_opp}, \code{gamma_struct_opp}, \code{status_opp}
      (structural interpretation, v0.9.1): the outcome-side solution for
      sign branches with \eqn{s_T s_Y = -1}; see the section on outcome-side
      orientation. \code{r2_T} belongs to the first solution with
      \eqn{\gamma_U > 0}, or to the first solution of the other
      orientation when there is none.
    \item \code{solutions}, \code{n_solutions} (structural interpretation,
      two or more members): a data frame with every admissible solution
      under \code{k}, ordered by \code{x}, then \code{|z|}, and its number
      of rows. Columns: \code{root_T} (index of the treatment root),
      \code{x} and \code{y} (the confounder's treatment and outcome
      loading), \code{z} (the normalized outcome loading,
      \eqn{y / \sqrt{1 + v y^2}}), \code{orientation} (the sign of
      \code{z}, which is the sign product \eqn{s_T s_Y} of the solution),
      \code{r2_T}, \code{r2_Y}, \code{b_T} (slope of \eqn{U} on \eqn{T}
      given \eqn{X}), \code{v} (\code{Var(U | T, X)}) and \code{s2}
      (implied \code{Var(T | X, U)}). \code{solutions} is \code{NULL}
      when there is none.
    \item \code{r2_T_opp} (same case): the treatment-side target of the
      first solution with \eqn{\gamma_U < 0} (\code{NA} if there is
      none). It equals \code{r2_T} when the treatment side has one root,
      the regular case at \eqn{k = 1}.
    \item \code{q_pi}, \code{q_gamma_struct}, \code{V_X}, \code{V_U},
      \code{s2} (structural interpretation): the squares of \code{pi} and
      \code{gamma_struct}, \code{Var(U | X)} implied by \code{cor_XU},
      and \code{Var(U | T, X)} and the implied \code{Var(T | X, U)} of
      the first solution. \code{q_gamma_naive} is \code{NA}.
    \item \code{sign_product} (one-member group): as in
      \code{\link{implied_structural_identity_targets}}.
  }
}
\section{Outcome-side orientation (v0.9.1)}{
The structural identity fixes \eqn{\gamma_U^2}, not the sign of
\eqn{\gamma_U}. Relative to the orientation of \eqn{U} fixed on the treatment
side, the identity has one solution for each sign of \eqn{\gamma_U}, and the
two magnitudes differ.

For a \emph{single-member} group \eqn{U} is oriented like the benchmark:
\eqn{\gamma_U} takes the sign of the benchmark's naive coefficient, and that
one solution serves every sign branch. \code{gamma_struct} is signed, and
\code{r2_Y_opp} repeats \code{r2_Y}. This reproduces
\code{\link{implied_structural_identity_targets}} for either sign of either
loading.

For groups with \emph{two or more members} both orientations are returned.
\code{r2_Y} and \code{gamma_struct} are the solution with
\eqn{\gamma_U > 0}, used by sign branches with \eqn{s_T s_Y = +1};
\code{r2_Y_opp} and \code{gamma_struct_opp} are the solution with
\eqn{\gamma_U < 0}, used by branches with \eqn{s_T s_Y = -1}. With this
assignment the implied range mirrors exactly when the outcome is recoded as
\eqn{1 - Y}.

An orientation can be without a solution: the bundle's naive outcome
coefficients are then larger than a confounder of equal strength and that
orientation can produce. It gets status \code{"ceiling_exceeded"} and
\code{NA}, the grouped form of the single-variable feasibility ceiling. This
can happen for a strong bundle even when all loadings are positive.
\code{\link{apesens}} leaves such cells out of the range and does not report
the other orientation in their place.

Versions 0.8.0 to 0.9.0 always returned the root selected for
\eqn{\gamma_U > 0}, which was the wrong root for a one-member group loading
negatively on \eqn{Y}, made grouped results depend on the coding of
\eqn{Y}, and returned the other orientation's root under status
\code{"ok"} when no root with \eqn{\gamma_U > 0} existed.
}
\section{Root orientation (v0.8.3)}{
The treatment-side quadratic of the structural inversion has two roots. They
are the two orientations of the hypothetical confounder \eqn{U} at the stated
\code{cor_XU}: the structural model is invariant under
\eqn{(U, \pi_U, \gamma_U, \rho) \mapsto (-U, -\pi_U, -\gamma_U, -\rho)}, so the
other root at \eqn{\rho} equals the chosen root at \eqn{-\rho}. For a
\emph{single-member} group the root is sign-aligned with the member's own
loading on \eqn{T} (\code{sign(pi_U) == sign(pi_OLS)}), which reproduces
\code{\link{implied_structural_identity_targets}} exactly
(\eqn{\pi = \pi^{ols}/(1+\rho)}) for either sign of the loading; versions
before 0.8.3 took the nonnegative root unconditionally, which for a
negatively loading member has magnitude \eqn{|\pi^{ols}|/(1-\rho)} and answers
the single-variable question at \eqn{-\rho}. For groups with two or more
members the nonnegative root is taken: \eqn{U} is oriented to load
nonnegatively on \eqn{T}, and \code{cor_XU} is read relative to that
orientation. For a bundle whose members load on \eqn{T} with mixed signs no
single orientation matches every member, so sweep \code{cor_XU} over values
symmetric about zero (e.g. \code{c(-0.2, -0.1, 0, 0.1, 0.2)}).
}

\section{Methodological framing}{
  Under the assumptions
  \enumerate{
    \item \eqn{U} is a single scalar latent variable,
    \item Within the latent linear index, \eqn{U} enters additively with
      coefficient \eqn{\gamma}; in the treatment equation \eqn{U} enters
      additively with coefficient \eqn{\pi},
    \item \eqn{\mathrm{Cor}(X_j, U) = \rho} for some/any \eqn{X_j} in the
      group; the inversion treats the group as a proxy for a single
      structural factor,
  }
  the group as a whole is the benchmark. Under
  \code{interpretation = "observable"} the input is the group's joint
  observable \eqn{R^2}s: they
  measure how much variance the group jointly explains beyond the rest of
  the controls, which is exactly the strength a single \eqn{U} with those
  partial \eqn{R^2}s would have. Under the default \code{"structural"}
  the input is the group's joint strength in the structural equations
  (see Description).

  This is the grouped analog of \code{\link{implied_structural_identity_targets}}.
  Under the default interpretation a group of one member gives exactly
  the single-benchmark result (the group function calls that inversion).

  \strong{What is identified.} As in the single-variable case, the
  procedure identifies the \emph{magnitudes} \eqn{|\pi_U|} and
  \eqn{|\gamma_U|} of a hypothetical scalar \eqn{U} structurally as
  strong as the bundle. The signs are not identified by partial-
  \eqn{R^2} values and are handled downstream via the sign grid
  \eqn{(s_T, s_Y) \in \{-1, +1\}^2} in
  \code{\link{benchmark_structural_range}}. For a group with two or more
  members \eqn{|\gamma_U|} depends on the sign product \eqn{s_T s_Y}
  (see the section on outcome-side orientation).
}
\seealso{
  \code{\link{implied_structural_identity_targets}} for the single-variable
  version. \code{\link{benchmark_structural_range}} and
  \code{\link{apesens}} for the high-level entry points.
}
\examples{
\donttest{
set.seed(1)
n <- 1500
X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8)
X3 <- rnorm(n); U <- rnorm(n)
T_ <- 0.4 * X1 + 0.3 * X2 + 0.5 * U + rnorm(n)
Y  <- as.integer(0.5 * T_ + 0.4 * X1 + 0.3 * X2 + 0.2 * X3 + 0.5 * U +
                 rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2, X3 = X3)
fit <- glm(Y ~ T_ + X1 + X2 + X3, family = binomial("probit"), data = df)

res <- apesens(fit, treatment = "T_",
               benchmark = list(ses = c("X1", "X2")),
               mode = "structural_range",
               cor_XU = c(0, 0.1, 0.2), k = c(1, 2))
print(res)
}
}
\keyword{models}
