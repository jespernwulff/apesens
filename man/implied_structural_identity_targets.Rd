\name{implied_structural_identity_targets}
\alias{implied_structural_identity_targets}
\title{Analytical Structural-Identity Inversion}
\description{
  Under the assumptions
  \enumerate{
    \item \eqn{X_j} independent of \eqn{U} (or with user-supplied
      \code{cor_XU}),
    \item \eqn{U} is the only omitted variable,
    \item linear-additive latent index,
  }
  inverts the relationship between the naive probit's coefficients and the
  structural parameters \eqn{(\pi, \gamma)} of a hypothetical \eqn{U}
  structurally identical to the benchmark \eqn{X_j}. Returns the implied
  partial \eqn{R^2_T(U|X)} and \eqn{R^2_Y(U|T,X)} for use in
  \code{sensitivity_sweep} or \code{\link{benchmark_structural_range}}.
  For a continuous treatment this is the inversion behind the two
  structural modes of \code{\link{apesens}}: \code{"structural_strict"}
  (which fixes \code{cor_XU = 0}) and \code{"structural_range"}.

  Auto-detects binary vs continuous T and dispatches:
  \itemize{
    \item Continuous T: closed-form algebraic inversion.
    \item Binary T: closed-form pi from probit-of-T-on-X plus
      simulation-based gamma and beta_T recovery via optim(). This is
      the inversion \code{\link{apesens}} used for binary treatments
      before version 0.9.0. \code{apesens} no longer uses it: it anchors
      a binary treatment at the benchmark's latent partial \eqn{R^2}s
      (\code{\link{latent_benchmark_r2}}) and evaluates with
      \code{\link{binary_fixed_r}}. The binary inversion remains for
      direct calls, for \code{\link{benchmark_structural_range}} called
      directly on a binary treatment, and for the deprecated
      \code{\link{binary_structural_simulation}}; its simulation step
      treats the benchmark as standard normal. A call on a binary
      treatment gives a warning that says so (versions after 0.9.3).
  }

  \strong{What is identified.} The procedure identifies the
  \emph{magnitudes} \eqn{|\pi_U|} and \eqn{|\gamma_U|}. The signs of
  \eqn{\pi_U} and \eqn{\gamma_U} are \emph{not} identified by partial-
  \eqn{R^2} values alone. For a continuous treatment the returned
  \code{pi} and \code{gamma_struct} are signed: they are the benchmark's
  own loadings under the hypothesis, and \code{sign_product} is the sign
  of their product (\code{r2_T} and \code{r2_Y} do not depend on the
  signs). The binary path returns \code{pi} as a magnitude. The sign
  branching \eqn{(s_T, s_Y) \in \{-1, +1\}^2} is
  handled downstream in \code{\link{sensitivity_sweep}} and
  \code{\link{benchmark_structural_range}} via their \code{signs}
  argument. The accompanying paper gives the formal statement.
}
\usage{
implied_structural_identity_targets(benchmark_name, Y, T_vec, X_design,
                                    naive_fit = NULL,
                                    cor_XU = 0, k = 1,
                                    gamma_max = NULL,
                                    treatment_type =
                                      c("auto", "continuous", "binary"),
                                    ...)
}
\arguments{
  \item{benchmark_name}{Character. Name of the benchmark covariate in
    \code{X_design}.}
  \item{Y, T_vec, X_design}{Response, treatment, design.}
  \item{naive_fit}{Pre-fitted naive probit. Refit internally if NULL.}
  \item{cor_XU}{User's prior on Cor(U, X_j). Default 0
    (strict X-independent case).}
  \item{k}{Strength multiplier (k=1 = structurally identical to X_j). For a
    continuous treatment the loadings are recovered under this \code{k}
    (v0.9.3).}
  \item{gamma_max}{Bound on the benchmark's structural outcome loading. \code{NULL}
    (default): no bound for a continuous treatment, whose inversion is a closed form
    with feasibility condition \eqn{R^2_Y < 1}; 20 for the root-finder of the binary
    path.}
  \item{treatment_type}{One of \code{"auto"}, \code{"continuous"}, or
    \code{"binary"}.}
  \item{...}{Additional arguments passed to the underlying inversion
    (e.g., \code{n_sim} for binary T).}
}
\section{v0.8.0 corrections (important)}{
Two hidden unit-scale assumptions were removed (see NEWS). (1) The
benchmark is
now residualized on the other controls and standardized internally;
the returned \code{pi} and \code{gamma_struct} are loadings per SD of
the residualized benchmark, and results are invariant to the
benchmark's units. (2) For continuous treatments the structural
T-equation error variance is identified from the observed
\code{Var(T | X)} rather than assumed equal to 1; the return value
gains \code{s_x}, \code{w2} (observed \code{Var(T | X)}) and
\code{s2} (implied \code{Var(T | X, U)}), and a new status
\code{"t_residual_infeasible"} flags hypotheses inconsistent with
the data. Pre-v0.8.0 output was correct only when the benchmark had
unit conditional variance and \code{Var(T | X, U) = 1}.
}

\section{Inversion under k (v0.9.3, continuous treatment)}{
The hypothesis is \eqn{(\pi_U, \gamma_U) = k(\pi, \gamma)}, with
\eqn{(\pi, \gamma)} the benchmark's own loadings per SD in the same full
model. With \eqn{p}, \eqn{g} its coefficients per SD in the treatment
regression and the naive probit, and \eqn{w^2} the observed
\code{Var(T | X)}:
\deqn{\pi = p / (1 + k\rho),\quad R^2_T = (1-\rho^2)(k\pi)^2 / w^2,\quad
  v = (1-\rho^2)(1 - R^2_T),\quad A = (1 + k\rho)(1 - R^2_T),}
\deqn{\gamma = \mathrm{sign}(A)\, g / \sqrt{A^2 - k^2 v g^2},\quad
  R^2_Y = k^2\gamma^2 v / (1 + k^2\gamma^2 v).}
At \eqn{k = 1} this is the earlier inversion. Up to 0.9.2 the \eqn{k = 1}
loadings were scaled by \eqn{k} with the treatment-error variance held
fixed, which does not return the true effect when the omitted variable is
\eqn{k} times the benchmark. Statuses: \code{"k_rho_singular"}
(\eqn{1 + k\rho = 0}), \code{"t_residual_infeasible"} (\eqn{R^2_T \ge 1}),
\code{"ceiling_exceeded"} (no finite real outcome loading). The returned
\code{pi} and \code{gamma_struct} are the benchmark's loadings under
\code{k}; \code{sign_product} is the sign product of the hypothesis.
}

\value{
  List with components \code{pi}, \code{gamma_struct}, \code{beta_T_struct}
  (binary T only), implied \code{r2_T} and \code{r2_Y}, recovered
  \code{gamma_hat_naive}, \code{sign_product} (continuous T) and
  \code{status} (\code{"ok"}, \code{"ceiling_exceeded"},
  \code{"t_residual_infeasible"}, \code{"k_rho_singular"},
  \code{"optim_did_not_converge"}, ...).
}
\section{Caveats}{
  The strict-independence assumption (\code{cor_XU = 0}) is brittle in
  applied work because users typically include \eqn{X_j} as a control
  \emph{because} it correlates with potential confounders. For applied
  use, supply a user-prior range over Cor(U, X_j) via
  \code{\link{benchmark_structural_range}} or \code{\link{apesens}}.
}
\seealso{
  \code{\link{benchmark_structural_range}}, \code{\link{apesens}}.
}
\keyword{models}
