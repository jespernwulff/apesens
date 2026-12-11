\name{binary_structural_simulation}
\alias{binary_structural_simulation}
\alias{bootstrap_binary_structural_simulation}
\title{Bivariate-Probit-Style Structural Sensitivity for Binary Treatment (Deprecated)}
\description{
  \strong{Deprecated.} This path recovers \eqn{\beta_T} at
  \eqn{k = 1} and holds it fixed as the confounder grows, so rows at
  \eqn{k \neq 1} omit the coefficient channel (implied APE 0.27 against a
  truth of 0.11 at \eqn{k = 2} on a test design). Those rows are
  returned as \code{NA} with \code{status = "retired_k_ne_1"}, unless
  \code{legacy_k = TRUE} asks for them. The function warns on
  every call. Use \code{\link{apesens}}, which evaluates binary treatments
  with \code{\link{binary_fixed_r}}.

  The binary-T equivalent of \code{\link{benchmark_structural_range}}.

  For each (cor_XU, k, sign), recovers structural \eqn{(\pi, \gamma, \beta_T)}
  via a two-step inversion (closed-form pi from a probit of T on X;
  simulation-based recovery of gamma and beta_T) and then evaluates the
  implied APE \emph{directly} via the discrete-change formula
  \deqn{\theta = E[\Phi(\beta_T + X'\gamma + s_Y k \gamma U) -
                    \Phi(X'\gamma + s_Y k \gamma U)],}
  with the expectation over observed X and \eqn{U \sim \rho X_j + \sqrt{1-\rho^2}\epsilon}.

  \code{\link{apesens}} does not call it.
}
\usage{
binary_structural_simulation(fit, treatment, benchmark,
                             cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                             k = c(1, 2, 3),
                             signs = list(c(1L, 1L), c(1L, -1L),
                                          c(-1L, 1L), c(-1L, -1L)),
                             sim_seed = 42L,
                             inversion_n_sim = 20000L,
                             legacy_k = FALSE,
                             verbose = FALSE)

bootstrap_binary_structural_simulation(fit, treatment, benchmark,
                                       cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                       k = c(1, 2, 3),
                                       signs = list(c(1L, 1L), c(1L, -1L),
                                                    c(-1L, 1L), c(-1L, -1L)),
                                       n_boot = 100,
                                       alpha = 0.05,
                                       cluster = NULL,
                                       inversion_n_sim = 20000L,
                                       sim_seed = 42L,
                                       boot_seed = 20260516,
                                       progress = TRUE,
                                       legacy_k = FALSE,
                                       verbose = FALSE)
}
\arguments{
  \item{fit}{Fitted glm probit object with a binary treatment.}
  \item{treatment, benchmark}{Names of the treatment and benchmark covariates
    in \code{model.matrix(fit)}.}
  \item{cor_XU_grid}{User's prior range for the correlation between
    \eqn{U} and the benchmark's residual on the other control variables.}
  \item{k}{Strength multipliers (k = 1 means "structurally identical").}
  \item{signs}{Sign-pair list controlling the direction of U's influence on
    T and Y.}
  \item{sim_seed}{Seed for the U-simulation step.}
  \item{inversion_n_sim}{Sample size for the inversion's optim() step.}
  \item{legacy_k}{Logical. \code{TRUE} returns the values at
    \eqn{k \neq 1}, which omit the coefficient channel. For comparison
    only.}
  \item{n_boot, alpha, cluster, boot_seed}{Bootstrap controls; mirror
    \code{\link{bootstrap_structural_range}}.}
  \item{progress}{Logical (default \code{TRUE}). Show a
    \code{utils::txtProgressBar} over the bootstrap replicates. Set
    \code{FALSE} for quiet runs.}
  \item{verbose}{Logical. Emit high-level progress messages.}
}
\value{
  Data frame indexed by (benchmark, k, cor_XU, s_T, s_Y) with the recovered
  structural parameters, implied APE, and status.
}
\section{Assumptions}{
  Linear-additive latent index, structural identity
  (\eqn{\gamma_U = k\gamma}, \eqn{\pi_U = s_T k \pi}), and
  \eqn{X_{-j} \perp U}. The supplied \code{cor_XU} is the correlation
  of \eqn{U} with the residual of \eqn{X_j} on the other control variables.
}
\seealso{
  \code{\link{apesens}}, \code{\link{implied_structural_identity_targets}}.
}
\keyword{models}
