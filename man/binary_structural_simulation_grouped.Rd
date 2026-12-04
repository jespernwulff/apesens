\name{binary_structural_simulation_grouped}
\alias{binary_structural_simulation_grouped}
\title{Grouped Structural-Equivalence Sensitivity for Binary Treatment (Deprecated)}
\description{
  \strong{Deprecated in version 0.9.0.} This path recovers \eqn{\beta_T} at
  \eqn{k = 1} and holds it fixed as the confounder grows, so rows at
  \eqn{k \neq 1} omit the coefficient channel (implied APE 0.27 against a
  truth of 0.11 at \eqn{k = 2} on a test design). Those rows are now
  returned as \code{NA} with \code{status = "retired_k_ne_1"}, unless
  \code{legacy_k = TRUE} reproduces the old values. The function warns on
  every call. Use \code{\link{apesens}}, which evaluates binary treatments
  with \code{\link{binary_fixed_r}}.

  The grouped-benchmark analog of \code{\link{binary_structural_simulation}}:
  the binary-T equivalent of grouped Mode 3 (\code{\link{apesens}} with
  \code{benchmark = list(name = c(...))} and continuous T).

  Recovers the joint structural strength of a hypothetical single
  confounder as strong as the observable bundle, simulates \eqn{U}
  correlated with the bundle, and evaluates the implied APE directly via
  the discrete-change formula. Before version 0.9.0 it was called by
  \code{\link{apesens}} when the treatment was binary,
  \code{mode = "structural_range"}, and a grouped benchmark was
  supplied; \code{apesens} no longer calls it.
}
\usage{
binary_structural_simulation_grouped(fit, treatment, group_name,
                                     group_members,
                                     cor_XU_grid = c(0, 0.1, 0.2),
                                     k = c(1, 2, 3),
                                     signs = list(c(1L, 1L), c(1L, -1L),
                                                  c(-1L, 1L), c(-1L, -1L)),
                                     sim_seed = 42L,
                                     inversion_n_sim = 20000L,
                                     use_full_inversion = TRUE,
                                     legacy_k = FALSE,
                                     verbose = FALSE)
}
\arguments{
  \item{fit}{Fitted \code{glm} probit object with a binary treatment.}
  \item{treatment}{Character. Name of the binary treatment in
    \code{model.matrix(fit)}.}
  \item{group_name}{Character. Label for the benchmark bundle (used in
    the output and in messages).}
  \item{group_members}{Character vector of covariate names in
    \code{model.matrix(fit)} that make up the bundle.}
  \item{cor_XU_grid}{Numeric prior range for the bundle-to-\eqn{U}
    correlation. May also be a named numeric vector for a per-member
    (multivariate-rho) prior.}
  \item{k}{Strength multipliers (\code{k = 1} means \dQuote{as strong as
    the bundle}).}
  \item{signs}{List of \code{c(s_T, s_Y)} sign pairs.}
  \item{sim_seed}{Integer seed for the \eqn{U}-simulation and inversion
    synthetic data.}
  \item{inversion_n_sim}{Number of simulated observations per inversion.}
  \item{use_full_inversion}{Logical. \code{TRUE} (default) uses the full
    \eqn{(K+1)}-dimensional inversion (v0.6.2). \code{FALSE} falls back to
    the faster v0.6.1 mixed-scale approximation (less accurate; the
    bundle's contribution to the latent index uses the naive gammas).}
  \item{legacy_k}{Logical. \code{TRUE} returns the pre-0.9.0 values at
    \eqn{k \neq 1}. For reproducing old results only.}
  \item{verbose}{Logical; print progress messages.}
}
\value{
  Data frame indexed by (benchmark, k, cor_XU / rho_label, s_T, s_Y) with
  the recovered structural parameters, the implied discrete-change APE,
  and a status flag.
}
\seealso{
  \code{\link{binary_structural_simulation}} for the single-variable
  binary-T version.
  \code{\link{bootstrap_binary_structural_simulation_grouped}} for the
  bootstrap wrapper.
  \code{\link{apesens}} for the high-level dispatcher.
}
\keyword{models}
