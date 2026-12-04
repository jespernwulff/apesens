\name{bootstrap_binary_structural_simulation_grouped}
\alias{bootstrap_binary_structural_simulation_grouped}
\title{Bootstrap for Grouped Binary-T Structural Sensitivity (Deprecated)}
\description{
  \strong{Deprecated in version 0.9.0.} This path recovers \eqn{\beta_T} at
  \eqn{k = 1} and holds it fixed as the confounder grows, so rows at
  \eqn{k \neq 1} omit the coefficient channel (implied APE 0.27 against a
  truth of 0.11 at \eqn{k = 2} on a test design). Those rows are now
  returned as \code{NA} with \code{status = "retired_k_ne_1"}, unless
  \code{legacy_k = TRUE} reproduces the old values. The function warns on
  every call. Use \code{\link{apesens}}, which evaluates binary treatments
  with \code{\link{binary_fixed_r}}.

  Case (or cluster) bootstrap around
  \code{\link{binary_structural_simulation_grouped}}. Resamples the data
  \code{n_boot} times, re-runs the grouped binary-T structural-equivalence
  query on each replicate, and aggregates the per-cell APE distribution
  into mean, SD, and empirical \eqn{[\alpha/2, 1-\alpha/2]} quantiles.

  This is the grouped binary-T analog of
  \code{\link{bootstrap_structural_range}}. Before version 0.9.0 it was
  dispatched by \code{\link{apesens}} when the treatment was binary, the
  benchmark a group, \code{mode = "structural_range"}, and
  \code{bootstrap = TRUE}; \code{apesens} no longer calls it.
}
\usage{
bootstrap_binary_structural_simulation_grouped(fit, treatment, group_name,
                                               group_members,
                                               cor_XU_grid = c(0, 0.1, 0.2),
                                               k = c(1, 2, 3),
                                               signs = list(c(1L, 1L),
                                                            c(1L, -1L),
                                                            c(-1L, 1L),
                                                            c(-1L, -1L)),
                                               n_boot = 100,
                                               alpha = 0.05,
                                               cluster = NULL,
                                               use_full_inversion = TRUE,
                                               inversion_n_sim = 20000L,
                                               sim_seed = 42L,
                                               boot_seed = 20260518,
                                               n_cores = 1L,
                                               progress = TRUE,
                                               legacy_k = FALSE,
                                               verbose = FALSE)
}
\arguments{
  \item{fit}{Fitted \code{glm} probit object with a binary treatment.}
  \item{treatment}{Character. Name of the binary treatment in
    \code{model.matrix(fit)}.}
  \item{group_name}{Character. Label for the benchmark bundle.}
  \item{group_members}{Character vector of covariate names making up the
    bundle.}
  \item{cor_XU_grid, k, signs, use_full_inversion, inversion_n_sim,
    sim_seed}{Passed through to
    \code{\link{binary_structural_simulation_grouped}} on each replicate.}
  \item{n_boot}{Number of bootstrap replicates. Default 100.}
  \item{alpha}{Significance level for the empirical quantile CI.}
  \item{cluster}{Optional length-\eqn{n} vector of cluster IDs. When
    supplied, clusters are resampled with replacement (cluster
    bootstrap) rather than rows.}
  \item{boot_seed}{Integer seed used to pre-generate the bootstrap
    indices, so results are deterministic regardless of worker order.}
  \item{n_cores}{Integer. If \code{> 1}, runs the replicates on a PSOCK
    cluster of \code{min(n_cores, n_boot)} workers.}
  \item{progress}{Logical (default \code{TRUE}). Show a progress bar over
    the replicates. Serial runs use a base-R \code{utils::txtProgressBar};
    parallel runs show a bar when the suggested \pkg{pbapply} package is
    installed. Set \code{FALSE} for quiet runs.}
  \item{legacy_k}{Logical. \code{TRUE} returns the pre-0.9.0 values at
    multiples other than \eqn{k = 1}. For reproducing old results only.}
  \item{verbose}{Logical. Emit high-level progress messages.}
}
\value{
  Data frame indexed by (benchmark, k, cor_XU / rho_label, s_T, s_Y) with
  the mean, SD, and empirical CI of the APE across bootstrap replicates,
  carrying \code{n_boot}, \code{n_boot_successful}, \code{alpha}, and
  \code{boot_kind} attributes plus the per-replicate \code{per_boot}
  table.
}
\note{
  Each replicate runs a full \eqn{(K+1)}-dimensional inversion per
  \code{cor_XU} value, so cost is substantial; use \code{n_cores > 1} to
  parallelise, or \code{use_full_inversion = FALSE} for a ~10x faster but
  less accurate approximation.
}
\seealso{
  \code{\link{binary_structural_simulation_grouped}} for the point
  estimate.
  \code{\link{bootstrap_structural_range}} for the continuous-T analog.
  \code{\link{apesens}} for the high-level dispatcher.
}
\keyword{models}
