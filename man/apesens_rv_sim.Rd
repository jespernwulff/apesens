\name{apesens_rv_sim}
\alias{apesens_rv_sim}
\title{Simulation-Based Binary-T Robustness Value (Deprecated)}
\description{
  Deprecated in version 0.9.0. The simulation-based robustness value plugged
  in the naive standard error at every coordinate and assumed Gaussian
  covariates in its inversion, so its \code{rv_qa} could be badly wrong on
  real designs (0.001 on the Boston mortgage data at \eqn{t = 3.5}). The
  function now emits a deprecation warning and forwards to
  \code{\link{apesens_rv}}, which for a binary treatment evaluates each point
  of the diagonal with the fixed-correlation bivariate probit of
  \code{\link{binary_fixed_r}}. The old implementation is kept in the
  package namespace as \code{apesens:::.apesens_rv_sim_legacy}.
}
\usage{
apesens_rv_sim(fit, treatment, alpha = 0.05, cap_r2 = 0.95, n_grid = 20, ...)
}
\arguments{
  \item{fit}{Fitted probit \code{glm}. The treatment must be binary.}
  \item{treatment}{Character. Name of the binary treatment.}
  \item{alpha}{Significance level for \code{rv_qa}.}
  \item{cap_r2}{Upper bound for the diagonal grid.}
  \item{n_grid}{Number of grid points reported in \code{$grid}.}
  \item{...}{Arguments of the old implementation (\code{vcov_fun},
    \code{inversion_n_sim}, \code{sim_seed}, \code{signs}, \code{n_cores},
    \code{verbose}); accepted and ignored.}
}
\value{
  The value of \code{\link{apesens_rv}}, with
  \code{method = "biprobit_fixed_r"}.
}
\seealso{
  \code{\link{apesens_rv}}, \code{\link{binary_fixed_r}}.
}
\keyword{models}
