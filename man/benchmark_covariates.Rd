\name{benchmark_covariates}
\alias{benchmark_covariates}
\title{Compute Per-Covariate Benchmark Table}
\description{
  For each observed control, computes (i) its treatment-side partial R^2,
  (ii) its outcome-side latent-scale partial R^2, and (iii) the APE shift
  from dropping it from the naive probit.

  This is the input table used internally by \code{\link{benchmark_sensitivity}}
  and \code{\link{benchmark_structural_range}}; users can also examine it
  directly to see how strong each observed control is in benchmark terms.
}
\usage{
benchmark_covariates(Y, T_vec, X_design, X_names = NULL,
                     groups = NULL,
                     vcov_fun = stats::vcov)
}
\arguments{
  \item{Y, T_vec, X_design}{Response, treatment, design (with intercept).}
  \item{X_names}{Character vector of single-variable covariate names to
    evaluate. Default: all non-intercept columns of \code{X_design} if
    \code{groups} is also NULL; \code{NULL} suppresses single-variable rows
    if you supply \code{groups} instead.}
  \item{groups}{Optional named list of character vectors, each a group of
    covariate names. For each group, computes the JOINT partial R^2 of T
    on the group (treatment side) and of Y* on the group via the naive
    coefficients (outcome side). Reduces to the single-variable case when
    a group has length 1. sensemakr-equivalent functionality.}
  \item{vcov_fun}{Covariance estimator (see \code{\link{apesens}}).}
}
\value{
  Data frame with rows per covariate or group. Columns:
  \itemize{
    \item \code{covariate}: name (variable name for singles, list name
      for groups).
    \item \code{n_vars}: number of variables in the benchmark (1 for
      singles, >1 for groups).
    \item \code{r2_T_bench}: (joint) partial R^2 of T on the benchmark
      given other Xs.
    \item \code{r2_Y_bench}: (joint) latent-scale partial R^2 of the
      benchmark with Y^* given (T, other Xs).
    \item \code{ape_with_Xj}, \code{ape_without_Xj}: naive APE with vs
      without the benchmark variables in the model.
    \item \code{delta_ape_j}: ape_without_Xj - ape_with_Xj. The actual
      APE shift attributable to including the benchmark.
  }
}
\examples{
\donttest{
set.seed(1)
n <- 1500
X1 <- rnorm(n); X2 <- 0.5 * X1 + rnorm(n, sd = 0.8); X3 <- rnorm(n)
T_ <- 0.4 * X1 + 0.3 * X2 + rnorm(n)
Y  <- as.integer(0.5 * T_ + 0.6 * X1 + 0.4 * X2 + 0.2 * X3 + rnorm(n) > 0)
X_design <- cbind(`(Intercept)` = 1, X1 = X1, X2 = X2, X3 = X3)

## Single-variable benchmarks (default)
benchmark_covariates(Y, T_, X_design)

## Grouped benchmark: joint contribution of X1+X2
benchmark_covariates(Y, T_, X_design,
  X_names = "X3",
  groups = list(joint_12 = c("X1", "X2")))
}
}
\seealso{
  \code{\link{benchmark_sensitivity}}, \code{\link{benchmark_structural_range}},
  \code{\link{apesens}}.
}
\keyword{models}
