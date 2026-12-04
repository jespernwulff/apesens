\name{ape_helpers}
\alias{ape_continuous}
\alias{ape_continuous_naive}
\alias{ape_binary}
\alias{ape_binary_naive}
\alias{ape_delta_method_se}
\alias{achieved_r2}
\alias{pseudo_latent_outcome}
\alias{pseudo_latent_T}
\title{APE Formulas and Delta-Method SE Helpers}
\description{
  Computational helpers exported for use in simulations and custom
  pipelines.

  \itemize{
    \item \code{ape_continuous} / \code{ape_continuous_naive}: average
      derivative APE for continuous T, with / without an explicit U term.
    \item \code{ape_binary} / \code{ape_binary_naive}: discrete-change
      APE for binary T.
    \item \code{ape_delta_method_se}: delta-method standard error for the
      APE; auto-detects continuous vs binary T from \code{T_vec}.
    \item \code{achieved_r2}: post-fit achieved partial R^2s of a
      constructed U.
    \item \code{pseudo_latent_outcome}: Albert-Chib conditional expectation
      \eqn{E[Y^*|Y,T,X]} given a fitted naive probit.
    \item \code{pseudo_latent_T}: analog for binary T.
  }
}
\usage{
ape_continuous(beta_T, gamma, delta, T_vec, X_design, U)
ape_continuous_naive(beta_T, gamma, T_vec, X_design)
ape_binary(beta_T, gamma, delta, T_vec, X_design, U)
ape_binary_naive(beta_T, gamma, T_vec, X_design)

ape_delta_method_se(fit, T_vec, X_design, U = NULL,
                    T_name = "T_", U_name = "U",
                    vcov_fun = stats::vcov,
                    treatment_type = c("auto", "continuous", "binary"))

achieved_r2(fit, T_vec, X_design, U)

pseudo_latent_outcome(naive_fit, Y)
pseudo_latent_T(T_vec, X_design)
}
\arguments{
  \item{beta_T, gamma, delta}{Latent-index coefficients.}
  \item{T_vec, X_design, U}{Treatment, design matrix (with intercept), and
    confounder.}
  \item{fit, naive_fit}{Fitted glm probit objects.}
  \item{Y}{Binary response.}
  \item{T_name, U_name}{Column names in the fit for the treatment and
    confounder coefficients.}
  \item{vcov_fun}{Covariance estimator function (see \code{\link{apesens}}).}
  \item{treatment_type}{One of \code{"auto"}, \code{"continuous"},
    \code{"binary"}.}
}
\value{
  Scalars (APE computations), numeric vectors of length n (the two
  \code{pseudo_latent_*} functions) or lists (\code{ape_delta_method_se}:
  ape, se, t, se_coef, se_full, beta_T, gamma, delta, the fitted index
  eta for a continuous treatment or eta_1 and eta_0 for a binary one
  (the index with the treatment set to 1 and to 0; the entries that do
  not apply are \code{NULL}), and treatment_type; \code{achieved_r2}:
  r2_T_ach, r2_Y_ach, delta_aug). Since 0.9.3 \code{se} is the full
  standard error for the population effect (\code{se_full}: coefficients
  plus the average over the regressors) unless
  \code{options(apesens.se = "coefficient")}; with \code{U} supplied it is
  the coefficient-only one. See \code{\link{apesens}}.
}
\seealso{
  \code{\link{apesens}}, \code{\link{sensitivity_sweep}}.
}
\keyword{models}
