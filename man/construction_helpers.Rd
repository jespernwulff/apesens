\name{construction_helpers}
\alias{build_orthogonal_basis}
\alias{construct_U}
\alias{fit_naive_probit}
\alias{fit_augmented_probit}
\title{Construction of the Synthetic Confounder U}
\description{
  Low-level building blocks for the orthogonal-construction approach.

  \itemize{
    \item \code{build_orthogonal_basis}: returns three mutually-orthogonal
      unit-variance vectors \eqn{(z_T, z_Y, z_0)} used to assemble U at any
      partial-R^2 target. Auto-detects binary T and uses the pseudo-latent
      T residual on the latent scale.
    \item \code{construct_U}: assembles
      \eqn{U = s_T \sqrt{a} z_T + s_Y \sqrt{(1-a)b} z_Y + \sqrt{(1-a)(1-b)} z_0}.
    \item \code{fit_naive_probit} / \code{fit_augmented_probit}: thin
      wrappers around \code{glm()} that handle canonical column naming.
  }
}
\usage{
build_orthogonal_basis(Y_tilde_star, T_vec, X_design,
                       seed = NULL,
                       treatment_type = c("auto", "continuous", "binary"))

construct_U(basis, a, b, s_T = +1L, s_Y = +1L)

fit_naive_probit(Y, T_vec, X_design)
fit_augmented_probit(Y, T_vec, X_design, U)
}
\arguments{
  \item{Y_tilde_star}{Pseudo-latent outcome (see
    \code{\link{pseudo_latent_outcome}}).}
  \item{T_vec, X_design, U, Y}{Treatment, design (with intercept),
    confounder, response.}
  \item{seed}{Integer seed for the noise component. The global RNG state
    is saved and restored — bootstrap loops are safe.}
  \item{treatment_type}{One of \code{"auto"}, \code{"continuous"},
    \code{"binary"}. Affects how \eqn{z_T} is computed.}
  \item{basis}{List from \code{build_orthogonal_basis}.}
  \item{a, b}{Treatment- and outcome-side R^2 targets.}
  \item{s_T, s_Y}{Sign-pair (each \eqn{\pm 1}).}
}
\value{
  \code{build_orthogonal_basis}: list with elements \code{z_T},
  \code{z_Y}, \code{z_0}, \code{treatment_type}.

  \code{construct_U}: numeric vector of length n.

  \code{fit_naive_probit} / \code{fit_augmented_probit}: a \code{glm}
  object.
}
\seealso{
  \code{\link{sensitivity_sweep}}, \code{\link{apesens}}.
}
\keyword{models}
