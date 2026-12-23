\name{structural_multiples}
\alias{structural_multiples}
\title{Zero-crossing and largest feasible multiple of a structural benchmark}
\description{
Structural calibration asks what the average partial effect would be if an
omitted variable were \eqn{k} times as strong as an observed benchmark, with
the benchmark's own loadings recovered under that hypothesis (inversion
under \eqn{k}). The hypothesis is not feasible for every \eqn{k}: beyond some
multiple the implied outcome-side or treatment-side partial \eqn{R^2} would
reach one. For each benchmark correlation this function returns the multiple
at which the implied effect reaches zero and the largest feasible multiple.
}
\usage{
structural_multiples(fit, treatment, benchmark,
                     cor_XU = c(0, 0.1, 0.2, 0.3),
                     k_upper = 20, tol = 1e-6,
                     vcov_fun = stats::vcov)
}
\arguments{
\item{fit}{A fitted probit \code{glm} with a continuous treatment.}
\item{treatment}{Name of the treatment column in \code{model.matrix(fit)}.}
\item{benchmark}{A covariate name (or several), or a named list of groups,
  as in \code{\link{apesens}}.}
\item{cor_XU}{Numeric vector of correlations between the omitted variable
  and the benchmark residual. For a group of two or more variables the size
  is the largest multiple correlation with the group; a negative value gives
  the multiples for the strongest confounding, a positive one for the
  weakest (section \dQuote{Correlation with a group} of
  \code{\link{apesens}}). A list of named vectors gives one correlation per
  member instead. The default has no negative values; see
  \code{\link{apesens}}.}
\item{k_upper}{Largest multiple examined.}
\item{tol}{Relative tolerance of the searches.}
\item{vcov_fun}{Covariance function for the naive fit (not used for the
  multiples themselves).}
}
\details{
The effect is evaluated on the sign product that moves the naive estimate
toward zero. For a group of two or more variables several solutions of that
orientation can exist at one multiple (\code{n_roots}). All of them count,
as in \code{\link{apesens}}: the effect reported for a multiple is the one
furthest toward zero, and past it, and \code{k_zero} is the smallest
multiple at which any solution is at zero or past it. For a single benchmark
the coordinate is the benchmark-oriented one, and \code{own_branch} says
whether the toward-zero branch is the hypothesis' own sign product.

\code{k_max} is the upper end of the interval of feasible multiples that
starts at zero. Larger multiples can be feasible again: for a single
benchmark with a negative \code{cor_XU} beyond \eqn{k = -1/\rho}, where the
inversion is singular, and for a group also with a positive one. Such
multiples are not reported.

Where the effect passes through zero continuously, the solution at
\code{k_zero} lies at the latent-error correlation at which the sensitivity
curve crosses zero (see \code{\link{plot_sensitivity_curve}}), whatever the
benchmark correlation. For a group \code{k_zero} can instead be the multiple
at which a further solution appears, already past zero. A group is searched
in steps of 0.1 percent of the multiple, so a solution that exists only
within a narrower interval can be missed.

For a group and a scalar \code{cor_XU} other than zero, \code{k_max} is, for
a negative value, the multiple up to which every correlation with the group
of at most that size has a solution, and for a positive value the multiple up
to which some correlation has one. \code{k_zero} is the multiple at which the
strongest, or the weakest, confounding brings the effect to zero. The search
uses steps of 4 percent of the multiple.
}
\value{
A data frame with one row per benchmark and correlation:
\item{benchmark, cor_XU}{The cell. \code{cor_XU} is \code{NA} for a prior
  with one correlation per member, which a further column \code{rho_label}
  then describes.}
\item{ape_at_1}{Implied effect at \eqn{k = 1}.}
\item{k_zero}{Smallest multiple at which the implied effect is zero or
  past it; \code{NA} when every solution keeps the sign of the naive
  estimate on the feasible interval.}
\item{k_max}{Largest feasible multiple; \code{Inf} when every multiple up to
  \code{k_upper} is feasible.}
\item{limit}{Which side binds at \code{k_max}: \code{"outcome"} or
  \code{"treatment"}.}
\item{ape_at_k_max, r2_T_at_k_max, r2_Y_at_k_max}{The effect and the
  coordinate at \code{k_max}.}
\item{n_roots}{Largest number of solutions on the toward-zero branch met in
  the search (1 for a group and a scalar \code{cor_XU} other than zero, where
  the row describes one end over all solutions).}
\item{own_branch}{For a single benchmark, whether the toward-zero branch is
  the sign product of the hypothesis (at \eqn{k = 1}).}
}
\seealso{\code{\link{apesens}}, \code{\link{breakdown_k}} (multiples of the
observed partial \eqn{R^2}s), \code{\link{apesens_rv}}.}
\examples{
set.seed(1)
n <- 2000
X1 <- rnorm(n); X2 <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * X2 + rnorm(n)
Y <- as.integer(0.4 * T_ + 0.5 * X1 + 0.2 * X2 + rnorm(n) > 0)
fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"))
structural_multiples(fit, "T_", "X1", cor_XU = c(0, 0.2))
}
