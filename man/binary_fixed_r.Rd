\name{binary_fixed_r}
\alias{binary_fixed_r}
\alias{latent_benchmark_r2}
\title{Implied APE of a Binary Treatment by a Bivariate Probit at a Fixed Correlation}
\description{
  For a binary treatment, a hypothetical confounder \eqn{U} independent of
  \eqn{X} with latent partial \eqn{R^2}s \eqn{(R^2_T, R^2_Y)} and loading
  signs \eqn{(s_T, s_Y)} turns the outcome and treatment probits into a
  recursive bivariate probit whose latent error correlation is
  \deqn{r = s_T s_Y \sqrt{R^2_T R^2_Y / (1 - R^2_T + R^2_T R^2_Y)}.}
  Integrating \eqn{U} out gives the implied APE as the discrete change
  \eqn{E[\Phi(X'\tilde\gamma_X + \tilde\beta_T) - \Phi(X'\tilde\gamma_X)]} at
  the normalized outcome-equation coefficients. \code{binary_fixed_r()}
  maximizes the bivariate probit likelihood with the correlation fixed at
  \eqn{r} and averages that discrete change over the sample. Nothing is
  simulated and the covariates may have any distribution, because the
  likelihood conditions on \eqn{X}. Only the sign product enters.

  \code{latent_benchmark_r2()} returns the latent partial \eqn{R^2}s of an
  observed benchmark (one covariate or a group): the treatment-side value
  from the probit of \eqn{T} on \eqn{X}, the outcome-side value from the
  naive outcome probit, each as \eqn{q/(1+q)} with \eqn{q} the quadratic
  form of the benchmark's coefficients in the covariance of its residuals
  on the remaining regressors of that equation.

  \code{\link{apesens}} uses both for every binary treatment: the coordinate
  at multiple \eqn{k} is \eqn{(k R^2_{T,b}, k R^2_{Y,b})}.
}
\usage{
binary_fixed_r(fit, treatment, r2_T, r2_Y, sign_prod = c(1L, -1L),
               alpha = 0.05, cluster = NULL)

latent_benchmark_r2(fit, treatment, benchmark)
}
\arguments{
  \item{fit}{A fitted probit \code{glm} with a binary (0/1) treatment.}
  \item{treatment}{Character. Name of the treatment in
    \code{model.matrix(fit)}.}
  \item{r2_T, r2_Y}{Latent partial \eqn{R^2}s of the hypothetical confounder
    with the treatment (given \eqn{X}) and with the latent outcome (given
    \eqn{T^*} and \eqn{X}). Recycled against each other.}
  \item{sign_prod}{Sign products \eqn{s_T s_Y} to evaluate (\code{1} and/or
    \code{-1}).}
  \item{alpha}{Level of the reported confidence interval.}
  \item{cluster}{Optional length-\eqn{n} cluster identifier for a
    cluster-robust sandwich variance.}
  \item{benchmark}{Character vector: one covariate name, or several for a
    group.}
}
\details{
  The standard error is the delta-method SE of the APE from the sandwich
  variance of the constrained likelihood (Hessian by central differences of
  the analytic score). Since 0.9.3 it also includes the sampling error of
  the average over the regressors, so that it targets the population APE;
  \code{options(apesens.se_binary = "coefficient")} gives the earlier
  coefficient-only standard error. At \eqn{r = 0} the two equations
  decouple and the naive APE is recovered. A coordinate with
  \eqn{R^2_T \ge 1} or \eqn{R^2_Y \ge 1} is inadmissible and is returned
  with \code{NA} values and \code{status = "inadmissible"}.

  \strong{Fits that do not reach a maximum.} Each fit is checked for
  stationarity (the score at the returned parameters). Two things can go
  wrong while the optimizer reports convergence. At a latent correlation
  close to one the start values can lie where the bivariate probability
  underflows, and the optimizer returns them unchanged. At a correlation
  close to zero in a small sample it can stop a few iterations short of
  the maximum. A fit that fails the check is finished with Newton steps;
  if that does not help it is repeated by continuation, walking the
  correlation up from zero in small steps; if that also fails the row has
  \code{status = "optim_stalled"} and \code{NA} values. Up to 0.9.3 such
  rows showed the naive APE, or a value close to it, with status
  \code{"ok"}.

  The check has a threshold (a largest score component of 1e-3 per
  observation). At a correlation very close to zero (below about 0.01 in
  absolute value) with regressors on raw scales, the optimizer can return
  its start values with a score below that threshold; the row then shows
  the naive APE without the small correction the coordinate implies (an
  error of at most the size of that correction). Centring and scaling the
  regressors before fitting the probit avoids this.
  \code{status = "optim_did_not_converge"} means that the optimizer
  stopped at its iteration limit; the value is reported and is unreliable.

  \strong{Scale of \eqn{k}.} \code{apesens()} scales the benchmark's
  partial \eqn{R^2}s linearly in \eqn{k} for binary treatments (observable
  strength, as in sensemakr). For continuous treatments under
  \code{mode = "structural_range"} it sets the confounder's loadings to
  \eqn{k} times the benchmark's, so \eqn{R^2} grows roughly in \eqn{k^2}.
  Multiples are therefore not on the same scale across the two treatment
  types.

  \strong{Admissibility and SEs.} \code{apesens()} and \code{binary_fixed_r()}
  report a coordinate with a partial \eqn{R^2} of one or more as
  inadmissible. The lower-level \code{\link{benchmark_sensitivity}} and
  \code{\link{breakdown_k}} keep their \code{cap_r2} truncation (default
  0.95, flagged by \code{capped = TRUE}), so above the cap the two answer
  different questions. The evaluator's SE is always based on the sandwich
  (clustered when \code{cluster} is given); \code{vcov_fun} in
  \code{apesens()} only affects the naive SE for a binary treatment.

  Fixing the correlation in a bivariate probit is the device of Altonji,
  Elder and Taber (2005); the map from the two partial \eqn{R^2}s to the
  correlation is derived in the accompanying paper.
}
\value{
  \code{binary_fixed_r()}: a data frame with one row per coordinate and
  sign product: \code{r2_T}, \code{r2_Y}, \code{sign_prod}, \code{r},
  \code{ape}, \code{se}, \code{t}, \code{ci_lo}, \code{ci_hi},
  \code{status}.

  \code{latent_benchmark_r2()}: a named vector \code{c(r2_T, r2_Y)}.
}
\examples{
\donttest{
set.seed(1)
n <- 2000
X1 <- rnorm(n); X2 <- rbinom(n, 1, 0.3); U <- rnorm(n)
T_ <- as.integer(0.4 * X1 + 0.3 * X2 + 0.6 * U + rnorm(n) > 0)
Y  <- as.integer(-0.5 + 0.3 * X1 + 0.5 * X2 + 0.4 * T_ + 0.6 * U +
                   rnorm(n) > 0)
fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"))
b <- latent_benchmark_r2(fit, "T_", "X1")
binary_fixed_r(fit, "T_", r2_T = 2 * b[["r2_T"]], r2_Y = 2 * b[["r2_Y"]])
}
}
\seealso{
  \code{\link{apesens}} (benchmark multiples, bootstrap),
  \code{\link{apesens_rv}} (robustness values on the diagonal).
}
\keyword{models}
