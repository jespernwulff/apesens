\name{apesens_aie}
\alias{apesens_aie}
\alias{print.apesens_aie_result}
\alias{summary.apesens_aie_result}
\title{Sensitivity of the Average Interaction Effect to an Omitted Variable}
\description{
For a probit with an interaction of two continuous variables,
\code{apesens_aie()} gives the range of the Average Interaction Effect
(AIE) implied by an omitted variable that is at most \code{k} times as
strongly related to the model as an observed benchmark covariate, and,
with \code{bootstrap = TRUE}, a simultaneous sampling interval for that
range.
}
\usage{
apesens_aie(fit, interaction_vars, benchmark,
            k = c(1, 2, 3),
            bootstrap = FALSE,
            n_boot = 1000,
            alpha = 0.05,
            cluster = NULL,
            seed = 1L,
            h = NULL,
            n_cores = 1L,
            progress = TRUE)

\method{print}{apesens_aie_result}(x, digits = 4, ...)

\method{summary}{apesens_aie_result}(object, digits = 4, ...)
}
\arguments{
  \item{fit}{A probit fit, \code{glm(y ~ x1 * x2 + ..., family =
    binomial("probit"), data = )}. Each of the two interacted variables
    must enter as itself and in the product of the two, and in no other
    term. Prior weights and offsets are not supported.}
  \item{interaction_vars}{Character vector of length two: the names of
    the two interacted variables. Their order does not change the result.}
  \item{benchmark}{Name of one numeric covariate of the fit that enters
    as a single linear term (not a factor, not transformed, not in an
    interaction). Its relation to the outcome and to the two interacted
    variables sets the size of the loading box.}
  \item{k}{Multiples of the benchmark's loadings; non-negative numbers.}
  \item{bootstrap}{If \code{TRUE}, the rows (or clusters) are resampled
    \code{n_boot} times and a simultaneous interval is returned for the
    range at each multiple.}
  \item{n_boot}{Number of resamples.}
  \item{alpha}{One minus the level of the simultaneous interval.}
  \item{cluster}{Optional vector with one entry per row of the fit. The
    standard error of the naive AIE is then cluster-robust (covariance of
    the probit coefficients as in \code{\link{apesens}}), and with
    \code{bootstrap = TRUE} whole clusters are resampled. Missing entries
    are an error.}
  \item{seed}{Seed for the resampling. The caller's random-number stream
    is left as it was.}
  \item{h}{Step(s) of the numerical cross-difference behind the AIE;
    passed to \code{\link{aie_glm_2way_cc}}.}
  \item{n_cores}{Number of worker processes for the bootstrap.}
  \item{progress}{Show a progress bar during the bootstrap.}
  \item{x, object}{A result of \code{apesens_aie()}.}
  \item{digits}{Significant digits to print.}
  \item{...}{Ignored.}
}
\details{
\strong{The correction.} Let the probit index be linear in the two
interacted variables \eqn{X_1}, \eqn{X_2} and their product. Suppose an
omitted variable \eqn{U} is, given the regressors, Gaussian with constant
variance and a conditional mean that is linear in the regressors. The
probit without \eqn{U} is then still a probit, and the AIE with \eqn{U}
held fixed is
\deqn{\theta(h_1, h_2) = \tilde\theta + h_1 A_2 + h_2 A_1 - h_1 h_2 A_0,}
where \eqn{\tilde\theta} is the AIE of the fitted model
(\code{\link{aie_glm_2way_cc}}), \eqn{A_0} is the sample mean of
\eqn{\eta\phi(\eta)} at the fitted index \eqn{\eta}, \eqn{A_j} is the
sample mean of \eqn{\eta\phi(\eta) d_j} with \eqn{d_j} the slope of the
fitted index in \eqn{X_j}, and \eqn{h_j} is the part of that slope that is
due to \eqn{U}: the coefficient of \eqn{U} times the slope of its
conditional mean in \eqn{X_j}, divided by the factor by which leaving
\eqn{U} out rescales the probit. If \eqn{U} is unrelated to both
interacted variables given the other regressors, \eqn{h_1 = h_2 = 0} and
the fitted AIE needs no correction, however strongly \eqn{U} affects the
outcome.

\strong{The loading box.} The benchmark \eqn{B} gives a reference size
for the two loadings: \eqn{g_j = \gamma_B \lambda_{Bj}}, the probit
coefficient of \eqn{B} times the coefficient of \eqn{X_j} in the
least-squares projection of \eqn{B} on the other regressors of the model
(the two interacted variables and the controls; the product term is left
out). The box at multiple \eqn{k} is \eqn{|h_j| \le k |g_j|} for
\eqn{j = 1, 2}. The correction is linear in each loading when the other
is held fixed, so the smallest and the largest implied AIE over the box
are at its four corners; these are the columns \code{range_lo} and
\code{range_hi}. A corner is labelled by the signs \eqn{(s_1, s_2)} with
\eqn{h_j = s_j k g_j}; \eqn{(+1, +1)} is an omitted variable whose
loadings have the signs of the benchmark's. The range does not depend on
the units of the three variables.

\strong{Sampling uncertainty.} The range is an estimate and has no
coverage level of its own: when the corrections are small relative to the
sampling error of the AIE, the whole estimated range can lie on one side
of the true effect. With \code{bootstrap = TRUE} every resample refits
the probit and recomputes the projection, the AIE and the three moments,
and \code{\link{simultaneous_interval}} gives an interval that covers all
four corner effects at once, hence the whole range. A resample in which
the probit does not converge, or loses a coefficient, is counted as
incomplete and reported; it is not replaced.

\strong{What the result rests on.} The form of the confounding described
above (Gaussian, conditional mean linear in the regressors); the probit
link; a benchmark whose loadings are a sensible yardstick for the omitted
variable. The interval accounts for the sampling error of the benchmark's
loadings; it says nothing on whether \code{k} times the benchmark is the
right size. When the slope of an interacted variable in the benchmark's
projection is close to zero, its sign differs across resamples (component
\code{share_sign_differs} of \code{box}, and a line in the printed
output): the direction of that loading is then not determined by the
data, and only the range, not a single corner, should be read.
}
\value{
An object of class \code{apesens_aie_result}, a list with components
\item{naive}{The AIE of the fit, its standard error (delta method over
  the probit coefficients) and their ratio. With \code{cluster} the
  standard error is cluster-robust, and the result also has
  \code{naive_vcov = "cluster"} and \code{n_clusters}.}
\item{box}{One row per interacted variable: \code{lambda} (slope in the
  benchmark's projection), \code{gamma_B} (probit coefficient of the
  benchmark), \code{g} (their product, the half-width of the box at
  \code{k = 1}) and, after a bootstrap, \code{share_sign_differs}.}
\item{moments}{\eqn{A_0}, \eqn{A_1}, \eqn{A_2}.}
\item{corners}{One row per multiple and corner: the signs \code{s1},
  \code{s2}, the loadings \code{h1}, \code{h2}, the implied AIE and,
  after a bootstrap, its bootstrap standard deviation.}
\item{range}{One row per multiple: \code{range_lo}, \code{range_hi}, the
  corners at which they are attained and, after a bootstrap,
  \code{sim_lo}, \code{sim_hi} (the simultaneous interval),
  \code{critical}, \code{n_boot}, \code{n_complete},
  \code{n_incomplete} and \code{status}.}
\item{boot}{After a bootstrap: the number of resamples, what was
  resampled, the seed, the per-resample estimates (\code{primitives}) and
  the corner effects per multiple (\code{draws}).}
\item{interaction_vars, benchmark, k, bootstrap, alpha, h, n}{The inputs
  and the number of rows.}

\code{print()} shows the range (and the interval) per multiple;
\code{summary()} adds the implied AIE at each corner of the box.
}
\seealso{
\code{\link{aie_glm_2way_cc}} for the AIE itself,
\code{\link{simultaneous_interval}} for the interval, and
\code{\link{apesens_aie_sbi}} for a simulation-based interval that does
not fix the form of the confounding in the same way.
}
\examples{
set.seed(1)
n <- 2000
x1 <- rnorm(n); x2 <- 0.3 * x1 + rnorm(n)
w <- 0.5 * x1 - 0.4 * x2 + rnorm(n)        # observed benchmark
u <- 0.5 * x1 - 0.4 * x2 + rnorm(n)        # left out of the model
y <- as.integer(-0.2 + 0.4 * x1 + 0.3 * x2 + 0.3 * x1 * x2 +
                  0.7 * w + 0.7 * u + rnorm(n) > 0)
d <- data.frame(y, x1, x2, w)
fit <- glm(y ~ x1 * x2 + w, family = binomial("probit"), data = d)

res <- apesens_aie(fit, c("x1", "x2"), benchmark = "w", k = c(1, 2))
res
summary(res)

\donttest{
## with a simultaneous 95\% interval (a few seconds)
apesens_aie(fit, c("x1", "x2"), benchmark = "w", k = c(1, 2),
            bootstrap = TRUE, n_boot = 200, progress = FALSE)
}
}
\keyword{models}
