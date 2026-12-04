\name{simultaneous_interval}
\alias{simultaneous_interval}
\alias{apesens_simultaneous}
\alias{print.apesens_simultaneous}
\title{Simultaneous sampling interval for a sensitivity range}
\description{
A sensitivity range (the smallest and largest implied effect over a set of
confounding specifications) has no nominal coverage level. These functions
compute an interval that covers all candidate effects of the range jointly,
from bootstrap resamples in which every model is refitted and every
benchmark re-estimated.
}
\usage{
simultaneous_interval(estimate, draws, alpha = 0.05)

apesens_simultaneous(result, boot, alpha = NULL, branch = NULL)
}
\arguments{
\item{estimate}{Numeric vector of the candidate effects in the original
  sample, one per label (grid point, sign product, root), preferably named.}
\item{draws}{Numeric matrix with one row per resample and one column per
  candidate, in the order (or with the names) of \code{estimate}. \code{NA}
  marks a candidate that is not evaluable in that resample.}
\item{alpha}{One minus the nominal level. For \code{apesens_simultaneous}
  the default is the level of the bootstrap result.}
\item{result}{A full-sample \code{\link{apesens}} result
  (\code{mode = "structural_range"} or \code{"observable"}). With
  \code{c(kT, kY)} pairs in \code{k} every pair is a multiple of its own
  (versions up to 0.9.3 kept one pair per \code{kT}).}
\item{boot}{The same call with \code{bootstrap = TRUE}.}
\item{branch}{\code{"toward_zero"}: the candidates are the cells on the sign
  product that moves the estimate toward zero (default for a continuous
  treatment). \code{"both"}: both sign products (default for a binary
  treatment, whose reported range spans the two).}
}
\details{
With \eqn{\hat\theta_\ell} the candidate estimates and \eqn{\theta^*_\ell}
their bootstrap counterparts, let \eqn{q} be the \eqn{1-\alpha} quantile of
\eqn{\max_\ell |\theta^*_\ell - \hat\theta_\ell|}. The interval is
\deqn{[\min_\ell \hat\theta_\ell - q,\; \max_\ell \hat\theta_\ell + q].}
Deviations are taken label by label before the end points are selected, so
ties and changing extrema are allowed. Under joint asymptotic normality of
the candidates and bootstrap consistency the interval covers every candidate
effect, and therefore the whole population range, with asymptotic
probability at least \eqn{1-\alpha}. It covers the structural effect when
its specification is one of the candidates and the stipulated strength is
the true one; whether that is so is a substantive judgment the interval does
not address.

The argument needs the same finite set of candidates in a neighbourhood of
the population fit. A resample that loses a candidate (a grid point that is
infeasible in that resample, a root that disappears) cannot supply the joint
statistic. Such resamples are not used and are never dropped silently: they
are counted in \code{n_incomplete}, the status is \code{"incomplete_draws"},
and \code{apesens_simultaneous} warns. Grid points that are not evaluable in
the full sample are not candidates (\code{n_not_evaluable}, status
\code{"grid_partly_infeasible"}).

For a structural range the candidates are labelled by benchmark correlation,
sign product and root, per benchmark and multiple. A single
benchmark-calibrated effect needs no simultaneous interval; use the
percentile interval of the bootstrap result.
}
\value{
\code{simultaneous_interval} returns a list with \code{lo}, \code{hi}, the
point range (\code{range_lo}, \code{range_hi}), the critical value, the
level, the numbers of candidates, resamples, complete and incomplete
resamples, \code{missing_by_candidate}, the resampled maxima
(\code{max_dev}) and \code{status}.

\code{apesens_simultaneous} returns a data frame with one row per benchmark
and multiple (and the column \code{kY} when \code{k} held
\code{c(kT, kY)} pairs): \code{range_lo}, \code{range_hi}, \code{int_lo}, \code{int_hi},
\code{level}, \code{n_candidates}, \code{n_not_evaluable}, \code{n_boot},
\code{n_complete}, \code{n_incomplete}, \code{n_extra} (resamples with a
candidate the full sample does not have) and \code{status}. It stops
when \code{result} has no cell on the sign branch asked for;
\code{branch = "both"} then takes the cells of both sign products.
}
\seealso{\code{\link{apesens}}, \code{\link{structural_multiples}}.}
\examples{
## the generic function
set.seed(1)
est <- c(a = 0.10, b = 0.12, c = 0.15)
draws <- sweep(matrix(rnorm(600, sd = 0.01), 200, 3), 2, est, "+")
colnames(draws) <- names(est)
simultaneous_interval(est, draws)[c("lo", "hi", "range_lo", "range_hi", "status")]

\donttest{
n <- 1500
X1 <- rnorm(n); X2 <- rnorm(n)
T_ <- 0.2 * X1 + 0.3 * X2 + rnorm(n)
Y <- as.integer(0.4 * T_ + 0.2 * X1 + 0.2 * X2 + rnorm(n) > 0)
fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"))
res <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = 1)
bt  <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.2), k = 1,
               bootstrap = TRUE, n_boot = 100, progress = FALSE)
apesens_simultaneous(res, bt)
}
}
