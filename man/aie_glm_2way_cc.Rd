\name{aie_glm_2way_cc}
\alias{aie_glm_2way_cc}
\title{Two-Way Continuous-Continuous Average Interaction Effect for a
Fitted GLM}
\description{
Computes the Average Interaction Effect (AIE) for a two-way
continuous-continuous interaction in a fitted GLM (probit, logit, or
linear), using the analytic engine of Radean (2023) (Stata
\code{ginteff}). In a check made during development, on a probit fit
and with one common step for both variables (the default up to 0.9.3),
the estimate and its standard error were identical to those of an R
implementation of \code{ginteff}; that check is not among the package's
tests.
}
\usage{
aie_glm_2way_cc(fit, var1, var2, h = NULL, vcov_fun = stats::vcov,
                data = NULL)
}
\arguments{
  \item{fit}{A fitted \code{glm} or \code{lm} object whose formula
    contains an explicit interaction between \code{var1} and \code{var2}.}
  \item{var1, var2}{Character names of the two interacted continuous
    variables.}
  \item{h}{Numerical step of the central differences. \code{NULL}
    (default) uses one step per variable, \code{0.01 * sd(var1)} and
    \code{0.01 * sd(var2)}. One number is a common step for both
    variables; two numbers are the steps for \code{var1} and
    \code{var2}. Versions up to 0.9.3 used the common step
    \code{0.01 * max(sd(var1), sd(var2))}, which is far too large for
    the variable with the smaller scale when the two standard deviations
    differ by a factor of 100 or more (see \code{NEWS}); pass that number
    to reproduce an earlier result.}
  \item{vcov_fun}{A function returning a covariance matrix; defaults to
    \code{stats::vcov}.}
  \item{data}{Optional data frame on which to evaluate the interaction.
    \code{NULL} (default) recovers the data from \code{fit}; give the
    data frame when it cannot be recovered that way.}
}
\details{
The AIE is computed as a signed linear combination of the conditional
mean evaluated at the four vertices of a small hypercube in
\eqn{(X_1, X_2)} around the observed data, divided by \eqn{(2h)^2}. The
standard error is obtained by delta method through the analytic
gradient.

The effect is evaluated with the terms of the fit. Bases that depend on
the data (\code{poly()}, \code{splines::ns()}, \code{scale()}) are
those of the fit, also when the fit used \code{subset} or dropped rows
with missing values. Versions up to 0.9.3 rebuilt such a basis on the
rows at hand, which gave a different basis, and a wrong AIE without any
message, whenever the fit had not used every row of its data (see
\code{NEWS}).

Fits with prior weights, with an offset, or of class \code{svyglm} are
refused: the average would leave the weights or the offset out. When
\code{data} is not given, the data are recovered from the fit; if they
no longer reproduce its linear predictor the function stops. That
happens when the data frame was changed after fitting, and when a
data-dependent transformation is nested in another call, such as
\code{I(scale(x)^2)}, in a fit with \code{subset} or missing rows.
}
\value{
A list with components
\code{aie} (the AIE point estimate),
\code{se} (delta-method standard error),
\code{t} (t-statistic against zero),
\code{gradient} (the gradient vector used in the delta method),
\code{h} (the two steps used, named by variable), and
\code{n_used} (the number of rows of the data frame the effect was
evaluated on).
}
\references{
Radean, M. (2023). ginteff: a generalized command for computing
interaction effects. \emph{The Stata Journal} 23(2): 301-335.

Ai, C., and Norton, E. C. (2003). Interaction terms in logit and probit
models. \emph{Economics Letters} 80(1): 123-129.
}
\seealso{
\code{\link{apesens_aie}} for the sensitivity of this AIE to an omitted
variable, and \code{\link{apesens_aie_sbi}} for a simulation-based
sensitivity interval.
}
\examples{
\dontrun{
  set.seed(1)
  n <- 2000
  X1 <- rnorm(n); X2 <- rnorm(n)
  Y <- as.integer(0.5 * X1 + 0.4 * X2 + 0.3 * X1 * X2 + rnorm(n) > 0)
  fit <- glm(Y ~ X1 * X2, family = binomial("probit"))
  aie_glm_2way_cc(fit, "X1", "X2")
}
}
