\name{apesens_rv}
\alias{apesens_rv}
\alias{print.apesens_rv_result}
\title{Robustness Value for the Probit APE (Benchmark-Free)}
\description{
  Computes the smallest \eqn{r} on the diagonal \eqn{R^2_T = R^2_Y = r}
  at which the worst-case-toward-zero APE crosses zero (RV_q) or its
  lower confidence bound first crosses zero (RV_qa).

  Probit-APE analog of the Cinelli & Hazlett (2020) Robustness Value
  (also the Chernozhukov et al. "Long story short" sharp-bound framework
  for OLS). It answers the benchmark-FREE question:
  \dQuote{What is the smallest partial-\eqn{R^2} of a hypothetical
  confounder (on both T and Y* simultaneously) that would zero the
  probit APE?}

  Compare with \code{\link{breakdown_k}}, which answers the
  benchmark-ANCHORED question: \dQuote{What multiple of \eqn{X_j}'s
  observed strength would suffice?}
}
\usage{
apesens_rv(fit, treatment,
           alpha = 0.05,
           vcov_fun = stats::vcov,
           construction_seed = 1L,
           cap_r2 = 0.95,
           n_grid = 30,
           signs = list(c(1L, 1L), c(1L, -1L),
                        c(-1L, 1L), c(-1L, -1L)),
           engine = c("closed_form", "construction"),
           cluster = NULL)
}
\arguments{
  \item{fit}{A fitted \code{glm} probit object. Continuous and binary
    treatments are both supported. For binary T each point
    of the diagonal is evaluated by the fixed-correlation bivariate probit
    of \code{\link{binary_fixed_r}}.}
  \item{treatment}{Character. Name of the treatment variable in
    \code{model.matrix(fit)}.}
  \item{alpha}{Significance level for RV_qa. Default 0.05.}
  \item{vcov_fun}{Function mapping a glm fit to a covariance matrix.
    Default \code{stats::vcov}. Pass
    \code{function(f) sandwich::vcovHC(f, type = "HC3")} for HC3.}
  \item{construction_seed}{Integer. Seed for the orthogonal-basis
    construction.}
  \item{cap_r2}{Numeric. Upper bound for the partial-\eqn{R^2} grid.
    Default 0.95.}
  \item{n_grid}{Integer. Number of grid points for the initial search.
    Bisection refines the breakdown between bracketing grid points.}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). For binary treatments \code{"closed_form"} selects the
    fixed-correlation bivariate probit and \code{"construction"} the old
    pseudo-latent construction, which over-corrects.}
  \item{signs}{List of \code{c(s_T, s_Y)} sign pairs. All four by
    default. For binary T only the worst-case sign product is needed and
    this argument is not used.}
  \item{cluster}{Optional vector of cluster identifiers, one per
    observation used in the fit. When no \code{vcov_fun} is given it makes
    the standard errors cluster-robust: the naive one, and those behind
    \code{rv_qa}. For a continuous treatment this is the cluster-robust
    covariance of the probit coefficients described in
    \code{\link{apesens}}; for a binary treatment the fixed-correlation
    fits use their clustered sandwich. With a \code{vcov_fun} and a
    continuous treatment \code{cluster} is not used (a warning says so).
    Missing identifiers, a wrong length or a single cluster are an error
    where it is used.}
}
\value{
  Object of class \code{apesens_rv_result}: list with components
  \itemize{
    \item \code{rv_q}: smallest \eqn{r} that brings the worst-case APE
      to zero, or \code{NA} if not reached within \code{cap_r2}.
    \item \code{rv_qa}: smallest \eqn{r} that makes the result no
      longer significant at \code{alpha}. \code{0} when the naive
      estimate is already insignificant at \code{alpha}. \code{NA} if significance is not lost within
      \code{cap_r2}.
    \item \code{alpha}, \code{cap_r2}: settings.
    \item \code{naive_ape}, \code{naive_se}, \code{naive_t}: the
      unadjusted estimate. When \code{cluster} made the standard error,
      \code{naive_vcov = "cluster"} and \code{n_clusters} are added.
    \item \code{grid}: data frame with the per-\eqn{r} worst-case APE,
      SE, and \eqn{|t|}.
  }

  Has a custom \code{print} method giving the verbal interpretation.
}
\section{Methodological notes}{
  \itemize{
    \item This RV is on the probit \emph{latent} scale (\eqn{Y^*} has
      unit variance). The corresponding sensemakr RV from a linear
      probability model fit on the same data will typically be smaller,
      reflecting the \eqn{Y} vs \eqn{Y^*} variance difference. Both
      are coherent within their respective scales.
    \item The RV is a summary along the diagonal
      \eqn{R^2_T = R^2_Y}. It says nothing about asymmetric
      \eqn{(R^2_T, R^2_Y)} pairs that could also bring the APE to
      zero. For those, use \code{\link{sensitivity_sweep}} on the full
      plane.
    \item For binary \eqn{T} the robustness values are found
      by root-finding on the worst-case branch of the fixed-correlation
      bivariate probit, and the result has
      \code{method = "biprobit_fixed_r"}. Its partial \eqn{R^2}s are on the
      latent scale on both axes, so a ratio to an LPM-based robustness value
      also reflects the treatment axis, not only the outcome scale.
      \code{\link{apesens_rv_sim}} is deprecated and forwards here.
  }
}
\examples{
\donttest{
set.seed(1)
n <- 2000
X1 <- rnorm(n); U <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
Y  <- as.integer(0.5 * T_ + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1)
fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)
rv <- apesens_rv(fit, treatment = "T_")
print(rv)
}
}
\seealso{
  \code{\link{breakdown_k}} for the benchmark-anchored analog.
  \code{\link{apesens}} for the full sensitivity workflow.
}
\keyword{models}
