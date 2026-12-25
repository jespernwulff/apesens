\name{apesens-package}
\alias{apesens-package}
\docType{package}
\title{Sensitivity Analysis for Average Partial Effects in Probit Models}
\description{
  Omitted-variable sensitivity analysis targeting the Average Partial Effect
  (APE) in probit models. Conceptual cousin of the \code{sensemakr} package
  (Cinelli and Hazlett 2020), but on the probability scale rather than the
  latent-index coefficient.
}
\section{Entry point}{
  \code{\link{apesens}} takes a fitted probit \code{glm}, the name of the
  treatment and a benchmark covariate (or a named group of covariates),
  and returns the APE implied by an omitted confounder \eqn{k} times as
  strong as the benchmark. It handles continuous and binary treatments.

  For a continuous treatment \dQuote{as strong as the benchmark} has
  three meanings, chosen by \code{mode}:
  \describe{
    \item{\code{"observable"} (Mode 1)}{the confounder has \eqn{k} times
      the benchmark's observed partial \eqn{R^2}s, on the treatment side
      and on the latent outcome side. The fewest assumptions.}
    \item{\code{"structural_strict"} (Mode 2)}{the confounder has
      \eqn{k} times the benchmark's loadings in the structural equations
      and is uncorrelated with the benchmark.}
    \item{\code{"structural_range"} (Mode 3, the default)}{as Mode 2,
      over a user-supplied range of correlations between the confounder
      and the part of the benchmark that the other control variables do not
      explain (\code{cor_XU}); returns the implied APE range.}
  }
  For a binary treatment every mode uses one anchoring, \eqn{k} times the
  benchmark's latent partial \eqn{R^2}s, and the implied APE is evaluated
  by a bivariate probit with the latent error correlation fixed at the
  implied value; see \code{\link{binary_fixed_r}}.
}
\section{Further tools}{
  \describe{
    \item{\code{\link{apesens_rv}}}{robustness values without a
      benchmark: the smallest confounder strength (equal partial
      \eqn{R^2}s on both sides) at which the APE, or its confidence
      bound, reaches zero.}
    \item{\code{\link{structural_multiples}}}{for a structural benchmark
      and a continuous treatment, the multiple at which the implied APE
      reaches zero and the largest feasible multiple.}
    \item{\code{plot} method for \code{apesens} results}{naive estimate and
      the implied range per benchmark multiple, with bootstrap intervals
      (\code{\link{plot.apesens_result}}).}
    \item{\code{\link{plot_sensitivity_curve}}}{the implied APE against the
      latent-error correlation, with the benchmark multiples located on
      the same axis.}
    \item{\code{\link{apesens_simultaneous}}}{a simultaneous sampling
      interval for a sensitivity range, from a bootstrap of the analysis.}
    \item{Interaction effects}{\code{\link{aie_glm_2way_cc}} computes the
      average interaction effect (AIE) of two continuous regressors,
      \code{\link{apesens_aie}} its range under an omitted variable at
      most \code{k} times as strong as a benchmark covariate, with a
      simultaneous bootstrap interval, and
      \code{\link{apesens_aie_sbi}} a simulation-based sensitivity
      interval.}
  }
  The functions behind \code{apesens} (for example
  \code{\link{benchmark_structural_range}} and
  \code{\link{sensitivity_sweep}}) are exported for simulations and
  custom pipelines. Functions whose help title says \dQuote{Deprecated}
  are superseded and should not be used for new work.
}
\section{Sampling uncertainty}{
  Analytic standard errors treat the confounder's strength (the benchmark
  multiple) as known. For a continuous treatment a robust covariance of
  the probit coefficients enters through \code{vcov_fun} (for example
  \code{sandwich::vcovHC}). A benchmark's strength is itself estimated:
  \code{bootstrap = TRUE} re-estimates it in every resample, and with
  \code{cluster} whole clusters are resampled, which is the recommended
  route for clustered data. Without a bootstrap \code{cluster} makes the
  analytic standard errors cluster-robust (see \code{\link{apesens}}).
}
\references{
  Cinelli, C., and Hazlett, C. (2020). Making sense of sensitivity.
  \emph{JRSS B} 82(1), 39--67.

  Albert, J. H., and Chib, S. (1993). Bayesian analysis of binary and
  polychotomous response data. \emph{JASA} 88(422), 669--679.

  Wooldridge, J. M. (2010). \emph{Econometric Analysis of Cross Section
  and Panel Data} (2nd ed.). MIT Press.
}
\keyword{package}
