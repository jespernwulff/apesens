\name{apesens_aggregate}
\alias{apesens_aggregate}
\alias{print.apesens_aggregate_result}
\title{Multi-Confounder Aggregation for APE Sensitivity}
\description{
  Sensitivity to MULTIPLE independent omitted confounders. Where
  \code{\link{apesens}} answers \dQuote{what if one confounder as strong
  as the benchmark existed?}, \code{apesens_aggregate()} answers
  \dQuote{what if several distinct confounders, each proxied by its own
  observable benchmark, existed jointly?}.

  Each element of \code{confounder_list} represents ONE independent
  confounder: a single covariate name (single-variable benchmark) or a
  character vector (grouped benchmark). For each, the structural-identity
  inversion recovers the implied \eqn{(\pi_j, \gamma_j)}; the procedure
  then adds up the squared loadings of the confounders and evaluates the
  implied APE of one confounder with these totals (closed form by default;
  see \code{engine}). The result is an approximation, not a bound; see the
  details.

  Continuous treatment only.
}
\usage{
apesens_aggregate(fit, treatment, confounder_list,
                  k = c(1),
                  cor_XU = c(0),
                  signs = list(c(1L, 1L), c(1L, -1L),
                               c(-1L, 1L), c(-1L, -1L)),
                  vcov_fun = stats::vcov,
                  construction_seed = 1L,
                  cap_r2 = 0.95,
                  group_interpretation = c("structural", "observable"),
                  engine = c("closed_form", "construction"),
                  verbose = FALSE)

\method{print}{apesens_aggregate_result}(x, digits = 4, \dots)
}
\arguments{
  \item{fit}{A fitted \code{glm} probit object (continuous treatment).}
  \item{treatment}{Character. Name of the treatment variable in
    \code{model.matrix(fit)}.}
  \item{confounder_list}{A non-empty list. Each element represents ONE
    independent confounder and is either a single character string
    (single-variable benchmark) or a character vector (grouped
    benchmark). Mix freely.}
  \item{k}{Numeric vector of strength multipliers applied to every
    confounder's recovered structural strength. The strengths are
    recovered at \eqn{k = 1} and then scaled, with the implied
    treatment-error variance held at its \eqn{k = 1} value. This is not
    the inversion under \eqn{k} that \code{\link{apesens}} uses. At
    multiples other than \eqn{k = 1} its results therefore
    differ from \code{apesens(mode = "structural_range")} even for a
    single confounder, and it can return a value at a multiple that
    \code{apesens} reports as infeasible.}
  \item{cor_XU}{Numeric prior for the correlation between \eqn{U} and a
    benchmark's residual on the other control variables, applied uniformly.
    It does not enter the recovery of the benchmarks' strengths, which
    is done at \code{cor_XU = 0}; it enters only through the factor
    \eqn{1 - \rho^2} on the aggregate confounder's variance given the
    covariates, so \code{cor_XU} and \code{-cor_XU} give the same
    result. In \code{\link{apesens}} the correlation enters the
    inversion and its sign matters.}
  \item{signs}{List of \code{c(s_T, s_Y)} sign pairs.}
  \item{vcov_fun}{Function mapping a glm fit to a covariance matrix.}
  \item{construction_seed}{Integer seed for the orthogonal construction.}
  \item{cap_r2}{Upper cap on the aggregated partial-\eqn{R^2} targets.}
  \item{group_interpretation}{\code{"structural"} (default) or
    \code{"observable"}; see \code{\link{apesens}}. Applies to any
    grouped element of \code{confounder_list}.}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). Binary treatments are not supported by this function.}
  \item{verbose}{Logical; print progress messages.}
  \item{x}{An \code{apesens_aggregate_result} object (passed to
    \code{print}).}
  \item{digits}{Number of digits for the printed summary.}
  \item{\dots}{Unused; accepted for S3 generic compatibility.}
}
\value{
  An object of class \code{"apesens_aggregate_result"}: a list whose
  \code{envelope} component gives the aggregated implied-APE range per
  \code{k}, with the per-confounder recovered \eqn{(\pi_j,
  \gamma_{j,\mathrm{struct}})} retained for inspection. Has a
  \code{print} method.
}
\details{
  The single-confounder assumption behind \code{\link{apesens}} is
  usually violated in applied work. \code{apesens_aggregate()} lets the
  user state a multi-confounder hypothesis explicitly and gives an
  approximation to the APE under it. The approximation is not a bound and
  can miss in both directions, for two reasons:
  \itemize{
    \item The bias from several independent confounders depends on the sum
      of the products of their loadings on the treatment and on the
      outcome. The function adds the squared loadings on each side, which
      gives that sum only when all confounders have the same ratio of the
      two loadings, with the same sign. Otherwise it overstates the bias.
    \item Each benchmark's loadings are recovered as if its confounder were
      the only one omitted. This understates the bias, more so with more
      confounders and at larger \code{k}.
  }
  Simulated examples (n = 150,000, \code{k = 1}, each confounder exactly as
  strong as its benchmark) of the shift from the naive APE that the function
  reports, relative to the true shift: 1.00 for one confounder; 0.90, 0.85
  and 0.70 for two, three and five confounders with the same loadings; 2.6
  for two confounders, one mainly related to the treatment and one mainly to
  the outcome; 7.5 for two confounders whose biases nearly offset each
  other. List only variables that stand for different confounders: every
  entry adds to the totals.
}
\examples{
\donttest{
set.seed(1)
n <- 3000
X1 <- rnorm(n); X2 <- rnorm(n); U1 <- rnorm(n); U2 <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * U1 + 0.3 * U2 + rnorm(n)
Y <- as.integer(0.4 * T_ + 0.4 * X1 + 0.4 * X2 +
                0.4 * U1 + 0.4 * U2 + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2)
fit <- glm(Y ~ T_ + X1 + X2, family = binomial("probit"), data = df)
## Two independent confounders, proxied by X1 and X2 respectively:
res <- apesens_aggregate(fit, "T_", list("X1", "X2"), k = c(1, 2))
print(res)
}
}
\seealso{
  \code{\link{apesens}} for the single-confounder procedure.
}
\keyword{models}
