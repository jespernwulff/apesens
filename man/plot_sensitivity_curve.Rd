\name{plot_sensitivity_curve}
\alias{plot_sensitivity_curve}
\alias{plot.apesens_curve}
\alias{print.apesens_curve}
\title{Sensitivity Curve: Implied APE against the Latent-Error Correlation}
\description{
  Draws the implied average partial effect as a function of one sensitivity
  parameter, the latent-error correlation \eqn{r}, with a pointwise band, the
  naive estimate at \eqn{r = 0}, and vertical marks at the two correlations
  at which the effect and its interval reach zero. Optionally locates the
  multiples of a benchmark (from \code{\link{apesens}}) on the same axis,
  below the curve.

  Works for continuous treatments (closed form, instant) and binary
  treatments (one bivariate probit fit per point of the curve).
}
\usage{
plot_sensitivity_curve(fit, treatment, result = NULL, boot = NULL,
                       r = NULL, alpha = 0.05,
                       vcov_fun = stats::vcov, cluster = NULL,
                       side = "both", plot = TRUE, progress = FALSE, ...)

\method{plot}{apesens_curve}(x, result = NULL, boot = NULL, side = "both",
     main = NULL,
     xlab = "Latent-error correlation r",
     ylab = "Implied average partial effect",
     col = "#2a78d6", xlim = NULL, ylim = NULL, annotate = TRUE, ...)

\method{print}{apesens_curve}(x, digits = 4, ...)
}
\arguments{
  \item{fit}{A fitted probit \code{glm}, as for \code{\link{apesens}}.}
  \item{treatment}{Character. Name of the treatment in
    \code{model.matrix(fit)}.}
  \item{result}{Optional. A full-sample \code{\link{apesens}} result for the
    same fit and treatment, or a list of such results (for example one with
    \code{mode = "observable"} and one with the default
    \code{mode = "structural_range"}). Their benchmark multiples are drawn
    below the curve at the correlations they imply.}
  \item{boot}{Optional. The same analysis run with \code{bootstrap = TRUE}
    (one result, or a list with one entry per entry of \code{result};
    \code{NULL} entries are allowed). Supplies the whiskers on the benchmark
    positions.}
  \item{r}{Optional numeric vector of correlations at which to evaluate the
    curve. Strictly inside \eqn{(-1, 1)} for a continuous treatment and
    within \eqn{[-0.9, 0.9]} for a binary one. The default covers 0.4 on the
    side that moves the estimate away from zero and 0.6 on the side that
    moves it toward zero, and more (up to 0.9) when the zero crossing of a
    continuous treatment or the smallest benchmark multiple lies further
    out, in steps of 0.01 for a continuous treatment and 0.05 for a binary
    one. Larger multiples that fall outside the axis are marked by an arrow
    at its edge.}
  \item{alpha}{Level of the pointwise band and of the interval crossing
    (default 0.05).}
  \item{vcov_fun}{Covariance function for the naive fit, as in
    \code{\link{apesens}}. Continuous treatments only; for a binary treatment
    the fixed-correlation fit has its own sandwich covariance.}
  \item{cluster}{Optional cluster identifiers (length n) for a
    cluster-robust band: for a binary treatment through the sandwich of
    the fixed-correlation fits, for a continuous treatment through the
    covariance of the probit coefficients when no \code{vcov_fun} is given
    (as in \code{\link{apesens}}). Missing identifiers are an error.}
  \item{side}{Which sign products of the benchmark multiples to draw:
    \code{"both"} (default) or \code{"toward_zero"}. One value, or one per
    entry of \code{result}.}
  \item{plot}{If \code{FALSE}, compute and return the curve without
    drawing.}
  \item{progress}{If \code{TRUE}, show a progress bar over the points of the
    curve (binary treatments).}
  \item{x}{An object returned by \code{plot_sensitivity_curve}.}
  \item{main, xlab, ylab}{Title and axis labels.}
  \item{col}{Colour of the curve; the band uses the same colour, made
    transparent.}
  \item{xlim, ylim}{Axis limits. Default: the range of the curve and its
    band.}
  \item{annotate}{If \code{TRUE} (default), label the naive estimate and the
    two crossings.}
  \item{digits}{Number of digits to print.}
  \item{...}{For \code{plot_sensitivity_curve}: passed to the \code{plot}
    method (\code{main}, \code{xlab}, \code{ylab}, \code{col}, \code{xlim},
    \code{ylim}, \code{annotate}). Otherwise ignored.}
}
\details{
  \strong{One sensitivity parameter.} The implied APE depends on the
  coordinate \eqn{(R^2_T, R^2_Y)} and on the signs only through
  \deqn{r = s_T s_Y \sqrt{\frac{R^2_T R^2_Y}{1 - R^2_T + R^2_T R^2_Y}},}
  the correlation, given the covariates, between the composite errors of
  the outcome and treatment equations (each error including the omitted
  confounder). For a continuous treatment
  \deqn{\mathrm{APE}(r) = \left(\hat\beta_T - \frac{r}{w\sqrt{1 - r^2}}\right)
    \overline{\phi(\hat\eta)},}
  with \eqn{w} the standard deviation of the treatment given the covariates
  and \eqn{\hat\beta_T}, \eqn{\hat\eta} from the naive probit; this is the
  closed form used by \code{\link{apesens}}, written in \eqn{r}. For a binary
  treatment \eqn{\mathrm{APE}(r)} is the average discrete change of the
  recursive bivariate probit with the error correlation fixed at \eqn{r}
  (\code{\link{binary_fixed_r}}).

  \strong{Sign of the axis.} \eqn{r} is the correlation itself, not its
  absolute value: \eqn{\mathrm{APE}(r)} is decreasing in \eqn{r}. A positive
  naive estimate moves toward zero for \eqn{r > 0}, a negative one for
  \eqn{r < 0}, and the two crossings are searched on that side.

  \strong{The two crossings} are the robustness values of
  \code{\link{apesens_rv}} on the \eqn{r} scale: a robustness value \eqn{x}
  (the diagonal coordinate \eqn{R^2_T = R^2_Y = x}) corresponds to
  \eqn{|r| = x / \sqrt{1 - x + x^2}}. The returned \code{crossings} table
  gives both. For a continuous treatment the zero crossing is exact,
  \eqn{r / \sqrt{1 - r^2} = \hat\beta_T w}. For a binary treatment the
  crossings are roots of the fitted values (tolerance \code{1e-4} in
  \eqn{r}), bracketed on the grid; if the effect has not reached zero on the
  grid the correlations 0.7, 0.8 and 0.9 are tried and added to the curve.

  \strong{What the band means.} The band is the sampling error of the
  implied APE at a \emph{stipulated} \eqn{r}. For a continuous treatment
  it uses the full delta-method standard error described in
  \code{\link{apesens}} (section on standard errors), with
  \code{vcov_fun} for its coefficient part; with
  \code{options(apesens.se = "coefficient")} it is the coefficient-only
  one. For a binary treatment it uses the standard error of the
  fixed-correlation fit (\code{\link{binary_fixed_r}}), which at
  \eqn{r = 0} can differ slightly from the standard error
  \code{apesens} prints for the naive APE. A benchmark
  multiple is an \emph{estimated} position on the axis, and its sampling
  error is not in the band: reading the band at a benchmark's position
  treats that position as known and understates the uncertainty,
  increasingly so at larger multiples. The whiskers show the uncertainty of
  the positions separately, and are drawn only when \code{boot} is supplied:
  \code{apesens(..., bootstrap = TRUE)} re-estimates the benchmark in every
  resample. They run between the \code{alpha/2} and \code{1 - alpha/2}
  quantiles (the \code{alpha} of the bootstrap call) of the resampled
  positions; for a structural range, from the lower quantile of the
  resampled weak end to the upper quantile of the resampled strong end. For
  an interval that combines both sources at a benchmark multiple, see the
  \code{plot} method for \code{apesens} results
  (\code{\link{plot.apesens_result}}).

  \strong{Benchmark positions.} A multiple evaluated by \code{apesens} at a
  single coordinate is a point; a structural range (\code{mode =
  "structural_range"}) is a bar from its weak to its strong end over the
  \code{cor_XU} prior. Positions are computed from the coordinates
  \code{apesens} actually evaluated, so the curve
  at a drawn position equals the implied APE in \code{result$details}.
  A multiple that is not evaluable in the full sample (inadmissible, or
  above the structural ceiling) is labelled as such and gets no whisker. A
  whisker that rests on part of the resamples only, because the multiple
  was not evaluable in the others, is announced by a message; the counts are
  in the returned table. With \code{mode = "structural_strict"} a bootstrap
  result has no per-resample coordinates and no whiskers are drawn.

  \strong{Cost for binary treatments.} Each point is one bivariate probit
  fit, started from the nearest fit already computed; with a few thousand
  observations and a dozen covariates a fit takes on the order of a second.
  The default grid has 21 points, and locating the two crossings takes some
  further fits. Compute once and redraw with
  \code{plot()}: the returned object carries everything that is drawn, and
  benchmark results can be added at that stage (\code{plot(cv, result =
  res)}) without refitting.

  \strong{Graphics.} Base graphics. With benchmark multiples the figure has
  two panels and uses \code{\link[graphics]{layout}}; the graphical
  parameters are restored afterwards. Without them the curve is drawn in the
  current panel with the current margins.
}
\value{
  Invisibly, an object of class \code{"apesens_curve"}: a list with
  \item{curve}{data frame with columns \code{r}, \code{ape}, \code{se},
    \code{lo}, \code{hi} (the band) and \code{status};}
  \item{crossings}{data frame with one row for \code{"zero"} and one for
    \code{"interval"}: the correlation \code{r}, the corresponding robustness
    value \code{rv}, and \code{status} (\code{"ok"}, \code{"at_zero"} when
    the naive interval already includes zero, \code{"not_reached"});}
  \item{positions}{\code{NULL}, or a data frame with one row per benchmark,
    multiple and sign product: \code{r_lo}, \code{r_hi} (equal for a point),
    the implied APE there (\code{ape_lo}, \code{ape_hi}), the whisker
    (\code{w_lo}, \code{w_hi}) and the number of resamples behind it
    (\code{n_boot_ok} of \code{n_boot});}
  \item{naive}{the curve at \eqn{r = 0} (\code{ape}, \code{se});}
  and \code{treatment}, \code{treatment_type}, \code{n_obs}, \code{alpha},
  \code{direction} (sign of the naive APE).
}
\examples{
set.seed(1)
n <- 1000
X1 <- rnorm(n); U <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1)
fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

## the curve alone
cv <- plot_sensitivity_curve(fit, "T_")
cv

## with the multiples of a benchmark, at observable strength
res <- apesens(fit, "T_", "X1", mode = "observable")
plot_sensitivity_curve(fit, "T_", result = res, main = "Effect of T on Y")

\donttest{
## whiskers on the positions: the same analysis with a bootstrap
bt <- apesens(fit, "T_", "X1", mode = "observable", bootstrap = TRUE,
              n_boot = 100, progress = FALSE)
plot(cv, result = res, boot = bt)

## binary treatment: one bivariate probit per point, so compute once ...
D <- as.integer(T_ > 0)
fit_b <- glm(Y ~ D + X1, family = binomial("probit"))
cv_b <- plot_sensitivity_curve(fit_b, "D", r = seq(-0.3, 0.6, by = 0.1),
                               plot = FALSE)
## ... and redraw as often as needed
plot(cv_b, result = apesens(fit_b, "D", "X1"))
}
}
\seealso{
  \code{\link{apesens}}, \code{\link{apesens_rv}},
  \code{\link{plot.apesens_result}}, \code{\link{binary_fixed_r}},
  \code{\link{plot_sensitivity_contour}}.
}
\keyword{hplot}
