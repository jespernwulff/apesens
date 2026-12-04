\name{plot_sensitivity_contour}
\alias{plot_sensitivity_contour}
\title{Base-R Contour Plot of the Sensitivity Surface}
\description{
  Plots a contour map of the worst-case APE over a 2D grid in
  \eqn{(R^2_T, R^2_Y)} space, with a heavy zero-APE contour, a dashed
  significance contour, observed-covariate benchmark points, and
  optional breakdown markers.

  Visual idiom mirrors \code{sensemakr} for OLS.
}
\usage{
plot_sensitivity_contour(wc_grid, bench_table = NULL,
                         benchmark_wc = NULL,
                         breakdown_pts = NULL,
                         naive_ape, naive_se,
                         alpha = 0.05,
                         main = NULL,
                         xlab = expression(R[T]^2),
                         ylab = expression(R[Y*"*"]^2),
                         ape_levels = NULL,
                         ...)
}
\arguments{
  \item{wc_grid}{Output of \code{\link{worst_case_pointwise}} on a grid
    sweep. The sweep itself (output of \code{\link{sensitivity_sweep}},
    one row per grid point and sign pair) is also accepted and is reduced
    to its worst case toward zero first; versions up to 0.9.3 plotted the
    first sign pair of each grid point in that case. Needs the columns
    \code{a}, \code{b_star}, \code{ape} and \code{t}.}
  \item{bench_table}{Optional. Output of \code{\link{benchmark_covariates}}
    -- the dots overlaid as benchmark points.}
  \item{benchmark_wc}{Optional. Output of \code{benchmark_worst_case}.}
  \item{breakdown_pts}{Optional breakdown points to mark: a result of
    \code{\link{breakdown_k}}, a list of such results, or a data frame
    with the columns \code{a}, \code{b_star}, \code{criterion}
    (\code{"zero"} or \code{"signif"}) and \code{k}. Results without a
    breakdown inside the search range are skipped.}
  \item{naive_ape, naive_se}{Naive APE and its standard error, e.g. from
    \code{\link{ape_delta_method_se}}. Both are needed for the default
    title (not when \code{main} is given); \code{naive_ape} is also
    needed to find the direction "toward zero" when \code{wc_grid} is an
    uncollapsed sweep.}
  \item{alpha}{Significance level for the dashed contour.}
  \item{main}{Optional plot title.}
  \item{xlab, ylab}{Axis labels.}
  \item{ape_levels}{Optional numeric vector of APE contour levels.}
  \item{...}{Passed to \code{contour}.}
}
\value{
  Invisibly, a list with the grid axes (\code{a_vals}, \code{b_vals}) and
  the matrices of the plotted APE and its t-statistic over the grid
  (\code{ape_mat}, \code{t_mat}). Called for the side effect of
  drawing on the current graphics device.
}
\seealso{
  \code{\link{apesens}}, \code{\link{sensitivity_sweep}},
  \code{\link{breakdown_k}}.
}
\examples{
set.seed(1)
n <- 600
x1 <- rnorm(n); x2 <- rnorm(n)
d <- 0.4 * x1 + 0.2 * x2 + rnorm(n)
y <- as.integer(0.5 * d + 0.4 * x1 + 0.3 * x2 + rnorm(n) > 0)
## the design holds the intercept column and the controls, with names
X <- cbind(`(Intercept)` = 1, x1 = x1, x2 = x2)
naive <- fit_naive_probit(y, d, X)
est <- ape_delta_method_se(naive, d, X)
grid <- seq(0, 0.5, by = 0.05)
sweep <- sensitivity_sweep(y, d, X, naive,
                           r2_T_grid = grid, r2_Y_ach_grid = grid)
worst <- worst_case_pointwise(sweep, est$ape)
bk <- list(breakdown_k("x1", y, d, X, naive, criterion = "zero"),
           breakdown_k("x1", y, d, X, naive, criterion = "signif"))
plot_sensitivity_contour(worst, naive_ape = est$ape, naive_se = est$se,
                         breakdown_pts = bk)
}
\keyword{hplot}
