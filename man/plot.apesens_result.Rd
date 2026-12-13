\name{plot.apesens_result}
\alias{plot.apesens_result}
\title{Benchmark Ranges Plot for an apesens Result}
\description{
  Draws the naive estimate with its confidence interval and, below it, the
  implied APE for each benchmark multiple \eqn{k}: a thick bar for a range,
  a square for a single value. When the same analysis run with
  \code{bootstrap = TRUE} is supplied, a thin line gives the bootstrap
  interval of each entry.
}
\usage{
\method{plot}{apesens_result}(x, boot = NULL, alpha = 0.05, main = NULL,
     xlab = "Implied average partial effect",
     col = "#2a78d6", xlim = NULL, legend = TRUE, ...)
}
\arguments{
  \item{x}{A full-sample result of \code{\link{apesens}}
    (\code{bootstrap = FALSE}).}
  \item{boot}{Optional. The result of the same call with
    \code{bootstrap = TRUE}: same fit, treatment, benchmark, mode and
    \code{cor_XU} grid.}
  \item{alpha}{Level of the confidence interval of the naive estimate
    (default 0.05). The bootstrap intervals have the level of the bootstrap
    call.}
  \item{main, xlab}{Title and axis label.}
  \item{col}{Colour of the benchmark entries.}
  \item{xlim}{Axis limits. Default: everything that is drawn, and zero.}
  \item{legend}{If \code{TRUE} (default), draw a legend above the panel.}
  \item{...}{Ignored.}
}
\details{
  \strong{What is drawn for each multiple.}
  \itemize{
    \item \code{mode = "structural_range"} (continuous treatment): the range
      of the implied APE over the \code{cor_XU} prior, on the sign branches
      that move the estimate toward zero (the range in \code{x$envelope}).
      It is computed per benchmark from \code{x$details}, so a call with
      several groups gets one set of rows per group.
    \item \code{mode = "observable"} (continuous treatment): the single
      implied APE, at the sign that moves the estimate toward zero.
    \item \code{mode = "structural_strict"}: the single implied APE on the
      benchmark's own sign branch, which can move the estimate away from
      zero. Every multiple with a value is drawn, and its interval uses
      every resample with a value.
    \item Binary treatment: the range over the two sign products. A multiple
      whose implied partial \eqn{R^2} reaches one is labelled inadmissible.
  }

  \strong{The thin lines} are drawn only when \code{boot} is supplied,
  because a full-sample result has no valid interval at a benchmark
  multiple: its standard errors hold the benchmark's estimated strength
  fixed, and are too small by a margin that grows with \eqn{k}. The
  bootstrap of \code{apesens} resamples rows (or clusters), refits the model
  and re-estimates the benchmark in every resample, so its intervals include
  both sources of sampling error. For each entry the line runs from the
  \code{alpha/2} quantile of the resampled lower end to the
  \code{1 - alpha/2} quantile of the resampled upper end (for a single
  value: its percentile interval), with the \code{alpha} of the bootstrap
  call. The limits are computed from the per-resample table
  (\code{attr(boot$details, "per_boot")}) on the same cells as the bar. They
  are not the \code{ape_lo}, \code{ape_hi} printed for a bootstrap result
  with \code{mode = "structural_range"}, which span all sign branches.

  A multiple that is not evaluable in the full sample (inadmissible, or
  above the structural ceiling) gets no interval. A resample in which a
  multiple is not evaluable does not contribute; the returned table gives
  the number of resamples behind each interval (\code{n_boot_ok} of
  \code{n_boot}), and a message says so when an interval rests on part of
  the resamples only. Such an interval is conditional on the multiple being
  evaluable.

  For \code{mode = "structural_range"} a multiple can be feasible for some
  \code{cor_XU} priors and not for others, and the feasible set can differ
  between the full sample and a resample. The interval then pools ranges
  over different sets of priors. \code{n_boot_same} is the number of
  resamples in which the feasible set is that of the full sample; a message
  names the multiples for which it is smaller than \code{n_boot_ok}. For
  those, \code{\link{apesens_simultaneous}} is the tool: it counts the
  incomplete resamples and reports whether a regular interval exists.

  The intervals are for the quantity the procedure reports, the implied APE
  if a confounder is \eqn{k} times as strong as the benchmark. Whether
  \eqn{k} times the benchmark is the right strength is the analyst's
  judgement, not something an interval covers.

  The device's graphical parameters are restored afterwards.
}
\value{
  Invisibly, a data frame with one row per drawn row: \code{label},
  \code{kind} (\code{"naive"}, \code{"range"} or \code{"value"}),
  \code{benchmark}, \code{k}, \code{lo}, \code{hi}, \code{est}, the interval
  (\code{int_lo}, \code{int_hi}: the confidence interval for the naive row,
  the bootstrap interval otherwise), \code{status}, \code{n_boot},
  \code{n_boot_ok}, \code{n_boot_same} and the vertical position \code{y}.
  Attributes
  \code{"anchoring"} and \code{"boot_level"}.
}
\examples{
set.seed(1)
n <- 1000
X1 <- rnorm(n); U <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1)
fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

res <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2))
plot(res, main = "Effect of T on Y: multiples of X1")

\donttest{
## with bootstrap intervals
bt <- apesens(fit, "T_", "X1", cor_XU = c(0, 0.1, 0.2), bootstrap = TRUE,
              n_boot = 100, progress = FALSE)
tab <- plot(res, boot = bt)
tab[, c("label", "lo", "hi", "int_lo", "int_hi", "n_boot_ok")]
}
}
\seealso{
  \code{\link{apesens}}, \code{\link{plot_sensitivity_curve}},
  \code{\link{bootstrap_structural_range}}.
}
\keyword{hplot}
