\name{breakdown_k}
\alias{breakdown_k}
\title{Smallest k That Erases the APE / Loses Significance}
\description{
  Given a benchmark covariate, finds the smallest multiplier \eqn{k} such
  that a confounder \eqn{k} times as strong as the benchmark drives the
  worst-case APE to zero (\code{criterion = "zero"}) or out of statistical
  significance (\code{criterion = "signif"}). Strength is observable
  strength: the coordinate at \eqn{k} is \eqn{k} times the benchmark's
  observed partial \eqn{R^2}s (\code{r2_T_bench}, \code{r2_Y_bench} of
  \code{\link{benchmark_covariates}}), each capped at \code{cap_r2}. For
  multiples of a benchmark's structural loadings see
  \code{\link{structural_multiples}}.

  Uses upward probing on \eqn{k} until the criterion is first violated,
  then bisects via \code{uniroot}.
}
\usage{
breakdown_k(benchmark_name, Y, T_vec, X_design, naive_fit,
            benchmark_table = NULL,
            criterion = c("zero", "signif"),
            alpha = 0.05,
            signs = list(c(1L, 1L), c(1L, -1L),
                         c(-1L, 1L), c(-1L, -1L)),
            seed = 1L,
            k_max = 10,
            k_probes = c(0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 7, 10),
            cap_r2 = 0.95,
            tol = 0.02,
            vcov_fun = stats::vcov,
            engine = c("closed_form", "construction"))
}
\arguments{
  \item{benchmark_name}{Character. Name of the benchmark covariate.}
  \item{Y, T_vec, X_design, naive_fit}{Response, treatment, design
    (with the intercept column \code{"(Intercept)"} and column names),
    and the naive probit returned by
    \code{\link{fit_naive_probit}(Y, T_vec, X_design)}. A \code{glm}
    fitted by the user is refused, because the function relies on the
    internal column names of that fit.}
  \item{benchmark_table}{Optional output of \code{benchmark_covariates}.
    Computed internally if NULL.}
  \item{criterion}{\code{"zero"} for the smallest k where worst-case APE
    crosses 0; \code{"signif"} for the smallest k where the lower
    confidence bound first crosses 0 (i.e., significance is lost).}
  \item{alpha}{Significance level for the signif criterion (default 0.05).}
  \item{signs, seed, cap_r2, vcov_fun}{See \code{\link{apesens}}.}
  \item{k_max}{Upper bound on the search. \code{k_max} itself is always
    evaluated, so a breakdown between the largest probe and \code{k_max}
    is found.}
  \item{k_probes}{Numeric vector of probe values for upward bracketing.
    Values above \code{k_max} are not used.}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). For a binary treatment \code{"closed_form"} evaluates
    each coordinate with the fixed-correlation bivariate probit of
    \code{\link{binary_fixed_r}}.}
  \item{tol}{Tolerance for the bisection root finder.}
}
\value{
  List with components \code{k} (the breakdown multiplier; \code{Inf} if
  the criterion is not met at any probe value up to \code{k_max}),
  \code{status}, \code{criterion}, \code{alpha}, \code{naive_ape} and
  \code{naive_se}. When a breakdown is found (\code{status} \code{"ok"}
  or \code{"ok_cap_active"}) the list also has \code{cap_active}
  (TRUE if the cap on R^2 was hit at the breakdown; interpret with
  caution), \code{final_ape}, \code{final_se}, \code{final_t},
  \code{final_a}, \code{final_b_star}, \code{final_sign} (the implied
  APE, the coordinate and the sign pair at the breakdown) and
  \code{r2_T_bench}, \code{r2_Y_bench} (the benchmark's observed partial
  \eqn{R^2}s). Other statuses: \code{"already_broken"} (\code{k = 0}:
  the criterion already holds for the naive estimate),
  \code{"not_broken_within_k_max"} (\code{k = Inf}),
  \code{"not_broken_below_inadmissible"} (\code{k = Inf}: the search
  ended at the largest multiple at which \eqn{k} times the benchmark's
  partial \eqn{R^2}s stays below one, returned as
  \code{k_inadmissible}; larger multiples describe no omitted variable
  and are not examined),
  \code{"uniroot_failed"} and \code{"naive_eval_failed"}
  (\code{k = NA}).
}
\seealso{
  \code{\link{apesens}}, \code{\link{benchmark_sensitivity}},
  \code{\link{plot_sensitivity_contour}}.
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

## How many times as strong as x1 (in observed partial R2s) would an
## omitted variable have to be for the worst-case APE to reach zero,
## and for it to lose significance at the 5 percent level?
bk_zero <- breakdown_k("x1", y, d, X, naive, criterion = "zero")
bk_sig  <- breakdown_k("x1", y, d, X, naive, criterion = "signif")
c(zero = bk_zero$k, signif = bk_sig$k)
bk_zero$status
}
\keyword{models}
