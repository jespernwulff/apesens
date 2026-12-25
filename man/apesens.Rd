\name{apesens}
\alias{apesens}
\alias{print.apesens_result}
\alias{summary.apesens_result}
\title{APE Sensitivity to Omitted-Variable Bias}
\description{
  Top-level entry point. Given a fitted probit \code{glm}, the name of the
  treatment variable and the name of a benchmark covariate, returns the
  implied APE under hypothetical confounding strengths.

  Auto-detects continuous vs binary treatment. For a continuous treatment
  the implied APE is evaluated in closed form from the naive fit (or by the
  constructive engine). For a binary treatment it is evaluated
  by a recursive bivariate probit with the latent error correlation fixed at
  the value implied by the coordinate; see \code{\link{binary_fixed_r}}.
}
\usage{
apesens(fit, treatment, benchmark,
        cor_XU = c(0, 0.1, 0.2, 0.3),
        k = c(1, 2, 3),
        signs = list(c(1L, 1L), c(1L, -1L),
                     c(-1L, 1L), c(-1L, -1L)),
        mode = c("structural_range", "observable", "structural_strict"),
        bootstrap = FALSE,
        n_boot = 200,
        alpha = 0.05,
        vcov_fun = stats::vcov,
        cluster = NULL,
        construction_seed = 1L,
        cap_r2 = 0.95,
        group_interpretation = c("structural", "observable"),
        engine = c("closed_form", "construction"),
        n_cores = 1L,
        progress = TRUE,
        verbose = FALSE)
}
\arguments{
  \item{fit}{A fitted \code{glm} probit object, e.g.
    \code{glm(Y ~ T + X1 + X2, family = binomial("probit"), data = df)}.}
  \item{treatment}{Character. Name of the treatment variable in
    \code{model.matrix(fit)}.}
  \item{benchmark}{Character (single variable) OR named list of character
    vectors (grouped benchmarks, sensemakr style; one row per list element
    using joint partial R^2 of the group).
    \code{mode = "structural_range"} with grouped benchmarks is supported
    for continuous T via
    \code{\link{implied_structural_identity_targets_group}}.
    \code{mode = "structural_strict"} is single-variable only for continuous
    T. For binary T a single group is supported in every mode.}
  \item{cor_XU}{Numeric vector. User's prior range over the correlation
    between the omitted variable \eqn{U} and the part of the benchmark that
    the other control variables do not explain (the residual of the
    benchmark from its regression on them; the treatment is not among
    them). This is not the correlation with the benchmark
    itself: if \eqn{U} is unrelated to the other control variables,
    \eqn{Cor(U, X_j)} is this number times
    \eqn{sd(residual) / sd(X_j)}, so a prior stated for
    \eqn{Cor(U, X_j)} is divided by that ratio before it is passed.
    The procedure reports the implied APE for each value in the grid.
    Default \code{c(0, 0.1, 0.2, 0.3)}. The default has no negative values.
    With a negative correlation the implied APE can lie further toward zero,
    so unless a negative correlation can be ruled out, cover both signs, for
    example with \code{seq(-0.2, 0.2, by = 0.1)}. Each entry is one scalar
    prior. For a group of two or more variables its size is the largest
    multiple correlation of \eqn{U} with the group and its sign says which
    end of the implied range is reported; see the section on the
    correlation with a group. One correlation per member is a \emph{list} of
    named vectors, one per prior, e.g.
    \code{list(c(X1 = 0.3, X2 = 0.1))}; the names of a plain numeric vector
    are not used (a warning says so when they are names of group members).
    Not used for binary treatments (a message says so when it is supplied).}
  \item{k}{Numeric vector of finite, non-negative strength multipliers
    (\code{k = 1, 2, 3} means "as strong as", "twice as strong", "three
    times as strong"). What is multiplied depends on the mode: in
    \code{mode = "observable"} (and for a binary treatment) the benchmark's
    partial \eqn{R^2}s, in the structural modes its loadings, so the same
    \code{k} is a much stronger confounder in the structural modes. There
    the benchmark's loadings are recovered under each \code{k} (see the
    section on structural multiples) and a multiple can be infeasible. In
    \code{mode = "observable"} with a continuous treatment \code{k} may also
    be a list of \code{c(kT, kY)} pairs.}
  \item{signs}{List of \code{c(s_T, s_Y)} sign pairs. All four combinations
    by default; user can restrict to a substantively-motivated direction.
    Not used by \code{mode = "structural_strict"}, which evaluates the
    benchmark's own sign product.}
  \item{mode}{One of \code{"structural_range"} (default; Mode 3),
    \code{"observable"} (Mode 1; sensemakr-style), or
    \code{"structural_strict"} (Mode 2: \code{cor_XU = 0} and the sign
    product of the benchmark's own loadings, single benchmark only). For a
    binary treatment there is one anchoring (see below); a structural mode
    asked for by name is replaced with a message.}
  \item{bootstrap}{Logical. If TRUE, wraps the procedure in a case (or
    cluster) bootstrap and returns sample-distribution-aware CIs
    (\code{ape_lo}/\code{ape_hi}) plus a per-replicate \code{per_boot}
    table. Supported for all three modes. A multiple that has no value
    in the full sample gets no interval (section on bootstrap tables).}
  \item{n_boot}{Number of bootstrap replicates. Resamples that give no
    result (a resample in which a model cannot be fitted, for instance)
    are left out, and one warning says how many.}
  \item{alpha}{Significance level for the bootstrap CI (default 0.05).}
  \item{vcov_fun}{Function taking a glm fit and returning a covariance
    matrix for the probit coefficients. Default \code{stats::vcov}. Pass
    \code{function(f) sandwich::vcovHC(f, type = "HC3")} for HC3. It is
    applied to an internal refit of the full sample whose data hold only
    the regressors, under the column names of the design matrix. A cluster
    variable inside it must therefore be a vector, not a formula:
    \code{function(f) sandwich::vcovCL(f, cluster = df$id)}. A formula is
    looked up outside the data of the fit (R stops, or takes an object of
    that name from the workspace, whatever it holds), and a warning says
    so. For clustered data \code{cluster} gives the same covariance without
    such a function. \code{vcov_fun} is not applied inside bootstrap
    resamples, which supply values only. With clustered data the analytic
    standard error is only partly cluster-robust (the terms for the
    residual treatment variance and for the average over the regressors
    treat observations as independent); for intervals prefer
    \code{bootstrap = TRUE} with \code{cluster}. For a binary treatment
    \code{vcov_fun} enters the naive standard error only.}
  \item{cluster}{Optional vector of cluster IDs, one per observation used
    in the fit (if \code{glm()} dropped rows with missing values, drop the
    same rows). With \code{bootstrap = TRUE}, clusters are resampled with
    replacement. When no \code{vcov_fun} is given it also makes the
    analytic standard errors cluster-robust: the naive standard error and
    the standard errors of the sensitivity cells. For a continuous
    treatment this is a cluster-robust covariance of the probit
    coefficients with the factor \eqn{G/(G-1)} for \eqn{G} clusters, the
    covariance that \code{sandwich::vcovCL(fit, cluster)} returns for a
    glm; see \code{vcov_fun} for what it leaves out (a message repeats
    it). For a binary treatment the cells use the clustered sandwich of
    the constrained bivariate likelihood. A \code{vcov_fun} that is given
    keeps precedence for the probit coefficients; for a continuous
    treatment without a bootstrap \code{cluster} is then not used (a
    warning says so). Missing IDs, a wrong length or a single cluster are
    an error where it is used.}
  \item{construction_seed}{Integer seed for the orthogonal-basis construction
    (continuous T); not used for binary T.}
  \item{cap_r2}{Cap on the partial-R-squared targets (default 0.95). It
    is not applied to an exact structural solution under the
    closed-form engine, which is evaluated at its own coordinate. In
    \code{mode = "observable"} a multiple at which \eqn{k} times a
    partial \eqn{R^2} of the benchmark lies between the cap and one is
    evaluated at the cap and flagged (column \code{capped}); when the
    product reaches one the row is flagged and has no value (\code{NA}),
    because no omitted variable has that strength.}
  \item{group_interpretation}{For grouped structural-equivalence
    (continuous T): \code{"structural"} (default) or
    \code{"observable"}.}
  \item{n_cores}{Integer. If \code{> 1} AND \code{bootstrap = TRUE},
    runs the bootstrap replicates on a PSOCK cluster.}
  \item{progress}{Logical (default \code{TRUE}). When
    \code{bootstrap = TRUE}, show a progress bar over the bootstrap
    replicates. Serial runs use a base-R \code{utils::txtProgressBar};
    parallel runs show a bar when the suggested \pkg{pbapply} package
    is installed. Set \code{FALSE} for quiet runs. Ignored when
    \code{bootstrap = FALSE}.}
  \item{engine}{Evaluation engine for continuous treatments:
    \code{"closed_form"} (default) evaluates the implied APE
    analytically from the naive fit --- exactly scale-invariant, no
    synthetic-confounder construction, augmented refits, or
    achieved-R^2 root-finding --- with delta-method SEs propagated
    through the inversion map. \code{"construction"} is the original
    synthetic-confounder engine, retained as a cross-check (agreement
    between the engines is a diagnostic of the conditional-Gaussianity
    assumption). Binary treatments use the fixed-correlation bivariate
    probit regardless of \code{engine}.}
  \item{verbose}{If TRUE, prints high-level progress messages.}
}
\value{
  An object of class \code{"apesens_result"}: a list with components
  \code{mode}, \code{treatment_type} (continuous / binary),
  \code{naive} (point + SE + t for the naive APE), \code{envelope}
  (implied APE range per benchmark and k), and \code{details}
  (the full per-cell sensitivity table). When \code{cluster} made the
  naive standard error, the result also has \code{naive_vcov = "cluster"}
  and \code{n_clusters}. \code{mode =
  "structural_strict"} without a bootstrap returns \code{details} only,
  one row per \code{k}, with the evaluated \code{sign_product}.

  For \code{mode = "structural_range"} without a bootstrap the envelope
  also has \code{cells_ok} and \code{cells}: the number of \code{cor_XU}
  priors with a value on the toward-zero sign branch, and the number of
  priors. A row with \code{cells_ok < cells} is a range over part of the
  prior grid.

  With \code{bootstrap = TRUE} the envelope holds percentile limits
  (\code{ape_lo}, \code{ape_hi}) and counts of resamples, and
  \code{details} is the per-cell bootstrap table, with the per-resample
  values in \code{attr(details, "per_boot")}; see the section on
  bootstrap tables. In \code{mode = "observable"} (continuous treatment)
  and \code{mode = "structural_strict"} the columns \code{ape} and
  \code{se} are then the mean and the standard deviation over the
  resamples, not the estimate and its analytic standard error.

  Has a custom \code{print} method that displays the envelope as a
  human-readable table, and a \code{plot} method,
  \code{\link{plot.apesens_result}}.

  The per-cell table of \code{mode = "structural_range"} also
  has \code{root} (label of the solution within its sign branch),
  \code{own_branch} (whether the sign branch is the hypothesis itself) and
  both standard errors, \code{se_coef} and \code{se_full} (continuous
  treatments; a binary-treatment table has \code{se} only).
}
\section{Bootstrap tables}{
  With \code{bootstrap = TRUE} a row of the envelope has an interval
  exactly where the same call without bootstrap has a value. A multiple
  that the full sample cannot evaluate (an infeasible structural multiple,
  or one at which \code{k} times a partial \eqn{R^2} reaches one) is
  \code{NA}, also when some resamples can evaluate it: those resamples
  are a selected subset, and an interval from them describes no quantity
  of the sample at hand. A note under the printed table names such rows.

  Columns of the envelope with \code{bootstrap = TRUE}, beside the
  limits:
  \itemize{
    \item \code{n_boot}: the number of resamples asked for.
    \item \code{n_boot_ok} (\code{mode = "observable"} with a continuous
      treatment, \code{mode = "structural_strict"}; a row is one cell):
      the number of resamples with a value.
    \item \code{n_boot_min} (\code{mode = "structural_range"}, binary
      treatment; a row is a range over cells): the smallest number of
      resamples with a value over the row's cells.
    \item From the full sample: \code{cells_ok} and \code{cells}
      (\code{mode = "structural_range"}), \code{status}
      (\code{mode = "structural_strict"}, binary treatment),
      \code{capped} (\code{mode = "observable"}).
  }
  When the count is below \code{n_boot}, the limits use the resamples
  that have a value.

  In \code{mode = "structural_range"} the limits of a row are the
  smallest lower and the largest upper percentile limit over the cells
  (prior, sign branch, solution) that have a value in the full sample;
  \code{cells_ok < cells} says that only part of the priors has a value
  on the branch toward zero in the full sample.
  For an interval for the toward-zero range as a whole use
  \code{\link{apesens_simultaneous}}.
}
\section{Structural multiples}{
  "An omitted variable \eqn{k} times as strong as the benchmark" compares
  coefficients in the same full model. The structural modes therefore
  recover the benchmark's own loadings under the proposed \eqn{k}
  (inversion under \eqn{k}).

  A multiple is not always feasible: beyond some \eqn{k} the implied
  outcome-side or treatment-side partial \eqn{R^2} would reach one. Such
  cells have \code{NA} values and a \code{status}
  (\code{"ceiling_exceeded"}, \code{"t_residual_infeasible"},
  \code{"k_rho_singular"}, \code{"T_no_admissible_root"}, and
  \code{"partly_infeasible"} for a group); the envelope of a
  multiple without an evaluable cell on the toward-zero branch is \code{NA}.
  When a multiple is feasible for some \code{cor_XU} priors only, its range
  is taken over those priors (\code{cells_ok} of \code{cells} in the
  envelope, and a note in the printed table); such a row is not comparable
  with a row that covers the whole grid, and can look milder than a smaller
  multiple. \code{\link{structural_multiples}} returns the largest feasible
  multiple and the multiple at which the implied effect reaches zero, per
  prior.

  For a single benchmark all four sign branches are evaluated at the
  benchmark-oriented coordinate, as before; only the branch with
  \eqn{s_T s_Y = \mathrm{sign}(\pi\gamma)} is the hypothesis
  \eqn{(\pi_U, \gamma_U) = k(\pi, \gamma)} (\code{own_branch}). For a group
  of two or more variables strength is the standard deviation of the group's
  index contribution, each sign product is solved separately, and at
  \eqn{k > 1} a sign product can have several solutions, all of which enter
  the range (\code{root}, at \code{cor_XU = 0} and for a list of member
  correlations; the ends reported for other scalar priors are taken over
  all solutions).
}
\section{Correlation with a group}{
  For a group of two or more variables the calculation needs the
  correlation of \eqn{U} with every member (each member taken as its
  residual on the control variables outside the group). One number given to
  every member would describe a different \eqn{U} for every coding of the
  group: a variable that has correlation 0.2 with experience and 0.2 with
  its square does not have correlation 0.2 with centred experience and its
  square, or with each of two orthogonal polynomials, although all of these
  give the same probit.

  \code{abs(cor_XU)} is therefore the largest \emph{multiple correlation}
  of \eqn{U} with the group, that is, its correlation with the best linear
  combination of the members. It does not depend on how the group is coded.
  All combinations of member correlations up to that size are considered,
  and the cell reports one end of what they imply:
  \itemize{
    \item \code{cor_XU < 0}: the strongest confounding, the solution that
      moves the estimate furthest on the sign branch in question;
    \item \code{cor_XU > 0}: the weakest;
    \item \code{cor_XU = 0}: \eqn{U} uncorrelated with the group.
  }
  With \code{cor_XU = seq(-0.2, 0.2, by = 0.1)} the range therefore covers
  every \eqn{U} whose multiple correlation with the group is at most 0.2.
  This is the rule of a single benchmark, for which the correlations up to
  0.2 are the interval from -0.2 (strongest confounding) to 0.2 (weakest).
  With the default, which has no negative value, a group's range runs from
  \eqn{U} uncorrelated with the group to the weakest confounding.

  At a multiple \eqn{k > 1} some of the correlations can have no solution.
  The strongest confounding is then not defined and the cell is \code{NA}
  with status \code{"partly_infeasible"}; the weakest is taken over the
  correlations that have one. The member correlations behind each cell are
  in \code{attr(result$details, "member_cor")} (not kept by a bootstrap);
  passing them as a list, as described under \code{cor_XU}, gives the same
  cell. In a bootstrap both ends are found again in every resample.

  Also at \eqn{k > 1}, the weakest confounding can lie at a multiple
  correlation below \code{abs(cor_XU)} (two positive values then give the
  same number) or, when few correlations have a solution, at the edge of
  those that do. The coverage of the simultaneous interval of a group was
  checked by simulation at \eqn{k = 1} only.
}
\section{Standard errors}{
  Analytic standard errors target the population effect: besides the probit
  coefficients they account for the estimated residual treatment variance
  and for the average over the sample's regressors. \code{se_coef} is the
  coefficient-only standard error and \code{se_full} the full one;
  \code{se} is the full one unless \code{options(apesens.se =
  "coefficient")} (\code{options(apesens.se_binary = ...)} for binary
  treatments). A standard error at a benchmark multiple holds the estimated
  benchmark fixed; use \code{bootstrap = TRUE}, and
  \code{\link{apesens_simultaneous}} for a range.
}
\section{Binary treatments}{
  For a binary treatment every \code{mode} uses one anchoring and one
  evaluator. The coordinate at multiple \eqn{k} is \eqn{k} times the
  benchmark's latent partial \eqn{R^2}s (\code{\link{latent_benchmark_r2}}),
  with \eqn{U} independent of \eqn{X}, so \code{cor_XU} plays no role and
  the result records \code{mode = "observable"}. The four sign pairs collapse
  exactly to the two sign products \eqn{s_T s_Y}; \code{$details} has one row
  per (\code{k}, \code{sign_prod}) and \code{$envelope} gives the range over
  the sign products together with the worst case toward zero
  (\code{ape_wc}, \code{t_wc}), which is the branch whose sign product equals
  the sign of the naive APE. A multiple whose implied partial \eqn{R^2}
  reaches one is reported as inadmissible (\code{NA}), not truncated.
  At a latent correlation very close to one the likelihood may have no
  maximum the optimizer can reach; such a cell has status
  \code{"optim_stalled"} and no value. The envelope's \code{status} lists every status
  of the row's cells, and \code{ape_wc} is \code{NA} when the toward-zero
  cell has no value.
  \code{cluster} gives cluster-robust standard errors, and with
  \code{bootstrap = TRUE} a case or cluster bootstrap of the whole procedure.
  The treatment must be coded 0/1 (or be logical, or a two-level factor);
  a treatment with two other values, such as 1/2, stops with an error.

  For continuous treatments \code{mode = "structural_range"} sets the
  confounder's loadings to \eqn{k} times the benchmark's, so its partial
  \eqn{R^2}s grow roughly in \eqn{k^2}; binary multiples are linear in
  \eqn{R^2}. Multiples are not on the same scale across the two treatment
  types.

  The simulation-based inversion for binary treatments recovers
  \eqn{\beta_T} at \eqn{k = 1} only, so its results at \eqn{k \neq 1} omit
  the coefficient channel (implied APE 0.27 against a truth of 0.11 at
  \eqn{k = 2} on a test design). That path is deprecated and not used here;
  see \code{\link{binary_structural_simulation}}.
}
\section{Input validation}{
  The following checks run at entry (most are shared with the other
  exported entry points):
  \itemize{
    \item A \strong{binomial-family} fit is required; other families
      stop with an error.
    \item A \strong{non-probit link} (e.g. logit) is accepted with a
      one-line \code{message()}: the model is re-fit as a probit
      internally and all results are on the probit scale. (The AIE
      functions do not refit; they stop on a non-probit fit.)
    \item Fits with \strong{prior weights or offsets} are rejected
      (the internal refits would silently drop them).
    \item The \strong{treatment must enter the index linearly and
      alone}: any term involving the treatment other than the bare
      treatment (interactions \code{T:Z}, \code{I(T^2)},
      \code{poly(T, 2)}, \code{log(T) * Z}, an interaction of a logical
      or factor treatment, ...) stops with an error. A treatment that is
      itself a transformation and enters alone, such as \code{log(T)}, is
      accepted, and the effect is then with respect to \code{log(T)}.
      For the effect of an interaction of two continuous variables, see
      \code{\link{aie_glm_2way_cc}}.
    \item A treatment with exactly \strong{two distinct values must be
      coded 0/1}; \code{k} must be finite and non-negative.
    \item Covariates may not use the \strong{reserved internal column
      names} \code{Y}, \code{T_}, \code{U} (they would silently
      collide with the internal refit columns); rename and re-fit.
    \item The response may be numeric strictly in \{0, 1\}, logical,
      or a 2-level factor; matrix (\code{cbind}) responses and
      factors with more than 2 levels are rejected.
  }
}
\examples{
\donttest{
set.seed(1)
n <- 1000
X1 <- rnorm(n); U <- rnorm(n)
T_ <- 0.5 * X1 + 0.3 * U + rnorm(n)
Y  <- as.integer(0.5 * T_ - 0.2 + 0.7 * X1 + 0.7 * U + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1)
fit <- glm(Y ~ T_ + X1, family = binomial("probit"), data = df)

res <- apesens(fit, treatment = "T_", benchmark = "X1",
                cor_XU = c(0, 0.1, 0.2), k = c(1, 2, 3))
print(res)
}
}
\seealso{
  \code{\link{benchmark_structural_range}} (Mode 3 core),
  \code{\link{benchmark_sensitivity}} (Mode 1 core),
  \code{\link{binary_fixed_r}} (binary T evaluator),
  \code{\link{bootstrap_structural_range}} (bootstrap wrapper),
  \code{\link{implied_structural_identity_targets_group}} (grouped Mode 3
  inversion), \code{\link{plot.apesens_result}} and
  \code{\link{plot_sensitivity_curve}} (plots of a result).
}
\keyword{models}
