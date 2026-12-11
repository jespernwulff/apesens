\name{apesens_aie_sbi}
\alias{apesens_aie_sbi}
\alias{build_aie_sbi_corpus}
\alias{filter_aie_sbi_corpus}
\alias{print.apesens_aie_sbi_corpus}
\alias{print.apesens_aie_sbi_result}
\title{Prior-Predictive-Calibrated SBI Posterior for the Average
Interaction Effect (AIE) in Probit Models}
\description{
A generative simulation-based-inference (SBI) procedure for the probit
AIE under omitted-variable bias. The returned envelope is a credible
interval under the analyst-specified corpus prior, with
\strong{prior-predictive} calibration: if the empirical DGP is drawn
from that prior, the interval covers the true AIE with the nominal
probability. This is not a fixed-DGP frequentist coverage statement.

The two-step workflow is:

\enumerate{
  \item Build a corpus of (naive features, true AIE) pairs from
    forward simulations over a prior on structural parameters.
    Computationally expensive; do this once and reuse.
  \item Given a fitted probit, extract its naive features, look up
    its local neighborhood in the corpus, and return a posterior over
    the true AIE.
}

Two estimator variants are exposed: \code{"knn"} (default, base R only;
wider intervals) and \code{"qrf"} (requires \pkg{ranger}; narrower
intervals). Both are prior-predictive intervals: their level refers to
data-generating processes drawn from the prior, and is not a guarantee
for a given application.
}
\usage{
build_aie_sbi_corpus(N = 10000L, n_per = 2000L, n_cores = 1L,
                     seed = 1L, verbose = FALSE)

filter_aie_sbi_corpus(corpus, k_max, eps = 1e-8)

apesens_aie_sbi(fit, interaction_vars, benchmark,
                corpus,
                k_max = c(1, 2, 3, Inf),
                estimator = c("knn", "qrf"),
                K_knn = 100L,
                num_trees_qrf = 500L,
                alpha = 0.1,
                verbose = FALSE)
}
\arguments{
  \item{N}{Integer; number of DGPs to simulate for the corpus.
    Recommended: 5,000-20,000 for applied use.}
  \item{n_per}{Sample size per simulated DGP. Default 2000. The interval
    is calibrated for samples of this size, so set it to the number of
    observations of the fit; \code{apesens_aie_sbi()} warns when the two
    differ by more than a quarter.}
  \item{n_cores}{If \code{> 1}, parallelise the corpus build via
    PSOCK. Each worker loads the apesens namespace.}
  \item{seed}{Integer RNG seed for the prior draw and per-DGP
    simulations. Deterministic given fixed \code{N}, \code{n_per},
    \code{n_cores}.}
  \item{verbose}{If \code{TRUE}, report progress / drop counts.}
  \item{corpus}{An \code{apesens_aie_sbi_corpus} object from
    \code{build_aie_sbi_corpus()}.}
  \item{k_max}{Numeric; the benchmark-conditioning multiplier.
    \code{filter_aie_sbi_corpus} keeps DGPs where the simulated U is
    at most \code{k_max} times as strong as the benchmark W on each
    axis (latent loading + correlation with \eqn{X_1}). \code{Inf}
    returns the unconditional corpus.}
  \item{eps}{Floor on benchmark strength to keep division stable when
    \eqn{\gamma_W} is near zero.}
  \item{fit}{A fitted \code{glm} (probit) with an explicit
    \code{var1 * var2} interaction and the chosen benchmark.}
  \item{interaction_vars}{Length-2 character vector,
    e.g. \code{c("X1", "X2")}.}
  \item{benchmark}{Character(1); name of the covariate that plays the
    W-role of the corpus simulator. Must be in \code{coef(fit)} and
    must not be one of \code{interaction_vars}.}
  \item{estimator}{\code{"knn"} (default; no extra dependency) or
    \code{"qrf"} (requires \pkg{ranger}). See Details.}
  \item{K_knn}{Number of nearest neighbours for the k-NN estimator.
    Default 100. With small filtered corpora, the function uses
    \code{min(K_knn, n_filtered)}.}
  \item{num_trees_qrf}{Number of trees for the QRF estimator. Default
    500.}
  \item{alpha}{Posterior CI level. Default 0.1 reports the 90\%
    interval. The 95\% interval is always reported alongside.}
}
\details{
The corpus simulator generates the four structural parameters that
matter for AIE bias (\eqn{\beta_1, \beta_2, \beta_{12}, \alpha_0}),
two confounder loadings (\eqn{\gamma_W} observable, \eqn{\gamma_U}
omitted), and two correlation parameters (\eqn{\rho_{X_1 W},
\rho_{X_1 U}}). The prior is uniform on fixed ranges:
\eqn{\alpha_0 \in [-0.5, 0.3]}, \eqn{\beta_1, \beta_2 \in [0, 0.7]},
\eqn{\beta_{12} \in [-0.1, 0.5]},
\eqn{\gamma \in [0, 0.7]}, \eqn{\rho \in [-0.3, 0.5]}.

For each draw, the simulator builds \eqn{X_1, X_2 \sim N(0,1)},
\eqn{W} correlated with \eqn{X_1} at \eqn{\rho_{X_1 W}}, \eqn{U}
correlated with \eqn{X_1} at \eqn{\rho_{X_1 U}}, latent index
\eqn{\eta^{*} = \alpha_0 + \beta_1 X_1 + \beta_2 X_2 + \beta_{12} X_1
X_2 + \gamma_W W + \gamma_U U}, and \eqn{Y = 1(\eta^{*} + \varepsilon
> 0)} with standard-normal \eqn{\varepsilon}. The true AIE is
computed analytically from the FULL latent index. A naive probit is
then fit on \eqn{(Y, X_1, X_2, W)} only (omitting \eqn{U}); the
recorded features are (\eqn{\hat\beta_1}, \eqn{\hat\beta_2},
\eqn{\hat\beta_{12}}, \eqn{\hat\beta_W}, \eqn{\hat\alpha_0},
\eqn{\overline\eta}, \eqn{\widehat{\mathrm{Var}}(\hat\eta)}, partial
\eqn{R^2(X_1 X_2 | X_1, X_2, W)}, \eqn{\overline Y},
\eqn{\widehat{\mathrm{Cor}}(X_1, W)}, naive AIE).

The k-NN estimator standardises features per the corpus's column
mean / sd, finds the \eqn{K} nearest neighbours by Euclidean distance
in standardised feature space, and reports the quantiles of the
corresponding true AIE values. The QRF estimator instead trains a
quantile-regression forest mapping features to true AIE and reads
the posterior quantiles off the forest. The forest usually gives
narrower intervals than k-NN, at the cost of an extra dependency.

The function also reports a \strong{prior-support diagnostic}: how
many of the 11 query features land within the corpus's per-feature
range. Features outside the range indicate a corpus-DGP mismatch
(extrapolation); the posterior is approximate in that case and the
print method warns.

\strong{Units.} The corpus is simulated with the two interacted
variables and the benchmark in standardized form (mean zero, unit
variance). The function therefore re-expresses the fit in standardized
copies of these three variables before it reads the features, and
converts the posterior back: \code{naive_aie} and \code{envelope} are
in the units of the data and do not depend on how the variables are
scaled or centred. The re-expression is exact when the three variables enter
the model linearly, apart from the product of the two interacted
variables; other terms in them (a square, an interaction with a further
variable) are not accounted for.

\strong{What the corpus does not contain.} The simulator has the two
interacted variables, the benchmark and the confounder only, with
coefficients drawn from fixed ranges (the main effects are not negative
there), and no further controls. A model with other controls, or with
coefficients of the standardized variables outside those ranges, lies
partly outside the corpus; the prior-support diagnostic reports which
features do. In the simulator the benchmark and the confounder are
related to the first of the two interacted variables only, so the result
depends on which variable is listed first in \code{interaction_vars}
(posterior median 0.054 against 0.052 in one check). The interval in the
application of the accompanying paper
was computed with a corpus built for that application, not with
\code{build_aie_sbi_corpus()}.
}
\section{Calibration: what is being claimed}{
The calibration claim is \strong{prior-predictive}, not fixed-DGP
frequentist. Formally, let \eqn{\pi(\theta)} be the corpus prior over
structural parameters, let \eqn{\psi} denote the naive-fit feature
vector, and let \eqn{\tau(\theta)} denote the true AIE. The reported
\eqn{(1-\alpha)} credible interval \eqn{C(\psi)} satisfies
\deqn{\Pr_{\theta \sim \pi, \mathrm{data} \sim \mathcal{S}(\theta)}
        \{\tau(\theta) \in C(\psi)\} = 1 - \alpha}
in the large-\eqn{N} limit, i.e. when the empirical DGP is itself
treated as a draw from the prior. This is \emph{not} the same as
saying that at each fixed true \eqn{\theta_0} the interval has
\eqn{(1-\alpha)} frequentist coverage as \eqn{n \to \infty}. The
accompanying paper gives the formal statement and discusses the
difference between the two notions of coverage.

\strong{Scope and simulation evidence.} The interval is calibrated on
average over the prior from which the corpus is simulated, not for a
fixed data-generating process. In the simulations at fixed
data-generating processes reported in the accompanying paper, at
nominal 90\%, the
nearest-neighbour interval contained the target in every test sample,
with and without an unmodelled \eqn{U \cdot X_1} interaction; the
forest interval contained it in 92.5-93\% of the samples in the
baseline designs and in 88.5-90\% with the interaction, with lowest
rates of 85\% and 86.5\% under a large outcome loading and a
chi-squared confounder. For applied use,
reporting both \code{estimator = "knn"} AND \code{estimator = "qrf"}
shows how far the result depends on the estimator, and the prior-
support diagnostic flags features outside the corpus range.
}
\value{
\code{build_aie_sbi_corpus} returns an object of class
\code{apesens_aie_sbi_corpus} with components \code{prior},
\code{features}, \code{n_per}, \code{seed}, \code{n_built}.

\code{filter_aie_sbi_corpus} returns the same class with the rows
restricted to the benchmark-conditioning predicate.

\code{apesens_aie_sbi} returns an object of class
\code{apesens_aie_sbi_result} with components \code{interaction_vars},
\code{benchmark}, \code{estimator}, \code{naive_aie} (in the units of
the data), \code{query_features} (the features of the fit, in
standardized units), \code{standardization} (the means and standard
deviations used, and \code{aie_factor}, the AIE in standardized units
divided by the AIE in the units of the data), \code{prior_support} (an
n-in / n-total diagnostic), \code{corpus_n}, \code{envelope} (one row
per \code{k_max} with \code{median}, \code{ci_lower_90 / ci_upper_90}
and the 95\% interval, in the units of the data), \code{alpha}.
}
\seealso{
\code{\link{aie_glm_2way_cc}} for the AIE of the fit, which is one of
the features the interval is built on; \code{\link{apesens_aie}} for
the range of the AIE over a loading box calibrated to a benchmark.
}
\examples{
\dontrun{
  ## Build a corpus once (~30s on 4 cores at N = 5000).
  corpus <- build_aie_sbi_corpus(N = 5000L, n_per = 2000L,
                                  n_cores = 4L, seed = 1L)

  ## Fit your probit.
  set.seed(1L); n <- 2000
  X1 <- rnorm(n); X2 <- rnorm(n); W <- rnorm(n)
  U  <- rnorm(n)
  eta <- -0.2 + 0.4 * X1 + 0.5 * X2 + 0.3 * X1 * X2 +
         0.5 * W + 0.5 * U
  Y <- as.integer(eta + rnorm(n) > 0)
  df <- data.frame(Y = Y, X1 = X1, X2 = X2, W = W)
  fit <- glm(Y ~ X1 * X2 + W, family = binomial("probit"), data = df)

  ## SBI posterior under several benchmark-conditioning priors.
  r_knn <- apesens_aie_sbi(fit, c("X1", "X2"), benchmark = "W",
                            corpus = corpus,
                            k_max = c(1, 2, 3, Inf),
                            estimator = "knn")
  print(r_knn)

  ## Triangulate with the QRF estimator (needs ranger):
  r_qrf <- apesens_aie_sbi(fit, c("X1", "X2"), benchmark = "W",
                            corpus = corpus,
                            k_max = c(1, 2, 3, Inf),
                            estimator = "qrf")
}
}
