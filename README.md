# apesens

Sensitivity analysis for omitted-variable bias on the Average Partial Effect (APE) in probit regression. Conceptual cousin of [`sensemakr`](https://github.com/carloscinelli/sensemakr) (Cinelli and Hazlett, 2020), but targeting the probability-scale APE rather than the latent-index coefficient.

Website: [jespernwulff.github.io/apesens](https://jespernwulff.github.io/apesens/), with a get-started page, a worked example, guides that explain the ideas in plain words, and the function reference.

The top-level wrapper, `apesens(fit, treatment, benchmark, ...)`, takes a fitted `glm` probit object and reports the implied APE under a hypothetical omitted confounder calibrated against an observable benchmark. Continuous and binary treatments are both supported, with auto-dispatch.

## Installation

```r
install.packages("remotes")  # if not already installed
remotes::install_github("jespernwulff/apesens")
```

The package needs nothing beyond base R. Its `Suggests` field lists `sandwich` (robust covariance matrices), `ranger` (the forest estimator of `apesens_aie_sbi()`), `pbapply` (progress bar for a parallel bootstrap), `knitr` and `rmarkdown` (to list the vignettes with `vignette()`), and `testthat` (the test suite). Install the ones you want with, for example,

```r
install.packages(c("sandwich", "knitr"))
```

## Quick start

```r
library(apesens)

# Fit a naive probit (omitting the suspected confounder U):
fit <- glm(low ~ smoke + age + lwt + race + ptl + ht + ui + ftv,
           family = binomial("probit"),
           data = MASS::birthwt)

# Sensitivity of the effect of smoking, with lwt as the benchmark:
res <- apesens(fit,
               treatment = "smoke",
               benchmark = "lwt",
               k         = c(1, 2, 3))
print(res)
```

`smoke` is a binary treatment. The table has one row per multiple `k`: the implied APE if an omitted confounder had `k` times the benchmark's latent partial R^2 with the treatment and with the outcome. `ape_lo` and `ape_hi` are the range over the two possible signs of the confounding, and `ape_wc` is the value on the side that moves the estimate toward zero. A binary treatment has one way of anchoring at the benchmark, so `mode` and `cor_XU` play no role (see `?apesens`, section "Binary treatments"); the treatment must be coded 0/1.

For a continuous treatment the default is a structural calibration, with a prior range for the correlation between the omitted confounder and the part of the benchmark that the other control variables do not explain:

```r
fit_c <- glm(type ~ glu + bmi + age + ped + npreg + bp + skin,
             family = binomial("probit"),
             data = MASS::Pima.tr)

res_c <- apesens(fit_c,
                 treatment = "glu",
                 benchmark = "bmi",
                 cor_XU    = c(0, 0.1, 0.2, 0.3),
                 k         = c(1, 2, 3))
print(res_c)
```

Each row is now the range of the implied APE over the `cor_XU` prior, on the sign branches that move the estimate toward zero. The values above, which are the default, contain no negative correlation; unless a negative one can be ruled out, cover both signs, for example with `cor_XU = seq(-0.2, 0.2, by = 0.1)`. Here `k` multiplies the benchmark's loadings (in `mode = "observable"`, and for a binary treatment, it multiplies the partial R^2s), so the same `k` stands for a stronger confounder than in the first example. A multiple can be infeasible for part of the prior or for all of it: the columns `cells_ok` and `cells` say how much of the prior grid a row rests on, and `structural_multiples()` returns the largest feasible multiple and the multiple at which the implied APE reaches zero.

For grouped benchmarks (a bundle of observables jointly proxying the suspected confounder):

```r
res_g <- apesens(fit_c,
                 treatment = "glu",
                 benchmark = list(body = c("bmi", "skin")),
                 k         = c(1, 2))
```

For the effect of an interaction between two continuous variables (the Average Interaction Effect, AIE):

```r
fit_int <- glm(low ~ age * lwt + smoke + ht + ui,
               family = binomial("probit"),
               data = MASS::birthwt)
aie <- aie_glm_2way_cc(fit_int, "age", "lwt")   # both variables continuous
c(AIE = aie$aie, SE = aie$se)

# How far could an omitted variable move it? Benchmark: smoking
apesens_aie(fit_int, c("age", "lwt"), benchmark = "smoke", k = c(1, 2),
            bootstrap = TRUE, n_boot = 500)
```

`aie_glm_2way_cc()` returns the AIE, the average cross-partial of Pr(Y = 1) with respect to the two variables, with a delta-method standard error; it follows the analytic engine of Radean (2023), Stata `ginteff`. `apesens_aie()` gives the range of the AIE implied by an omitted variable whose contributions to the slopes of the probit index in the two interacted variables are at most `k` times those of a benchmark covariate, and with `bootstrap = TRUE` a simultaneous 95% interval for that range (a few seconds here). The correction behind it is exact for an omitted variable that is Gaussian given the regressors with a conditional mean linear in them; the two interacted variables must enter the model as themselves and in their product only. See `?apesens_aie`. A second route is `apesens_aie_sbi()`, a simulation-based interval: it compares the fit with a corpus of simulated data sets in which a confounder at most `k_max` times as strong as a benchmark covariate was left out. The corpus that the package builds has three standardized Gaussian variables and no further controls; a model with further controls, or with coefficients outside the simulated ranges, lies partly outside it, the function says which features of the fit do, and its interval is then not reliable. See `?apesens_aie_sbi`.

For a benchmark-free Robustness Value:

```r
apesens_rv(fit, treatment = "smoke")
```

For bootstrap intervals, in which the benchmark's strength is re-estimated in every resample:

```r
res <- apesens(fit,
               treatment = "smoke",
               benchmark = "lwt",
               bootstrap = TRUE,
               n_boot    = 200,
               n_cores   = 4)
```

This takes two to three minutes: for a binary treatment every cell of every resample is a bivariate probit fit. A continuous treatment is much faster (about a minute for 200 resamples of `fit_c` on one core). With clustered data pass the cluster identifier as `cluster`.

Two plots (base graphics; both return what they draw). The bootstrap below takes about five minutes on four cores:

```r
res  <- apesens(fit, treatment = "smoke", benchmark = "lwt")
boot <- apesens(fit, treatment = "smoke", benchmark = "lwt",
                bootstrap = TRUE, n_boot = 500, n_cores = 4)

# Naive estimate and the implied range per benchmark multiple;
# thin lines are bootstrap intervals (benchmark re-estimated per resample):
plot(res, boot = boot)

# Implied APE against the latent-error correlation r, with the benchmark
# multiples located on the same axis (smoke is binary, so each point of the
# curve is one bivariate probit fit):
plot_sensitivity_curve(fit, treatment = "smoke", result = res, boot = boot)
```

The band of the curve is the sampling error at a stipulated correlation; it does not include the sampling error of a benchmark's position, which the whiskers and the thin lines show. See `?plot_sensitivity_curve` and `?plot.apesens_result`.

## What the procedure does

The procedure answers: given a fitted probit, how strong would an omitted confounder need to be to materially change the implied APE? For a continuous treatment it supports three precise senses of "as strong as the observable benchmark":

Mode 1, observable strength (`mode = "observable"`). Assumption-light, the sensemakr-style mode. A hypothetical U with `k` times the naive-model partial R^2 statistics of X_j would imply this APE.

Mode 2, strict structural identity (`mode = "structural_strict"`). Assumes X_j is independent of U, that U is the only omitted variable, that U enters linearly, and that U is oriented like X_j (the same signs of the two loadings). Returns the APE implied by a U whose loadings are `k` times those of X_j.

Mode 3, generalized structural (`mode = "structural_range"`, the default). The user supplies a prior range for the correlation between U and the residual of X_j on the other control variables; the procedure returns the implied APE range across that prior, for either orientation of U.

The multiple `k` is not on the same scale in the three modes: Mode 1 multiplies partial R^2s, Modes 2 and 3 multiply loadings, under which the partial R^2s grow roughly with `k` squared. A binary treatment has one anchoring, at `k` times the benchmark's latent partial R^2s.

Additional capabilities:

* The Average Interaction Effect (AIE) of two continuous regressors via `aie_glm_2way_cc()`, following the analytic engine of Radean (2023) (`ginteff`); its range over a loading box calibrated to a benchmark covariate, with a simultaneous bootstrap interval, via `apesens_aie()`; and a simulation-based sensitivity interval via `apesens_aie_sbi()`.
* Continuous and binary treatments (auto-dispatched). A binary treatment is evaluated by a recursive bivariate probit with the latent correlation fixed at the value the coordinate implies (`binary_fixed_r()`); the earlier simulation path, whose results at k other than 1 were wrong, is deprecated.
* Grouped benchmarks: a bundle of observables taken together. A scalar `cor_XU` is then the largest multiple correlation of the confounder with the group (negative: strongest confounding, positive: weakest), so results do not depend on how the group is coded; one correlation per member is `cor_XU = list(c(X1 = 0.3, X2 = 0.1))`.
* An approximation for several distinct latent confounders, each with its own benchmark, via `apesens_aggregate()`. It is not a bound; its help page says when it is far off.
* Benchmark-free Robustness Value via `apesens_rv()`.
* Breakdown-k search on the observable-strength scale via `breakdown_k()`; see its help page for the arguments (it takes the response, treatment and design matrix).
* Worst-case contour plotting via `plot_sensitivity_contour()`.
* Sensitivity curve on the latent-error correlation axis via `plot_sensitivity_curve()`, and a benchmark-ranges plot via `plot()` on an `apesens()` result.
* Structural calibration under the proposed multiple: the benchmark's loadings are recovered in the model in which the omitted variable is `k` times as strong, for single and grouped benchmarks, with a status for every infeasible cell. `structural_multiples()` returns the multiple at which the implied APE reaches zero and the largest feasible multiple.
* Standard errors for the population APE: the delta method over the probit coefficients, the residual treatment variance and the average over the regressors; for a continuous treatment the coefficient-only standard error is returned beside it in the per-cell table.
* Simultaneous sampling interval for a sensitivity range via `apesens_simultaneous()` / `simultaneous_interval()`, with resamples that lose a candidate counted and reported.
* Robust covariance matrices for the probit coefficients through `vcov_fun` (for example `sandwich::vcovHC`) with a continuous treatment. With clustered data pass the cluster identifiers as `cluster`: under `bootstrap = TRUE` whole clusters are resampled, and without a bootstrap the standard errors are cluster-robust (for a continuous treatment through the covariance of the probit coefficients; for intervals use the bootstrap).
* Parallel bootstrap via `n_cores`.

## Vignettes

Two vignettes ship pre-rendered with the package:

```r
# Introductory walk-through:
browseURL(system.file("doc/apesens-intro.html", package = "apesens"))

# Applied workflow:
browseURL(system.file("doc/apesens-applied-workflow.html", package = "apesens"))
```

## Status

Version 1.1.1. What has been checked: the test suite has 1906 expectations, among them comparisons of the implied APE with the truth in simulated designs. The package has been built, checked and tested on Windows under R 4.2.1 and R 4.5.2, and a GitHub Actions workflow runs `R CMD check` and the tests on Linux, macOS and Windows. It is not on CRAN.

Limits to know about. The standard error at a benchmark multiple treats the estimated benchmark as known; use the bootstrap, and `apesens_simultaneous()` for a range. The analytic standard errors treat observations as independent. The range of `apesens_aie()` has no coverage level without its bootstrap interval, and it rests on the form of confounding stated in its help page. `apesens_aie_sbi()` needs a probit fit and two continuous interacted variables; the corpus behind it is simulated without further controls (its support diagnostic says when a fit lies outside it), and its result depends on which of the two variables is listed first. `apesens_aggregate()` is an approximation that can understate or overstate the joint bias. It and the deprecated functions recover the benchmark at `k = 1` and scale, not under the proposed multiple.

The method and the simulation evidence are described in Taylor, Wulff and Würtz (in preparation); see References.

## References

Cinelli, C., and Hazlett, C. (2020). Making sense of sensitivity: extending omitted variable bias. *Journal of the Royal Statistical Society Series B* 82 (1), 39-67.

Taylor, L., Wulff, J. N., and Würtz, A. H. (in preparation). Sensitivity analysis of average partial and average interaction effects in probit models. Manuscript, Department of Economics and Business Economics, Aarhus University.

Wooldridge, J. M. (2010). *Econometric analysis of cross section and panel data* (2nd ed.). MIT Press.

Albert, J. H., and Chib, S. (1993). Bayesian analysis of binary and polychotomous response data. *Journal of the American Statistical Association* 88 (422), 669-679.

Cramer, J. S. (2007). Robustness of logit analysis: unobserved heterogeneity and mis-specified disturbances. *Oxford Bulletin of Economics and Statistics* 69 (4), 545-555.

Ai, C., and Norton, E. C. (2003). Interaction terms in logit and probit models. *Economics Letters* 80 (1), 123-129.

Radean, M. (2023). ginteff: a generalized command for computing interaction effects. *The Stata Journal* 23 (2), 301-335.
