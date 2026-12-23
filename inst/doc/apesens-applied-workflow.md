---
title: "Applied workflow with apesens"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Applied workflow with apesens}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---



## What this vignette covers

This vignette walks through the `apesens` applied workflow for probit-model sensitivity analysis on the **probability-scale APE**. It covers:

- The high-level `apesens()` wrapper (replaces direct calls to the lower-level functions).
- **Three answer modes**: observable, strict structural, generalized structural (with cor_XU prior).
- **Grouped benchmarks** — sensemakr-style joint partial-$R^2$ anchoring.
- **Multivariate-rho** priors for groups.
- **Multi-confounder aggregation** — `apesens_aggregate()`, an approximation for K independent omitted variables.
- **Benchmark-free Robustness Value** — `apesens_rv()`, the analog of `sensemakr::sensemakr()`'s RV.
- Bootstrap CIs and recommended applied workflows.

For a walk-through of the functions that `apesens()` is built from, see `vignette("apesens-intro")`.

## Setup


``` r
library(apesens)
set.seed(2027)
```

We use a small synthetic example designed to mimic a typical applied scenario: a binary outcome (think "patient mortality"), a continuous treatment (think "dose"), and four observed controls (mix of demographic, clinical, and behavioral). One control (`X1`) is moderately correlated with an omitted confounder $U$ that affects both treatment and outcome.


``` r
n  <- 4000
## Build correlated (X1, U) plus three independent controls
X1 <- rnorm(n)
U  <- 0.3 * X1 + sqrt(1 - 0.3^2) * rnorm(n)  # cor(X1, U) = 0.3
X2 <- rnorm(n)
X3 <- rnorm(n)
X4 <- 0.4 * X3 + sqrt(1 - 0.4^2) * rnorm(n)   # X3, X4 share a factor
T_ <- 0.4 * X1 + 0.25 * X2 + 0.15 * X3 + 0.5 * U + rnorm(n)
Y  <- as.integer(0.4 * T_ - 0.1 + 0.5 * X1 + 0.4 * X2 +
                  0.3 * X3 + 0.2 * X4 + 0.5 * U + rnorm(n) > 0)
df <- data.frame(Y = Y, T_ = T_, X1 = X1, X2 = X2, X3 = X3, X4 = X4)

## True APE (from the full latent model, including U)
eta_true <- -0.1 + 0.4 * T_ + 0.5 * X1 + 0.4 * X2 + 0.3 * X3 +
             0.2 * X4 + 0.5 * U
ape_true <- mean(dnorm(eta_true)) * 0.4

cat(sprintf("n = %d, P(Y=1) = %.3f, true APE = %.4f\n",
            n, mean(Y), ape_true))
#> n = 4000, P(Y=1) = 0.471, true APE = 0.0955
```


``` r
fit <- glm(Y ~ T_ + X1 + X2 + X3 + X4,
            family = binomial("probit"), data = df)
summary(fit)$coefficients
#>               Estimate Std. Error   z value      Pr(>|z|)
#> (Intercept) -0.1040969 0.02364953 -4.401650  1.074308e-05
#> T_           0.5300746 0.02373463 22.333383 1.751532e-110
#> X1           0.4823912 0.02859723 16.868460  7.677165e-64
#> X2           0.3001371 0.02490713 12.050247  1.933691e-33
#> X3           0.2242992 0.02639573  8.497556  1.936235e-17
#> X4           0.2299456 0.02605531  8.825286  1.091800e-18
```

The naive estimate (which omits $U$) over-states the treatment effect because $U$ enters both $T$ and $Y^*$.

## The `apesens()` wrapper

The high-level entry point for most analyses. It auto-dispatches binary vs continuous T, takes a benchmark covariate, and returns an `apesens_result` object with a custom print method.

### Observable-strength benchmark (Mode 1)

The default sensemakr-style answer: "if $U$ had the same observable joint partial $R^2$s as `X1`, what would the APE be?"


``` r
res_obs <- apesens(fit, treatment = "T_", benchmark = "X1",
                    mode = "observable",
                    k = c(1, 2, 3))
print(res_obs)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : T_ (continuous)
#>   benchmark : X1
#>   mode      : observable
#>   engine    : closed_form
#>   naive APE : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Observable-strength benchmark (worst-case sign per (k)):
#> 
#>  benchmark kT kY      ape       se      t r2_T_ach r2_Y_ach capped
#>         X1  1  1  0.09309 0.005356 17.379   0.1910   0.1579  FALSE
#>         X1  2  2  0.03464 0.005925  5.846   0.3821   0.3158  FALSE
#>         X1  3  3 -0.04889 0.007077 -6.907   0.5731   0.4736  FALSE
#> 
#>   se and t take the benchmark's estimated strength as given;
#>   bootstrap = TRUE estimates it again in every resample.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```

The envelope shows the implied APE at $k = 1, 2, 3$ multiples of `X1`'s observable strength.

### Structural-range benchmark (Mode 3, recommended)

The recommended applied interface. The user supplies a *range* for $\mathrm{Cor}(U, X_1)$; the procedure returns the implied APE for each value in the grid. If the prior range covers the true correlation, the implied APE range covers truth.


``` r
res_struct <- apesens(fit, treatment = "T_", benchmark = "X1",
                       mode = "structural_range",
                       cor_XU = c(0, 0.1, 0.2, 0.3),
                       k = c(1, 2, 3))
print(res_struct)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : T_ (continuous)
#>   benchmark : X1
#>   mode      : structural_range
#>   engine    : closed_form
#>   naive APE : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Implied APE under Cor(U, residual of X1) in [0, 0.3]:
#>   (worst-case-toward-zero across sign branches, range across cor_XU)
#> 
#>  benchmark k   ape_lo ape_hi   width cells_ok cells
#>         X1 1  0.06650 0.1045 0.03805        4     4
#>         X1 2 -0.06193 0.0208 0.08274        2     4
#>         X1 3       NA     NA      NA        0     4
#> 
#>   Note: some cells were not evaluable (status: ceiling_exceeded, t_residual_infeasible) and are left
#>   out of the range above; an NA bound means that no cell was evaluable.
#>   See $details$status.
#>   Rows with cells_ok < cells (k = 2) are ranges over part of the
#>   cor_XU grid only; do not compare them with rows that cover the whole grid.
#>   structural_multiples() gives the largest feasible multiple per prior.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```

The envelope spans `cor_XU` ∈ [0, 0.3]. This grid contains no negative correlation; unless a negative one can be ruled out, cover both signs, for example with `cor_XU = seq(-0.2, 0.2, by = 0.1)`.

## Grouped benchmarks (bundle of correlated proxies)

When a hypothetical confounder is best proxied by SEVERAL observed covariates jointly (e.g., income + education + occupation as proxies for SES), use a grouped benchmark.

### Grouped observable (Mode 1 on a bundle)


``` r
res_grp_obs <- apesens(fit, treatment = "T_",
                        benchmark = list(SES = c("X3", "X4")),
                        mode = "observable",
                        k = c(1, 2, 3))
print(res_grp_obs)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : T_ (continuous)
#>   benchmark : SES = {X3, X4}  [grouped]
#>   mode      : observable
#>   engine    : closed_form
#>   naive APE : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Observable-strength benchmark (worst-case sign per (k)):
#> 
#>  benchmark kT kY    ape       se     t r2_T_ach r2_Y_ach capped
#>        SES  1  1 0.1285 0.005140 24.99  0.01427   0.1244  FALSE
#>        SES  2  2 0.1184 0.005191 22.80  0.02854   0.2488  FALSE
#>        SES  3  3 0.1081 0.005251 20.58  0.04281   0.3732  FALSE
#> 
#>   se and t take the benchmark's estimated strength as given;
#>   bootstrap = TRUE estimates it again in every resample.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```

The bundle's *joint* partial $R^2$ typically exceeds any single member's, so a SES-bundle confounder is treated as stronger than X3 or X4 alone.

### Grouped structural (Mode 3 on a bundle)

The default `group_interpretation = "structural"` uses an attenuation-corrected inversion (the single-variable Mode 3 semantics applied to the group's contribution to the index):


``` r
res_grp_struct <- apesens(fit, treatment = "T_",
                           benchmark = list(SES = c("X3", "X4")),
                           mode = "structural_range",
                           cor_XU = c(0, 0.1, 0.2),
                           k = c(1, 2, 3))
print(res_grp_struct)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : T_ (continuous)
#>   benchmark : SES = {X3, X4}  [grouped]
#>   mode      : structural_range
#>   engine    : closed_form
#>   naive APE : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Implied APE for cor_XU in [0, 0.2]; |cor_XU| = the largest multiple
#>   correlation of U with group {SES} (< 0 strongest, > 0 weakest confounding):
#>   (worst-case-toward-zero across sign branches, range across cor_XU)
#> 
#>  benchmark k  ape_lo  ape_hi    width cells_ok cells
#>        SES 1 0.12760 0.13114 0.003541        3     3
#>        SES 2 0.09334 0.11632 0.022978        3     3
#>        SES 3 0.07675 0.09911 0.022359        2     3
#> 
#>   Note: some cells were not evaluable (status: ceiling_exceeded) and are left
#>   out of the range above; an NA bound means that no cell was evaluable.
#>   See $details$status.
#>   Rows with cells_ok < cells (k = 3) are ranges over part of the
#>   cor_XU grid only; do not compare them with rows that cover the whole grid.
#>   structural_multiples() gives the largest feasible multiple per prior.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```

For a group, `cor_XU` is the largest *multiple correlation* of $U$ with the group: the correlation of $U$ with the best linear combination of the members. All combinations of member correlations up to that size are considered. A negative value reports the strongest confounding among them and a positive value the weakest, so `cor_XU = seq(-0.2, 0.2, by = 0.1)` covers every $U$ whose multiple correlation with the group is at most 0.2. The result does not depend on how the group is coded (a variable and its square, centred or not; the dummies of a factor with any base level).

### Grouped structural with PER-X correlation prior (multirho)

These correlations belong to the coding in the model. If you suspect $U$ has DIFFERENT correlations with each bundle member (e.g., "$U$ is strongly correlated with income but weakly with education"), supply a *list* of named numeric vectors, one vector per prior (a plain named vector would be read as several scalar priors):


``` r
res_grp_multirho <- apesens(fit, treatment = "T_",
                             benchmark = list(SES = c("X3", "X4")),
                             mode = "structural_range",
                             cor_XU = list(
                               c(X3 = 0.05, X4 = 0.25),
                               c(X3 = 0.10, X4 = 0.20),
                               c(X3 = 0.20, X4 = 0.10)
                             ),
                             k = c(1))
print(res_grp_multirho)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : T_ (continuous)
#>   benchmark : SES = {X3, X4}  [grouped]
#>   mode      : structural_range
#>   engine    : closed_form
#>   naive APE : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Implied APE across 3 cor_XU prior(s):
#>   (worst-case-toward-zero across sign branches, range across cor_XU)
#> 
#>  benchmark k ape_lo ape_hi    width cells_ok cells
#>        SES 1   0.13 0.1311 0.001056        3     3
#> 
#>   See ?apesens for the three modes and bootstrap option.
head(res_grp_multirho$details[, c("rho_label", "ape", "se", "t")], 8)
#>           rho_label       ape          se        t
#> 1 X3=0.050,X4=0.250 0.1300478 0.005133260 25.33435
#> 2 X3=0.050,X4=0.250 0.1503865 0.005063010 29.70298
#> 3 X3=0.050,X4=0.250 0.1503865 0.005063010 29.70298
#> 4 X3=0.050,X4=0.250 0.1300478 0.005133260 25.33435
#> 5 X3=0.100,X4=0.200 0.1304008 0.005131713 25.41078
#> 6 X3=0.100,X4=0.200 0.1498136 0.005064455 29.58138
#> 7 X3=0.100,X4=0.200 0.1498136 0.005064455 29.58138
#> 8 X3=0.100,X4=0.200 0.1304008 0.005131713 25.41078
```

The `rho_label` column gives unambiguous identification of each prior.

## Binary treatments

For a binary treatment `apesens()` evaluates each coordinate with a recursive bivariate probit whose latent error correlation is fixed at the value the coordinate implies (see `?binary_fixed_r`). The coordinate at multiple $k$ is $k$ times the benchmark's latent partial $R^2$s, with $U$ independent of $X$, so `cor_XU` plays no role and every `mode` gives the same answer. The four sign pairs collapse to the two sign products, and a multiple whose implied partial $R^2$ reaches one is reported as inadmissible.


``` r
D <- as.integer(0.5 * X1 + 0.3 * X2 + 0.5 * U + rnorm(n) > 0)
Yb <- as.integer(-0.2 + 0.4 * D + 0.5 * X1 + 0.4 * X2 + 0.3 * X3 +
                   0.5 * U + rnorm(n) > 0)
fit_b <- glm(Yb ~ D + X1 + X2 + X3 + X4, family = binomial("probit"))
res_bin <- apesens(fit_b, treatment = "D", benchmark = "X1", k = c(1, 2))
print(res_bin)
#> 
#> apesens — sensitivity analysis for the APE
#> ==================================================
#>   n         : 4000
#>   treatment : D (binary)
#>   benchmark : X1
#>   mode      : observable
#>   engine    : biprobit_fixed_r
#>               [binary T -> bivariate probit at the implied correlation]
#>   naive APE : 0.2182  (SE 0.0158, t 13.81)
#> 
#>   Implied APE at k times the benchmark's latent partial R2s,
#>   U independent of X; range over the two sign products:
#> 
#>  benchmark k   ape_lo ape_hi  width   ape_wc   t_wc   r2_T   r2_Y status
#>         X1 1  0.08892 0.3455 0.2565  0.08892  5.963 0.2434 0.1732     ok
#>         X1 2 -0.06066 0.4849 0.5455 -0.06066 -4.636 0.4868 0.3465     ok
#> 
#>   t_wc takes the benchmark's estimated strength as given;
#>   bootstrap = TRUE estimates it again in every resample.
#> 
#>   See ?apesens for the three modes and bootstrap option.
```

`ape_wc` is the worst case toward zero, the branch whose sign product equals the sign of the naive APE. For binary treatments the multiples scale the partial $R^2$s linearly, as in sensemakr, whereas the continuous-treatment structural mode scales the loadings; multiples are therefore not on the same scale across the two cases.

## Multi-confounder aggregation: `apesens_aggregate()`

When you suspect MULTIPLE INDEPENDENT confounders, each proxied by a different observable, use `apesens_aggregate()`. The procedure treats each entry as one distinct latent factor, adds up the squared loadings, and evaluates one confounder with these totals. The result is an approximation, not a bound: it tends to understate the joint bias when the confounders have similar loadings, and it overstates it, sometimes by a large factor, when they differ in how strongly, or with which sign, they relate to the treatment and the outcome (see `?apesens_aggregate`).


``` r
res_agg <- apesens_aggregate(
  fit, treatment = "T_",
  confounder_list = list(
    "X1",                 # one confounder proxied by X1
    c("X3", "X4")         # another confounder proxied by X3 + X4 bundle
  ),
  cor_XU = c(0, 0.1),
  k = c(1, 2))
print(res_agg)
#> 
#> apesens_aggregate — multi-confounder sensitivity
#> ==================================================
#>   n            : 4000
#>   treatment    : T_
#>   n_confounders: 2
#>     [1] X1
#>     [2] X3 + X4
#>   naive APE    : 0.1384  (SE 0.0051, t 27.15)
#> 
#>   Aggregated implied APE under cor_XU in [0, 0.1]:
#>   (worst-case-toward-zero per (k, cor_XU); span across cor_XU)
#> 
#>  k   ape_lo   ape_hi    width
#>  1  0.05722  0.05793 0.000716
#>  2 -0.06481 -0.06334 0.001463
#> 
#>   Each entry treated as an INDEPENDENT confounder.
#>   This is an approximation, not a bound; see ?apesens_aggregate.
#>   Recovered structural strengths per spec:
#>     [1] X1: pi=0.5402 gamma_struct=0.7551
#>     [2] X3+X4: pi=0.1338 gamma_struct=0.4150
```

When to use which:

- Single hypothesized confounder, one proxy → `apesens(fit, "T", "X1")`.
- Single confounder, multiple correlated proxies → `apesens(fit, "T", benchmark = list(name = c("X1", "X2")))`.
- MULTIPLE confounders, each with its own proxy → `apesens_aggregate(fit, "T", list("X1", c("X3","X4")))`.

## Benchmark-free Robustness Value: `apesens_rv()`

The benchmark-free question: "what is the smallest partial $R^2$ in BOTH legs (on the diagonal) that would zero the APE?" Analog of sensemakr's RV but on the probit latent scale.


``` r
rv <- apesens_rv(fit, treatment = "T_", n_grid = 20)
print(rv)
#> 
#> apesens — robustness values (benchmark-free)
#> ==================================================
#>   Treatment: continuous
#>   Naive APE: 0.1384 (SE 0.0051, t 27.15)
#>   Grid cap : R^2 in [0.001, 0.95]
#> 
#>   RV_q  (point-to-zero):       0.4407
#>   RV_qa (alpha=0.05 signif): 0.4122
#> 
#>   Interpretation:
#>   A confounder explaining at least 44.1% of variance in BOTH
#>   treatment (T) and latent outcome (Y*) residuals (orthogonal to X)
#>   is strong enough to bring the probit APE to zero.
```

Two scalar outputs:

- `rv_q`: smallest $r$ that drives the point estimate to zero.
- `rv_qa`: smallest $r$ that drives the lower CI bound to zero.

`apesens_rv` complements `breakdown_k` (which gives the benchmark-anchored multiple): the former is observable-free, the latter is benchmark-anchored.

## Bootstrap CIs

The no-bootstrap Mode 3 envelope is NOT a frequentist CI — it shows the range of point estimates across the rho prior, not data-sampling uncertainty. For calibrated coverage, use `bootstrap = TRUE`:


``` r
## About a minute for n_boot = 200 on one core at this sample size.
## Set eval = TRUE to run.
res_boot <- apesens(fit, treatment = "T_", benchmark = "X1",
                     mode = "structural_range",
                     cor_XU = c(0, 0.1, 0.2),
                     k = c(1),
                     bootstrap = TRUE, n_boot = 200)
print(res_boot)
```

The bootstrap interval of a single cell is a percentile interval for the implied APE at that cell. For the range over the `cor_XU` prior as a whole, `apesens_simultaneous()` gives a simultaneous interval and reports whether every resample had the same feasible cells.

## Comparison to sensemakr

`apesens` and `sensemakr` agree on substantive verdicts when applied to the same data — same partial $R^2$ benchmarks, same breakdown signs. They differ in scale:

- `sensemakr` (LPM): coefficient = slope of the linear-probability approximation.
- `apesens` (probit APE): average derivative of the probit conditional mean.

Both are on the probability scale, but the LPM coefficient is the slope of a linear approximation, while the APE accounts for probit curvature. They tend to agree closely except at extreme implied confounder strengths where the curvature matters.


``` r
## If you have sensemakr installed:
library(sensemakr)
lpm <- lm(Y ~ T_ + X1 + X2 + X3 + X4, data = df)
sens <- sensemakr(lpm, treatment = "T_",
                   benchmark_covariates = "X1",
                   kd = c(1, 2, 3))
summary(sens)
```

## When to use which — decision table

| Question | Function |
| --- | --- |
| Quick observable benchmark | `apesens(fit, "T", "X1", mode = "observable")` |
| Structural equivalence with rho prior | `apesens(fit, "T", "X1", mode = "structural_range")` |
| Grouped bundle as proxy | `apesens(fit, "T", benchmark = list(name = c("X1","X2")))` |
| Per-X correlation prior | as above + `cor_XU = list(c(X1 = 0.3, X2 = 0.1))` |
| Multiple distinct confounders | `apesens_aggregate(fit, "T", list("X1", "X2"))` |
| Benchmark-free threshold (RV) | `apesens_rv(fit, "T")` |
| Benchmark-anchored threshold | `breakdown_k("X1", ...)` |
| Frequentist CI on the implied APE | `apesens(..., bootstrap = TRUE)` |

For robust SEs with a continuous treatment, pass `vcov_fun = function(f) sandwich::vcovHC(f, type = "HC3")`. With clustered data use `bootstrap = TRUE` together with `cluster`.

## References

- Cinelli, C., & Hazlett, C. (2020). "Making sense of sensitivity: Extending omitted variable bias." *Journal of the Royal Statistical Society: Series B*.
- Chernozhukov, V., Cinelli, C., Newey, W., Sharma, A., & Syrgkanis, V. (2022). "Long story short: Omitted variable bias in causal machine learning." NBER Working Paper 30302.
- Wooldridge, J. M. (2010). *Econometric Analysis of Cross Section and Panel Data*, 2e. MIT Press. Chapter 15 (probit/logit).
