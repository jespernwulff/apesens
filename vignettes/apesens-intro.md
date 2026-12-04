---
title: "Sensitivity Analysis for the APE in Probit Models with apesens"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Sensitivity Analysis for the APE in Probit Models with apesens}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---



## What this package does

`apesens` answers the question:

> *"How sensitive is my reported APE (the average partial effect of a probit model) to an unobserved confounder?"*

It's a conceptual cousin of `sensemakr` (Cinelli & Hazlett 2020), but targeting the **probability-scale** APE rather than the latent-index coefficient.

The package offers **three distinct senses** of "as strong as observed control $X_j$":

1. **Observable-strength** — assumption-light, the sensemakr-style benchmark. Quick and pedantic.
2. **Strict structural identity** — assumes $X_j \perp U$, sole confounder, linear-additive index. Recovers the structural truth when those hold.
3. **Generalized structural with user-supplied $\mathrm{Cor}(U, X_j)$ prior** — *recommended for applied use*. Takes a prior range, returns an APE range.

Plus a case bootstrap for sampling uncertainty.

This vignette walks through all of them on a small synthetic example, using the functions that `apesens()` is built from. In applied work you would call `apesens()` itself, which wraps these steps and also handles binary treatments and grouped benchmarks; see `vignette("apesens-applied-workflow")`.

## Setup


``` r
library(apesens)
set.seed(2026)
```

We simulate a small data set ($n = 2000$) with one observed control $X_1$ and one omitted confounder $U$. To make the question concrete, $U$ is constructed to be *structurally identical* to $X_1$ — same coefficient on the latent outcome ($\gamma = 0.7$), same loading on the treatment ($\pi = 0.7$), independent draws.


``` r
n  <- 2000
X1 <- rnorm(n)
U  <- rnorm(n)
T_ <- 0.7 * X1 + 0.7 * U + rnorm(n)
beta_T   <- 0.5
gamma    <- 0.7
inter    <- -0.2
Y_latent <- beta_T * T_ + inter + gamma * X1 + gamma * U + rnorm(n)
Y <- as.integer(Y_latent > 0)
X_design <- cbind(`(Intercept)` = 1, X1 = X1)

c(P_Y1 = mean(Y))
#>  P_Y1 
#> 0.465
```

The true APE (computable from the DGP) and the naive APE (what the researcher would report from a probit on $(Y, T, X_1)$, omitting $U$):


``` r
naive_fit  <- fit_naive_probit(Y, T_, X_design)
naive_info <- ape_delta_method_se(naive_fit, T_, X_design)
ape_true <- ape_continuous(beta_T,
                           c(`(Intercept)` = inter, X1 = gamma),
                           gamma, T_, X_design, U)
cat(sprintf("True APE:  %.4f\nNaive APE: %.4f (SE %.4f, t %.2f)\n",
            ape_true, naive_info$ape, naive_info$se,
            naive_info$ape / naive_info$se))
#> True APE:  0.1107
#> Naive APE: 0.1696 (SE 0.0062, t 27.32)
```

Naive over-estimates the APE because the omitted $U$ biases the probit fit.

## Mode 1 — observable-strength benchmark

The default benchmark anchors at $X_1$'s **partial $R^2$s in the naive model**. *"What APE would result if $U$ had the same observable partial $R^2$s as $X_1$?"* — a precise but pedantic claim.


``` r
bench   <- benchmark_covariates(Y, T_, X_design)
bs_obs  <- benchmark_sensitivity(Y, T_, X_design, naive_fit,
                                 benchmark_table = bench,
                                 benchmarks = "X1",
                                 k = c(1, 2, 3))
bs_wc   <- benchmark_worst_case(bs_obs, naive_ape = naive_info$ape)
bs_wc[, c("benchmark", "kT", "kY", "ape", "se", "t",
          "r2_T_ach", "r2_Y_ach")]
#>   benchmark kT kY          ape          se          t  r2_T_ach  r2_Y_ach
#> 1        X1  1  1  0.130284182 0.006585268 19.7841870 0.2177576 0.1205532
#> 2        X1  2  2  0.077087969 0.007428751 10.3769754 0.4355152 0.2411065
#> 3        X1  3  3 -0.007425459 0.009294686 -0.7988929 0.6532729 0.3616597
```

This says: a confounder with the same observable partial $R^2$s as $X_1$ would imply an adjusted APE of about 0.13. Twice as strong: about 0.077. Three times: about -0.007.

The applied user typically wants something different: *structural* equivalence to $X_1$, not partial-$R^2$ equivalence. We turn to that next.

## Mode 2 — strict structural identity (assumes $X_1 \perp U$)

Under three assumptions — (i) $X_1 \perp U$, (ii) $U$ is the sole omitted variable, (iii) latent index is linear-additive — we can analytically recover the *structural* coefficient $\gamma_X^{\text{struct}}$ from the (attenuated) naive coefficient. In this design, where the benchmark and the treatment error have unit variance, the relation is

$$\widehat\gamma_X^{\text{naive}} = \frac{\gamma}{\sqrt{(1 + \pi^2)(1 + \pi^2 + \gamma^2)}}.$$

`implied_structural_identity_targets()` does the inversion in general (it standardizes the benchmark and uses the observed residual variance of the treatment, both estimated from the sample) and returns the implied $(R^2_T, R^2_Y)$ for a structurally-identical $U$.


``` r
tgt <- implied_structural_identity_targets("X1", Y, T_, X_design,
                                            naive_fit = naive_fit,
                                            cor_XU = 0, k = 1)
data.frame(
  pi_recovered     = tgt$pi,
  gamma_struct     = tgt$gamma_struct,
  gamma_hat_naive  = tgt$gamma_hat_naive,
  R2_T_target      = tgt$r2_T,
  R2_Y_target      = tgt$r2_Y
)
#>   pi_recovered gamma_struct gamma_hat_naive R2_T_target R2_Y_target
#> 1    0.6385555    0.6666667       0.4277388   0.2783762   0.2428382
```

The procedure recovers $\gamma_{\text{struct}} \approx$ 0.67 (true value 0.7) from $\widehat\gamma_X^{\text{naive}} \approx$ 0.43 — the un-attenuation. Querying the sensitivity machinery at the implied $(R^2_T, R^2_Y)$:


``` r
sw <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                        r2_T_grid     = c(tgt$r2_T),
                        r2_Y_ach_grid = c(tgt$r2_Y),
                        signs = list(c(1L, 1L)))
ape_mode2 <- sw$ape[1]
cat(sprintf("Mode 2 recovery: %.4f  (truth %.4f, error %+.1f%%)\n",
            ape_mode2, ape_true,
            100 * (ape_mode2 - ape_true) / ape_true))
#> Mode 2 recovery: 0.1039  (truth 0.1107, error -6.1%)
```

The naive estimate is off by +53%; the recovered one by -6%. What remains is sampling error: the benchmark's two loadings are estimated from this sample of $n = 2000$, and the implied APE inherits their error. (The evaluation itself is exact; the default engine involves no simulation.)

**Caveat.** The $X_1 \perp U$ assumption is brittle: if $X_1$ and $U$ are correlated, the recovered loadings are biased. In real applications you usually pick $X_1$ as a control *because* it correlates with potential confounders, so $X_1 \perp U$ is often exactly wrong. Mode 3 below handles this.

## Mode 3 — generalized structural with $\mathrm{Cor}(U, X_1)$ prior (recommended)

You supply a *range* for $\mathrm{Cor}(U, X_1)$. The function returns the implied APE for each value in the grid. If your prior range covers the true correlation, the implied APE range covers the truth up to sampling error.


``` r
br <- benchmark_structural_range(Y, T_, X_design, naive_fit,
                                  benchmarks = "X1",
                                  cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                  k = c(1))
br_ts <- br[br$s_T == 1 & br$s_Y == 1, ]
br_ts[, c("cor_XU", "r2_T_target", "r2_Y_target",
          "gamma_struct", "ape", "se")]
#>    cor_XU r2_T_target r2_Y_target gamma_struct       ape          se
#> 1     0.0   0.2783762   0.2428382    0.6666667 0.1039385 0.006961662
#> 5     0.1   0.2277623   0.1856636    0.5460952 0.1193890 0.006730134
#> 9     0.2   0.1855841   0.1434467    0.4628170 0.1307975 0.006578840
#> 13    0.3   0.1498949   0.1109967    0.4017411 0.1395666 0.006474744
```

The implied APE range under $\mathrm{Cor}(U, X_1) \in [0, 0.3]$:


``` r
cat(sprintf("Mode 3 range: [%.4f, %.4f]  (truth %.4f)\n",
            min(br_ts$ape), max(br_ts$ape), ape_true))
#> Mode 3 range: [0.1039, 0.1396]  (truth 0.1107)
```

Honest interpretation: *under the assumption that the true $\mathrm{Cor}(U, X_1)$ is in $[0, 0.3]$ and $U$ is structurally identical to $X_1$, the adjusted APE lies in that range.* In this sample the truth lies in the range (the true correlation is 0, the lower end of the prior).

## The earlier construction engine and its seed

The results above come from the default engine, which evaluates the implied APE in closed form and involves no random numbers. The package also keeps its earlier engine, which constructs a synthetic confounder with a random component $z_0$ and refits the probit. `benchmark_structural_range_mc()` always uses that engine and averages over construction seeds; it shows how much the earlier engine's answer depends on the seed.


``` r
mc <- benchmark_structural_range_mc(Y, T_, X_design, naive_fit,
                                     benchmarks = "X1",
                                     cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                     k = c(1),
                                     n_seeds = 15)
mc_ts <- mc[mc$s_T == 1 & mc$s_Y == 1, ]
mc_ts[, c("cor_XU", "n_seeds_ok", "ape_mean", "ape_sd",
          "ape_lo", "ape_hi")]
#>    cor_XU n_seeds_ok  ape_mean      ape_sd     ape_lo    ape_hi
#> 4     0.1         15 0.1189766 0.001633383 0.11577756 0.1211280
#> 8     0.2         15 0.1305893 0.001401308 0.12786756 0.1324950
#> 12    0.3         15 0.1394781 0.001211135 0.13715252 0.1411822
#> 16    0.0         15 0.1031871 0.001936470 0.09936151 0.1056311
```

The per-cell SD over seeds is small compared with the standard errors. **This is a diagnostic of the construction engine, not a sample-distribution CI.**

## Honest CI — case bootstrap over the data

For the "where would the APE land if I re-collected the data?" question, use `bootstrap_structural_range()`. (About a minute for 200 resamples at this sample size; this vignette uses a tiny $n_{\text{boot}} = 30$ just to demonstrate the API.)


``` r
boot_agg <- bootstrap_structural_range(Y, T_, X_design,
                                       benchmarks = "X1",
                                       cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                       k = c(1),
                                       n_boot = 30,
                                       construction_seed = 1L,
                                       progress = FALSE)
boot_ts <- boot_agg[boot_agg$s_T == 1 & boot_agg$s_Y == 1, ]
boot_ts[, c("cor_XU", "n_boot_ok", "ape_mean", "ape_sd",
            "ape_lo", "ape_hi")]
#>    cor_XU n_boot_ok  ape_mean      ape_sd    ape_lo    ape_hi
#> 4     0.0        30 0.1047920 0.011163466 0.0883127 0.1267500
#> 8     0.1        30 0.1200442 0.009659592 0.1050123 0.1400029
#> 12    0.2        30 0.1313179 0.008654692 0.1177343 0.1495888
#> 16    0.3        30 0.1399911 0.007943216 0.1275616 0.1568496
```

These per-cell SDs are data-sampling variability. They are larger than the delta-method SEs in the Mode 3 table, because every resample also re-estimates the benchmark's strength, which the delta-method SE holds fixed.


``` r
env <- bootstrap_outer_envelope(boot_agg, sign_filter = c(1L, 1L))
cat(sprintf("Bootstrap envelope: [%.4f, %.4f]  (truth %.4f, covers: %s)\n",
            env$ape_envelope_lo, env$ape_envelope_hi, ape_true,
            ifelse(ape_true >= env$ape_envelope_lo &
                   ape_true <= env$ape_envelope_hi, "yes", "no")))
#> Bootstrap envelope: [0.0883, 0.1568]  (truth 0.1107, covers: yes)
```

For real reporting, use `n_boot = 200` or more.

## Breakdown analysis

The smallest multiplier $k$ that would erase the result entirely. Observable-strength interpretation:


``` r
bk_zero <- breakdown_k("X1", Y, T_, X_design, naive_fit,
                       criterion = "zero", k_max = 10)
bk_sig  <- breakdown_k("X1", Y, T_, X_design, naive_fit,
                       criterion = "signif", k_max = 10)
cat(sprintf("Smallest k to drive APE to zero:    %.2f\n", bk_zero$k))
#> Smallest k to drive APE to zero:    2.93
cat(sprintf("Smallest k to lose significance:    %.2f\n", bk_sig$k))
#> Smallest k to lose significance:    2.76
```

## Summary — which mode to use when

| Want to know... | Use |
| --- | --- |
| Quick sensemakr-style benchmark | `benchmark_sensitivity()` |
| Strict structural under $X_1 \perp U$ | `implied_structural_identity_targets() + sensitivity_sweep()` |
| **Honest range under $\mathrm{Cor}(U, X_1) \in$ prior** | **`benchmark_structural_range()`** |
| Seed dependence of the earlier construction engine | `benchmark_structural_range_mc()` |
| **Sample-distribution-aware CI** | **`bootstrap_structural_range()`** |
| Smallest $k$ to erase result | `breakdown_k()` |
| Contour plot with benchmark overlay | `plot_sensitivity_contour()` |

For robust standard errors, most functions above take a `vcov_fun` argument for the covariance of the probit coefficients (for example `sandwich::vcovHC`). With clustered data use the bootstrap with `cluster`.

## References

- Cinelli, C., & Hazlett, C. (2020). Making sense of sensitivity. *JRSS B* 82(1), 39–67.
- Wooldridge, J. M. (2010). *Econometric Analysis of Cross Section and Panel Data* (2nd ed.). MIT Press.

The derivations behind the three modes are in the paper that accompanies the package (in preparation).
