## quickstart.R — apesens v0.1.0
##
## Worked example showing the three answer modes.
##
## DGP: structural-identity. X1 and the omitted U have identical structural
## coefficients on T and Y* (pi_X1 = pi_U, gamma_X1 = gamma_U), but X1 and U
## are independent draws. Under this DGP, "as strong as X1" in the
## structural-equivalence sense is EXACTLY U, so Modes 2 and 3 should
## recover the true APE to MC tolerance (~6%). Mode 1 (observable strength)
## answers a DIFFERENT question and does not recover the truth in this DGP.
##
## Run with:
##   source(system.file("examples", "quickstart.R", package = "apesens"))

library(apesens)
suppressPackageStartupMessages(library(sandwich))

set.seed(20260515)

## --- DGP --------------------------------------------------------------------
n     <- 10000
pi_   <- 0.7      ## loading of both X1 and U on T
gamma <- 0.7      ## coefficient of both X1 and U on Y*
beta_T_true <- 0.5
intercept   <- -0.2

X1 <- rnorm(n)
U  <- rnorm(n)    ## independent of X1
T_ <- pi_ * X1 + pi_ * U + rnorm(n)
Y_latent <- beta_T_true * T_ + intercept + gamma * X1 + gamma * U + rnorm(n)
Y <- as.integer(Y_latent > 0)
X_design <- cbind(`(Intercept)` = 1, X1 = X1)

gamma_true_vec <- c(`(Intercept)` = intercept, X1 = gamma)
ape_true <- ape_continuous(beta_T_true, gamma_true_vec, gamma,
                            T_, X_design, U)

## --- Naive fit and reference numbers ---------------------------------------
naive_fit <- fit_naive_probit(Y, T_, X_design)
naive_info <- ape_delta_method_se(naive_fit, T_, X_design)
ape_naive <- naive_info$ape
se_naive  <- naive_info$se

cat(sprintf("True APE (full model with U):  %.4f\n", ape_true))
cat(sprintf("Naive APE (omits U):           %.4f  (SE %.4f, t %.2f)\n",
            ape_naive, se_naive, ape_naive / se_naive))

## --- Mode 1: observable-strength benchmark ---------------------------------
cat("\n=== Mode 1: observable-strength benchmark ===\n")
cat("(Anchors at X1's partial R^2s IN THE NAIVE MODEL — a precise but\n")
cat(" pedantic claim. Doesn't deliver structural-equivalence semantics.)\n\n")
bench <- benchmark_covariates(Y, T_, X_design)
bs <- benchmark_sensitivity(Y, T_, X_design, naive_fit,
                             benchmark_table = bench,
                             benchmarks = "X1",
                             k = c(1, 2, 3))
bs_wc <- benchmark_worst_case(bs, naive_ape = ape_naive)
print(bs_wc[, c("benchmark", "kT", "kY",
                "ape", "se", "t",
                "r2_T_ach", "r2_Y_ach")],
      row.names = FALSE, digits = 4)

## --- Mode 2: strict structural identity (assumes X1 ⊥ U) ------------------
cat("\n=== Mode 2: strict structural identity (cor_XU = 0, k = 1) ===\n")
cat("(Assumes X1 ⊥ U + sole confounder + linear-additive. Under those\n")
cat(" assumptions, recovers the true APE for a U structurally identical\n")
cat(" to X1.)\n\n")
tgt0 <- implied_structural_identity_targets("X1", Y, T_, X_design,
                                             naive_fit = naive_fit,
                                             cor_XU = 0, k = 1)
cat(sprintf("  Implied (R^2_T, R^2_Y) = (%.4f, %.4f)\n",
            tgt0$r2_T, tgt0$r2_Y))
cat(sprintf("  Solved gamma_struct    = %.4f  (naive gamma_hat = %.4f)\n",
            tgt0$gamma_struct, tgt0$gamma_hat_naive))
sw0 <- sensitivity_sweep(Y, T_, X_design, naive_fit,
                         r2_T_grid     = c(tgt0$r2_T),
                         r2_Y_ach_grid = c(tgt0$r2_Y),
                         signs = list(c(1L, 1L)))
cat(sprintf("  Recovered APE: %.4f  (truth %.4f, error %+.1f%%)\n",
            sw0$ape[1], ape_true,
            100 * (sw0$ape[1] - ape_true) / ape_true))

## --- Mode 3: generalized structural with user-supplied cor_XU range -------
cat("\n=== Mode 3: generalized structural over Cor(U, X1) prior ===\n")
cat("(Recommended for applied use. User supplies a range; output is the\n")
cat(" implied APE range conditional on that prior covering the truth.)\n\n")
br <- benchmark_structural_range(Y, T_, X_design, naive_fit,
                                  benchmarks = "X1",
                                  cor_XU_grid = c(0, 0.1, 0.2, 0.3),
                                  k = c(1))
br_truesign <- br[br$s_T == 1 & br$s_Y == 1, ]
print(br_truesign[, c("benchmark", "k", "cor_XU",
                       "r2_T_target", "r2_Y_target",
                       "gamma_struct", "ape", "se", "t")],
      row.names = FALSE, digits = 4)
cat(sprintf("\n  Implied APE range under cor_XU in [0, 0.3]: [%.4f, %.4f]\n",
            min(br_truesign$ape, na.rm = TRUE),
            max(br_truesign$ape, na.rm = TRUE)))
cat(sprintf("  True APE: %.4f -- inside range: %s\n",
            ape_true,
            if (ape_true >= min(br_truesign$ape) &&
                ape_true <= max(br_truesign$ape)) "YES" else "no"))
cat("  (True Cor(X1, U) in this DGP = 0 by construction; the range covers it.)\n")

## --- Bonus: breakdown_k ----------------------------------------------------
cat("\n=== breakdown_k(X1, criterion = 'zero') ===\n")
cat("(Smallest observable-strength k at which the worst-case APE crosses 0.)\n\n")
bk <- breakdown_k("X1", Y, T_, X_design, naive_fit,
                  criterion = "zero", k_max = 10)
cat(sprintf("  Smallest k: %.3f\n", bk$k))
cat(sprintf("  At breakdown: APE = %.5f, SE = %.5f, (a, b*) = (%.3f, %.3f)\n",
            bk$final_ape, bk$final_se, bk$final_a, bk$final_b_star))

cat("\n--- Done. See ?apesens for the three modes. ---\n")
