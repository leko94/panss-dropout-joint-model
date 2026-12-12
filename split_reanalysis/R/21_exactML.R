## ===========================================================================
## 21_exactML.R  -  route A: exact interval-censored maximum likelihood (own code,
## R/10_exact_core.R), DEVELOPMENT half. Dropouts contribute S(L|b) - S(R|b),
## completers S(8|b). Gauss-Hermite with 3 nodes per dimension while searching,
## 5 per dimension for the reported fit; BFGS; Newton polish; standard errors
## from the numerical observed information. Three starting values.
## ===========================================================================
SCRIPT <- "21_exactML"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "10_exact_core.R"))
suppressPackageStartupMessages(library(nlme))
say("==== ", SCRIPT, " started")
d <- read_dev()
P <- ex_setup(d$surv, d$long)
say("development half: ", length(P), " patients, ", sum(d$surv$Event), " dropouts (interval censored)")
NW <- max(1L, min(EXACT_WORKERS, parallel::detectCores() - 1L))
cl <- ex_cluster(NW); on.exit(parallel::stopCluster(cl), add = TRUE)
say("cluster of ", NW, " workers for the numerical gradient and Hessian")
ck <- function(x) file.path(DIR_MOD, paste0("exactML_", x, ".rds"))

## ---- starting values ---------------------------------------------------------------
lm0 <- readRDS(file.path(DIR_MOD, "lme_start_dev.rds"))
fx <- unname(fixef(lm0)); D0 <- as.matrix(getVarCov(lm0)); s0 <- lm0$sigma
crude <- log(-log(1 - mean(d$surv$Event)) / HORIZON)
starts <- list(
  s1 = ex_pack(fx[1:4], fx[5:6], s0, D0, c(0, 0), 0, 0, rep(crude, 5)),
  s2 = ex_pack(fx[1:4] + c(5, -5, 5, -5), c(0, 0), s0 * 1.3, D0 * 1.5, c(0.2, 0.02), 0.01, 0.1, rep(-5, 5)),
  s3 = { set.seed(EXACT_START_SEED)
         ex_pack(fx[1:4], fx[5:6], s0, D0, c(0, 0), 0, 0, rep(crude, 5)) + stats::rnorm(EX_NPAR, 0, 3 * EX_PSC) },
  ## review point: s3 is only a jitter of s1, so s4 starts far away (diagonal D, other signs)
  s4 = ex_pack(fx[1:4] - c(5, -8, 8, -5), -fx[5:6], s0 * 0.8, diag(diag(D0)) * 0.7, c(-0.2, 0), 0.03, 0.25,
               crude + seq(-1, 1, length.out = 5)))
G3 <- ex_grid(3); G5 <- ex_grid(5); G7 <- ex_grid(7)

## ---- search at 3 nodes per dimension from each start ---------------------------------------
res <- list()
for (nm in names(starts)) {
  say("---- start ", nm, ": logLik at start ", round(ex_loglik(starts[[nm]], P, G3), 3))
  f <- ck(paste0(nm, "_k3_final"))
  if (file.exists(f)) { r <- readRDS(f); say("  using saved result") } else {
    st <- ex_bfgs(starts[[nm]], P, G3, cl = cl, ckpt = ck(paste0(nm, "_k3_bfgs")), say = say)
    nw <- ex_newton(st$v, P, G3, cl = cl, say = say)
    r <- list(v = nw$v, ll = ex_loglik(nw$v, P, G3), maxgrad = max(abs(nw$g)), ok = nw$ok)
    saveRDS(r, f)
  }
  res[[nm]] <- r
  say(sprintf("  start %s: logLik(k=3) %.4f  max|grad| %.1e", nm, r$ll, r$maxgrad))
}
S <- data.frame(start = names(res), logLik_k3 = vapply(res, `[[`, 0, "ll"),
                max_abs_grad = vapply(res, `[[`, 0, "maxgrad"))
V <- sapply(res, `[[`, "v"); S$max_abs_par_diff_from_best <- apply(abs(V - V[, which.max(S$logLik_k3)]), 2, max)
print(S, row.names = FALSE)
write_table(S, "T_exactML_starts", caption = "Exact ML: three starting values reach the same maximum (3 nodes per dimension)")
must(diff(range(S$logLik_k3)) < 0.01, "all starting values reach the same maximum (log-likelihoods within 0.01)")

## ---- reported fit: 5 nodes per dimension ------------------------------------------------
best <- res[[which.max(S$logLik_k3)]]$v
f5 <- ck("k5_final")
if (file.exists(f5)) fit <- readRDS(f5) else {
  st <- ex_bfgs(best, P, G5, cl = cl, ckpt = ck("k5_bfgs"), say = say)
  nw <- ex_newton(st$v, P, G5, cl = cl, say = say)
  say("---- observed information at 5 nodes per dimension")
  H <- ex_hessian(nw$v, P, G5, cl = cl)
  fit <- list(v = nw$v, g = nw$g, H = H, ll5 = ex_loglik(nw$v, P, G5), ll3 = ex_loglik(nw$v, P, G3),
              ll7 = ex_loglik(nw$v, P, G7), v3 = best)
  saveRDS(fit, f5)
}
ev <- eigen(-fit$H, symmetric = TRUE, only.values = TRUE)$values
must(max(abs(fit$g)) < 1e-3, sprintf("gradient at the estimate is close to zero (max |grad| = %.1e)", max(abs(fit$g))))
must(all(ev > 0), sprintf("the observed information is positive definite (smallest eigenvalue %.3g)", min(ev)))
Vc <- solve(-fit$H); se <- sqrt(diag(Vc))
conv <- data.frame(
  Quantity = c("logLik, 5 nodes/dim (reported)", "logLik, 3 nodes/dim at the same estimate",
               "logLik, 7 nodes/dim at the same estimate", "max |gradient| (5 nodes)",
               "smallest eigenvalue of the observed information", "condition number of the information",
               "largest |estimate(k=5) - estimate(k=3)| / SE", "parameters", "patients", "AIC", "BIC"),
  Value = c(round(fit$ll5, 4), round(fit$ll3, 4), round(fit$ll7, 4), signif(max(abs(fit$g)), 3),
            signif(min(ev), 4), signif(max(ev) / min(ev), 4), round(max(abs(fit$v - fit$v3) / se), 3),
            EX_NPAR, length(P), round(-2 * fit$ll5 + 2 * EX_NPAR, 2), round(-2 * fit$ll5 + log(length(P)) * EX_NPAR, 2)))
print(conv, row.names = FALSE)
write_table(conv, "T_exactML_convergence", caption = "Exact ML: convergence and quadrature checks")

## ---- parameter table (raw scale), with D, sigma and the baseline by simulation -------------
set.seed(EXACT_START_SEED)
draws <- MASS::mvrnorm(10000, fit$v, Vc)
tr <- function(v) { t <- ex_unpack(v); c(t$beta, t$bcov, t$sigma, t$D[lower.tri(t$D, TRUE)], t$gam, t$a1, t$a2, exp(t$lh0)) }
lab <- c(EX_LAB[1:6], "sigma", paste0("D[", c(1, 2, 3, 4, 2, 3, 4, 3, 4, 4), ",", c(1, 1, 1, 1, 2, 2, 2, 3, 3, 4), "]"),
         EX_LAB[18:21], paste0("h0: weeks ", c("0-1", "1-2", "2-4", "4-6", "6-8")))
est <- tr(fit$v); sim <- t(apply(draws, 1, tr))
direct <- c(1:6, 18:21)                         # Wald on the estimation scale for these (same index)
se_d <- rep(NA_real_, length(est)); se_d[direct] <- se[direct]
lo <- ifelse(is.na(se_d), apply(sim, 2, stats::quantile, 0.025), est - 1.96 * se_d)
hi <- ifelse(is.na(se_d), apply(sim, 2, stats::quantile, 0.975), est + 1.96 * se_d)
sd_ <- ifelse(is.na(se_d), apply(sim, 2, stats::sd), se_d)
PT <- data.frame(Method = "Exact ML", Parameter = lab, Estimate = signif(est, 6), SE = signif(sd_, 4),
                 Lower = signif(lo, 6), Upper = signif(hi, 6))
utils::write.csv(PT, file.path(DIR_MOD, "params_exactML.csv"), row.names = FALSE)
HR <- data.frame(Method = "Exact ML (interval censored)",
  HR_per10_PANSS = exp(10 * fit$v[20]), HR10_low = exp(10 * (fit$v[20] - 1.96 * se[20])), HR10_high = exp(10 * (fit$v[20] + 1.96 * se[20])),
  HR_slope = exp(fit$v[21]), HRs_low = exp(fit$v[21] - 1.96 * se[21]), HRs_high = exp(fit$v[21] + 1.96 * se[21]),
  HR_haloperidol = exp(fit$v[18]), HRh_low = exp(fit$v[18] - 1.96 * se[18]), HRh_high = exp(fit$v[18] + 1.96 * se[18]),
  HR_dose = exp(fit$v[19]), HRd_low = exp(fit$v[19] - 1.96 * se[19]), HRd_high = exp(fit$v[19] + 1.96 * se[19]))
utils::write.csv(HR, file.path(DIR_MOD, "assoc_exactML.csv"), row.names = FALSE)
print(HR)
## the plug-in parameter list used by the prediction integral
saveRDS(list(th = ex_unpack(fit$v), cuts = EX_CUTS, v = fit$v, vcov = Vc, method = "Exact ML"),
        file.path(DIR_MOD, "plugin_exactML.rds"))
say("==== ", SCRIPT, " finished")
