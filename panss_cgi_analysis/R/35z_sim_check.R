## ===========================================================================
## 35z_sim_check.R  -  diagnostic for the J3 predict()/plug-in difference (no result changed):
##  (A) the log-baseline shift implied by JMbayes2's own centring, for all 24 JMbayes2 fits:
##      log h(t) = bs_gammas + sum_k alpha_k (W_k(t) - Wlong_bar_k), where the CGI value term is
##      computed from X centred by Xbar (columns not in Z); so the shift to subtract from
##      bs_gammas is sum_k alpha_k Wlong_bar_k - alpha_CGIvalue * sum(Xbar_CGI * beta_CGI);
##      compared with the shift matched to predict() (T3d);
##  (B) synthetic patients drawn from the J3 full model as the plug-in defines it (posterior
##      means, analytic shift): is the plug-in calibrated on its own model (checks the code),
##      and how does JMbayes2's predict() of the same fit do on them?
## Output: logs/sim_check.txt and 06_report/tables/T3g_*, T3h_* (aggregates only).
## ===========================================================================
SCRIPT <- "35z_sim_check"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R", "validation_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2) })
sink(file.path(DIR_LOG, "sim_check.txt"), split = TRUE)
## ---- (A) analytic shift --------------------------------------------------------------
analytic_shift <- function(fit, model) {
  al <- fit$statistics$Mean$alphas; wb <- unlist(lapply(fit$Wlong_bar, as.numeric))
  stopifnot(length(al) == length(wb))
  sh <- sum(al * wb)
  if (two_markers(model)) { xb <- fit$model_data$Xbar[[2]]; be <- fit$statistics$Mean$betas2
    cval <- sum(xb * be); iv <- grep("value(CGI)", names(al), fixed = TRUE)
    if (length(iv)) sh <- sh - al[[iv]] * cval }
  unname(sh) }
A <- list()
for (m in c("J1", "J2", "J3", "J4")) for (p in c("full", paste0("fold", 1:5))) {
  fit <- readRDS(file.path(DIR_MOD, sprintf("jmb_%s_%s.rds", m, p))); th <- readRDS(file.path(DIR_MOD, sprintf("th_%s_%s.rds", m, p)))
  A[[length(A) + 1]] <- data.frame(Model = m, Fit = p, shift_matched = round(th$shift, 4), shift_analytic = round(analytic_shift(fit, m), 4),
                                   matched_rms = round(th$shift_rms, 4)) }
A <- do.call(rbind, A); A$difference <- A$shift_matched - A$shift_analytic; print(A, row.names = FALSE)
write_table(A, "T3g_baseline_shift_analytic", caption = "JMbayes2 log-baseline level: shift matched to predict() (10 cases) against the shift implied by JMbayes2's centring of the association terms")
## ---- (B) synthetic patients from the J3 full model ---------------------------------------
fit <- readRDS(file.path(DIR_MOD, "jmb_J3_full.rds")); th <- readRDS(file.path(DIR_MOD, "th_J3_full.rds"))
th$lh0 <- th$lh0 + th$shift - analytic_shift(fit, "J3"); th$shift <- analytic_shift(fit, "J3")
set.seed(3030); n <- 10000L; q <- nrow(th$D)
B <- matrix(rnorm(n * q), n) %*% chol(th$D)
tg <- seq(0, 8, by = 0.01)
haz <- exp(log_hazard(th, B, tg))                                   # n x length(tg)
H <- t(apply(haz, 1, function(h) c(0, cumsum((h[-1] + h[-length(h)]) / 2 * 0.01))))
u <- -log(runif(n)); Tev <- vapply(seq_len(n), function(i) { j <- which(H[i, ] >= u[i])[1]; if (is.na(j)) Inf else tg[j] }, 0)
vis <- c(0, 1, 2, 4, 6); lo <- list()
for (i in seq_len(n)) { v <- vis[vis < Tev[i]]; if (!length(v)) next
  mp <- traj(th$markers$PANSS, B[i, , drop = FALSE], v); mc <- traj(th$markers$CGI, B[i, , drop = FALSE], v)
  lo[[i]] <- data.frame(PatientKey = sprintf("SIM%04d", i), week = v,
                        PANSS = as.numeric(mp) + rnorm(length(v), 0, th$markers$PANSS$sigma),
                        CGI = as.numeric(mc) + rnorm(length(v), 0, th$markers$CGI$sigma)) }
lo <- do.call(rbind, lo)
cat("\nsynthetic patients:", n, "; left before week 8:", sum(Tev <= 8), sprintf("(%.1f%%)", 100 * mean(Tev <= 8)), "\n")
R <- list()
for (s in c(1, 2, 4, 6)) { at <- which(Tev > s); k <- sprintf("SIM%04d", at)
  pr <- vapply(k, function(z) ex_predict(th, history_to(lo, z, s), s, N = 4000L), 0)
  js <- round(s / 0.01) + 1; orc <- 1 - exp(-(H[at, ncol(H)] - H[at, js]))     # risk given the true random effects
  R[[length(R) + 1]] <- data.frame(landmark = s, PatientKey = k, Event = as.integer(Tev[at] <= 8), plug = pr, oracle = orc) }
R <- do.call(rbind, R)
cal <- function(y, p) { lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)); c(observed = mean(y), mean_pred = mean(p),
  slope = unname(coef(glm(y ~ lp, family = binomial))[2]), citl = unname(coef(glm(y ~ offset(lp), family = binomial))[1])) }
C1 <- do.call(rbind, lapply(split(R, R$landmark), function(x) data.frame(landmark = x$landmark[1], n = nrow(x),
  plug = t(round(cal(x$Event, x$plug), 4)), oracle = t(round(cal(x$Event, x$oracle), 4)),
  AUC_plug = round(auc_delong(x$plug, x$Event)[1], 3), AUC_oracle = round(auc_delong(x$oracle, x$Event)[1], 3))))
cat("\n(B1) plug-in on synthetic patients from its own model (expected: observed = mean_pred, slope 1, citl 0; oracle = risk given the true random effects, for the noise level)\n"); print(C1, row.names = FALSE)
## predict() of the J3 fit on a subsample of the same synthetic patient-landmarks
set.seed(3031); sub <- do.call(rbind, lapply(split(R, R$landmark), function(x) x[sample(nrow(x), 60), ]))
own <- vapply(seq_len(nrow(sub)), function(i) { k <- sub$PatientKey[i]; s <- sub$landmark[i]; h <- history_to(lo, k, s); h$PatientKey <- k
  pred_jmb(fit, h, k, s, n_samples = 1000L, model = "J3") }, 0)
sub$own <- own
C2 <- do.call(rbind, lapply(split(sub, sub$landmark), function(x) data.frame(landmark = x$landmark[1], n = nrow(x),
  observed = round(mean(x$Event), 4), mean_plug = round(mean(x$plug), 4), mean_own = round(mean(x$own), 4),
  mean_abs_diff = round(mean(abs(x$own - x$plug)), 4), largest = round(max(abs(x$own - x$plug)), 4),
  cor = round(cor(x$own, x$plug), 3))))
cat("\n(B2) predict() against the plug-in on 240 synthetic patient-landmarks\n"); print(C2, row.names = FALSE)
cat("\nBrier on the subsample: plug-in", round(mean((sub$Event - sub$plug)^2), 4), " predict()", round(mean((sub$Event - sub$own)^2), 4), "\n")
write_table(C1, "T3h_sim_plugin_calibration", caption = "Plug-in predictions of J3 on 10,000 synthetic patients drawn from the fitted J3 model (oracle: risk given the true random effects)")
write_table(C2, "T3i_sim_predict_vs_plugin", caption = "JMbayes2 predict() against the plug-in for J3 on 240 synthetic patient-landmarks")
sink(); say("==== ", SCRIPT, " finished")
