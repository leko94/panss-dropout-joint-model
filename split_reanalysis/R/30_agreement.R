## ===========================================================================
## 30_agreement.R  -  DEVELOPMENT half only (the validation half stays locked).
## (1) Each package's own prediction function against the direct integral at the
##     same estimates, on 40 patient-landmarks (8 at each landmark).
## (2) Exact ML's direct integral against 7 nodes and against importance sampling.
## (3) JMbayes2 Monte Carlo size: dev predictions with n and 2n draws; the AUC
##     must not move in the third decimal.
## (4) Apparent (development-half) predictions of all four methods, every landmark.
## Stop rule (plan 9): a package differing from direct integration by more than
## 0.01 on average.
## ===========================================================================
SCRIPT <- "30_agreement"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "10_exact_core.R"))
source(file.path("R", "11_validation_core.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JM); library(JMbayes2)
  library(INLA); library(INLAjoint) })
INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
say("==== ", SCRIPT, " started")
d <- read_dev(); sv <- d$surv; lo <- d$long
PL <- list(`Exact ML` = readRDS(file.path(DIR_MOD, "plugin_exactML.rds")), JM = readRDS(file.path(DIR_MOD, "plugin_JM.rds")),
           JMbayes2 = readRDS(file.path(DIR_MOD, "plugin_JMbayes2.rds")), INLAjoint = readRDS(file.path(DIR_MOD, "plugin_INLAjoint.rds")))
jm5  <- readRDS(file.path(DIR_MOD, paste0("JM_GHk", max(JM_GHK), ".rds")))
jmb  <- readRDS(file.path(DIR_MOD, readLines(file.path(DIR_MOD, "JMbayes2_final_fit.txt"))[1]))
inla <- readRDS(file.path(DIR_MOD, "INLAjoint_fit.rds"))
## objects the packages look up by name when predicting
dnsW <- function(week) { h <- 1e-4
  (ns(week + h, knots = c(1, 4), Boundary.knots = c(0, 8)) - ns(week - h, knots = c(1, 4), Boundary.knots = c(0, 8))) / (2 * h) }
NSOBJ <- ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8))
f1 <- function(x) predict(NSOBJ, x)[, 1]; f2 <- function(x) predict(NSOBJ, x)[, 2]; f3 <- function(x) predict(NSOBJ, x)[, 3]
OUT <- DIR_VAL
CTX <- inla_context(d)
## ---- (1)+(2) agreement on 40 development patient-landmarks ----------------------------
ag <- list()
for (s in LANDMARKS) {
  at <- at_risk(sv, s); at <- at[order(at$TrialCode, at$CRFID), ][seq_len(8), ]
  hi <- history_to(lo, at$PatientKey, s)
  direct <- lapply(PL, function(x) ex_predict(x$th, at, hi, s, cuts = x$cuts))
  ex7 <- ex_predict(PL$`Exact ML`$th, at, hi, s, k = 7)
  ## importance sampling for exact ML: b from its prior, weights p(y|b) S(s|b)
  set.seed(SEED_BOOT); th <- ex_prep_theta(PL$`Exact ML`$th); qS <- ex_hquad(s); qH <- ex_hquad(HORIZON)
  isamp <- vapply(seq_len(nrow(at)), function(i) {
    r <- hi$PatientKey == at$PatientKey[i]; u <- c(at$Hal[i], at$Dose[i]); mu <- sum(u * th$bcov); eta <- sum(u * th$gam)
    B <- t(MASS::mvrnorm(40000, rep(0, 4), th$D)) + th$beta; Z <- ex_X(hi$week[r])
    lw <- colSums(stats::dnorm(hi$PANSS[r], Z %*% B + mu, th$sigma, log = TRUE)) + ex_logS(qS, B, mu, eta, th)
    w <- exp(lw - max(lw)); sum(w * -expm1(ex_logS(qH, B, mu, eta, th) - ex_logS(qS, B, mu, eta, th))) / sum(w) }, 0)
  sj0 <- tryCatch(pred_survfitJM(jm5, at, hi, s, simulate = FALSE), error = function(e) { say("  survfitJM(simulate=FALSE) failed: ", conditionMessage(e)); rep(NA, nrow(at)) })
  sj1 <- tryCatch(pred_survfitJM(jm5, at, hi, s, simulate = TRUE), error = function(e) { say("  survfitJM(simulate=TRUE) failed: ", conditionMessage(e)); rep(NA, nrow(at)) })
  t0 <- Sys.time()
  inp <- tryCatch(with_inla(CTX, pred_inla(inla, at, hi, s)), error = function(e) { say("  INLAjoint predict failed: ", conditionMessage(e)); rep(NA, nrow(at)) })
  t_inla <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  jo <- pred_jmb(jmb, at, hi, s, n_samples = 1000L)
  ag[[length(ag) + 1]] <- data.frame(Landmark = s, PatientKey = at$PatientKey,
    direct_exactML_k5 = direct$`Exact ML`, direct_exactML_k7 = ex7, importance_sampling_exactML = isamp,
    direct_JM = direct$JM, survfitJM_simulateFALSE = sj0, survfitJM_simulateTRUE = sj1,
    direct_INLAjoint = direct$INLAjoint, INLAjoint_predict = inp,
    direct_JMbayes2_postmeans = direct$JMbayes2, JMbayes2_predict = jo)
  say(sprintf("  landmark %d done (INLAjoint predict %.0f s for 8 patients)", s, t_inla))
}
AG <- do.call(rbind, ag)
write_table(AG, "T_prediction_agreement_dev", dir = OUT, caption = "Package predictions against direct integration, 40 development patient-landmarks")
cmp <- function(a, b, what) data.frame(Comparison = what, mean_abs_diff = mean(abs(AG[[a]] - AG[[b]]), na.rm = TRUE),
                                       max_abs_diff = max(abs(AG[[a]] - AG[[b]]), na.rm = TRUE), mean_diff = mean(AG[[a]] - AG[[b]], na.rm = TRUE),
                                       n = sum(!is.na(AG[[a]] - AG[[b]])))
AS <- rbind(cmp("direct_exactML_k7", "direct_exactML_k5", "Exact ML: 7 vs 5 nodes per dimension"),
            cmp("importance_sampling_exactML", "direct_exactML_k5", "Exact ML: importance sampling (40,000 draws) vs direct"),
            cmp("survfitJM_simulateTRUE", "direct_JM", "JM: survfitJM (simulate = TRUE, M = 500) vs direct"),
            cmp("survfitJM_simulateFALSE", "direct_JM", "JM: survfitJM (simulate = FALSE, at the EB estimate) vs direct"),
            cmp("INLAjoint_predict", "direct_INLAjoint", "INLAjoint: predict() vs direct at posterior means"),
            cmp("JMbayes2_predict", "direct_JMbayes2_postmeans", "JMbayes2: predict() vs direct at posterior means"))
AS[, 2:4] <- signif(AS[, 2:4], 3); print(AS, row.names = FALSE)
write_table(AS, "T_prediction_agreement_summary", dir = OUT, caption = "Mean and largest absolute differences, 40 development patient-landmarks")
write_table(AS, "T_prediction_agreement_summary", caption = "Package predictions against direct integration (development half)")

DONE34 <- file.exists(file.path(DIR_VAL, "predictions_development.rds")) && file.exists(file.path(DIR_VAL, "JMbayes2_n_samples.txt"))
if (DONE34) say("  the Monte Carlo size and the apparent predictions are already saved; not recomputed") else {
## ---- (3) JMbayes2 Monte Carlo size: double the draws until no AUC moves in the 3rd decimal --
n_mc <- JMB_PRED_SAMPLES; MC <- NULL
HS <- lapply(LANDMARKS, function(s) { at <- at_risk(sv, s); list(at = at, hi = history_to(lo, at$PatientKey, s)) })
prev <- lapply(seq_along(LANDMARKS), function(j) pred_jmb(jmb, HS[[j]]$at, HS[[j]]$hi, LANDMARKS[j], n_samples = n_mc, cores = 4L))
repeat {
  nxt <- lapply(seq_along(LANDMARKS), function(j) pred_jmb(jmb, HS[[j]]$at, HS[[j]]$hi, LANDMARKS[j], n_samples = 2L * n_mc, cores = 4L))
  mc <- data.frame(Landmark = LANDMARKS, n_samples = n_mc,
                   AUC_n = vapply(seq_along(LANDMARKS), function(j) auc(prev[[j]], HS[[j]]$at$Event), 0),
                   AUC_2n = vapply(seq_along(LANDMARKS), function(j) auc(nxt[[j]], HS[[j]]$at$Event), 0),
                   max_abs_pred_diff = vapply(seq_along(LANDMARKS), function(j) max(abs(prev[[j]] - nxt[[j]])), 0))
  mc$AUC_change <- abs(mc$AUC_n - mc$AUC_2n); MC <- rbind(MC, mc)
  say(sprintf("  JMbayes2 draws %d vs %d: largest AUC change %.5f", n_mc, 2L * n_mc, max(mc$AUC_change)))
  if (max(mc$AUC_change) < 0.0005 || 2L * n_mc >= 8000L) break
  n_mc <- 2L * n_mc; prev <- nxt
}
write_table(MC, "T_JMbayes2_MC_size", dir = DIR_VAL, caption = "JMbayes2 predict(): AUC with n and 2n Monte Carlo draws (development half)")
must(max(mc$AUC_change) < 0.0005, sprintf("JMbayes2: doubling the draws changes no AUC in the third decimal (at n = %d)", n_mc))
writeLines(as.character(n_mc), file.path(DIR_VAL, "JMbayes2_n_samples.txt"))

## ---- (4) apparent (development-half) predictions, every landmark ----------------------------
PD <- list()
for (j in seq_along(LANDMARKS)) {
  s <- LANDMARKS[j]; at <- HS[[j]]$at; hi <- HS[[j]]$hi
  must(all(at$Event == 0 | at$L >= s), sprintf("landmark %d: every patient at risk attended week %d", s, s))
  for (m in c("Exact ML", "JM", "INLAjoint"))
    PD[[length(PD) + 1]] <- data.frame(Half = "Development", Landmark = s, PatientKey = at$PatientKey, Method = m,
                                       pred = ex_predict(PL[[m]]$th, at, hi, s, cuts = PL[[m]]$cuts), y = at$Event)
  PD[[length(PD) + 1]] <- data.frame(Half = "Development", Landmark = s, PatientKey = at$PatientKey, Method = "JMbayes2",
                                     pred = prev[[j]], y = at$Event)
  say(sprintf("  apparent predictions at week %d: %d patients at risk, %d events", s, nrow(at), sum(at$Event)))
}
PD <- do.call(rbind, PD); saveRDS(PD, file.path(DIR_VAL, "predictions_development.rds"))

}
## ---- Addendum 3: INLAjoint is validated with its own predict(); the apparent predictions follow --
PD <- readRDS(file.path(DIR_VAL, "predictions_development.rds"))
if (INLA_OWN_PREDICT && !isTRUE(attr(PD, "inla_own_predict"))) {
  PD <- PD[PD$Method != "INLAjoint", ]
  for (s in LANDMARKS) { at <- at_risk(sv, s); hi <- history_to(lo, at$PatientKey, s)
    PD <- rbind(PD, data.frame(Half = "Development", Landmark = s, PatientKey = at$PatientKey, Method = "INLAjoint",
                               pred = with_inla(CTX, pred_inla(inla, at, hi, s)), y = at$Event))
    say("  INLAjoint predict(), development half, week ", s, ": ", nrow(at), " patients") }
  attr(PD, "inla_own_predict") <- TRUE; saveRDS(PD, file.path(DIR_VAL, "predictions_development.rds"))
}

## ---- stop rule ----------------------------------------------------------------------
## Addendum 2 (Leko, 11 Dec 2026): survfitJM's bias for the piecewise baseline is confirmed and
## reported; JM's predictions come from direct integration (plan 7.2), so the 0.01 rule is applied
## to the package functions whose predictions are compared or used: JMbayes2 and INLAjoint.
report(AS$mean_abs_diff[grepl("simulate = TRUE", AS$Comparison)] <= 0.01, "JM survfitJM agrees with direct integration (reported only; Addendum 2)")
## Addendum 3: INLAjoint's own predict() is used for its validation, so its plug-in comparison is reported only
report(AS$mean_abs_diff[grepl("^INLAjoint", AS$Comparison)] <= 0.01, "INLAjoint predict() vs plug-in at posterior means (reported only; Addendum 3)")
used <- AS[AS$Comparison %in% c("JMbayes2: predict() vs direct at posterior means"), ]
for (r in seq_len(nrow(used))) report(used$mean_abs_diff[r] <= 0.01, paste0(used$Comparison[r], ": mean |difference| ", used$mean_abs_diff[r]))
writeLines(c(paste("Agreement checked", format(Sys.time())),
             capture.output(print(AS, row.names = FALSE))), file.path(OUT, "agreement_decision.txt"))
must(all(used$n == 40), "every package prediction function ran on all 40 development patient-landmarks")
must(all(used$mean_abs_diff <= 0.01), "every package agrees with direct integration within 0.01 on average (plan 9)")
say("==== ", SCRIPT, " finished")
