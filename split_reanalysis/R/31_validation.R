## ===========================================================================
## 31_validation.R  -  the ONE use of the validation half.
## Checks the lock, predicts pi_i(s) = P(T <= 8 | T > s, PANSS to s) for every
## validation patient attending at s (s = 0, 1, 2, 4, 6) with all four methods,
## and computes: AUC (DeLong, logit-scale CI), calibration-in-the-large, slope,
## calibration curves (loess, deciles), Brier, IPA; 2,000-sample bootstrap CIs
## (patients resampled, predictions fixed, SEED_BOOT); paired DeLong tests with
## Holm adjustment (exploratory); apparent performance beside it; Riley precision.
## ===========================================================================
SCRIPT <- "31_validation"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "10_exact_core.R"))
source(file.path("R", "11_validation_core.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2); library(INLA); library(INLAjoint) })
INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
say("==== ", SCRIPT, " started")
must(file.exists(file.path(DIR_VAL, "agreement_decision.txt")), "the agreement checks (30) were run first")
AGS <- utils::read.csv(file.path(DIR_VAL, "T_prediction_agreement_summary.csv"))
must(all(AGS$n == 40), "every package prediction function ran on all 40 development patient-landmarks (otherwise the 0.01 rule is untested)")
must(all(AGS$mean_abs_diff[grepl("^JMbayes2: predict\\(\\)", AGS$Comparison)] <= 0.01),
     "every package agrees with direct integration within 0.01 on average (plan 9)")

## ---- the lock ---------------------------------------------------------------------
vf <- c(file.path(DIR_LOCK, "val_patients_LOCKED.csv"), file.path(DIR_LOCK, "val_long_LOCKED.csv"))
rec <- utils::tail(readLines(file.path(DIR_PLAN, "validation_lock_md5.txt")), 2)
rec <- setNames(sub(".* ", "", rec), sub(" .*", "", rec))
must(all(unname(tools::md5sum(vf)) == rec[basename(vf)]), "the validation files are unchanged since they were locked (MD5)")
opened <- file.path(DIR_PLAN, "validation_opened.txt")
if (!file.exists(opened)) writeLines(paste("Validation half first opened by 31_validation.R on", format(Sys.time())), opened)
say(readLines(opened)[1])
sv <- utils::read.csv(vf[1]); lo <- utils::read.csv(vf[2])
say("validation half: ", nrow(sv), " patients, ", sum(sv$Event), " dropouts")

PL <- list(`Exact ML` = readRDS(file.path(DIR_MOD, "plugin_exactML.rds")), JM = readRDS(file.path(DIR_MOD, "plugin_JM.rds")))
if (INLA_OWN_PREDICT) { inla <- readRDS(file.path(DIR_MOD, "INLAjoint_fit.rds")); CTX <- inla_context(read_dev()) } else
  PL$INLAjoint <- readRDS(file.path(DIR_MOD, "plugin_INLAjoint.rds"))          # Addendum 4
jmb <- readRDS(file.path(DIR_MOD, readLines(file.path(DIR_MOD, "JMbayes2_final_fit.txt"))[1]))
N_MC <- as.integer(readLines(file.path(DIR_VAL, "JMbayes2_n_samples.txt"))[1])
say("JMbayes2 predict() with ", N_MC, " Monte Carlo draws (chosen on the development half by 30_agreement.R), seed ", SEED_MCMC)
METH <- c("Exact ML", "JM", "JMbayes2", "INLAjoint")

## ---- predictions -------------------------------------------------------------------
pf <- file.path(DIR_VAL, "predictions_validation.rds")
if (file.exists(pf)) PV <- readRDS(pf) else {
  PV <- list()
  for (s in LANDMARKS) {
    at <- at_risk(sv, s); hi <- history_to(lo, at$PatientKey, s)
    must(all(at$Event %in% c(0, 1)) && !any(is.na(at$Event)), sprintf("week %d: every patient's status at week 8 is known (no censoring before 8)", s))
    for (m in names(PL)) PV[[length(PV) + 1]] <- data.frame(Half = "Validation", Landmark = s, PatientKey = at$PatientKey,
      Method = m, pred = ex_predict(PL[[m]]$th, at, hi, s, cuts = PL[[m]]$cuts), y = at$Event)
    if (INLA_OWN_PREDICT) PV[[length(PV) + 1]] <- data.frame(Half = "Validation", Landmark = s, PatientKey = at$PatientKey,
      Method = "INLAjoint", pred = with_inla(CTX, pred_inla(inla, at, hi, s)), y = at$Event)
    PV[[length(PV) + 1]] <- data.frame(Half = "Validation", Landmark = s, PatientKey = at$PatientKey, Method = "JMbayes2",
      pred = pred_jmb(jmb, at, hi, s, n_samples = N_MC, cores = 4L), y = at$Event)
    say(sprintf("  week %d: %d at risk, %d dropouts before week 8", s, nrow(at), sum(at$Event)))
  }
  PV <- do.call(rbind, PV); saveRDS(PV, pf)
}
PD <- readRDS(file.path(DIR_VAL, "predictions_development.rds"))
if (INLA_OWN_PREDICT) must(isTRUE(attr(PD, "inla_own_predict")), "apparent INLAjoint predictions come from its own predict(), like the validation ones") else
  must(!isTRUE(attr(PD, "inla_own_predict")), "apparent INLAjoint predictions are plug-in, like the validation ones (Addendum 4)")
must(all(PV$pred > 0 & PV$pred < 1), "all validation predictions lie in (0, 1)")

## ---- point estimates, validation and apparent ---------------------------------------------
pm <- function(P) do.call(rbind, lapply(split(P, list(P$Method, P$Landmark), drop = TRUE), function(g)
  data.frame(Half = g$Half[1], Method = g$Method[1], Landmark = g$Landmark[1], t(point_measures(g$pred, g$y)))))
VM <- pm(PV); AM <- pm(PD)

## ---- bootstrap: validation patients resampled, predictions held fixed -----------------------------
set.seed(SEED_BOOT)
ids <- sv$PatientKey
BI <- replicate(N_BOOT, sample(ids, length(ids), replace = TRUE), simplify = FALSE)
boot <- list()
for (s in LANDMARKS) for (m in METH) {
  g <- PV[PV$Landmark == s & PV$Method == m, ]; idx <- split(seq_len(nrow(g)), g$PatientKey)
  B <- t(vapply(BI, function(b) { r <- unlist(idx[b], use.names = FALSE); p <- g$pred[r]; y <- g$y[r]
    c(AUCboot = auc(p, y), CITL = citl(p, y), slope = cslope(p, y), Brier = brier(p, y), IPA = ipa(p, y)) }, numeric(5)))
  q <- apply(B, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  boot[[length(boot) + 1]] <- data.frame(Method = m, Landmark = s, t(setNames(as.vector(q), paste(rep(colnames(B), each = 2), c("low", "high"), sep = "_"))))
}
BT <- do.call(rbind, boot)
V <- merge(VM, BT, by = c("Method", "Landmark")); V <- V[order(match(V$Method, METH), V$Landmark), ]
must(!any(grepl("\\.(x|y)$", names(V))), "no duplicated column names after merging the bootstrap intervals")
utils::write.csv(V, file.path(DIR_VAL, "validation_measures_full.csv"), row.names = FALSE)

f3 <- function(x) sprintf("%.3f", x); ci <- function(e, l, h) sprintf("%.3f (%.3f, %.3f)", e, l, h)
T4 <- data.frame(Landmark = V$Landmark, Method = V$Method, `At risk` = V$n, Events = V$events,
                 `AUC, validation (DeLong 95% CI)` = ci(V$AUC, V$AUC_low, V$AUC_high),
                 `AUC, apparent (development)` = f3(AM$AUC[match(paste(V$Method, V$Landmark), paste(AM$Method, AM$Landmark))]),
                 check.names = FALSE)
write_table(T4, "T4_AUC_by_landmark", caption = "Table 4. AUC by landmark and method: validation half, with apparent (development) AUC")
T5 <- data.frame(Landmark = V$Landmark, Method = V$Method, `Observed risk` = f3(V$observed), `Mean predicted` = f3(V$mean_predicted),
                 `Calibration-in-the-large` = ci(V$CITL, V$CITL_low, V$CITL_high), `Calibration slope` = ci(V$slope, V$slope_low, V$slope_high),
                 Brier = ci(V$Brier, V$Brier_low, V$Brier_high), IPA = ci(V$IPA, V$IPA_low, V$IPA_high), check.names = FALSE)
write_table(T5, "T5_calibration_Brier_IPA", caption = "Table 5. Calibration, Brier score and IPA by landmark, validation half (bootstrap 95% CI)")
AP <- AM[, c("Method", "Landmark", "n", "events", "AUC", "CITL", "slope", "Brier", "IPA")]; AP[, 5:9] <- round(AP[, 5:9], 3)
write_table(AP, "T_apparent_development", caption = "Apparent performance in the development half")

## ---- paired DeLong comparisons, Holm-adjusted (exploratory) ------------------------------
pr <- utils::combn(METH, 2, simplify = FALSE); cmpl <- list()
for (s in LANDMARKS) for (pq in pr) {
  a <- PV[PV$Landmark == s & PV$Method == pq[1], ]; b <- PV[PV$Landmark == s & PV$Method == pq[2], ]
  b <- b[match(a$PatientKey, b$PatientKey), ]
  r <- auc_paired(a$pred, b$pred, a$y)
  cmpl[[length(cmpl) + 1]] <- data.frame(Landmark = s, Comparison = paste(pq, collapse = " - "), AUC_difference = r[["diff"]],
                                         low = r[["low"]], high = r[["high"]], p = r[["p"]])
}
CP <- do.call(rbind, cmpl); CP$p_Holm <- stats::p.adjust(CP$p, "holm"); CP[, 3:7] <- signif(CP[, 3:7], 3)
write_table(CP, "T_paired_DeLong_Holm", caption = "Paired DeLong comparisons of AUC, Holm-adjusted over all 30 (exploratory)")

## ---- Riley: precision the validation events give ----------------------------------------
RL <- do.call(rbind, lapply(LANDMARKS, function(s) { g <- PV[PV$Landmark == s & PV$Method == "JMbayes2", ]
  data.frame(Landmark = s, n = nrow(g), t(round(riley_precision(g$pred, g$y), 3))) }))
RL$meets_100_events <- RL$events >= 100
write_table(RL, "T_Riley_precision", caption = "Validation events and the precision they give (targets: O/E and slope CI width about 0.2, C-statistic CI width 0.1)")

## ---- figures ---------------------------------------------------------------------------
FIG <- file.path(DIR_REP, "figures"); cols <- c(`Exact ML` = "black", JM = "#1f77b4", JMbayes2 = "#2ca02c", INLAjoint = "#d62728")
grDevices::png(file.path(FIG, "F_AUC_by_landmark.png"), width = 2000, height = 1200, res = 200)
graphics::plot(NA, xlim = c(-0.4, 6.4), ylim = range(c(V$AUC_low, V$AUC_high, AM$AUC)), xaxt = "n", xlab = "Landmark (week)", ylab = "AUC for dropout by week 8")
graphics::axis(1, LANDMARKS)
for (j in seq_along(METH)) { m <- METH[j]; w <- V[V$Method == m, ]; x <- w$Landmark + (j - 2.5) * 0.12
  graphics::segments(x, w$AUC_low, x, w$AUC_high, col = cols[m], lwd = 2); graphics::points(x, w$AUC, pch = 19, col = cols[m])
  a <- AM[AM$Method == m, ]; graphics::points(a$Landmark + (j - 2.5) * 0.12, a$AUC, pch = 4, col = cols[m]) }
graphics::abline(h = 0.5, lty = 3)
graphics::legend("bottomleft", c(METH, "dot: validation (95% CI)", "cross: apparent"), col = c(cols, NA, NA), pch = c(rep(19, 4), NA, NA), bty = "n", cex = 0.8)
grDevices::dev.off()
grDevices::png(file.path(FIG, "F_calibration_curves.png"), width = 3000, height = 650 * 2, res = 200)
graphics::par(mfrow = c(2, 5), mar = c(4, 4, 2, 1))
for (m in c("Exact ML", "JMbayes2")) for (s in LANDMARKS) {
  g <- PV[PV$Landmark == s & PV$Method == m, ]; lim <- c(0, max(0.6, max(g$pred)))
  graphics::plot(NA, xlim = lim, ylim = lim, xlab = "Predicted risk", ylab = "Observed proportion", main = paste0(m, ", week ", s))
  graphics::abline(0, 1, lty = 3)
  dc <- cut(g$pred, unique(stats::quantile(g$pred, seq(0, 1, 0.1))), include.lowest = TRUE)
  graphics::points(tapply(g$pred, dc, mean), tapply(g$y, dc, mean), pch = 19, col = cols[m])
  lf <- try(stats::loess(y ~ pred, data = g, span = 0.75, degree = 1), silent = TRUE)
  if (!inherits(lf, "try-error")) { xx <- seq(min(g$pred), max(g$pred), length.out = 100); graphics::lines(xx, stats::predict(lf, data.frame(pred = xx)), col = cols[m], lwd = 2) }
}
grDevices::dev.off()
cd <- do.call(rbind, lapply(split(PV, list(PV$Method, PV$Landmark), drop = TRUE), function(g) {
  dc <- cut(g$pred, unique(stats::quantile(g$pred, seq(0, 1, 0.1))), include.lowest = TRUE)
  data.frame(Method = g$Method[1], Landmark = g$Landmark[1], decile = seq_along(levels(dc)),
             mean_predicted = as.numeric(tapply(g$pred, dc, mean)), observed = as.numeric(tapply(g$y, dc, mean)), n = as.numeric(table(dc))) }))
utils::write.csv(cd, file.path(DIR_REP, "tables", "T_calibration_deciles.csv"), row.names = FALSE)
print(T4, row.names = FALSE)
say("==== ", SCRIPT, " finished")
