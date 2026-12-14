## ===========================================================================
## 40_external.R  -  Stage 4: the validation trials are opened ONCE (plan section 7).
##   1. check the locked files against their MD5 record; record the opening time;
##   2. PANSS-CGI agreement in Marder and Remvig (stage-2 linking) and in all five trials;
##   3. predictions of every model, fixed in stage 3 (landmark fits, plug-in parameters of
##      the full fits, the selected two-marker model, the ensemble, the recalibration);
##   4. performance by set (Marder active = primary with Remvig; Marder placebo separately),
##      the pre-specified comparisons, net benefit, calibration plots, Riley precision.
## ===========================================================================
SCRIPT <- "40_external"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "validation_core.R", "agreement_core.R")) source(file.path("R", f))
say("==== ", SCRIPT, " started")
## ---- 1. open the locked files -------------------------------------------------------------
md5 <- utils::read.csv(file.path(DIR_DATA, "external_LOCKED_md5.csv"))
now <- unname(tools::md5sum(file.path(DIR_LOCK, md5$file)))
must(all(now == md5$md5), "the locked validation files are unchanged since the data build (MD5)")
op <- file.path(DIR_LOG, "external_opened.txt")
if (!file.exists(op)) writeLines(paste("validation trials first opened", format(Sys.time())), op) else
  cat(paste("re-run", format(Sys.time())), "\n", file = op, append = TRUE)
say(readLines(op)[1])
rl <- function(p, t) utils::read.csv(file.path(DIR_LOCK, paste0(p, t, ".csv")))
EXT <- list(); for (t in EXT_TRIALS) EXT[[t]] <- list(long = rl("ext_long_", t), surv = rl("ext_patients_", t), agree = rl("ext_agree_long_", t))

## ---- 2. agreement study ---------------------------------------------------------------------
link <- utils::read.csv(file.path(DIR_AGR, "linking_pooled_stage2.csv"))$PANSS
xa <- do.call(rbind, lapply(EXT, `[[`, "agree"))
run_agreement(xa[, c("PatientKey", "Trial", "Site", "week", "PANSS", "CGI")], "external", link = link)
s2 <- utils::read.csv(file.path(DIR_DATA, "agree_stage2_long.csv"))
all5 <- rbind(s2[, c("PatientKey", "Trial", "Site", "week", "PANSS", "CGI")], xa[, c("PatientKey", "Trial", "Site", "week", "PANSS", "CGI")])
run_agreement(all5, "all_trials", link = link)

## ---- 3. predictions -----------------------------------------------------------------------
LMF <- readRDS(file.path(DIR_MOD, "landmark_fits.rds"))
RC <- utils::read.csv(file.path(DIR_MOD, "recalibration.csv"))
sel <- utils::read.csv(file.path(DIR_REP, "tables", "T3f_two_marker_selection.csv"))
JS_FULL <- sel$selected[sel$Fit == "full"]
JOINT <- c("J1", "J2", "J3", "J4", "I1", "I3")
TH <- list(); for (m in JOINT) { f <- file.path(DIR_MOD, sprintf("th_%s_full.rds", m)); if (file.exists(f)) TH[[m]] <- readRDS(f) }
for (m in intersect(names(TH), c("J1", "J2", "J3", "J4")))     # Addendum 4: analytic baseline level
  must(identical(TH[[m]]$shift_method, "analytic"), paste(m, "uses the analytic baseline shift (Addendum 4); rerun 35_predict_internal.R"))
say("joint models available: ", paste(names(TH), collapse = ", "), "; selected two-marker model: ", JS_FULL)
PR <- list()
for (t in EXT_TRIALS) { lo <- EXT[[t]]$long; sv <- EXT[[t]]$surv
  for (s in LANDMARKS) {
    ld <- lm_data(lo, sv, s); base <- data.frame(Trial = t, PatientKey = ld$PatientKey, landmark = s, Event = ld$Event,
                                                 Placebo = sv$Placebo[match(ld$PatientKey, sv$PatientKey)])
    f2 <- LMF[[paste("L2", s)]]
    for (m in c("L1", "L2", "L3")) PR[[length(PR) + 1]] <- cbind(base, model = m, pred = lm_predict(LMF[[paste(m, s)]], ld, fallback = f2))
    for (m in names(TH)) PR[[length(PR) + 1]] <- cbind(base, model = m,
      pred = vapply(ld$PatientKey, function(k) ex_predict(TH[[m]], history_to(lo, k, s), s), 0))
  }
  say("predictions done: ", t)
}
PR <- do.call(rbind, PR)
js <- PR[PR$model == JS_FULL, ]; js$model <- "JS"; PR <- rbind(PR, js)
e <- merge(PR[PR$model == "JS", ], PR[PR$model == "L3", c("Trial", "PatientKey", "landmark", "pred")],
           by = c("Trial", "PatientKey", "landmark"), suffixes = c("", ".L3"))
e$pred <- (e$pred + e$pred.L3) / 2; e$model <- "E"; PR <- rbind(PR, e[, names(PR)])
rc <- RC[match(paste(PR$model, PR$landmark), paste(RC$model, RC$landmark)), ]
PR$pred_recal <- stats::plogis(rc$intercept + rc$slope * lgt(PR$pred))
utils::write.csv(PR, file.path(DIR_VAL, "predictions_external.csv"), row.names = FALSE)

## ---- 4. performance ---------------------------------------------------------------------------
SETS <- list("Pooled external (Marder active + Remvig)" = function(x) x[x$Placebo == 0, ],
             "Marder active arms" = function(x) x[x$Trial == "MARDER" & x$Placebo == 0, ],
             "Remvig" = function(x) x[x$Trial == "REMVIG", ],
             "Marder placebo" = function(x) x[x$Trial == "MARDER" & x$Placebo == 1, ])
MODELS <- intersect(c("L1", "L2", "L3", "J1", "J2", "J3", "J4", "JS", "I1", "I3", "E"), unique(PR$model))
P <- list()
for (sn in names(SETS)) for (m in MODELS) for (s in LANDMARKS) for (v in c("pred", "pred_recal")) {
  x <- SETS[[sn]](PR[PR$model == m & PR$landmark == s, ]); if (nrow(x) < 10 || sum(x$Event) < 2) next
  p <- x[[v]]; if (any(is.na(p))) next
  pm <- point_measures(p, x$Event); bi <- boot_ci(p, x$Event, ipa)
  P[[length(P) + 1]] <- data.frame(Set = sn, Model = m, Predictions = if (v == "pred") "original" else "recalibrated",
    Landmark = s, n = pm[["n"]], events = pm[["events"]], observed = round(pm[["observed"]], 3), mean_predicted = round(pm[["mean_predicted"]], 3),
    AUC = round(pm[["AUC"]], 3), AUC_low = round(pm[["AUC_low"]], 3), AUC_high = round(pm[["AUC_high"]], 3),
    CITL = round(pm[["CITL"]], 3), slope = round(pm[["slope"]], 3), Brier = round(pm[["Brier"]], 4),
    IPA = round(pm[["IPA"]], 3), IPA_low = round(bi[[1]], 3), IPA_high = round(bi[[2]], 3))
}
P <- do.call(rbind, P)
write_table(P, "T5a_external_performance", caption = "External validation by set, model and landmark (original and recalibrated predictions)")

## Riley precision of the pooled external set (from the JS predictions)
RP <- do.call(rbind, lapply(LANDMARKS, function(s) { x <- SETS[[1]](PR[PR$model == "JS" & PR$landmark == s, ])
  r <- riley_precision(x$pred, x$Event); data.frame(Landmark = s, n = nrow(x), events = r[["events"]],
    CI_width_OE = round(r[["CI_width_OE"]], 3), CI_width_slope = round(r[["CI_width_slope"]], 3), CI_width_C = round(r[["CI_width_C"]], 3)) }))
write_table(RP, "T5b_external_precision", caption = "Expected precision of the pooled external validation (Riley et al.)")

## pre-specified comparisons, pooled external set, landmarks 1, 2, 4, 6, Holm within each comparison
pairs <- list(primary = c("JS", "J1"), secondary1 = c("L3", "L1"), secondary2 = c("JS", "L3"), secondary3 = c("E", "JS"), secondary4 = c("E", "L3"))
PC <- list()
for (nm in names(pairs)) { pr <- pairs[[nm]]; if (!all(pr %in% MODELS)) next
  r <- do.call(rbind, lapply(c(1, 2, 4, 6), function(s) { a <- SETS[[1]](PR[PR$model == pr[1] & PR$landmark == s, ])
    b <- SETS[[1]](PR[PR$model == pr[2] & PR$landmark == s, ]); b <- b[match(paste(a$Trial, a$PatientKey), paste(b$Trial, b$PatientKey)), ]
    t <- auc_paired(a$pred, b$pred, a$Event)
    data.frame(Comparison = nm, Models = paste(pr, collapse = " - "), Landmark = s, AUC_difference = round(t[["diff"]], 3),
               low = round(t[["low"]], 3), high = round(t[["high"]], 3), p = t[["p"]]) }))
  r$p_Holm <- signif(stats::p.adjust(r$p, "holm"), 3); r$p <- signif(r$p, 3); PC[[length(PC) + 1]] <- r }
write_table(do.call(rbind, PC), "T5c_external_comparisons", caption = "Pre-specified comparisons in the pooled external set: paired DeLong AUC differences, Holm-adjusted over landmarks 1-6")

## net benefit, pooled external set
thr <- seq(0.10, 0.50, by = 0.05)
NB <- do.call(rbind, lapply(intersect(c("L1", "L3", "J1", "JS", "E"), MODELS), function(m) do.call(rbind, lapply(LANDMARKS, function(s) {
  x <- SETS[[1]](PR[PR$model == m & PR$landmark == s, ])
  data.frame(Model = m, Landmark = s, threshold = thr, net_benefit = round(net_benefit(x$pred, x$Event, thr), 4),
             net_benefit_recal = round(net_benefit(x$pred_recal, x$Event, thr), 4), treat_all = round(nb_all(x$Event, thr), 4)) }))))
write_table(NB, "T5d_external_net_benefit", caption = "Pooled external set: net benefit by risk threshold (treat none = 0)")

## figures: AUC by landmark and calibration (pooled external, original predictions)
show <- intersect(c("L1", "L3", "J1", "JS", "E"), MODELS); cols <- c("grey40", "#d62728", "#1f77b4", "#2ca02c", "#9467bd")[seq_along(show)]
LAB <- c(L1 = "Landmark: last PANSS", L3 = "Landmark: PANSS + change + CGI", J1 = "Joint: PANSS (Paper 6 model)",
         JS = "Joint: PANSS + CGI (selected)", E = "Ensemble (JS + L3)")
pp <- P[P$Set == names(SETS)[1] & P$Predictions == "original", ]
grDevices::png(file.path(DIR_REP, "figures", "F5a_external_AUC.png"), width = 2000, height = 1200, res = 200)
graphics::par(mar = c(4.5, 4.5, 1, 1))
graphics::plot(NA, xlim = c(-0.3, 6.6), ylim = c(0.35, 0.85), xlab = "Landmark (week)", ylab = "AUC, pooled external set", xaxt = "n")
graphics::axis(1, at = LANDMARKS); graphics::abline(h = 0.5, lty = 3)
for (i in seq_along(show)) { x <- pp[pp$Model == show[i], ]; off <- (i - (length(show) + 1) / 2) * 0.12
  graphics::segments(x$Landmark + off, x$AUC_low, x$Landmark + off, x$AUC_high, col = cols[i])
  graphics::points(x$Landmark + off, x$AUC, pch = 19, col = cols[i]); graphics::lines(x$Landmark + off, x$AUC, col = cols[i]) }
graphics::legend("topleft", LAB[show], col = cols, pch = 19, lty = 1, bty = "n", cex = 0.85)
grDevices::dev.off()
grDevices::png(file.path(DIR_REP, "figures", "F5b_external_calibration.png"), width = 2400, height = 1800, res = 200)
graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2, 1))
for (s in c(1, 2, 4, 6)) {
  graphics::plot(NA, xlim = c(0, 0.7), ylim = c(0, 0.7), xlab = "Predicted risk", ylab = "Observed proportion", main = paste("Landmark week", s))
  graphics::abline(0, 1, lty = 3)
  for (i in seq_along(show)) { x <- SETS[[1]](PR[PR$model == show[i] & PR$landmark == s, ])
    g <- cut(x$pred, unique(stats::quantile(x$pred, seq(0, 1, 0.2))), include.lowest = TRUE)
    graphics::points(tapply(x$pred, g, mean), tapply(x$Event, g, mean), col = cols[i], pch = 19, type = "b") }
  if (s == 1) graphics::legend("topleft", LAB[show], col = cols, pch = 19, bty = "n", cex = 0.7)
}
grDevices::dev.off()
print(pp[, c("Model", "Landmark", "n", "events", "AUC", "CITL", "slope", "IPA")], row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
