## ===========================================================================
## 36_internal_performance.R  -  Peuskens: apparent and cross-validated performance of
## every model, optimism, the recalibration (fixed here, applied unchanged in stage 4),
## net benefit, and paired DeLong comparisons (Holm over landmarks 1, 2, 4, 6).
## The ensemble E = mean of the selected two-marker joint model (JS) and L3.
## ===========================================================================
SCRIPT <- "36_internal_performance"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "validation_core.R"))
rd <- function(f) { x <- utils::read.csv(file.path(DIR_MOD, f)); x[, c("model", "PatientKey", "landmark", "Event", "pred")] }
CV <- rbind(rd("pred_cv_landmark.csv"), rd("pred_cv_joint.csv"))
AP <- rbind(rd("pred_apparent_landmark.csv"), rd("pred_apparent_joint.csv"))
ens <- function(x) { a <- x[x$model == "JS", ]; b <- x[x$model == "L3", ]
  m <- merge(a, b[, c("PatientKey", "landmark", "pred")], by = c("PatientKey", "landmark"), suffixes = c("", ".L3"))
  m$pred <- (m$pred + m$pred.L3) / 2; m$model <- "E"; m[, names(x)] }
CV <- rbind(CV, ens(CV)); AP <- rbind(AP, ens(AP))
MODELS <- intersect(c("L1", "L2", "L3", "J1", "J2", "J3", "J4", "JS", "I1", "I3", "E"), unique(CV$model))
LAB <- c(L1 = "Landmark: last PANSS", L2 = "Landmark: PANSS + recent change", L3 = "Landmark: PANSS + change + CGI",
         J1 = "Joint: PANSS value + slope", J2 = "Joint: PANSS value + recent slope", J3 = "Joint: PANSS + CGI, value + slope",
         J4 = "Joint: PANSS + CGI, value", JS = "Joint: selected two-marker", I1 = "INLAjoint: PANSS", I3 = "INLAjoint: PANSS + CGI",
         E = "Ensemble (JS + L3)")
perf <- function(X, what) do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(LANDMARKS, function(s) {
  x <- X[X$model == m & X$landmark == s, ]; if (!nrow(x)) return(NULL)
  pm <- point_measures(x$pred, x$Event); bi <- boot_ci(x$pred, x$Event, ipa)
  data.frame(Set = what, Model = m, Label = LAB[[m]], Landmark = s, n = pm[["n"]], events = pm[["events"]],
             AUC = round(pm[["AUC"]], 3), AUC_low = round(pm[["AUC_low"]], 3), AUC_high = round(pm[["AUC_high"]], 3),
             CITL = round(pm[["CITL"]], 3), slope = round(pm[["slope"]], 3), Brier = round(pm[["Brier"]], 4),
             IPA = round(pm[["IPA"]], 3), IPA_low = round(bi[[1]], 3), IPA_high = round(bi[[2]], 3)) }))))
P_cv <- perf(CV, "cross-validated"); P_ap <- perf(AP, "apparent")
write_table(P_cv, "T4a_internal_cv_performance", caption = "Peuskens, 5-fold cross-validated performance by model and landmark")
write_table(P_ap, "T4b_internal_apparent_performance", caption = "Peuskens, apparent performance (models fitted to all patients)")
op <- merge(P_ap[, c("Model", "Landmark", "AUC", "slope")], P_cv[, c("Model", "Landmark", "AUC", "slope")], by = c("Model", "Landmark"), suffixes = c("_apparent", "_cv"))
op$AUC_optimism <- round(op$AUC_apparent - op$AUC_cv, 3)
write_table(op[order(match(op$Model, MODELS), op$Landmark), ], "T4c_optimism", caption = "Optimism: apparent minus cross-validated AUC, and the calibration slopes")

## recalibration (intercept and slope on the logit), estimated on the cross-validated predictions
RC <- do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(LANDMARKS, function(s) {
  x <- CV[CV$model == m & CV$landmark == s, ]; co <- recal_fit(x$pred, x$Event)
  data.frame(model = m, landmark = s, intercept = co[1], slope = co[2]) }))))
utils::write.csv(RC, file.path(DIR_MOD, "recalibration.csv"), row.names = FALSE)
write_table(transform(RC, intercept = round(intercept, 3), slope = round(slope, 3)), "T4d_recalibration",
            caption = "Logistic recalibration estimated on the Peuskens cross-validated predictions (applied unchanged to the validation trials)")

## net benefit (cross-validated), thresholds 0.10-0.50
thr <- seq(0.10, 0.50, by = 0.05)
NB <- do.call(rbind, lapply(intersect(c("L1", "L3", "J1", "JS", "E"), MODELS), function(m) do.call(rbind, lapply(LANDMARKS, function(s) {
  x <- CV[CV$model == m & CV$landmark == s, ]
  data.frame(Model = m, Landmark = s, threshold = thr, net_benefit = round(net_benefit(x$pred, x$Event, thr), 4),
             treat_all = round(nb_all(x$Event, thr), 4)) }))))
write_table(NB, "T4e_internal_net_benefit", caption = "Peuskens, cross-validated net benefit by risk threshold (treat none = 0)")

## paired comparisons (cross-validated), Holm over landmarks 1, 2, 4, 6
pairs <- list(c("JS", "J1"), c("L3", "L1"), c("L2", "L1"), c("JS", "L3"), c("E", "JS"), c("E", "L3"), c("J2", "J1"))
PC <- list()
for (pr in pairs) { if (!all(pr %in% MODELS)) next
  r <- do.call(rbind, lapply(c(1, 2, 4, 6), function(s) { a <- CV[CV$model == pr[1] & CV$landmark == s, ]; b <- CV[CV$model == pr[2] & CV$landmark == s, ]
    b <- b[match(a$PatientKey, b$PatientKey), ]; t <- auc_paired(a$pred, b$pred, a$Event)
    data.frame(Comparison = paste(pr, collapse = " - "), Landmark = s, AUC_difference = round(t[["diff"]], 3),
               low = round(t[["low"]], 3), high = round(t[["high"]], 3), p = t[["p"]]) }))
  r$p_Holm <- signif(stats::p.adjust(r$p, "holm"), 3); r$p <- signif(r$p, 3); PC[[length(PC) + 1]] <- r }
write_table(do.call(rbind, PC), "T4f_internal_paired_DeLong", caption = "Peuskens, cross-validated paired AUC differences (DeLong), Holm-adjusted over landmarks 1-6")

## figure: cross-validated AUC by landmark
grDevices::png(file.path(DIR_REP, "figures", "F4a_internal_AUC.png"), width = 2000, height = 1200, res = 200)
graphics::par(mar = c(4.5, 4.5, 1, 1))
show <- intersect(c("L1", "L3", "J1", "JS", "E"), MODELS); cols <- c("grey40", "#d62728", "#1f77b4", "#2ca02c", "#9467bd")[seq_along(show)]
graphics::plot(NA, xlim = c(-0.3, 6.6), ylim = c(0.4, 0.8), xlab = "Landmark (week)", ylab = "Cross-validated AUC", xaxt = "n")
graphics::axis(1, at = LANDMARKS); graphics::abline(h = 0.5, lty = 3)
for (i in seq_along(show)) { x <- P_cv[P_cv$Model == show[i], ]; off <- (i - (length(show) + 1) / 2) * 0.12
  graphics::segments(x$Landmark + off, x$AUC_low, x$Landmark + off, x$AUC_high, col = cols[i])
  graphics::points(x$Landmark + off, x$AUC, pch = 19, col = cols[i]); graphics::lines(x$Landmark + off, x$AUC, col = cols[i]) }
graphics::legend("topleft", LAB[show], col = cols, pch = 19, lty = 1, bty = "n", cex = 0.85)
grDevices::dev.off()
print(P_cv[, c("Model", "Landmark", "AUC", "CITL", "slope", "IPA")], row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
