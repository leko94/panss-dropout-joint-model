## ===========================================================================
## 41_examples.R  -  four example patients from the Marder active arms, chosen by the
## fixed rules of Paper 6 from their scores only (selection written before any
## prediction is read), then their risks by landmark from L3, J1, the selected
## two-marker joint model (JS) and the ensemble (E), and a figure of their PANSS and
## CGI courses with the risks. Identifiers stay in logs/internal.
## ===========================================================================
SCRIPT <- "41_examples"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R")) source(file.path("R", f))
must(file.exists(file.path(DIR_LOG, "external_opened.txt")), "stage 4 has opened the validation trials (40_external.R)")
sv <- utils::read.csv(file.path(DIR_LOCK, "ext_patients_MARDER.csv")); lo <- utils::read.csv(file.path(DIR_LOCK, "ext_long_MARDER.csv"))
sv <- sv[sv$Placebo == 0, ]; lo <- lo[lo$PatientKey %in% sv$PatientKey, ]; lo <- lo[order(lo$PatientKey, lo$week), ]
per <- do.call(rbind, lapply(split(lo, lo$PatientKey), function(g) { k <- nrow(g)
  data.frame(PatientKey = g$PatientKey[1], nvis = k, base = g$PANSS[1], last = g$PANSS[k],
             rise_last = if (k >= 2) g$PANSS[k] - g$PANSS[k - 1] else NA_real_,
             w8 = if (any(g$week == 8)) g$PANSS[g$week == 8] else NA_real_) }))
P <- merge(sv[, c("PatientKey", "Treatment", "Hal", "Dose", "Event", "L", "R")], per, by = "PatientKey"); P$change <- P$last - P$base
chosen <- character(0)
pick <- function(cand, score, rule) { cand <- cand[order(score[match(cand$PatientKey, P$PatientKey)], cand$PatientKey), ]
  cand <- cand[!cand$PatientKey %in% chosen, ]; must(nrow(cand) > 0, paste("rule", rule, "has a candidate")); chosen <<- c(chosen, cand$PatientKey[1]); cand[1, ] }
D3 <- P[P$Event == 1 & P$nvis >= 3 & P$last > P$base, ]
R1 <- D3[D3$Hal == 0, ]; m1 <- stats::median(R1$change); E1 <- pick(R1, abs(P$change - m1), "1")
R2 <- D3[D3$Hal == 1, ]; m2 <- stats::median(R2$change); E2 <- pick(R2, abs(P$change - m2), "2")
R3 <- P[P$Event == 1 & P$nvis >= 2, ]; E3 <- pick(R3, -P$rise_last, "3")
R4 <- P[P$Event == 0, ]; m4 <- stats::median(R4$w8 - R4$base); E4 <- pick(R4, abs(P$w8 - P$base - m4), "4")
EX <- rbind(E1, E2, E3, E4); EX$Example <- paste0("X", 1:4)
EX$Rule <- c(sprintf("risperidone dropout, >= 3 visits, last score above baseline, change nearest the median (%+.1f) of %d", m1, nrow(R1)),
             sprintf("haloperidol 20 mg dropout, same rule, median %+.1f of %d", m2, nrow(R2)),
             sprintf("dropout with the largest rise between the last two visits, of %d", nrow(R3)),
             sprintf("completer with the week-8 change nearest the median (%+.1f) of %d", m4, nrow(R4)))
dir.create(file.path(DIR_LOG, "internal"), showWarnings = FALSE)
utils::write.csv(EX, file.path(DIR_LOG, "internal", "examples_external_INTERNAL.csv"), row.names = FALSE)
EX$Arm <- ifelse(EX$Hal == 1, "haloperidol 20 mg", paste0("risperidone ", EX$Dose, " mg"))
EX$Outcome <- ifelse(EX$Event == 1, sprintf("left between weeks %g and %g", EX$L, EX$R), "completed")
write_table(EX[, c("Example", "Arm", "nvis", "base", "last", "change", "rise_last", "Outcome", "Rule")], "T6a_example_patients",
            caption = "Example patients (Marder active arms), chosen by fixed rules from their scores before any prediction was read")
say("selection written: ", paste(EX$Example, EX$Arm, EX$Outcome, collapse = "; "))

## ---- their predictions (from the stage-4 prediction file) -----------------------------------
PR <- utils::read.csv(file.path(DIR_VAL, "predictions_external.csv"))
x <- PR[PR$PatientKey %in% EX$PatientKey & PR$model %in% c("L3", "J1", "JS", "E"), ]
x$Example <- EX$Example[match(x$PatientKey, EX$PatientKey)]
tab <- reshape(x[, c("Example", "model", "landmark", "pred")], idvar = c("Example", "model"), timevar = "landmark", direction = "wide")
names(tab) <- sub("pred.", "week_", names(tab)); for (v in grep("^week_", names(tab))) tab[[v]] <- round(tab[[v]], 2)
tab <- tab[order(tab$Example, match(tab$model, c("L3", "J1", "JS", "E"))), ]
write_table(tab, "T6b_example_predictions", caption = "Example patients: predicted risk of dropout by week 8 at each landmark")
## figure
grDevices::png(file.path(DIR_REP, "figures", "F6_example_patients.png"), width = 2600, height = 2200, res = 200)
graphics::par(mfrow = c(4, 2), mar = c(3.6, 4.2, 2.2, 1))
for (i in seq_len(nrow(EX))) { g <- lo[lo$PatientKey == EX$PatientKey[i], ]
  graphics::plot(g$week, g$PANSS, type = "b", pch = 19, xlim = c(0, 8), ylim = c(30, 160), xlab = "Week", ylab = "PANSS (dots), CGI x 20 (open)",
                 main = sprintf("%s: %s, %s", EX$Example[i], EX$Arm[i], EX$Outcome[i]), cex.main = 0.95)
  graphics::points(g$week, 20 * g$CGI, type = "b", pch = 1, lty = 2)
  if (EX$Event[i] == 1) graphics::rect(EX$L[i], 0, EX$R[i], 200, col = grDevices::rgb(1, 0, 0, 0.12), border = NA)
  y <- x[x$Example == EX$Example[i], ]
  graphics::plot(NA, xlim = c(0, 6), ylim = c(0, 0.8), xlab = "Landmark (week)", ylab = "Risk of leaving by week 8", main = "Predicted risk", cex.main = 0.95)
  cols <- c(L3 = "#d62728", J1 = "#1f77b4", JS = "#2ca02c", E = "#9467bd")
  for (m in names(cols)) { z <- y[y$model == m, ]; z <- z[order(z$landmark), ]; graphics::lines(z$landmark, z$pred, type = "b", pch = 19, col = cols[m]) }
  if (i == 1) graphics::legend("topleft", c("Landmark L3", "Joint J1 (PANSS)", "Joint, PANSS + CGI", "Ensemble"), col = cols, pch = 19, lty = 1, bty = "n", cex = 0.8)
}
grDevices::dev.off()
print(tab, row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
