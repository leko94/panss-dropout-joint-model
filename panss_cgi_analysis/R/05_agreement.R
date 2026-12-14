## ===========================================================================
## 05_agreement.R  -  Stage 2: PANSS and CGI agreement in Peuskens, Huttunen and
## Tatossian (A1-A4), and the dropout signal of each marker in Peuskens (A6).
## Marder and Remvig are analysed with the same code in stage 4.
## ===========================================================================
SCRIPT <- "05_agreement"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "agreement_core.R"))
ag <- utils::read.csv(file.path(DIR_DATA, "agree_stage2_long.csv"))
must(setequal(unique(ag$Trial), AGR_TRIALS_STAGE2), "stage 2 agreement data hold only Peuskens, Huttunen and Tatossian")
res <- run_agreement(ag, "stage2")

## ---- A6: dropout signal of each marker (Peuskens, landmark logistic regressions) ----------
x <- read_dev(); h <- x$long; p <- x$surv
h <- h[order(h$PatientKey, h$week), ]
auc <- function(y, s) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
rows <- list()
for (s in LANDMARKS) {
  at <- h[h$week == s, c("PatientKey", "PANSS", "CGI")]
  prev <- if (s > 0) { pw <- VISITS[match(s, VISITS) - 1]; h[h$week == pw, c("PatientKey", "PANSS", "CGI")] } else NULL
  if (!is.null(prev)) { names(prev) <- c("PatientKey", "P_prev", "C_prev"); at <- merge(at, prev, by = "PatientKey") }
  at <- merge(at, p[, c("PatientKey", "Event")], by = "PatientKey")
  at$zP <- as.numeric(scale(at$PANSS)); at$zC <- as.numeric(scale(at$CGI))
  if (s > 0) { at$zdP <- as.numeric(scale(at$PANSS - at$P_prev)); at$zdC <- as.numeric(scale(at$CGI - at$C_prev)) }
  forms <- list("PANSS level" = Event ~ zP, "CGI level" = Event ~ zC, "both levels" = Event ~ zP + zC)
  if (s > 0) forms <- c(forms, list("PANSS change" = Event ~ zdP, "CGI change" = Event ~ zdC,
                                    "PANSS level + change" = Event ~ zP + zdP, "CGI level + change" = Event ~ zC + zdC,
                                    "all four" = Event ~ zP + zdP + zC + zdC))
  cc <- stats::complete.cases(at[, intersect(c("zP", "zC", "zdP", "zdC"), names(at))])
  a <- at[cc, ]
  for (nm in names(forms)) {
    m <- stats::glm(forms[[nm]], family = stats::binomial, data = a)
    co <- summary(m)$coefficients[-1, , drop = FALSE]
    or <- paste(sprintf("%s %.2f (%.2f-%.2f)", sub("^z", "", rownames(co)), exp(co[, 1]),
                        exp(co[, 1] - 1.96 * co[, 2]), exp(co[, 1] + 1.96 * co[, 2])), collapse = "; ")
    rows[[length(rows) + 1]] <- data.frame(Landmark = s, AtRisk = nrow(a), Events = sum(a$Event), Model = nm,
      OR_per_SD = or, AUC_apparent = sprintf("%.3f", auc(a$Event, stats::fitted(m))), AIC = round(stats::AIC(m), 1))
  }
}
a6 <- do.call(rbind, rows); print(a6, row.names = FALSE)
write_table(a6, "T2h_dropout_signal_peuskens",
  caption = "Peuskens: dropout before week 8 by landmark, odds ratio per SD of each marker's level and change since the previous visit (apparent AUC)")
save_session(); say("==== ", SCRIPT, " finished")
