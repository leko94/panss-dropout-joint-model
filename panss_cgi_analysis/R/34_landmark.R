## ===========================================================================
## 34_landmark.R  -  landmark logistic models L1-L3 on Peuskens: cross-validated
## predictions (5 folds), apparent predictions, and the final fits on all patients
## (saved for stage 4). Plan section 5.
## ===========================================================================
SCRIPT <- "34_landmark"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "landmark_core.R"))
d <- read_dev(); lo <- d$long; sv <- d$surv
MODELS <- c("L1", "L2", "L3")
CV <- list(); AP <- list(); FITS <- list(); CO <- list()
for (s in LANDMARKS) {
  ld <- lm_data(lo, sv, s); ld$Fold <- sv$Fold[match(ld$PatientKey, sv$PatientKey)]
  say(sprintf("landmark %g: %d at risk, %d dropouts", s, nrow(ld), sum(ld$Event)))
  for (k in seq_len(N_FOLDS)) {
    tr <- ld[ld$Fold != k, ]; te <- ld[ld$Fold == k, ]
    f2 <- lm_fit(tr, "L2", s)
    for (m in MODELS) { f <- if (m == "L2") f2 else lm_fit(tr, m, s)
      CV[[length(CV) + 1]] <- data.frame(PatientKey = te$PatientKey, landmark = s, model = m, Fold = k,
                                         pred = lm_predict(f, te, fallback = f2), Event = te$Event) }
  }
  f2 <- lm_fit(ld, "L2", s)
  for (m in MODELS) { f <- if (m == "L2") f2 else lm_fit(ld, m, s)
    FITS[[paste(m, s)]] <- f
    AP[[length(AP) + 1]] <- data.frame(PatientKey = ld$PatientKey, landmark = s, model = m, Fold = ld$Fold,
                                       pred = lm_predict(f, ld, fallback = f2), Event = ld$Event)
    co <- summary(f)$coefficients
    CO[[length(CO) + 1]] <- data.frame(landmark = s, model = m, term = rownames(co), estimate = round(co[, 1], 4),
                                       se = round(co[, 2], 4), p = signif(co[, 4], 3)) }
}
CV <- do.call(rbind, CV); AP <- do.call(rbind, AP)
must(!any(is.na(CV$pred)) && !any(is.na(AP$pred)), "every landmark prediction exists")
utils::write.csv(CV, file.path(DIR_MOD, "pred_cv_landmark.csv"), row.names = FALSE)
utils::write.csv(AP, file.path(DIR_MOD, "pred_apparent_landmark.csv"), row.names = FALSE)
saveRDS(FITS, file.path(DIR_MOD, "landmark_fits.rds"))
write_table(do.call(rbind, CO), "T3b_landmark_coefficients", caption = "Landmark logistic models fitted to all Peuskens patients")
save_session(); say("==== ", SCRIPT, " finished")
