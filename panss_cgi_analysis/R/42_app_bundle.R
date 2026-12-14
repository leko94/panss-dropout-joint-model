## ===========================================================================
## 42_app_bundle.R  -  the Shiny app bundle (05_app/app_bundle.rds): the plug-in
## parameters of J1 and the selected two-marker joint model (all Peuskens), the
## landmark fits, the recalibration, the external performance table and the example
## patients (no identifiers). Then a test: the app's own functions reproduce the
## stage-4 predictions of the example patients exactly (same code, same seed).
## The bundle holds trial-derived data: it stays on this computer.
## ===========================================================================
SCRIPT <- "42_app_bundle"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "validation_core.R")) source(file.path("R", f))
sel <- utils::read.csv(file.path(DIR_REP, "tables", "T3f_two_marker_selection.csv")); JS <- sel$selected[sel$Fit == "full"]
th <- list(J1 = readRDS(file.path(DIR_MOD, "th_J1_full.rds")), JS = readRDS(file.path(DIR_MOD, sprintf("th_%s_full.rds", JS))))
LMF <- readRDS(file.path(DIR_MOD, "landmark_fits.rds"))
strip <- function(m) { m$data <- NULL; m$model <- NULL; m$residuals <- NULL; m$fitted.values <- NULL; m$effects <- NULL
  m$linear.predictors <- NULL; m$weights <- NULL; m$prior.weights <- NULL; m$y <- NULL; m$qr$qr <- NULL; m }
LMF <- lapply(LMF[grepl("^L[23] ", names(LMF))], strip)
RC <- utils::read.csv(file.path(DIR_MOD, "recalibration.csv")); RC <- RC[RC$model %in% c("L3", "J1", "JS", "E"), ]
PERF <- utils::read.csv(file.path(DIR_REP, "tables", "T5a_external_performance.csv"))
PERF <- PERF[PERF$Set == "Pooled external (Marder active + Remvig)" & PERF$Model %in% c("L3", "J1", "JS", "E"), ]
EXI <- utils::read.csv(file.path(DIR_LOG, "internal", "examples_external_INTERNAL.csv"))
lo <- utils::read.csv(file.path(DIR_LOCK, "ext_long_MARDER.csv"))
EXD <- lapply(seq_len(nrow(EXI)), function(i) { g <- lo[lo$PatientKey == EXI$PatientKey[i], c("week", "PANSS", "CGI")]; g[order(g$week), ] })
names(EXD) <- sprintf("%s: %s", EXI$Example, ifelse(EXI$Hal == 1, "haloperidol 20 mg", paste0("risperidone ", EXI$Dose, " mg")))
bundle <- list(th = th, js_model = JS, lmf = LMF, recal = RC, perf = PERF, examples = EXD, seed = SEED_MCMC, N = 20000L,
               created = format(Sys.time()), note = "Fitted to all 1,362 Peuskens patients; validated in Marder (active arms) and Remvig.")
saveRDS(bundle, file.path(DIR_APP, "app_bundle.rds"))
say("bundle written: ", round(file.size(file.path(DIR_APP, "app_bundle.rds")) / 1e6, 2), " MB")
## test: app functions against the stage-4 predictions
source(file.path(DIR_APP, "app_functions.R"))
PR <- utils::read.csv(file.path(DIR_VAL, "predictions_external.csv"))
chk <- list()
for (i in seq_len(nrow(EXI))) { h <- EXD[[i]]
  for (s in h$week[h$week %in% LANDMARKS]) { r <- app_predict(bundle, h, s)
    for (m in c("L3", "JS", "E")) { ref <- PR$pred[PR$PatientKey == EXI$PatientKey[i] & PR$landmark == s & PR$model == m]
      if (length(ref) == 1) chk[[length(chk) + 1]] <- data.frame(Example = EXI$Example[i], landmark = s, model = m, app = r$risk[r$model == m], stage4 = ref) } } }
chk <- do.call(rbind, chk); chk$diff <- chk$app - chk$stage4; print(chk, row.names = FALSE)
write_table(chk, "T6c_app_test", caption = "The app's predictions for the example patients against the stage-4 predictions")
must(all(abs(chk$diff) < 1e-8), "the app reproduces the stage-4 predictions of the example patients exactly")
save_session(); say("==== ", SCRIPT, " finished")
