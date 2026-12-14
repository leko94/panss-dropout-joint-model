## ===========================================================================
## 33_fit_inla.R  -  INLAjoint fits I1 and I3 (estimation check of J1 and J3): all
## Peuskens patients and each cross-validation training set. Saved and reused.
## ===========================================================================
SCRIPT <- "33_fit_inla"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R", "inla_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(INLA); library(INLAjoint); library(splines) })
INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
say("==== ", SCRIPT, " started; INLAjoint ", as.character(utils::packageVersion("INLAjoint")))
d <- read_dev()
for (part in c("full", paste0("fold", seq_len(N_FOLDS)))) for (m in INLA_MODELS) {
  f <- file.path(DIR_MOD, sprintf("inla_%s_%s.rds", m, part)); tf <- file.path(DIR_MOD, sprintf("th_%s_%s.rds", m, part))
  if (file.exists(tf)) next
  keys <- if (part == "full") NULL else d$surv$PatientKey[d$surv$Fold != as.integer(sub("fold", "", part))]
  t0 <- Sys.time(); say(m, " ", part, ": fitting")
  fit <- fit_inla(m, prep_fit_data(d, keys))
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  th <- th_from_inla(fit, m); th$minutes <- mins
  saveRDS(th, tf)
  if (part == "full") { saveRDS(fit, f); writeLines(capture.output(print(summary(fit))), file.path(DIR_MOD, sprintf("inla_%s_full_summary.txt", m))) }
  say(sprintf("   done in %.1f min", mins)); rm(fit); gc()
}
save_session(); say("==== ", SCRIPT, " finished")
