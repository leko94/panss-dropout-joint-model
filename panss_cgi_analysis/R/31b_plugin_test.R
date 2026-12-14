## ===========================================================================
## 31b_plugin_test.R  -  test of the plug-in route on 300 Peuskens patients (short
## chains): parameters read from a JMbayes2 J3 fit and an INLAjoint I1 fit, the
## baseline-level matching, and the plug-in against JMbayes2's predict() on 10
## patient-landmarks. Nothing here is a result. Output: 03_models/smoke/plugin_test.csv
## ===========================================================================
SCRIPT <- "31b_plugin_test"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R", "inla_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2) })
out <- file.path(DIR_MOD, "smoke"); dir.create(out, showWarnings = FALSE)
d <- read_dev(); cs <- readRDS(file.path(DIR_MOD, "cgi_structure.rds"))
set.seed(1); keys <- sample(d$surv$PatientKey, 300)
fd <- prep_fit_data(d, keys); lo <- d$long; sv <- d$surv
res <- list()
for (m in c("J3")) {
  fit <- fit_jmb(m, fd, 6000, cs); dr <- draws_jmb(fit)
  say(m, ": draw blocks ", paste(names(dr), vapply(dr, function(x) paste(dim(x), collapse = "x"), ""), collapse = "; "),
      "; D columns ", paste(head(colnames(dr$D), 3), collapse = ", "))
  th <- th_from_jmb(fit, m)
  set.seed(5); cases <- do.call(rbind, lapply(c(1, 2, 4), function(s) { a <- at_risk(sv[sv$PatientKey %in% keys, ], s)
    data.frame(PatientKey = sample(a$PatientKey, 4), landmark = s) }))
  th <- match_shift(fit, th, m, lo, cases[1:10, ])
  say(sprintf("%s: shift %.4f, rms on matching cases %.4f", m, th$shift, th$shift_rms))
  set.seed(6); chk <- do.call(rbind, lapply(LANDMARKS, function(s) { a <- at_risk(sv[sv$PatientKey %in% keys, ], s)
    data.frame(PatientKey = sample(a$PatientKey, 2), landmark = s) }))
  for (i in seq_len(nrow(chk))) { k <- chk$PatientKey[i]; s <- chk$landmark[i]; h <- history_to(lo, k, s)
    res[[length(res) + 1]] <- data.frame(model = m, PatientKey = k, landmark = s, shift = th$shift,
      own = pred_jmb(fit, h, k, s, n_samples = 2000L, model = m), plugin = ex_predict(th, h, s),
      plugin_avg = ex_predict_avg(th, dr, h, s, ndraw = 60L)) }
}
if (requireNamespace("INLAjoint", quietly = TRUE)) {
  suppressPackageStartupMessages({ library(INLA); library(INLAjoint) })
  INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
  if (FALSE) {
  t0 <- Sys.time(); fi <- fit_inla("I1", fd); th <- th_from_inla(fi, "I1")
  say(sprintf("I1 fitted in %.1f min; value assoc %.4f (scaled), lh0 %s", as.numeric(difftime(Sys.time(), t0, units = "mins")),
              th$assoc[[1]]$alpha, paste(round(th$lh0, 3), collapse = " ")))
  for (i in seq_len(nrow(chk))) { k <- chk$PatientKey[i]; s <- chk$landmark[i]; h <- history_to(lo, k, s)
    res[[length(res) + 1]] <- data.frame(model = "I1", PatientKey = k, landmark = s, shift = 0, own = NA, plugin = ex_predict(th, h, s), plugin_avg = NA) }
  }
}
r <- do.call(rbind, res); r$diff <- r$own - r$plugin; print(r, row.names = FALSE)
utils::write.csv(r, file.path(out, "plugin_test.csv"), row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
