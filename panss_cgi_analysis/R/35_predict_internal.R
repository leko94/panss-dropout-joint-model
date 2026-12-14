## ===========================================================================
## 35_predict_internal.R  -  Peuskens predictions of the joint models (Addendum 2):
##   * plug-in parameters of every JMbayes2 fit (full and the 5 fold fits), with the
##     baseline level matched to predict() on 10 training patient-landmarks;
##   * the check of predict() against the plug-in on 40 patient-landmarks (full fits);
##   * cross-validated predictions (each fold predicted by the fit without it) and
##     apparent predictions (full fit), landmarks 0, 1, 2, 4, 6;
##   * the selected two-marker model (J3 or J4 by WAIC, within each fold) as "JS".
## INLAjoint fits (I1, I3) are read the same way if present (33_fit_inla.R).
## ===========================================================================
SCRIPT <- "35_predict_internal"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R", "inla_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2) })
d <- read_dev(); lo <- d$long; sv <- d$surv
MODELS <- c("J1", "J2", "J3", "J4")
PARTS <- c("full", paste0("fold", seq_len(N_FOLDS)))

## 10 matching cases per fit: training patients at risk at landmarks 1, 2, 4 (fixed seed)
pick_cases <- function(keys, n, seed) { set.seed(seed)
  do.call(rbind, lapply(c(1, 2, 4), function(s) { a <- at_risk(sv[sv$PatientKey %in% keys, ], s)
    data.frame(PatientKey = sample(a$PatientKey, ceiling(n / 3)), landmark = s) }))[seq_len(n), ] }

TH <- list(); SH <- list()
for (m in MODELS) for (p in PARTS) {
  f <- file.path(DIR_MOD, sprintf("jmb_%s_%s.rds", m, p)); if (!file.exists(f)) { say("missing fit ", basename(f)); next }
  out <- file.path(DIR_MOD, sprintf("th_%s_%s.rds", m, p))
  fit <- readRDS(f)
  if (file.exists(out)) th <- readRDS(out) else {
    th <- th_from_jmb(fit, m)
    keys <- if (p == "full") sv$PatientKey else sv$PatientKey[sv$Fold != as.integer(sub("fold", "", p))]
    th <- match_shift(fit, th, m, lo, pick_cases(keys, 10, SEED_MCMC + 11)) }
  ## Addendum 4: the log-baseline level comes from JMbayes2's own centring of the association
  ## terms (analytic_shift); the level matched to predict() is kept for the report only.
  if (!identical(th$shift_method, "analytic")) {
    raw <- th$lh0 + th$shift; th$shift_matched <- th$shift; th$shift_matched_rms <- th$shift_rms
    th$shift <- analytic_shift(fit, m); th$shift_parts <- shift_parts(fit, m); th$lh0 <- raw - th$shift; th$shift_method <- "analytic"; saveRDS(th, out) }
  say(sprintf("%s %s: baseline shift %.4f (analytic); matched to predict() %.4f (RMS %.4f)", m, p, th$shift, th$shift_matched, th$shift_matched_rms))
  TH[[paste(m, p)]] <- th
  SH[[length(SH) + 1]] <- data.frame(Model = m, Fit = p, shift_analytic = round(th$shift, 4), shift_matched = round(th$shift_matched, 4),
                                     matched_rms = round(th$shift_matched_rms, 4))
  rm(fit); gc()
}
for (m in INLA_MODELS) for (p in PARTS) { f <- file.path(DIR_MOD, sprintf("th_%s_%s.rds", m, p))
  if (!file.exists(f)) { say("missing INLAjoint fit ", basename(f)); next }
  th <- readRDS(f); th$markers$PANSS$tf <- PANSS_TF      # drop the fit captured by an earlier closure
  if (file.size(f) > 5e6) saveRDS(th, f)
  TH[[paste(m, p)]] <- th }
if (length(SH)) write_table(do.call(rbind, SH), "T3d_JMbayes2_baseline_matching", caption = "JMbayes2 log-baseline level: from the centring of the association terms (used, Addendum 4) and matched to predict() on 10 training patient-landmarks")

## ---- check: predict() against the plug-in, 40 patient-landmarks, full fits --------------------
set.seed(SEED_MCMC + 40)
chk_cases <- do.call(rbind, lapply(LANDMARKS, function(s) { a <- at_risk(sv, s); data.frame(PatientKey = sample(a$PatientKey, 8), landmark = s) }))
CHK <- list()
## predict() is slow: its results of an earlier run on the same cases (same seed) are reused
cf <- file.path(DIR_MOD, "check_predict_vs_plugin.csv")
OWN_CACHE <- if (file.exists(cf)) { z <- utils::read.csv(cf, stringsAsFactors = FALSE)
  if (all(paste(chk_cases$PatientKey, chk_cases$landmark) %in% paste(z$PatientKey, z$landmark))) z else NULL } else NULL
if (!is.null(OWN_CACHE)) say("40-case check: predict() results reused from ", basename(cf))
for (m in MODELS) {
  f <- file.path(DIR_MOD, sprintf("jmb_%s_full.rds", m)); if (!file.exists(f) || is.null(TH[[paste(m, "full")]])) next
  fit <- readRDS(f); th <- TH[[paste(m, "full")]]; dr <- tryCatch(draws_jmb(fit), error = function(e) NULL)
  for (i in seq_len(nrow(chk_cases))) { k <- chk_cases$PatientKey[i]; s <- chk_cases$landmark[i]; h <- history_to(lo, k, s)
    CHK[[length(CHK) + 1]] <- data.frame(Model = m, PatientKey = k, landmark = s,
      own = if (!is.null(OWN_CACHE)) OWN_CACHE$own[OWN_CACHE$Model == m & OWN_CACHE$PatientKey == k & OWN_CACHE$landmark == s][1] else
              pred_jmb(fit, h, k, s, n_samples = JMB_PRED_SAMPLES, model = m), plugin = ex_predict(th, h, s),
      plugin_posterior_avg = tryCatch(ex_predict_avg(th, dr, h, s), error = function(e) NA_real_)) }
  rm(fit); gc()
}
if (length(CHK)) {
  CHK <- do.call(rbind, CHK); CHK$diff <- CHK$own - CHK$plugin
  utils::write.csv(CHK, file.path(DIR_MOD, "check_predict_vs_plugin.csv"), row.names = FALSE)
  ct <- do.call(rbind, lapply(split(CHK, CHK$Model), function(x) data.frame(Model = x$Model[1], cases = nrow(x),
          mean_abs_diff = round(mean(abs(x$diff)), 4), largest = round(max(abs(x$diff)), 4), mean_diff = round(mean(x$diff), 4),
          mean_abs_diff_posterior_avg = round(mean(abs(x$own - x$plugin_posterior_avg)), 4))))
  ct$passes_0.01 <- ifelse(ct$mean_abs_diff <= 0.01, "yes", "NO")
  print(ct, row.names = FALSE)
  write_table(ct, "T3e_check_predict_vs_plugin", caption = "JMbayes2 predict() (4,000 draws, time 8 alone) against the plug-in direct integration, 40 Peuskens patient-landmarks")
  for (i in seq_len(nrow(ct))) report(ct$mean_abs_diff[i] <= 0.01, sprintf("%s: predict() and plug-in agree within 0.01 on average (%.4f)", ct$Model[i], ct$mean_abs_diff[i]))
}

## ---- predictions ---------------------------------------------------------------------
predict_set <- function(th, keys, s) { a <- at_risk(sv[sv$PatientKey %in% keys, ], s)
  data.frame(PatientKey = a$PatientKey, landmark = s, Event = a$Event,
             pred = vapply(a$PatientKey, function(k) ex_predict(th, history_to(lo, k, s), s), 0)) }
PR_CV <- list(); PR_AP <- list()
JM_ALL <- c(MODELS, INLA_MODELS)
for (m in JM_ALL) {
  for (k in seq_len(N_FOLDS)) { th <- TH[[paste(m, paste0("fold", k))]]; if (is.null(th)) next
    keys <- sv$PatientKey[sv$Fold == k]
    for (s in LANDMARKS) PR_CV[[length(PR_CV) + 1]] <- cbind(model = m, Fold = k, predict_set(th, keys, s)) }
  th <- TH[[paste(m, "full")]]; if (is.null(th)) next
  for (s in LANDMARKS) PR_AP[[length(PR_AP) + 1]] <- cbind(model = m, Fold = NA, predict_set(th, sv$PatientKey, s))
  say("predictions done: ", m)
}
PR_CV <- do.call(rbind, PR_CV); PR_AP <- do.call(rbind, PR_AP)
## the selected two-marker model, within each fold (WAIC of that fold's J3 and J4 fits)
wfold <- list()
for (p in PARTS) { w <- vapply(c("J3", "J4"), function(m) { f <- file.path(DIR_MOD, sprintf("jmb_%s_%s.rds", m, p))
  if (!file.exists(f)) return(NA_real_); fc <- fit_crit(readRDS(f)); fc[["WAIC"]] }, 0)
  wfold[[p]] <- data.frame(Fit = p, WAIC_J3 = round(w[1], 1), WAIC_J4 = round(w[2], 1), selected = c("J3", "J4")[which.min(w)]) }
wfold <- do.call(rbind, wfold); print(wfold, row.names = FALSE)
write_table(wfold, "T3f_two_marker_selection", caption = "Two-marker joint model selected by WAIC (J3: value and slope of each marker; J4: value of each), all Peuskens and each fold")
js_cv <- do.call(rbind, lapply(seq_len(N_FOLDS), function(k) { sl <- wfold$selected[wfold$Fit == paste0("fold", k)]
  x <- PR_CV[PR_CV$model == sl & PR_CV$Fold == k, ]; x$model <- "JS"; x }))
js_ap <- PR_AP[PR_AP$model == wfold$selected[wfold$Fit == "full"], ]; js_ap$model <- "JS"
PR_CV <- rbind(PR_CV, js_cv); PR_AP <- rbind(PR_AP, js_ap)
utils::write.csv(PR_CV, file.path(DIR_MOD, "pred_cv_joint.csv"), row.names = FALSE)
utils::write.csv(PR_AP, file.path(DIR_MOD, "pred_apparent_joint.csv"), row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
