## ===========================================================================
## 32_folds_helper_core.R  -  extra worker for the cross-validation fits of one JMbayes2
## model, started beside 32b to shorten stage 3b. It waits until 32b has finished the
## full fit of the model (its chainstats file exists), takes the same iteration count,
## and fits the folds in reverse order (5, 4, ...) while 32b works forwards (1, 2, ...).
## Same function, data, seed and iterations as 32b, so a fold fitted by either is the
## same fit; a fold already saved (or being fitted by another helper) is skipped.
## ===========================================================================
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2); library(coda) })
say("==== ", SCRIPT, " started for ", HELPER_MODEL)
d <- read_dev(); cgi_struct <- readRDS(file.path(DIR_MOD, "cgi_structure.rds"))
m <- HELPER_MODEL
cs_file <- file.path(DIR_MOD, sprintf("jmb_%s_full_chainstats.csv", m))
t_wait <- Sys.time()
while (!file.exists(cs_file)) {
  if (difftime(Sys.time(), t_wait, units = "hours") > 12) stop("full fit of ", m, " not finished after 12 h")
  Sys.sleep(60)
}
Sys.sleep(20)   # let 32b finish writing the full fit
it <- attr(readRDS(file.path(DIR_MOD, sprintf("jmb_%s_full.rds", m))), "n_iter")
say(m, ": full fit done with n_iter ", it, "; fitting folds in reverse order")
for (k in rev(seq_len(N_FOLDS))) {
  f <- file.path(DIR_MOD, sprintf("jmb_%s_fold%d.rds", m, k)); lk <- paste0(f, ".helper")
  if (file.exists(f) || file.exists(lk)) { say(m, " fold ", k, ": already done or in progress, skipped"); next }
  writeLines(SCRIPT, lk)
  t0 <- Sys.time(); keys <- d$surv$PatientKey[d$surv$Fold != k]
  say(sprintf("%s fold %d: fit on %d patients, n_iter %d", m, k, length(keys), it))
  fit <- fit_jmb(m, prep_fit_data(d, keys), it, cgi_struct)
  attr(fit, "n_iter") <- it; attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cs <- chain_stats(fit); attr(fit, "max_Rhat") <- max(cs$Rhat)
  if (!file.exists(f)) saveRDS(fit, f) else say("   (32b saved this fold first; its fit is kept)")
  unlink(lk); say(sprintf("   done in %.1f min; largest R-hat %.4f", attr(fit, "minutes"), max(cs$Rhat)))
}
save_session(); say("==== ", SCRIPT, " finished")
