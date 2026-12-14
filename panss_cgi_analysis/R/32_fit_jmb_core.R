## ===========================================================================
## 32_fit_jmb_core.R  -  JMbayes2 fits of J1-J4: all Peuskens patients (iterations doubled
## from 20,000 until every R-hat <= 1.01), then each cross-validation training set
## (the iteration count that converged for the full fit). Each fit is saved and
## reused on a rerun. Plan section 5; Addendum 2 for the predictions.
## ===========================================================================
if (!exists("SCRIPT")) SCRIPT <- "32_fit_jmb"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2); library(coda) })
say("==== ", SCRIPT, " started; JMbayes2 ", as.character(utils::packageVersion("JMbayes2")))
d <- read_dev(); cgi_struct <- readRDS(file.path(DIR_MOD, "cgi_structure.rds"))
MODELS <- if (exists("MODELS_RUN")) MODELS_RUN else c("J1", "J2", "J3", "J4")
fd_all <- prep_fit_data(d)
conv <- list()
fname <- function(m, part) file.path(DIR_MOD, sprintf("jmb_%s_%s.rds", m, part))
iters <- c()
for (m in MODELS) {
  for (it in JMB_ITER) {
    f <- fname(m, "full")
    fit <- if (file.exists(f)) readRDS(f) else NULL
    if (!is.null(fit) && attr(fit, "n_iter") >= it) { say(m, ": using saved full fit (n_iter ", attr(fit, "n_iter"), ")") } else {
      t0 <- Sys.time(); say(m, ": full fit, n_iter ", it)
      fit <- fit_jmb(m, fd_all, it, cgi_struct)
      attr(fit, "n_iter") <- it; attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      saveRDS(fit, f); say(sprintf("   done in %.1f min", attr(fit, "minutes")))
    }
    cs <- chain_stats(fit)
    say(sprintf("   largest R-hat %.4f (%s), smallest ESS %.0f", max(cs$Rhat), cs$parameter[which.max(cs$Rhat)], min(cs$ESS)))
    if (max(cs$Rhat) <= RHAT_MAX) break
  }
  iters[m] <- attr(fit, "n_iter")
  utils::write.csv(cs, file.path(DIR_MOD, sprintf("jmb_%s_full_chainstats.csv", m)), row.names = FALSE)
  writeLines(capture.output(print(summary(fit))), file.path(DIR_MOD, sprintf("jmb_%s_full_summary.txt", m)))
  wa <- fit_crit(fit)
  conv[[m]] <- data.frame(Model = m, n_iter = attr(fit, "n_iter"), minutes = round(attr(fit, "minutes"), 1),
                          max_Rhat = round(max(cs$Rhat), 4), worst = cs$parameter[which.max(cs$Rhat)], min_ESS = round(min(cs$ESS)),
                          WAIC = round(unname(wa["WAIC"]), 1), DIC = round(unname(wa["DIC"]), 1), LPML = round(unname(wa["LPML"]), 1))
  report(max(cs$Rhat) <= RHAT_MAX, sprintf("%s: every R-hat <= %.2f (largest %.4f)", m, RHAT_MAX, max(cs$Rhat)))
}
CV <- do.call(rbind, conv); print(CV, row.names = FALSE)
write_table(CV, paste0("T3c_JMbayes2_full_fits_", paste(MODELS, collapse = "")), caption = "JMbayes2 fits to all Peuskens patients: convergence and fit criteria (marginal WAIC, DIC, LPML)")
## (the two-marker model, J3 or J4, is selected by WAIC in 35_predict_internal.R, Addendum 3)

## ---- cross-validation fits ----------------------------------------------------------
for (k in seq_len(N_FOLDS)) for (m in MODELS) {
  f <- fname(m, paste0("fold", k))
  if (file.exists(f)) next
  t0 <- Sys.time(); keys <- d$surv$PatientKey[d$surv$Fold != k]
  say(sprintf("%s fold %d: fit on %d patients, n_iter %d", m, k, length(keys), iters[m]))
  fit <- fit_jmb(m, prep_fit_data(d, keys), iters[m], cgi_struct)
  attr(fit, "n_iter") <- iters[m]; attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cs <- chain_stats(fit); attr(fit, "max_Rhat") <- max(cs$Rhat)
  saveRDS(fit, f); say(sprintf("   done in %.1f min; largest R-hat %.4f", attr(fit, "minutes"), max(cs$Rhat)))
}
save_session(); say("==== ", SCRIPT, " finished")
