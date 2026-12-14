## ===========================================================================
## 35x_diag_J3.R  -  diagnostic only (does not change any result): why do JMbayes2's own
## predict() and the plug-in differ for J3 (T3e: mean |diff| 0.031) but not for J1, J2, J4?
##  (1) the log-baseline shift implied by JMbayes2's centring of the association terms
##      (sum of alpha x Wlong_bar, if stored in the fit) against the shift matched to predict();
##  (2) on 12 check patient-landmarks: predict() with its default 55 MCMC steps per draw and
##      with 500 steps, the plug-in at 20,000 and 200,000 draws, and the plug-in with the
##      centring shift. Output has no patient identifiers.
## ===========================================================================
SCRIPT <- "35x_diag_J3"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "joint_core.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2) })
d <- read_dev(); lo <- d$long; sv <- d$surv
out <- file.path(DIR_LOG, "diag_J3.txt"); sink(out, split = TRUE)
cat("JMbayes2", as.character(packageVersion("JMbayes2")), "\n\n(1) centring of the association terms\n")
SH <- list()
for (m in c("J1", "J2", "J3", "J4")) {
  fit <- readRDS(file.path(DIR_MOD, sprintf("jmb_%s_full.rds", m))); th <- readRDS(file.path(DIR_MOD, sprintf("th_%s_full.rds", m)))
  md <- fit$model_data; nm <- names(md); cat("\n", m, ": model_data fields with bar/sds/mean:", paste(grep("bar|sds|mean", nm, value = TRUE), collapse = ", "), "\n")
  al <- fit$statistics$Mean$alphas; cat("   alphas:", paste(names(al), signif(al, 5), collapse = "; "), "\n")
  wb <- md$Wlong_bar; ws <- md$Wlong_sds
  if (!is.null(wb)) { wbv <- unlist(wb); cat("   Wlong_bar:", paste(signif(wbv, 6), collapse = ", "), "\n")
    if (!is.null(ws)) cat("   Wlong_sds:", paste(signif(unlist(ws), 6), collapse = ", "), "\n")
    sb <- if (length(wbv) == length(al)) sum(al * wbv) else NA
    cat(sprintf("   sum(alpha * Wlong_bar) = %.4f   shift matched to predict() = %.4f\n", sb, th$shift))
    SH[[m]] <- sb } else cat("   no Wlong_bar in model_data\n")
  for (z in grep("bar", nm, value = TRUE)) { cat("   --", z, ":\n"); print(utils::str(md[[z]])) }
}
cat("\n(2) predict() and plug-in on 12 check patient-landmarks (full fits)\n")
set.seed(SEED_MCMC + 77)
cases <- do.call(rbind, lapply(c(1, 2, 4, 6), function(s) { a <- at_risk(sv, s); data.frame(PatientKey = sample(a$PatientKey, 3), landmark = s) }))
own2 <- function(fit, h, k, s, ns, nm, model) {
  nd <- data.frame(PatientKey = factor(h$PatientKey, levels = k), week = h$week, PANSS = h$PANSS, Tfit = s, Event = 0)
  if (two_markers(model)) nd$CGI <- h$CGI
  r <- predict(fit, newdata = nd, process = "event", times = HORIZON, n_samples = ns, n_mcmc = nm, seed = SEED_MCMC)
  p <- as.numeric(r$pred)[abs(as.numeric(r$times) - HORIZON) < 1e-8]; p[1] }
R <- list()
for (m in c("J3", "J4")) {
  fit <- readRDS(file.path(DIR_MOD, sprintf("jmb_%s_full.rds", m))); th <- readRDS(file.path(DIR_MOD, sprintf("th_%s_full.rds", m)))
  thb <- th; if (!is.null(SH[[m]]) && is.finite(SH[[m]])) thb$lh0 <- th$lh0 + th$shift - SH[[m]]
  for (i in seq_len(nrow(cases))) { k <- cases$PatientKey[i]; s <- cases$landmark[i]; h <- history_to(lo, k, s)
    t0 <- Sys.time()
    r <- data.frame(Model = m, case = i, landmark = s,
      own_55 = own2(fit, h, k, s, 2000L, 55L, m), own_500 = own2(fit, h, k, s, 1000L, 500L, m),
      plug_20k = ex_predict(th, h, s), plug_200k = ex_predict(th, h, s, N = 200000L, seed = SEED_MCMC + 1),
      plug_barshift = ex_predict(thb, h, s))
    r$sec <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
    print(r, row.names = FALSE, digits = 4); R[[length(R) + 1]] <- r }
}
R <- do.call(rbind, R)
cat("\nmean absolute differences by model\n")
print(do.call(rbind, lapply(split(R, R$Model), function(x) data.frame(Model = x$Model[1],
  own55_vs_own500 = mean(abs(x$own_55 - x$own_500)), own55_vs_plug = mean(abs(x$own_55 - x$plug_20k)),
  own500_vs_plug = mean(abs(x$own_500 - x$plug_20k)), plug20k_vs_200k = mean(abs(x$plug_20k - x$plug_200k)),
  own500_vs_barshift = mean(abs(x$own_500 - x$plug_barshift))))), digits = 4, row.names = FALSE)
sink(); say("==== ", SCRIPT, " finished")
