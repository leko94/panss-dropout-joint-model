## ===========================================================================
## 40_examples_app.R  -  example patients (plan section 8), the app bundle, and
## the test that the app reproduces the validated JMbayes2 predictions.
##
## 1. Example patients are chosen from the validation half by the fixed rules of
##    plan section 8, from their PANSS data only; the selection is written to
##    disk BEFORE any prediction is read.
## 2. The app bundle (04_app/app_bundle.rds): the development-half JMbayes2 fit,
##    the prediction settings (seed 2028, 4000 draws), the example patients
##    (no identifiers), the performance table and a template.
## 3. For every example patient and landmark at which the patient is at risk,
##    the app's own functions (04_app/app_functions.R) predict the risk of dropout
##    by week 8; this is compared with the validation run (31). The number the
##    app reports is a single-time call (times = 8), exactly as validated; the grid
##    call used for the curve is reported beside it (Addendum 6). Pre-specified
##    tolerance: |app - validation| <= max(3 * sqrt(2) * sd_MC, 0.002), with
##    sd_MC the Monte Carlo SD of the app's prediction over five further seeds
##    (SEEDS_SENSITIVITY[1:5]). The validation run predicted all patients in one
##    call on 4 cores, so the two use different random streams and can agree only
##    within Monte Carlo error.
## The bundle holds trial data (SAMRC agreement): it stays on this computer.
## ===========================================================================
SCRIPT <- "40_examples_app"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "11_validation_core.R")); source(file.path("R", "10_exact_core.R"))
suppressPackageStartupMessages({ library(JMbayes2); library(parallel) })
source(file.path(DIR_APP, "app_functions.R"))
say("==== ", SCRIPT, " started")
must(file.exists(file.path(DIR_PLAN, "validation_opened.txt")), "stage 3 has run (the validation half was opened by 31)")
vf <- c(file.path(DIR_LOCK, "val_patients_LOCKED.csv"), file.path(DIR_LOCK, "val_long_LOCKED.csv"))
rec <- utils::tail(readLines(file.path(DIR_PLAN, "validation_lock_md5.txt")), 2)
rec <- setNames(sub(".* ", "", rec), sub(" .*", "", rec))
must(all(unname(tools::md5sum(vf)) == rec[basename(vf)]), "the validation files are unchanged since they were locked (MD5)")
sv <- utils::read.csv(vf[1]); lo <- utils::read.csv(vf[2])
must(nrow(sv) == 681 && sum(sv$Event) == 190, "validation half: 681 patients, 190 dropouts")
EXD <- file.path(DIR_APP, "examples"); INT <- file.path(DIR_LOG, "internal")   # identifiers stay out of the app folder
dir.create(EXD, showWarnings = FALSE); dir.create(INT, showWarnings = FALSE)

## ---- 1. selection by the fixed rules (PANSS data only) --------------------------------
lo <- lo[order(match(lo$PatientKey, sv$PatientKey), lo$week), ]
per <- do.call(rbind, lapply(split(lo, factor(lo$PatientKey, sv$PatientKey)), function(g) {
  g <- g[order(g$week), ]; k <- nrow(g)
  data.frame(PatientKey = g$PatientKey[1], nvis = k, base = if (g$week[1] == 0) g$PANSS[1] else NA_real_,
             last = g$PANSS[k], last_week = g$week[k], rise_last = if (k >= 2) g$PANSS[k] - g$PANSS[k - 1] else NA_real_,
             w8 = if (any(g$week == 8)) g$PANSS[g$week == 8] else NA_real_) }))
P <- merge(sv[, c("PatientKey", "CRFID", "Arm", "Hal", "Dose", "Event", "L", "R")], per, by = "PatientKey")
P$change <- P$last - P$base
must(all(!is.na(P$base)), "every validation patient has a week-0 score (the baseline)")
## smallest score; ties to the smaller CRF identifier. A patient already chosen by an
## earlier rule is skipped (the plan does not say; this keeps four different patients).
chosen <- character(0)
pick <- function(cand, score, rule) {
  cand <- cand[order(score[match(cand$PatientKey, P$PatientKey)], cand$CRFID), ]
  must(nrow(cand) > 0, paste("rule", rule, "has at least one candidate"))
  if (cand$PatientKey[1] %in% chosen) say("rule ", rule, ": the first choice was already chosen by an earlier rule; the next one is taken")
  cand <- cand[!cand$PatientKey %in% chosen, ]; must(nrow(cand) > 0, paste("rule", rule, "has a candidate not already chosen"))
  chosen <<- c(chosen, cand$PatientKey[1]); cand[1, ]
}
D3 <- P[P$Event == 1 & P$nvis >= 3 & P$last > P$base, ]
R1 <- D3[D3$Hal == 0, ]; med1 <- stats::median(R1$change)
E1 <- pick(R1, abs(P$change - med1), "1")
R2 <- D3[D3$Hal == 1, ]; med2 <- stats::median(R2$change)
E2 <- pick(R2, abs(P$change - med2), "2")
R3 <- P[P$Event == 1 & P$nvis >= 2, ]
E3 <- pick(R3, -P$rise_last, "3")
R4 <- P[P$Event == 0, ]; must(all(!is.na(R4$w8)), "every validation completer has a week-8 score")
med4 <- stats::median(R4$w8 - R4$base)
E4 <- pick(R4, abs(P$w8 - P$base - med4), "4")
EX <- rbind(E1, E2, E3, E4)
EX$Example <- c("E1", "E2", "E3", "E4")
EX$Rule <- c(sprintf("Risperidone dropout, >= 3 visits, last score above baseline: change closest to the median of %d such patients (%+.1f)", nrow(R1), med1),
             sprintf("Haloperidol dropout, >= 3 visits, last score above baseline: change closest to the median of %d such patients (%+.1f)", nrow(R2), med2),
             sprintf("Dropout with the largest rise from the second-last to the last visit, among %d dropouts with >= 2 visits", nrow(R3)),
             sprintf("Completer whose week-8 change is closest to the median of %d completers (%+.1f)", nrow(R4), med4))
must(!any(duplicated(EX$PatientKey)), "the four rules pick four different patients")
EX$Label <- c(sprintf("E1 risperidone %g mg, dropped out between weeks %g and %g", EX$Dose[1], EX$L[1], EX$R[1]),
              sprintf("E2 haloperidol 10 mg, dropped out between weeks %g and %g", EX$L[2], EX$R[2]),
              sprintf("E3 %s, dropped out between weeks %g and %g (late rise)", ifelse(EX$Hal[3] == 1, "haloperidol 10 mg", paste0("risperidone ", EX$Dose[3], " mg")), EX$L[3], EX$R[3]),
              sprintf("E4 %s, completed 8 weeks", ifelse(EX$Hal[4] == 1, "haloperidol 10 mg", paste0("risperidone ", EX$Dose[4], " mg"))))
## internal record with identifiers (stays in 04_app/internal on this computer)
utils::write.csv(EX[, c("Example", "Label", "PatientKey", "CRFID", "Arm", "Hal", "Dose", "Event", "L", "R", "nvis", "base", "last", "change", "rise_last", "w8", "Rule")],
                 file.path(INT, "example_selection_INTERNAL.csv"), row.names = FALSE)
SEL <- EX[, c("Example", "Label", "Arm", "nvis", "base", "last", "change", "rise_last", "Rule")]
names(SEL) <- c("Example", "Description", "Arm", "Visits", "Baseline PANSS", "Last PANSS", "Change", "Last rise", "Selection rule")
write_table(SEL, "T_example_patients", caption = "Example patients from the validation half, chosen by the fixed rules of the plan (section 8) before any prediction was read")
say("selection written before any prediction was read: ", paste(EX$Example, EX$Arm, collapse = "; "))
exdat <- lapply(EX$PatientKey, function(k) { g <- lo[lo$PatientKey == k, ]; g <- g[order(g$week), ]
  data.frame(week = g$week, PANSS = g$PANSS, Hal = g$Hal, Dose = g$Dose) })
names(exdat) <- EX$Label
for (i in seq_along(exdat)) utils::write.csv(exdat[[i]], file.path(EXD, paste0(EX$Example[i], ".csv")), row.names = FALSE)

## ---- 2. the bundle ----------------------------------------------------------------------------
jmb <- readRDS(file.path(DIR_MOD, readLines(file.path(DIR_MOD, "JMbayes2_final_fit.txt"))[1]))
N_MC <- as.integer(readLines(file.path(DIR_VAL, "JMbayes2_n_samples.txt"))[1])
must(N_MC == 4000L, "the validated number of Monte Carlo draws is 4000")
dev <- read_dev()
V <- utils::read.csv(file.path(DIR_VAL, "validation_measures_full.csv"), check.names = FALSE)
PD <- readRDS(file.path(DIR_VAL, "predictions_development.rds"))
AM <- do.call(rbind, lapply(split(PD[PD$Method == "JMbayes2", ], PD$Landmark[PD$Method == "JMbayes2"]), function(g)
  data.frame(Landmark = g$Landmark[1], t(point_measures(g$pred, g$y)))))
vj <- V[V$Method == "JMbayes2", ]; vj <- vj[order(vj$Landmark), ]
perf <- rbind(data.frame(Half = "Validation", Landmark = vj$Landmark, n = vj$n, events = vj$events, observed = vj$observed,
                         mean_predicted = vj$mean_predicted, AUC = vj$AUC, AUC_low = vj$AUC_low, AUC_high = vj$AUC_high,
                         CITL = vj$CITL, Cal_slope = vj$slope, IPA = vj$IPA),
              data.frame(Half = "Apparent (development)", Landmark = AM$Landmark, n = AM$n, events = AM$events, observed = AM$observed,
                         mean_predicted = AM$mean_predicted, AUC = AM$AUC, AUC_low = NA, AUC_high = NA,
                         CITL = AM$CITL, Cal_slope = AM$slope, IPA = AM$IPA))
meta <- list(model_label = "JMbayes2, development half (validated rule)", seed = SEED_MCMC, n_samples = N_MC,
             id_var = "PatientKey", time_var = "week", tfit_var = "Tfit", event_var = "Event",
             horizon = HORIZON, landmarks = LANDMARKS, knots = KNOTS, boundary_knots = BOUND,
             n_dev = nrow(dev$surv), events_dev = sum(dev$surv$Event),
             evtime_rule = "for fitting, each dropout time was drawn once from a uniform distribution on that interval (seed 2026)",
             jmbayes2_version = as.character(utils::packageVersion("JMbayes2")), created = Sys.time())
bundle <- list(fit = jmb, meta = meta, examples = exdat, performance = perf,
               template = data.frame(week = c(0, 1, 2), PANSS = c(95, 90, 88), Hal = 0, Dose = 8))
dp_check_bundle(bundle)
saveRDS(bundle, file.path(DIR_APP, "app_bundle.rds"))
say("wrote 04_app/app_bundle.rds (", round(file.size(file.path(DIR_APP, "app_bundle.rds")) / 2^20, 1), " MB); it holds trial data and stays on this computer")

## ---- 3. predictions for the examples, and the app test ---------------------------------------
TASK <- do.call(rbind, lapply(seq_len(nrow(EX)), function(i) { s <- LANDMARKS[EX$Event[i] == 0 | EX$L[i] >= LANDMARKS]
  data.frame(i = i, s = s) }))
say(nrow(TASK), " example patient-landmarks; each: the app prediction (grid to week 8), the week-8-only call, and 5 further seeds")
work <- function(k) {
  i <- TASK$i[k]; s <- TASK$s[k]; d <- exdat[[i]]; nd <- d[d$week <= s, ]
  t0 <- Sys.time()
  gr <- dp_grid(s, HORIZON)
  ev <- dp_predict_event(jmb, nd, s, gr$times, meta = meta)                # what the app shows (default settings)
  r8 <- dp_risk8(jmb, nd, s, meta = meta)                                  # week-8-only call, seed 2028
  sd_runs <- vapply(SEEDS_SENSITIVITY[1:5], function(sd) dp_risk8(jmb, nd, s, meta = meta, seed = sd)$cif, 0)
  data.frame(Example = EX$Example[i], PatientKey = EX$PatientKey[i], Landmark = s,
             app = ev$cif[nrow(ev)], app_low = ev$cif_low[nrow(ev)], app_upp = ev$cif_upp[nrow(ev)], app_time = ev$time[nrow(ev)],
             week8_call = r8$cif, week8_low = r8$cif_low, week8_upp = r8$cif_upp, sd_MC = stats::sd(c(r8$cif, sd_runs)),
             seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
cl <- makeCluster(4L); on.exit(stopCluster(cl), add = TRUE)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(JMbayes2))))
clusterExport(cl, c("TASK", "EX", "exdat", "jmb", "meta", "HORIZON", "SEEDS_SENSITIVITY", ls(pattern = "^(dp_|DP_|\\.dp_)", all.names = TRUE)))
R <- do.call(rbind, parLapply(cl, seq_len(nrow(TASK)), work))
stopCluster(cl); on.exit()
must(all(abs(R$app_time - HORIZON) < 1e-8), "every app prediction reaches week 8")

## only now the validation-run predictions are read
PV <- readRDS(file.path(DIR_VAL, "predictions_validation.rds"))
key <- function(d, m) paste(d$PatientKey, d$Landmark, m)
for (m in c("Exact ML", "JM", "JMbayes2", "INLAjoint")) {
  w <- PV[PV$Method == m, ]; R[[paste0("val_", gsub(" ", "", m))]] <- w$pred[match(key(R, m), key(w, m))]
}
must(!any(is.na(R$val_JMbayes2)), "every example patient-landmark is in the validation predictions")
## diagnostic: the direct integral at the JMbayes2 posterior means (plug-in), as in 30
PLJ <- readRDS(file.path(DIR_MOD, "plugin_JMbayes2.rds"))
R$direct_plugin_JMbayes2 <- vapply(seq_len(nrow(R)), function(k) { s <- R$Landmark[k]; key0 <- R$PatientKey[k]
  at <- sv[sv$PatientKey == key0, ]; hi <- history_to(lo, key0, s); ex_predict(PLJ$th, at, hi, s, cuts = PLJ$cuts) }, 0)
R$diff <- R$week8_call - R$val_JMbayes2
R$tol <- pmax(3 * sqrt(2) * R$sd_MC, 0.002)
R$pass <- abs(R$diff) <= R$tol
R$grid_vs_week8_call <- R$app - R$week8_call
R$grid_minus_direct <- R$app - R$direct_plugin_JMbayes2; R$week8_call_minus_direct <- R$week8_call - R$direct_plugin_JMbayes2
utils::write.csv(R[, setdiff(names(R), "PatientKey")], file.path(DIR_VAL, "T_app_test_examples.csv"), row.names = FALSE)
say(sprintf("app (week-8-only call) vs validation: largest |difference| %.4f; Monte Carlo SD %.4f to %.4f; grid call minus week-8-only call: %.4f to %.4f",
            max(abs(R$diff)), min(R$sd_MC), max(R$sd_MC), min(R$grid_vs_week8_call), max(R$grid_vs_week8_call)))
say(sprintf("against the direct integral at the posterior means: week-8-only call mean |difference| %.4f, grid call %.4f",
            mean(abs(R$week8_call_minus_direct)), mean(abs(R$grid_minus_direct))))
say(sprintf("seconds per patient-landmark (7 predictions): %.0f to %.0f", min(R$seconds), max(R$seconds)))
must(all(R$pass), "the app reproduces the validated JMbayes2 prediction for every example patient-landmark, within Monte Carlo error")

f3 <- function(x) sprintf("%.3f", x)
TE <- data.frame(Example = R$Example, Landmark = R$Landmark,
                 `JMbayes2, app (95% interval)` = sprintf("%.3f (%.3f, %.3f)", R$week8_call, R$week8_low, R$week8_upp),
                 `JMbayes2, validation run` = f3(R$val_JMbayes2), `Exact ML` = f3(R$val_ExactML), JM = f3(R$val_JM),
                 INLAjoint = f3(R$val_INLAjoint), check.names = FALSE)
write_table(TE, "T_example_predictions", caption = "Predicted risk of dropout by week 8 for the example patients at each landmark at which they were still attending")

## ---- figure: each example patient at each landmark ------------------------------------------
cl <- makeCluster(4L)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(JMbayes2))))
clusterExport(cl, c("TASK", "exdat", "jmb", "meta", "HORIZON", ls(pattern = "^(dp_|DP_|\\.dp_)", all.names = TRUE)))
FG <- parLapply(cl, seq_len(nrow(TASK)), function(k) { i <- TASK$i[k]; s <- TASK$s[k]; d <- exdat[[i]]; nd <- d[d$week <= s, ]
  list(ev = dp_predict_event(jmb, nd, s, dp_grid(s, HORIZON)$times, meta = meta),
       tr = dp_predict_long(jmb, nd, s, M = 1000, meta = meta)) })
stopCluster(cl)
grDevices::png(file.path(DIR_REP, "figures", "F_example_patients.png"), width = 3400, height = 2600, res = 200)
graphics::par(mfrow = c(4, 5), mar = c(3.2, 3.8, 2.2, 3.8), mgp = c(2, 0.6, 0))
for (i in seq_len(nrow(EX))) for (s in LANDMARKS) {
  k <- which(TASK$i == i & TASK$s == s)
  if (!length(k)) { graphics::plot.new(); graphics::text(0.5, 0.5, sprintf("%s: not attending at week %g", EX$Example[i], s), col = "grey40"); next }
  d <- exdat[[i]]; nd <- d[d$week <= s, ]
  rr <- R[R$Example == EX$Example[i] & R$Landmark == s, ]
  dp_plot_dynamic(nd[, c("week", "PANSS")], FG[[k]]$tr$traj, FG[[k]]$ev, s, type = "cumInc", target = HORIZON,
                  main = sprintf("%s, week %g: risk %.0f%%", EX$Example[i], s, 100 * rr$week8_call), cex = 0.8,
                  point = data.frame(time = HORIZON, cif = rr$week8_call, cif_low = rr$week8_low, cif_upp = rr$week8_upp))
  if (EX$Event[i] == 1) graphics::rect(EX$L[i], graphics::par("usr")[3], EX$R[i], graphics::par("usr")[4], col = grDevices::adjustcolor("red", 0.08), border = NA)
}
grDevices::dev.off()
say("wrote F_example_patients.png (rows E1-E4, columns weeks 0-6; shaded: the interval in which the patient dropped out)")
save_session(); say("==== ", SCRIPT, " finished")
