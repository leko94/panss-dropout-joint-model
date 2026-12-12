## ===========================================================================
## 25_compare.R  -  after the four fits: Table 3 (associations), Table S5 (all
## parameters), baseline plots and risk paths (spike/jump checks), diagnostics.
## DEVELOPMENT half only.
## ===========================================================================
SCRIPT <- "25_compare"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "10_exact_core.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JM); library(JMbayes2) })
say("==== ", SCRIPT, " started")
d <- read_dev(); sv <- d$surv; lo <- d$long
FIG <- file.path(DIR_REP, "figures")
METHODS <- c(exactML = "Exact ML", JM = "JM", JMbayes2 = "JMbayes2", INLAjoint = "INLAjoint")
cols <- c("black", "#1f77b4", "#d62728", "#2ca02c")
have <- function(m) file.exists(file.path(DIR_MOD, paste0("assoc_", m, ".csv")))

## ---- Table 3 ---------------------------------------------------------------------------
A <- do.call(rbind, lapply(names(METHODS)[vapply(names(METHODS), have, TRUE)],
                           function(m) utils::read.csv(file.path(DIR_MOD, paste0("assoc_", m, ".csv")))))
ci <- function(e, l, h) sprintf("%.3f (%.3f, %.3f)", e, l, h)
T3 <- data.frame(Method = A$Method,
                 `HR per 10 points of current PANSS` = ci(A$HR_per10_PANSS, A$HR10_low, A$HR10_high),
                 `HR per 1 point/week of current slope` = ci(A$HR_slope, A$HRs_low, A$HRs_high),
                 `HR haloperidol vs risperidone` = ci(A$HR_haloperidol, A$HRh_low, A$HRh_high),
                 `HR per mg randomised dose` = ci(A$HR_dose, A$HRd_low, A$HRd_high), check.names = FALSE)
print(T3, row.names = FALSE)
write_table(T3, "T3_associations", caption = "Table 3. Hazard ratios for dropout, four estimation routes, development half")
utils::write.csv(A, file.path(DIR_REP, "tables", "T3_associations_numeric.csv"), row.names = FALSE)
old <- c(per10 = "1.218-1.229 (full trial, midpoint/interval, old analysis)", slope = "1.147-1.180")
say("old analysis: per 10 points ", old[1], "; per point per week ", old[2])

grDevices::png(file.path(FIG, "F_forest_associations.png"), width = 2200, height = 1100, res = 200)
op <- graphics::par(mfrow = c(1, 2), mar = c(4, 12, 2, 1))
for (w in list(c("HR_per10_PANSS", "HR10_low", "HR10_high", "per 10 points of current PANSS", "1.218-1.229"),
               c("HR_slope", "HRs_low", "HRs_high", "per 1 point/week of current slope", "1.147-1.180"))) {
  y <- rev(seq_len(nrow(A)))
  graphics::plot(A[[w[1]]], y, xlim = range(c(1, A[[w[2]]], A[[w[3]]])), yaxt = "n", pch = 19, ylab = "",
                 xlab = paste("Hazard ratio", w[4]), main = "")
  graphics::segments(A[[w[2]]], y, A[[w[3]]], y); graphics::axis(2, y, A$Method, las = 1, cex.axis = 0.8)
  graphics::abline(v = 1, lty = 3)
  r <- as.numeric(strsplit(w[5], "-")[[1]]); graphics::rect(r[1], 0, r[2], nrow(A) + 1, col = grDevices::adjustcolor("grey", 0.3), border = NA)
  graphics::mtext("grey band: range in the old full-trial analysis", 3, cex = 0.7)
}
graphics::par(op); grDevices::dev.off()

## ---- Table S5: every parameter -------------------------------------------------------
cs <- if (file.exists(file.path(DIR_MOD, "JMbayes2_chain_stats.csv"))) utils::read.csv(file.path(DIR_MOD, "JMbayes2_chain_stats.csv")) else NULL
S5 <- rbind(
  if (file.exists(f <- file.path(DIR_MOD, "params_exactML.csv"))) utils::read.csv(f),
  if (file.exists(f <- file.path(DIR_MOD, "params_JM.csv"))) utils::read.csv(f),
  if (!is.null(cs)) data.frame(Method = "JMbayes2", Parameter = cs$parameter, Estimate = cs$mean, SE = cs$sd,
                               Lower = cs$q025, Upper = cs$q975),
  if (file.exists(f <- file.path(DIR_MOD, "params_INLAjoint.csv"))) utils::read.csv(f))
S5[, 3:6] <- lapply(S5[, 3:6], function(x) signif(x, 5))
write_table(S5, "TS5_all_parameters", caption = "Table S5. All parameters, four estimation routes, development half")

## ---- plug-in parameters (JMbayes2: posterior means, centring undone) -------------------------
plug <- list()
for (m in c("exactML", "JM", "INLAjoint")) { f <- file.path(DIR_MOD, paste0("plugin_", m, ".rds")); if (file.exists(f)) plug[[m]] <- readRDS(f) }
jf <- rev(sort(list.files(DIR_MOD, "^JMbayes2_iter[0-9]+\\.rds$", full.names = TRUE)))
jf <- jf[order(-as.numeric(gsub("\\D", "", basename(jf))))]
ptr <- file.path(DIR_MOD, "JMbayes2_final_fit.txt")
if (file.exists(ptr)) jf <- file.path(DIR_MOD, readLines(ptr)[1])
jfit <- if (length(jf)) readRDS(jf[1]) else NULL
if (!is.null(jfit)) {
  M <- jfit$statistics$Mean
  b <- unname(M$betas1); gm <- unname(M$gammas); al <- unname(M$alphas); bs <- unname(M$bs_gammas)
  ## D from the element NAMES of its chain block (not by position)
  dn <- cs[cs$block == "D", ]; dx <- sub("^D: ", "", dn$parameter); ij <- regmatches(dx, gregexpr("[0-9]+", dx))
  Dm <- matrix(NA_real_, 4, 4)
  for (r in seq_len(nrow(dn))) { i <- as.integer(ij[[r]][1]); j <- as.integer(ij[[r]][2]); Dm[i, j] <- Dm[j, i] <- dn$mean[r] }
  must(!any(is.na(Dm)), "JMbayes2 D rebuilt from its named elements")
  ## JMbayes2 0.6-0 keeps bs_gammas on an internally centred scale and does not store the
  ## centring constants in the fit, so the level of its log baseline on the raw scale is
  ## found below by matching its own predict() (one constant for all patients and times).
  shift <- 0
  plug$JMbayes2 <- list(th = list(beta = b[1:4], bcov = b[5:6], sigma = unname(M$sigmas), D = Dm, gam = gm,
                                  a1 = al[1], a2 = al[2], lh0 = bs[1:5] - shift),
                        cuts = c(0, 1, 2, 4, 6), method = "JMbayes2 (posterior means)")
  saveRDS(plug$JMbayes2, file.path(DIR_MOD, "plugin_JMbayes2.rds"))
}

## ---- risk paths of four development patients (fixed rule, landmark week 2) -------------------
s <- 2
cand <- sv[(sv$Event == 1 & sv$L >= 4) | sv$Event == 0, ]
pick <- c(head(cand$PatientKey[cand$Event == 1], 2), head(cand$PatientKey[cand$Event == 0], 2))
grid_t <- seq(s + 0.1, HORIZON, by = 0.1)
RP <- list(); OWN <- list()
if (!is.null(jfit)) for (pk in pick) {
  si <- sv[sv$PatientKey == pk, ]; hi <- lo[lo$PatientKey == pk & lo$week <= s, ]
  nd <- data.frame(PatientKey = factor(pk), week = hi$week, PANSS = hi$PANSS, Hal = si$Hal, Dose = si$Dose, Tfit = s, Event = 0)
  r <- try(predict(jfit, newdata = nd, process = "event", times = grid_t, n_samples = 500L, seed = SEED_MCMC), silent = TRUE)
  if (inherits(r, "try-error")) { say("  JMbayes2 predict() failed for ", pk, ": ", conditionMessage(attr(r, "condition"))); next }
  pr <- data.frame(t = as.numeric(r$times), risk = as.numeric(r$pred)); pr <- pr[pr$t > s + 1e-9, ]
  OWN[[pk]] <- pr
  RP[[length(RP) + 1]] <- data.frame(PatientKey = pk, Method = "JMbayes2", kind = "own predict()", t = pr$t, risk = pr$risk)
}
if (!is.null(jfit) && length(OWN)) {
  tt_fit <- c(3, 4, 5, 6, 7, 8)
  sse <- function(c0) { th <- plug$JMbayes2$th; th$lh0 <- th$lh0 - c0
    sum(vapply(names(OWN), function(pk) { si <- sv[sv$PatientKey == pk, ]; hi <- lo[lo$PatientKey == pk & lo$week <= s, ]
      o <- OWN[[pk]]; tgt <- stats::approx(o$t, o$risk, tt_fit)$y
      sum((vapply(tt_fit, function(t) ex_predict(th, si, hi, s, horizon = t, cuts = plug$JMbayes2$cuts), 0) - tgt)^2) }, 0)) }
  opt <- stats::optimize(sse, c(-6, 6)); shift <- opt$minimum
  plug$JMbayes2$th$lh0 <- plug$JMbayes2$th$lh0 - shift; plug$JMbayes2$shift <- shift
  saveRDS(plug$JMbayes2, file.path(DIR_MOD, "plugin_JMbayes2.rds"))
  say(sprintf("JMbayes2: level of the log baseline found by matching predict(): shift %.4f, RMS difference %.4f",
              shift, sqrt(opt$objective / (length(OWN) * length(tt_fit)))))
}
for (pk in pick) {
  si <- sv[sv$PatientKey == pk, ]; hi <- lo[lo$PatientKey == pk & lo$week <= s, ]
  for (m in names(plug)) RP[[length(RP) + 1]] <- data.frame(PatientKey = pk, Method = METHODS[[m]], kind = "plug-in",
    t = grid_t, risk = vapply(grid_t, function(t) ex_predict(plug[[m]]$th, si, hi, s, horizon = t, cuts = plug[[m]]$cuts), 0))
}
RP <- do.call(rbind, RP)
utils::write.csv(RP, file.path(DIR_MOD, "risk_paths_dev.csv"), row.names = FALSE)
jump <- stats::aggregate(risk ~ PatientKey + Method + kind, RP, function(r) max(diff(r)))
names(jump)[4] <- "largest_step_per_0.1wk"
write_table(jump, "T_risk_path_jumps", caption = "Largest increase of the predicted risk over 0.1 week (landmark week 2)")
report(all(jump$largest_step_per_0.1wk < 0.05), "no predicted risk path jumps by 0.05 or more within 0.1 week")
## JMbayes2: plug-in at posterior means against its own predict() at week 8 (a first look; stage 3 checks 30+)
if (!is.null(jfit)) {
  a <- RP[RP$Method == "JMbayes2" & abs(RP$t - HORIZON) < 1e-6, ]
  cmpJ <- stats::reshape(a[, c("PatientKey", "kind", "risk")], idvar = "PatientKey", timevar = "kind", direction = "wide")
  if (ncol(cmpJ) == 3) { names(cmpJ) <- c("PatientKey", "plugin", "own_predict"); print(cmpJ)
    report(max(abs(cmpJ$plugin - cmpJ$own_predict)) < 0.03, "JMbayes2 plug-in (level matched once) agrees with its own predict() within 0.03 at week 8 for every patient") }
}
grDevices::png(file.path(FIG, "F_risk_paths.png"), width = 2400, height = 1600, res = 200)
graphics::par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for (pk in pick) { z <- RP[RP$PatientKey == pk, ]
  graphics::plot(NA, xlim = c(s, 8), ylim = c(0, max(z$risk, 0.05)), xlab = "Week", ylab = "P(dropout by t | attending at week 2)",
                 main = paste("Development patient", match(pk, pick), if (sv$Event[sv$PatientKey == pk] == 1) "(dropout)" else "(completer)"))
  for (j in seq_along(plug)) { w <- z[z$Method == METHODS[[names(plug)[j]]] & z$kind == "plug-in", ]
    graphics::lines(w$t, w$risk, col = cols[j], lwd = 2) }
  jc <- cols[match("JMbayes2", names(plug))]; if (is.na(jc)) jc <- "orange"
  w <- z[z$kind == "own predict()", ]; if (nrow(w)) graphics::lines(w$t, w$risk, col = jc, lty = 2, lwd = 2)
  graphics::legend("topleft", c(METHODS[names(plug)], "JMbayes2 own predict()"), col = c(cols[seq_along(plug)], jc),
                   lty = c(rep(1, length(plug)), 2), lwd = 2, bty = "n", cex = 0.7) }
grDevices::dev.off()

## ---- baseline pieces ---------------------------------------------------------------------
BL <- do.call(rbind, lapply(names(plug), function(m) data.frame(Method = METHODS[[m]],
  piece = c("0-1", "1-2", "2-4", "4-6", "6-8"), log_h0 = plug[[m]]$th$lh0)))
BL$ratio_to_previous <- ave(BL$log_h0, BL$Method, FUN = function(x) c(NA, exp(abs(diff(x)))))
write_table(BL, "T_baseline_pieces", caption = "Baseline log hazard on the five visit intervals, raw PANSS scale")
grDevices::png(file.path(FIG, "F_baselines.png"), width = 1800, height = 1100, res = 200)
graphics::plot(NA, xlim = c(0, 8), ylim = range(BL$log_h0) + c(-0.5, 0.5), xlab = "Week", ylab = "log baseline hazard (raw PANSS scale)")
for (j in seq_along(plug)) { x <- c(0, 1, 2, 4, 6, 8); y <- plug[[j]]$th$lh0
  graphics::segments(x[-6], y, x[-1], y, col = cols[j], lwd = 2) }
graphics::legend("bottomright", METHODS[names(plug)], col = cols[seq_along(plug)], lwd = 2, bty = "n")
grDevices::dev.off()
spike <- any(BL$ratio_to_previous > 20, na.rm = TRUE)
report(!spike, "no baseline has a ratio above 20 between adjacent pieces")

## ---- diagnostics (JM fit, GHk 5) -----------------------------------------------------------
jm5 <- readRDS(file.path(DIR_MOD, paste0("JM_GHk", max(JM_GHK), ".rds")))
rs <- residuals(jm5, process = "Longitudinal", type = "Subject"); fs <- fitted(jm5, process = "Longitudinal", type = "Subject")
dat <- lo[order(match(lo$PatientKey, sv$PatientKey), lo$week), ]     # the order used in 22_JM.R
must(length(rs) == nrow(dat), "JM residuals line up with the development visits")
wk <- dat$week; re <- ranef(jm5)
grDevices::png(file.path(FIG, "S1_residual_diagnostics.png"), width = 2400, height = 1600, res = 200)
graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
graphics::plot(fs, rs, pch = 16, cex = 0.4, col = grDevices::adjustcolor(1, 0.4), xlab = "Fitted (subject)", ylab = "Residual (subject)", main = "Residuals vs fitted"); graphics::abline(h = 0, col = 2)
stats::qqnorm(rs / stats::sd(rs), pch = 16, cex = 0.4, main = "Normal QQ: subject residuals"); stats::qqline(rs / stats::sd(rs), col = 2)
graphics::boxplot(rs ~ wk, xlab = "Week", ylab = "Residual (subject)", main = "Residuals by visit"); graphics::abline(h = 0, col = 2)
graphics::plot(fs, dat$PANSS, pch = 16, cex = 0.4, col = grDevices::adjustcolor(1, 0.4), xlab = "Fitted (subject)", ylab = "Observed PANSS", main = "Observed vs fitted"); graphics::abline(0, 1, col = 2)
for (k in 1:2) { stats::qqnorm(re[, k], pch = 16, cex = 0.5, main = paste("Normal QQ: random effect", colnames(re)[k])); stats::qqline(re[, k], col = 2) }
grDevices::dev.off()
grDevices::png(file.path(FIG, "S2_random_effects_qq.png"), width = 2400, height = 700, res = 200)
graphics::par(mfrow = c(1, 4), mar = c(4, 4, 2, 1))
for (k in 1:4) { stats::qqnorm(re[, k], pch = 16, cex = 0.5, main = colnames(re)[k]); stats::qqline(re[, k], col = 2) }
grDevices::dev.off()
kurt <- function(x) mean((x - mean(x))^4) / stats::var(x)^2
DG <- data.frame(Quantity = c("subject residual SD", "kurtosis of subject residuals (normal = 3)",
                              "share of |standardised residual| > 3 (normal: 0.27%)"),
                 Value = c(round(stats::sd(rs), 3), round(kurt(rs), 2), sprintf("%.2f%%", 100 * mean(abs(rs / stats::sd(rs)) > 3))))
write_table(DG, "T_residual_summary", caption = "Residual summary (JM fit, development half)")

## population curve with the observed visit means
cf <- jm5$coefficients$betas; tt <- seq(0, 8, by = 0.05)
## averaged over the development patients' covariates (the model is linear in them)
pc <- as.numeric(cbind(1, ns(tt, knots = c(1, 4), Boundary.knots = c(0, 8))) %*% cf[1:4] + cf["Hal"] * mean(sv$Hal) + cf["Dose"] * mean(sv$Dose))
om <- stats::aggregate(PANSS ~ week, lo, mean); on <- stats::aggregate(PANSS ~ week, lo, length)
grDevices::png(file.path(FIG, "F_trajectory_population.png"), width = 1800, height = 1200, res = 200)
graphics::plot(tt, pc, type = "l", lwd = 2, ylim = range(c(pc, om$PANSS)) + c(-3, 3), xlab = "Week", ylab = "PANSS",
               main = "Fitted population curve (average covariates) and observed visit means")
graphics::points(om$week, om$PANSS, pch = 19, col = 2); graphics::text(om$week, om$PANSS, on$PANSS, pos = 3, cex = 0.7, col = 2)
graphics::legend("topright", c("fitted mean (JM, GHk 5)", "observed mean of attenders (n above)"), lwd = c(2, NA), pch = c(NA, 19), col = c(1, 2), bty = "n")
grDevices::dev.off()
utils::write.csv(data.frame(week = om$week, observed_mean = om$PANSS, n = on$PANSS,
                            fitted = as.numeric(cbind(1, ns(om$week, knots = c(1, 4), Boundary.knots = c(0, 8))) %*% cf[1:4] + cf["Hal"] * mean(sv$Hal) + cf["Dose"] * mean(sv$Dose))),
                 file.path(DIR_REP, "tables", "T_observed_vs_fitted_means.csv"), row.names = FALSE)
say("==== ", SCRIPT, " finished")
