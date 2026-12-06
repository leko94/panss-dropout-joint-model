## ===========================================================================
## review_round3.R - analyses requested in the pre-submission review (Dec 2026).
## Adds to the pipeline; changes none of its scripts. Every number goes to CSV.
##   R1  flexible calibration curves for JMbayes2 by trial and landmark      (M1)
##   R2  Holm-adjusted DeLong p-values, JMbayes2 vs landmark Cox            (M2)
##   R3  arm-by-time and dose-by-time terms in the longitudinal mean (LRT)   (M3)
##   R4  JMbayes2 performance in the Marder active arms (primary set)        (M5)
##   R5  Brier score and IPA after full recalibration, all trials           (moderate 2)
## usage: Rscript review_round3.R <refit_v3 folder> "<Schizophrenia Data Set.sav>" <output folder>
## ===========================================================================
args <- commandArgs(TRUE); REFIT <- args[1]; SAV <- args[2]; OUTD <- args[3]
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
suppressMessages({ library(splines); library(nlme) })
src <- readLines(file.path(REFIT, "scripts", "common.R"))
a <- grep("^\\.place <- function", src); b <- grep("^set.seed\\(SEED\\)", src)
eval(parse(text = src[a:(b - 1)]))                  # auc_ci, auc_paired, citl, cal_fit, ipa, lgt
SEED <- 2026; BOOT <- 2000
wr <- function(x, f) { write.csv(x, file.path(OUTD, f), row.names = FALSE); cat("wrote", f, "\n") }
cat("R", R.version.string, "\n", file = file.path(OUTD, "R0_session.txt"))

pdir <- list.dirs(file.path(REFIT, "preds"), recursive = FALSE); pdir <- pdir[grepl("standard_p2$", pdir)][1]
PD <- do.call(rbind, lapply(list.files(pdir, "\\.rds$", full.names = TRUE), readRDS))
PD$pred <- pmin(pmax(PD$pred, 1e-6), 1 - 1e-6)
JB <- "JMbayes2 (MCMC)"; LC <- "Landmark Cox"; LM <- c(0, 1, 2, 4, 6)

## ---- R1 calibration curves: loess of the outcome on the prediction (span 0.75, degree 2),
## ---- evaluated on a grid inside the 2.5-97.5% range of the predictions
groups <- list(PEUSKENS = function(d) d[d$Trial == "PEUSKENS", ], MARDER_active = function(d) d[d$Trial == "MARDER" & d$Treatment != "PLACEBO", ],
               MARDER_all = function(d) d[d$Trial == "MARDER", ], REMVIG = function(d) d[d$Trial == "REMVIG", ])
cc <- list()
for (g in names(groups)) for (s in LM) {
  q <- groups[[g]](PD[PD$Model == JB & PD$Landmark == s, ])
  fit <- stats::loess(y ~ pred, data = q, span = 0.75, degree = 2)
  gr <- seq(stats::quantile(q$pred, .025), stats::quantile(q$pred, .975), length.out = 50)
  pr <- stats::predict(fit, data.frame(pred = gr), se = TRUE)
  cc[[length(cc) + 1]] <- data.frame(group = g, Landmark = s, n = nrow(q), events = sum(q$y), predicted = gr,
    observed = pmin(pmax(pr$fit, 0), 1), low = pmin(pmax(pr$fit - 1.96 * pr$se.fit, 0), 1),
    high = pmin(pmax(pr$fit + 1.96 * pr$se.fit, 0), 1)) }
CC <- do.call(rbind, cc); wr(CC, "R1_calibration_curves.csv")
## predictions themselves, for the rug of the figure (deciles only: no patient-level data written)
dec <- do.call(rbind, lapply(names(groups), function(g) do.call(rbind, lapply(LM, function(s) {
  q <- groups[[g]](PD[PD$Model == JB & PD$Landmark == s, ]); k <- cut(rank(q$pred, ties.method = "first"), 10, labels = FALSE)
  data.frame(group = g, Landmark = s, decile = 1:10, mean_pred = tapply(q$pred, k, mean), observed = tapply(q$y, k, mean),
             n = as.numeric(table(k))) }))))
wr(dec, "R1_calibration_deciles.csv")
png(file.path(OUTD, "R1_calibration_curves.png"), width = 2400, height = 2000, res = 200, type = "cairo")
par(mfrow = c(4, 5), mar = c(3.4, 3.4, 2.2, 0.6), mgp = c(2.1, 0.6, 0), cex = 0.75)
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
lab <- c(PEUSKENS = "Development", MARDER_active = "Marder active", MARDER_all = "Marder all arms", REMVIG = "H\u00f8yberg")
for (g in names(groups)) for (s in LM) {
  x <- CC[CC$group == g & CC$Landmark == s, ]; d <- dec[dec$group == g & dec$Landmark == s, ]
  lim <- c(0, max(0.2, ceiling(10 * max(x$high, d$observed, x$predicted)) / 10))
  plot(NA, xlim = lim, ylim = lim, xlab = "Predicted risk", ylab = "Observed proportion",
       main = sprintf("%s, week %d", lab[g], s), font.main = 1, cex.main = 1)
  abline(0, 1, col = "grey60", lty = 2)
  polygon(c(x$predicted, rev(x$predicted)), c(x$low, rev(x$high)), col = adjustcolor("#257de0", 0.18), border = NA)
  lines(x$predicted, x$observed, col = "#257de0", lwd = 2)
  points(d$mean_pred, d$observed, pch = 16, cex = 0.7, col = "#1f1f1f")
  mtext(sprintf("n = %d, events = %d", x$n[1], x$events[1]), side = 3, line = 0.1, cex = 0.55, adj = 1) }
dev.off(); cat("wrote R1_calibration_curves.png\n")

## ---- R2 Holm-adjusted p-values for the family of JMbayes2 vs landmark Cox comparisons
T12 <- read.csv(file.path(REFIT, "tables", "T12_paired_AUC.csv"))
f <- T12[(T12$ModelA == JB & T12$ModelB == LC) | (T12$ModelA == LC & T12$ModelB == JB), ]
sgn <- ifelse(f$ModelA == JB, 1, -1)
fam <- data.frame(set = paste0(f$Trial, "_all"), Landmark = f$Landmark, AUC_JMbayes2_minus_LandmarkCox = sgn * f$AUC_difference,
                  CI_low = ifelse(sgn > 0, f$CI_low, -f$CI_high), CI_high = ifelse(sgn > 0, f$CI_high, -f$CI_low), p = f$p_value)
for (s in LM) { q <- PD[PD$Trial == "MARDER" & PD$Treatment != "PLACEBO" & PD$Landmark == s, ]
  A <- q[q$Model == JB, ]; B <- q[q$Model == LC, ]; B <- B[match(A$PatientID, B$PatientID), ]
  r <- auc_paired(A$pred, B$pred, A$y)
  fam <- rbind(fam, data.frame(set = "MARDER_active", Landmark = s, AUC_JMbayes2_minus_LandmarkCox = r[1], CI_low = r[2], CI_high = r[3], p = r[4])) }
fam$p_holm <- stats::p.adjust(fam$p, "holm"); fam$p_bonferroni <- stats::p.adjust(fam$p, "bonferroni")
fam$week0_excluded_p_holm <- NA
k <- fam$Landmark > 0; fam$week0_excluded_p_holm[k] <- stats::p.adjust(fam$p[k], "holm")
wr(fam, "R2_holm_JMbayes2_vs_landmarkCox.csv")

## ---- R3 does the trajectory shape differ by arm? development trial, ML fits, same random effects
D <- readRDS(file.path(REFIT, "fits", "data_mid_train_mean.rds"))$PEUSKENS$long
D$PatientID <- factor(as.character(D$PatientID))
ctl <- lmeControl(maxIter = 200, msMaxIter = 200, niterEM = 50, opt = "optim")
rnd <- ~ ns1 + ns2 + ns3 | PatientID
m0 <- lme(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, random = rnd, data = D, method = "ML", control = ctl)
m1 <- lme(PANSS ~ (ns1 + ns2 + ns3) * Hal + Dose, random = rnd, data = D, method = "ML", control = ctl)
m2 <- lme(PANSS ~ (ns1 + ns2 + ns3) * (Hal + Dose), random = rnd, data = D, method = "ML", control = ctl)
lr <- function(a, b, lab) { L <- 2 * (logLik(b) - logLik(a)); df <- attr(logLik(b), "df") - attr(logLik(a), "df")
  data.frame(comparison = lab, logLik_null = as.numeric(logLik(a)), logLik_alt = as.numeric(logLik(b)), LR = as.numeric(L), df = df,
             p = stats::pchisq(as.numeric(L), df, lower.tail = FALSE), AIC_null = AIC(a), AIC_alt = AIC(b), BIC_null = BIC(a), BIC_alt = BIC(b)) }
R3 <- rbind(lr(m0, m1, "haloperidol x spline (common shape vs arm-specific shape)"),
            lr(m0, m2, "haloperidol x spline + dose x spline"), lr(m1, m2, "dose x spline, given haloperidol x spline"))
wr(R3, "R3_shape_by_arm_LRT.csv")
## size of the difference: fitted mean change from baseline at each visit, haloperidol 10 mg vs risperidone 8 mg
nd <- expand.grid(week = c(0, 1, 2, 4, 6, 8), arm = c("haloperidol 10 mg", "risperidone 8 mg"))
B3 <- ns(nd$week, knots = c(1, 4), Boundary.knots = c(0, 8)); nd$ns1 <- B3[, 1]; nd$ns2 <- B3[, 2]; nd$ns3 <- B3[, 3]
nd$Hal <- as.numeric(nd$arm == "haloperidol 10 mg"); nd$Dose <- ifelse(nd$Hal == 1, 10, 8)
nd$common_shape <- predict(m0, nd, level = 0); nd$arm_shape <- predict(m1, nd, level = 0)
wr(nd[, c("arm", "week", "common_shape", "arm_shape")], "R3_fitted_means_by_arm.csv")

## ---- R4 / R5: JMbayes2 performance by set, with bootstrap IPA and cross-validated recalibration
perf <- function(q, set, s) {
  set.seed(SEED + s); a <- auc_ci(q$pred, q$y); cf <- cal_fit(q$pred, q$y); ci <- citl(q$pred, q$y)
  bs <- replicate(BOOT, { k <- sample(nrow(q), nrow(q), TRUE); if (length(unique(q$y[k])) < 2) NA_real_ else ipa(q$pred[k], q$y[k]) })
  ok <- nrow(q) >= 40 && sum(q$y) >= 10 && sum(1 - q$y) >= 10
  cv <- function(full) { fold <- sample(rep(1:10, length.out = nrow(q))); pn <- numeric(nrow(q))
    for (k in 1:10) { tr <- fold != k
      m <- if (full) stats::glm(q$y[tr] ~ lgt(q$pred[tr]), family = stats::binomial)
           else stats::glm(q$y[tr] ~ 1, family = stats::binomial, offset = lgt(q$pred[tr]))
      pn[!tr] <- if (full) stats::plogis(coef(m)[1] + coef(m)[2] * lgt(q$pred[!tr])) else stats::plogis(coef(m)[1] + lgt(q$pred[!tr])) }
    pn }
  data.frame(set = set, Landmark = s, n = nrow(q), events = sum(q$y), observed = mean(q$y), mean_predicted = mean(q$pred),
    AUC = a[1], AUC_low = a[2], AUC_high = a[3], CITL = ci[1], CITL_low = ci[2], CITL_high = ci[3],
    Cal_slope = cf[4], Cal_slope_low = cf[5], Cal_slope_high = cf[6], Brier = mean((q$pred - q$y)^2),
    Brier_null = mean((mean(q$y) - q$y)^2), IPA = ipa(q$pred, q$y),
    IPA_low = stats::quantile(bs, .025, na.rm = TRUE, names = FALSE), IPA_high = stats::quantile(bs, .975, na.rm = TRUE, names = FALSE),
    IPA_intercept_updated = if (ok) ipa(suppressWarnings(cv(FALSE)), q$y) else NA,
    IPA_fully_recalibrated = if (ok) ipa(suppressWarnings(cv(TRUE)), q$y) else NA)
}
sets <- list(PEUSKENS = function(d) d[d$Trial == "PEUSKENS", ], MARDER_active = function(d) d[d$Trial == "MARDER" & d$Treatment != "PLACEBO", ],
             MARDER_all = function(d) d[d$Trial == "MARDER", ], MARDER_placebo = function(d) d[d$Trial == "MARDER" & d$Treatment == "PLACEBO", ],
             REMVIG = function(d) d[d$Trial == "REMVIG", ])
R4 <- do.call(rbind, lapply(names(sets), function(g) do.call(rbind, lapply(LM, function(s) perf(sets[[g]](PD[PD$Model == JB & PD$Landmark == s, ]), g, s)))))
wr(R4, "R4_R5_JMbayes2_performance_by_set.csv")

## ---- old vs new: the original pipeline numbers for the same quantities, side by side
T08 <- read.csv(file.path(REFIT, "tables", "T08_validation_by_landmark.csv")); T11 <- read.csv(file.path(REFIT, "tables", "T11_recalibration.csv"))
old <- merge(T08[T08$Model == JB, c("Trial", "Landmark", "AUC", "CITL", "Cal_slope", "Brier", "IPA")],
             T11[T11$Model == JB, c("Trial", "Landmark", "IPA_intercept_updated", "IPA_fully_recalibrated")], all.x = TRUE)
new <- R4[R4$set %in% c("PEUSKENS", "MARDER_all", "REMVIG"), ]; new$Trial <- sub("_all", "", new$set)
sbs <- merge(old, new[, c("Trial", "Landmark", "AUC", "CITL", "Cal_slope", "Brier", "IPA", "IPA_intercept_updated", "IPA_fully_recalibrated")],
             by = c("Trial", "Landmark"), suffixes = c("_original", "_rerun"))
wr(sbs, "R9_old_vs_new_side_by_side.csv")
