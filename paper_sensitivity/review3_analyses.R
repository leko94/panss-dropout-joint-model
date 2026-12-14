## Analyses added for the third review (pre-submission check for BMC Med Res Methodol).
## Original scripts are untouched; every number below is written to a CSV in the output folder.
##  R1  flexible calibration curves of the JMbayes2 predictions, by trial and landmark (M1)
##  R2  Holm-adjusted p-values for the JMbayes2 vs landmark Cox DeLong comparisons (M2)
##  R3  likelihood-ratio tests of arm-by-time (spline) interactions in the development trial (M3)
##  R4  validation of JMbayes2 in the Marder ACTIVE arms, same metrics as Table 5 (M5)
##  R5  Brier score and IPA transported / intercept-updated / fully recalibrated (moderate point 2)
## usage: Rscript review3_analyses.R <refit_v3 folder> <output folder>
args <- commandArgs(TRUE); REFIT <- args[1]; OUTD <- args[2]
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
suppressMessages({ library(splines); library(nlme) })
src <- readLines(file.path(REFIT, "scripts", "common.R"))
a <- grep("^\\.place <- function", src); b <- grep("^set.seed\\(SEED\\)", src); eval(parse(text = src[a:(b - 1)]))
SEED <- 2026; BOOT <- 2000
wcsv <- function(x, f) write.csv(x, file.path(OUTD, f), row.names = FALSE)
pdir <- list.dirs(file.path(REFIT, "preds"), recursive = FALSE); pdir <- pdir[grepl("standard_p2$", pdir)][1]
PD <- do.call(rbind, lapply(list.files(pdir, "\\.rds$", full.names = TRUE), readRDS))
PD$pred <- pmin(pmax(PD$pred, 1e-6), 1 - 1e-6)
J <- PD[PD$Model == "JMbayes2 (MCMC)", ]
## validation sets: Marder active arms are the primary external set (decided after the first results)
sets <- list(PEUSKENS = J$Trial == "PEUSKENS", MARDER_active = J$Trial == "MARDER" & J$Treatment != "PLACEBO",
             MARDER_all = J$Trial == "MARDER", HOYBERG = J$Trial == "REMVIG")

## ---------------------------------------------------------------- R4, R5 ---
cvrec <- function(q, full) { set.seed(SEED); fold <- sample(rep(1:10, length.out = nrow(q))); pn <- numeric(nrow(q))
  for (k in 1:10) { tr <- fold != k
    m <- if (full) glm(q$y[tr] ~ lgt(q$pred[tr]), family = binomial) else glm(q$y[tr] ~ 1, family = binomial, offset = lgt(q$pred[tr]))
    pn[!tr] <- if (full) plogis(coef(m)[1] + coef(m)[2] * lgt(q$pred[!tr])) else plogis(coef(m)[1] + lgt(q$pred[!tr])) }
  pn }
rows <- list()
for (nm in names(sets)) for (s in c(0, 1, 2, 4, 6)) {
  q <- J[sets[[nm]] & J$Landmark == s, ]
  ac <- auc_ci(q$pred, q$y); ci <- citl(q$pred, q$y); cf <- cal_fit(q$pred, q$y)
  set.seed(SEED); bs <- replicate(BOOT, { k <- sample(nrow(q), nrow(q), TRUE); if (length(unique(q$y[k])) < 2) NA else ipa(q$pred[k], q$y[k]) })
  ok <- sum(q$y) >= 10 && sum(1 - q$y) >= 10
  rows[[length(rows) + 1]] <- data.frame(Set = nm, Landmark = s, n = nrow(q), events = sum(q$y), observed = mean(q$y),
    mean_predicted = mean(q$pred), AUC = ac[1], AUC_low = ac[2], AUC_high = ac[3], CITL = ci[1], CITL_low = ci[2], CITL_high = ci[3],
    Cal_slope = cf[4], Cal_slope_low = cf[5], Cal_slope_high = cf[6], Brier = mean((q$pred - q$y)^2),
    Brier_null = mean((mean(q$y) - q$y)^2), IPA = ipa(q$pred, q$y),
    IPA_low = quantile(bs, .025, na.rm = TRUE), IPA_high = quantile(bs, .975, na.rm = TRUE),
    IPA_intercept_updated = if (ok) ipa(suppressWarnings(cvrec(q, FALSE)), q$y) else NA,
    IPA_fully_recalibrated = if (ok) ipa(suppressWarnings(cvrec(q, TRUE)), q$y) else NA)
}
V <- do.call(rbind, rows); rownames(V) <- NULL; wcsv(V, "R4_R5_validation_JMbayes2_by_set.csv")

## -------------------------------------------------------------------- R2 ---
LC <- PD[PD$Model == "Landmark Cox", ]
pr <- list()
for (nm in names(sets)) for (s in c(0, 1, 2, 4, 6)) {
  A <- J[sets[[nm]] & J$Landmark == s, ]; B <- LC[match(paste(A$Trial, A$PatientID, s), paste(LC$Trial, LC$PatientID, LC$Landmark)), ]
  r <- auc_paired(A$pred, B$pred, A$y)
  pr[[length(pr) + 1]] <- data.frame(Set = nm, Landmark = s, n = nrow(A), AUC_JMbayes2 = auc_fun(A$pred, A$y),
    AUC_landmarkCox = auc_fun(B$pred, B$y), difference = r[1], low = r[2], high = r[3], p = r[4]) }
P2 <- do.call(rbind, pr); rownames(P2) <- NULL
## family 1 (reported): the 15 trial-by-landmark tests of the original comparison (Peuskens, Marder all, Hoyberg)
f1 <- P2$Set %in% c("PEUSKENS", "MARDER_all", "HOYBERG"); P2$p_holm_15 <- NA; P2$p_holm_15[f1] <- p.adjust(P2$p[f1], "holm")
## family 2: the same with the active-arm repeats (20 tests)
f2 <- P2$Set %in% c("PEUSKENS", "MARDER_all", "HOYBERG", "MARDER_active"); P2$p_holm_20 <- NA; P2$p_holm_20[f2] <- p.adjust(P2$p[f2], "holm")
wcsv(P2, "R2_paired_AUC_JMbayes2_vs_landmarkCox_holm.csv")

## -------------------------------------------------------------------- R3 ---
d <- readRDS(file.path(REFIT, "fits", "data_mid_train_mean.rds"))$PEUSKENS$long
ctl <- lmeControl(opt = "optim", msMaxIter = 400, maxIter = 400)
fit <- function(f) { m <- lme(f, random = ~ ns1 + ns2 + ns3 | PatientID, data = d, method = "ML", control = ctl); m$call$fixed <- f; m }
m0 <- fit(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose)
m1 <- fit(PANSS ~ (ns1 + ns2 + ns3) * Hal + Dose)
m2 <- fit(PANSS ~ (ns1 + ns2 + ns3) * (Hal + Dose))
lr <- function(a, b, lab) { st <- 2 * (as.numeric(logLik(b)) - as.numeric(logLik(a))); df <- attr(logLik(b), "df") - attr(logLik(a), "df")
  data.frame(comparison = lab, logLik_null = as.numeric(logLik(a)), logLik_alt = as.numeric(logLik(b)), LR = st, df = df,
             p = pchisq(st, df, lower.tail = FALSE), AIC_null = AIC(a), AIC_alt = AIC(b), BIC_null = BIC(a), BIC_alt = BIC(b)) }
R3 <- rbind(lr(m0, m1, "haloperidol x spline (common shape vs arm-specific shape)"),
            lr(m1, m2, "dose x spline, given haloperidol x spline"),
            lr(m0, m2, "haloperidol x spline and dose x spline together"))
wcsv(R3, "R3_arm_by_time_LRT.csv")
fx <- summary(m2)$tTable; wcsv(data.frame(term = rownames(fx), fx, row.names = NULL), "R3_interaction_model_fixed_effects.csv")
## fitted mean curves by arm from the interaction model (risperidone 1/8/16 mg, haloperidol 10 mg) at the visits
nd <- expand.grid(week = c(0, 1, 2, 4, 6, 8), arm = c("RIS 1", "RIS 8", "RIS 16", "HAL 10"))
nd$Hal <- as.numeric(nd$arm == "HAL 10"); nd$Dose <- c(1, 8, 16, 10)[match(nd$arm, c("RIS 1", "RIS 8", "RIS 16", "HAL 10"))]
B <- ns(nd$week, knots = c(1, 4), Boundary.knots = c(0, 8)); nd$ns1 <- B[, 1]; nd$ns2 <- B[, 2]; nd$ns3 <- B[, 3]
nd$common_shape <- predict(m0, nd, level = 0); nd$arm_specific <- predict(m2, nd, level = 0)
wcsv(nd[, c("arm", "week", "common_shape", "arm_specific")], "R3_mean_curves_by_arm.csv")

## -------------------------------------------------------------------- R1 ---
lab <- c(PEUSKENS = "Peuskens", MARDER_active = "Marder active", MARDER_all = "Marder all arms", HOYBERG = "H\u00f8yberg")
cal_rows <- list()
png(file.path(OUTD, "R1_calibration_curves.png"), width = 2600, height = 2400, res = 220, type = "cairo")
par(mfrow = c(4, 4), mar = c(3.2, 3.2, 2.2, 0.6), mgp = c(2, 0.6, 0), cex.main = 0.85, cex.lab = 0.85, cex.axis = 0.75)
for (nm in names(sets)) for (s in c(1, 2, 4, 6)) {
  q <- J[sets[[nm]] & J$Landmark == s, ]; lim <- c(0, 0.8)
  plot(NA, xlim = lim, ylim = lim, xlab = "Predicted risk", ylab = "Observed proportion",
       main = sprintf("%s, week %d (n=%d, %d left)", lab[nm], s, nrow(q), sum(q$y)))
  abline(0, 1, col = "grey55", lty = 2); grid(col = "grey92")
  lo <- try(loess(y ~ pred, data = q, span = 0.75, degree = 1), silent = TRUE)
  if (!inherits(lo, "try-error")) { xs <- seq(quantile(q$pred, .02), quantile(q$pred, .98), length.out = 60)
    pp <- predict(lo, data.frame(pred = xs), se = TRUE); okp <- is.finite(pp$fit)
    polygon(c(xs[okp], rev(xs[okp])), c(pmin(1, pmax(0, pp$fit + 1.96 * pp$se.fit))[okp], rev(pmin(1, pmax(0, pp$fit - 1.96 * pp$se.fit))[okp])),
            col = adjustcolor("#257de0", 0.18), border = NA)
    lines(xs[okp], pmin(1, pmax(0, pp$fit[okp])), col = "#257de0", lwd = 2)
    cal_rows[[length(cal_rows) + 1]] <- data.frame(Set = nm, Landmark = s, pred = xs, observed_smoothed = pp$fit, se = pp$se.fit) }
  g <- cut(rank(q$pred, ties.method = "first"), 5, labels = FALSE)
  points(tapply(q$pred, g, mean), tapply(q$y, g, mean), pch = 21, bg = "white", col = "#1f1f1f", lwd = 1.5, cex = 1.1)
  rug(q$pred, col = adjustcolor("grey30", 0.3), ticksize = 0.03)
}
dev.off(); wcsv(do.call(rbind, cal_rows), "R1_calibration_curves_data.csv")
cat("done\n")
