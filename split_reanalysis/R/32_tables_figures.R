## ===========================================================================
## 32_tables_figures.R  -  presentation fixes after the stage-3 review.
## Makes NO new prediction and changes no model: it reads the saved
## predictions (03_validation/predictions_validation.rds and
## predictions_development.rds) and the saved measures, and
##   - adds an optimism table (apparent minus validation),
##   - rewrites the Riley precision table with one flag per criterion
##     (CI width targets: O/E 0.2, calibration slope 0.3, C-statistic 0.1) and
##     adds the C-statistic width from the exact Newcombe variance (n1, n0),
##   - redraws the AUC figure (legend outside the plot) and the calibration
##     curves (loess only between the 2.5th and 97.5th percentiles of the
##     predictions, with a pointwise 95% band and a rug; all four methods).
## ===========================================================================
SCRIPT <- "32_tables_figures"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "11_validation_core.R"))
say("==== ", SCRIPT, " started")
must(file.exists(file.path(DIR_PLAN, "validation_opened.txt")), "stage 3 has run (the validation half was opened by 31)")
PV <- readRDS(file.path(DIR_VAL, "predictions_validation.rds"))
PD <- readRDS(file.path(DIR_VAL, "predictions_development.rds"))
V  <- utils::read.csv(file.path(DIR_VAL, "validation_measures_full.csv"), check.names = FALSE)
METH <- c("Exact ML", "JM", "JMbayes2", "INLAjoint")
must(setequal(unique(PV$Method), METH) && setequal(unique(PD$Method), METH), "saved predictions hold the four methods in both halves")
must(nrow(V) == length(METH) * length(LANDMARKS), "saved validation measures: one row per method and landmark")

## ---- optimism: apparent minus validation ---------------------------------------
pm <- function(P) do.call(rbind, lapply(split(P, list(P$Method, P$Landmark), drop = TRUE), function(g)
  data.frame(Method = g$Method[1], Landmark = g$Landmark[1], t(point_measures(g$pred, g$y)))))
AM <- pm(PD); VM <- pm(PV)
k <- match(paste(VM$Method, VM$Landmark), paste(V$Method, V$Landmark))
must(max(abs(VM$AUC - V$AUC[k])) < 1e-12, "recomputed validation AUCs equal the saved ones (31)")
j <- match(paste(VM$Method, VM$Landmark), paste(AM$Method, AM$Landmark))
OP <- data.frame(Method = VM$Method, Landmark = VM$Landmark,
                 AUC_apparent = AM$AUC[j], AUC_validation = VM$AUC, AUC_optimism = AM$AUC[j] - VM$AUC,
                 slope_apparent = AM$slope[j], slope_validation = VM$slope,
                 IPA_apparent = AM$IPA[j], IPA_validation = VM$IPA)
OP <- OP[order(match(OP$Method, METH), OP$Landmark), ]; OP[, 3:9] <- round(OP[, 3:9], 3)
write_table(OP, "T_optimism", caption = "Apparent (development half) and validation performance, and the optimism in AUC (apparent minus validation)")

## ---- Riley precision, one flag per criterion --------------------------------------
TARGET <- c(OE = 0.2, slope = 0.3, C = 0.1)
newcombe_width <- function(p, y) { C <- auc(p, y); n1 <- sum(y); n0 <- sum(1 - y)
  v <- C * (1 - C) * (1 + (n1 - 1) * (1 - C) / (2 - C) + (n0 - 1) * C / (1 + C)) / (n1 * n0); 2 * 1.96 * sqrt(v) }
RL <- do.call(rbind, lapply(LANDMARKS, function(s) { g <- PV[PV$Landmark == s & PV$Method == "JMbayes2", ]
  r <- riley_precision(g$pred, g$y)
  data.frame(Landmark = s, n = nrow(g), events = sum(g$y), observed_risk = round(mean(g$y), 3),
             CI_width_OE = round(r[["CI_width_OE"]], 3), OE_within_0.2 = r[["CI_width_OE"]] <= TARGET[["OE"]],
             CI_width_slope = round(r[["CI_width_slope"]], 3), slope_within_0.3 = r[["CI_width_slope"]] <= TARGET[["slope"]],
             CI_width_C = round(r[["CI_width_C"]], 3), C_within_0.1 = r[["CI_width_C"]] <= TARGET[["C"]],
             CI_width_C_exact_Newcombe = round(newcombe_width(g$pred, g$y), 3), events_at_least_100 = sum(g$y) >= 100) }))
write_table(RL, "T_Riley_precision", caption = paste("Validation events at each landmark and the precision they give (JMbayes2 predictions).",
  "Targets: 95% CI width at most 0.2 for O/E, 0.3 for the calibration slope and 0.1 for the C-statistic.",
  "CI_width_C uses the n/2 form of the variance; the exact Newcombe form with the observed numbers of events and non-events is shown beside it."))

## ---- figure: AUC by landmark --------------------------------------------------------
FIG <- file.path(DIR_REP, "figures"); cols <- c(`Exact ML` = "black", JM = "#1f77b4", JMbayes2 = "#2ca02c", INLAjoint = "#d62728")
grDevices::png(file.path(FIG, "F_AUC_by_landmark.png"), width = 2000, height = 1300, res = 200)
graphics::layout(matrix(1:2, 1), widths = c(4, 1.25)); graphics::par(mar = c(4.5, 4.5, 1, 0.5))
graphics::plot(NA, xlim = c(-0.4, 6.4), ylim = range(c(0.44, V$AUC_low, V$AUC_high, AM$AUC)), xaxt = "n",
               xlab = "Landmark (week)", ylab = "AUC for dropout by week 8")
graphics::axis(1, LANDMARKS); graphics::abline(h = 0.5, lty = 3, col = "grey40")
for (jj in seq_along(METH)) { m <- METH[jj]; w <- V[V$Method == m, ]; w <- w[order(w$Landmark), ]; x <- w$Landmark + (jj - 2.5) * 0.12
  graphics::segments(x, w$AUC_low, x, w$AUC_high, col = cols[m], lwd = 2); graphics::points(x, w$AUC, pch = 19, col = cols[m])
  a <- AM[AM$Method == m, ]; graphics::points(a$Landmark + (jj - 2.5) * 0.12, a$AUC, pch = 4, col = cols[m], cex = 1.1) }
graphics::par(mar = c(4.5, 0, 1, 0)); graphics::plot.new()
graphics::legend("center", c(METH, "", "validation half,", "  DeLong 95% CI", "apparent", "  (development half)"),
                 col = c(cols, NA, "grey20", NA, "grey20", NA), pch = c(rep(19, 4), NA, 19, NA, 4, NA),
                 lwd = c(rep(2, 4), NA, 2, NA, NA, NA), bty = "n", cex = 0.85)
grDevices::dev.off(); say("  wrote F_AUC_by_landmark.png")

## ---- figure: calibration curves, all four methods -----------------------------------------
grDevices::png(file.path(FIG, "F_calibration_curves.png"), width = 3000, height = 2400, res = 200)
graphics::par(mfrow = c(4, 5), mar = c(3.8, 3.8, 2, 0.6), mgp = c(2.3, 0.7, 0))
for (m in METH) for (s in LANDMARKS) {
  g <- PV[PV$Landmark == s & PV$Method == m, ]; lim <- c(0, max(0.6, max(g$pred)))
  graphics::plot(NA, xlim = lim, ylim = lim, xlab = "Predicted risk", ylab = "Observed proportion", main = paste0(m, ", week ", s), cex.main = 0.95)
  graphics::abline(0, 1, lty = 3)
  q <- stats::quantile(g$pred, c(0.025, 0.975)); xx <- seq(q[1], q[2], length.out = 80)
  lf <- try(stats::loess(y ~ pred, data = g, span = 0.75, degree = 1), silent = TRUE)
  if (!inherits(lf, "try-error")) { pr <- stats::predict(lf, data.frame(pred = xx), se = TRUE)
    lo <- pmax(pr$fit - 1.96 * pr$se.fit, 0); hi <- pmin(pr$fit + 1.96 * pr$se.fit, 1)
    graphics::polygon(c(xx, rev(xx)), c(lo, rev(hi)), col = grDevices::adjustcolor(cols[m], 0.18), border = NA)
    graphics::lines(xx, pr$fit, col = cols[m], lwd = 2) }
  dc <- cut(g$pred, unique(stats::quantile(g$pred, seq(0, 1, 0.1))), include.lowest = TRUE)
  graphics::points(tapply(g$pred, dc, mean), tapply(g$y, dc, mean), pch = 19, cex = 0.8, col = cols[m])
  graphics::rug(g$pred, col = grDevices::adjustcolor("grey30", 0.5), ticksize = 0.03)
}
grDevices::dev.off(); say("  wrote F_calibration_curves.png (loess between the 2.5th and 97.5th percentiles, 95% band, decile points, rug)")
save_session(); say("==== ", SCRIPT, " finished")
