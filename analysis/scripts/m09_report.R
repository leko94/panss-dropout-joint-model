## ===========================================================================
##  m09_report.R  -  validation, comparison tables and figures. Reads the
##  predictions and tables the model modules wrote; needs no joint-model
##  package, so it runs even if some models failed.
## ===========================================================================
MODULE <- "m09_report"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

combine_tables <- function(prefix) {
  fs <- list.files(file.path(OUT, "tables"), pattern = paste0("^", prefix, "_.*\\.csv$"), full.names = TRUE)
  fs <- fs[!grepl("^T[0-9]", basename(fs))]
  if (!length(fs)) return(NULL)
  tb <- lapply(fs, function(f) tryCatch(utils::read.csv(f), error = function(e) NULL))
  tb <- tb[!vapply(tb, is.null, TRUE)]
  if (!length(tb)) return(NULL)
  cols <- unique(unlist(lapply(tb, names)))
  do.call(rbind, lapply(tb, function(x) { for (c in setdiff(cols, names(x))) x[[c]] <- NA; x[, cols] }))
}

module_main({
  D <- get_data()

  ## ------------------------------------------------------ predictions ---
  PD <- step("collect predictions", {
    ## only predictions made under the current settings (profile, event-time
    ## rule, dose rule): see TAG in common.R
    fs <- list.files(PRED_DIR, pattern = "\\.rds$", full.names = TRUE)
    if (!length(fs)) stop("no prediction files in ", PRED_DIR, ": did the model modules run?")
    say("  reading predictions made with settings ", TAG)
    PD <- do.call(rbind, lapply(fs, readRDS))
    nbad <- sum(!is.finite(PD$pred))
    if (nbad) say("  dropping ", nbad, " predictions that are NA or not finite")
    PD <- PD[is.finite(PD$pred), ]
    PD$pred <- pmin(pmax(PD$pred, 1e-6), 1 - 1e-6)
    say("  ", nrow(PD), " predictions from ", length(unique(PD$Model)), " models: ",
        paste(sort(unique(PD$Model)), collapse = "; "))
    wcsv(PD, "T07_predictions_long"); PD })
  if (is.null(PD)) stop("nothing to report")
  MODELS <- sort(unique(PD$Model)); COLS <- setNames(grDevices::hcl.colors(length(MODELS), "Dark 3"), MODELS)

  ## ------------------------------------------------------- validation ---
  V <- step("validation by landmark", {
    rows <- list()
    for (tn in unique(PD$Trial)) for (mn in MODELS) for (s in sort(unique(PD$Landmark))) {
      q <- PD[PD$Trial == tn & PD$Model == mn & PD$Landmark == s, ]
      if (nrow(q) < 20 || length(unique(q$y)) < 2) next
      a <- auc_ci(q$pred, q$y); cf <- cal_fit(q$pred, q$y); ci <- citl(q$pred, q$y)
      bs <- replicate(P$boot, { k <- sample(nrow(q), nrow(q), TRUE)
        if (length(unique(q$y[k])) < 2) NA_real_ else ipa(q$pred[k], q$y[k]) })
      rows[[length(rows) + 1]] <- data.frame(Trial = tn,
        Setting = if (tn == "PEUSKENS") "apparent (training data)" else "external validation",
        Model = mn, Landmark = s, n = nrow(q), events = sum(q$y), observed = mean(q$y), mean_predicted = mean(q$pred),
        AUC = a[1], AUC_low = a[2], AUC_high = a[3], Brier = mean((q$pred - q$y)^2),
        IPA = ipa(q$pred, q$y), IPA_low = stats::quantile(bs, .025, na.rm = TRUE, names = FALSE),
        IPA_high = stats::quantile(bs, .975, na.rm = TRUE, names = FALSE),
        CITL = ci[1], CITL_low = ci[2], CITL_high = ci[3],
        Cal_slope = cf[4], Cal_slope_low = cf[5], Cal_slope_high = cf[6]) }
    V <- do.call(rbind, rows); wcsv(V, "T08_validation_by_landmark")
    ## averages are given for orientation only: an average calibration slope can
    ## hide miscalibration in opposite directions at different landmarks, so the
    ## per-landmark table above is the one to quote
    pb <- V[V$Landmark > 0, ]
    ag <- stats::aggregate(cbind(AUC, IPA, CITL, Cal_slope) ~ Trial + Model, pb,
                           FUN = function(x) mean(x, na.rm = TRUE), na.action = stats::na.pass)
    wcsv(ag[order(ag$Trial, -ag$AUC), ], "T09_validation_mean_postbaseline")
    V })

  step("recalibration, cross-validated inside each trial", {
    rows <- list()
    for (tn in unique(PD$Trial)) for (mn in MODELS) for (s in sort(unique(PD$Landmark))) {
      q <- PD[PD$Trial == tn & PD$Model == mn & PD$Landmark == s, ]
      if (nrow(q) < 40 || sum(q$y) < 10 || sum(1 - q$y) < 10) next
      cv <- function(full) { fold <- sample(rep(1:10, length.out = nrow(q))); pn <- numeric(nrow(q))
        for (k in 1:10) { tr <- fold != k
          m <- if (full) stats::glm(q$y[tr] ~ lgt(q$pred[tr]), family = stats::binomial)
               else stats::glm(q$y[tr] ~ 1, family = stats::binomial, offset = lgt(q$pred[tr]))
          pn[!tr] <- if (full) stats::plogis(coef(m)[1] + coef(m)[2] * lgt(q$pred[!tr]))
                     else stats::plogis(coef(m)[1] + lgt(q$pred[!tr])) }
        pn }
      rows[[length(rows) + 1]] <- data.frame(Trial = tn, Model = mn, Landmark = s,
        IPA_transported = ipa(q$pred, q$y),
        IPA_intercept_updated = ipa(suppressWarnings(cv(FALSE)), q$y),
        IPA_fully_recalibrated = ipa(suppressWarnings(cv(TRUE)), q$y)) }
    wcsv(do.call(rbind, rows), "T11_recalibration")
    NULL })

  step("paired AUC comparisons (DeLong)", {
    rows <- list()
    for (tn in unique(PD$Trial)) for (s in sort(unique(PD$Landmark)))
      for (i in seq_along(MODELS)) for (j in seq_along(MODELS)) { if (j <= i) next
        a <- PD[PD$Trial == tn & PD$Model == MODELS[i] & PD$Landmark == s, ]
        b <- PD[PD$Trial == tn & PD$Model == MODELS[j] & PD$Landmark == s, ]
        common <- intersect(a$PatientID, b$PatientID)
        if (length(common) < 20) next
        a <- a[match(common, a$PatientID), ]; b <- b[match(common, b$PatientID), ]
        if (sum(a$y) < 2 || sum(1 - a$y) < 2) next
        r <- auc_paired(a$pred, b$pred, a$y)
        rows[[length(rows) + 1]] <- data.frame(Trial = tn, Landmark = s, ModelA = MODELS[i],
          ModelB = MODELS[j], n = length(common), AUC_difference = r[1], CI_low = r[2],
          CI_high = r[3], p_value = r[4]) }
    wcsv(do.call(rbind, rows), "T12_paired_AUC")
    NULL })

  step("validation figures", {
    for (tn in unique(V$Trial)) {
      VV <- V[V$Trial == tn, ]
      for (fig in c("AUC", "IPA", "Cal_slope")) {
        png_open(paste0(c(AUC = "V1_AUC_", IPA = "V2_IPA_", Cal_slope = "V3_calibration_slope_")[fig], tn))
        par(mar = c(4, 4, 3, 1))
        yl <- switch(fig, AUC = c(.35, .9), IPA = range(c(VV$IPA_low, VV$IPA_high, 0), na.rm = TRUE),
                     Cal_slope = c(-1.5, 3))
        plot(NA, xlim = range(LANDMARKS), ylim = yl, xlab = "Landmark (weeks)",
             ylab = c(AUC = "AUC", IPA = "Index of prediction accuracy", Cal_slope = "Calibration slope")[fig],
             main = paste0(c(AUC = "Discrimination", IPA = "Accuracy", Cal_slope = "Calibration slope")[fig], ", ", tn))
        abline(h = c(AUC = .5, IPA = 0, Cal_slope = 1)[fig], lty = 2, col = "grey40")
        for (m in unique(VV$Model)) { q <- VV[VV$Model == m, ]; q <- q[order(q$Landmark), ]
          lines(q$Landmark, q[[fig]], type = "b", pch = 16, col = COLS[m], lwd = 2)
          if (fig == "AUC") arrows(q$Landmark, q$AUC_low, q$Landmark, q$AUC_high, length = .03,
                                   angle = 90, code = 3, col = COLS[m]) }
        legend("topleft", unique(VV$Model), col = COLS[unique(VV$Model)], lty = 1, pch = 16, bty = "n", cex = .65)
        dev.off() }
      for (s in sort(unique(PD$Landmark))) {
        q0 <- PD[PD$Trial == tn & PD$Landmark == s, ]; if (!nrow(q0)) next
        png_open(paste0("V4_calibration_", tn, "_s", s)); par(mar = c(4, 4, 3, 1))
        plot(NA, xlim = 0:1, ylim = 0:1, xlab = "Predicted risk", ylab = "Observed proportion",
             main = paste0("Calibration, ", tn, ", landmark week ", s)); abline(0, 1, lty = 2, col = "grey40")
        for (m in unique(q0$Model)) { q <- q0[q0$Model == m, ]; if (nrow(q) < 50) next
          br <- unique(stats::quantile(q$pred, 0:10 / 10)); if (length(br) < 3) next
          g <- cut(q$pred, br, include.lowest = TRUE)
          lines(tapply(q$pred, g, mean), tapply(q$y, g, mean), type = "b", pch = 16, col = COLS[m]) }
        legend("topleft", unique(q0$Model), col = COLS[unique(q0$Model)], lty = 1, pch = 16, bty = "n", cex = .6)
        dev.off() }
    }
    NULL })

  ## ----------------------------------------------- model comparison ---
  step("association, parameters and fit statistics across models", {
    A <- combine_tables("assoc"); if (!is.null(A)) wcsv(A, "T04_association_hazard_ratios")
    PRM <- combine_tables("params"); if (!is.null(PRM)) wcsv(PRM, "T03_parameters_all_models")
    FS <- combine_tables("fit")
    if (!is.null(FS)) {
      wcsv(FS, "T05_fit_statistics")
      ## which models' log-likelihoods are comparable (same event-time treatment)
      if (all(c("Model", "event_time", "logLik") %in% names(FS))) {
        ll <- suppressWarnings(as.numeric(FS$logLik))
        FS$likelihood_comparable_with <- vapply(seq_len(nrow(FS)), function(i) {
          if (is.na(ll[i])) return("")   # own logLik NA: nothing comparable
          ok <- which(seq_len(nrow(FS)) != i & !is.na(FS$event_time) & !is.na(FS$event_time[i]) &
                      FS$event_time == FS$event_time[i] & !is.na(ll))
          paste(unique(as.character(FS$Model[ok])), collapse = ", ") }, "")
        wcsv(FS, "T05_fit_statistics") } }
    if (!is.null(A) && nrow(A)) {
      png_open("C1_association_forest", w = 2200, h = 1100); par(mfrow = c(1, 2), mar = c(4, 14, 3, 1))
      for (k in 1:2) {
        est <- A[[c("HR_per10_PANSS", "HR_per_unit_slope")[k]]]
        lo  <- A[[c("HR_per10_low", "HR_slope_low")[k]]]; hi <- A[[c("HR_per10_high", "HR_slope_high")[k]]]
        yy <- rev(seq_len(nrow(A)))
        plot(est, yy, xlim = range(c(lo, hi, 1), na.rm = TRUE), yaxt = "n", pch = 16, ylab = "",
             xlab = c("Hazard ratio per 10-point higher current PANSS", "Hazard ratio per 1-point/week steeper slope")[k],
             main = c("Current value", "Current slope")[k])
        segments(lo, yy, hi, yy); abline(v = 1, lty = 2, col = "grey50")
        axis(2, at = yy, labels = A$Model, las = 1, cex.axis = .7) }
      dev.off() }
    NULL })

  ## ------------------------------------------------------- placebo ---
  step("placebo analysis", {
    M <- D$MARDER; sv <- M$surv; lo <- M$long
    tb <- stats::aggregate(cbind(Dropout, BaselinePANSS, nVisits) ~ Treatment, sv, mean)
    tb$n <- as.numeric(table(sv$Treatment)[tb$Treatment]); tb$dropout_pct <- round(100 * tb$Dropout, 1)
    wcsv(tb, "T13_placebo_vs_active")

    png_open("P1_attendance_by_arm"); par(mar = c(4, 4, 3, 1))
    km <- survfit(Surv(evtime, Dropout) ~ Treatment, data = sv); lv <- levels(factor(sv$Treatment))
    plot(km, col = seq_along(lv), lwd = 2, xlab = "Weeks from baseline", ylab = "Still attending",
         main = "Attendance by arm, MARDER"); legend("bottomleft", lv, col = seq_along(lv), lwd = 2, bty = "n")
    dev.off()

    png_open("P2_trajectories_placebo_vs_risperidone"); par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    for (grp in c("PLACEBO", "RISPERIDONE")) { d <- lo[lo$PatientID %in% sv$PatientID[sv$Treatment == grp], ]
      plot(NA, xlim = c(0, 8), ylim = range(lo$PANSS), xlab = "Weeks from baseline", ylab = "Total PANSS", main = grp)
      for (k in 0:1) { sub <- d[d$Dropout == k, ]; if (!nrow(sub)) next
        mw <- tapply(sub$PANSS, sub$week, mean)
        lines(as.numeric(names(mw)), mw, type = "b", pch = 16, lwd = 2, col = if (k) "red" else "black") }
      legend("topright", c("attended every visit", "missed a visit"), col = c("black", "red"), lwd = 2, bty = "n", cex = .7) }
    dev.off()

    ## why do placebo patients leave? inside MARDER, where placebo is estimable
    m1 <- coxph(Surv(evtime, Dropout) ~ Pbo + Hal + BaselinePANSS, data = sv); s <- summary(m1)$coefficients
    wcsv(data.frame(Term = rownames(s), HR = exp(s[, 1]), CI_low = exp(s[, 1] - 1.96 * s[, 3]),
                    CI_high = exp(s[, 1] + 1.96 * s[, 3]), p = s[, ncol(s)]), "T14_placebo_hazard_within_MARDER")

    q <- PD[PD$Trial == "MARDER", ]; rows <- list()
    for (mn in unique(q$Model)) for (s in sort(unique(q$Landmark))) for (grp in c("placebo", "active")) {
      z <- q[q$Model == mn & q$Landmark == s & (q$Pbo == 1) == (grp == "placebo"), ]
      if (nrow(z) < 20 || length(unique(z$y)) < 2) next
      a <- auc_ci(z$pred, z$y)
      rows[[length(rows) + 1]] <- data.frame(Model = mn, Landmark = s, group = grp, n = nrow(z),
        events = sum(z$y), AUC = a[1], AUC_low = a[2], AUC_high = a[3],
        mean_predicted = mean(z$pred), observed = mean(z$y)) }
    if (length(rows)) { R <- do.call(rbind, rows); wcsv(R, "T15_placebo_subgroup_validation")
      png_open("P3_placebo_subgroup_AUC", w = 2000); par(mar = c(4, 4, 3, 1))
      plot(NA, xlim = range(LANDMARKS), ylim = c(.3, 1), xlab = "Landmark (weeks)", ylab = "AUC",
           main = "Discrimination in placebo (solid) and active (dotted) arms, MARDER")
      abline(h = .5, lty = 2, col = "grey40")
      for (m in unique(R$Model)) for (g in c("placebo", "active")) {
        z <- R[R$Model == m & R$group == g, ]; if (!nrow(z)) next; z <- z[order(z$Landmark), ]
        lines(z$Landmark, z$AUC, type = "b", col = COLS[m], lwd = 2, lty = if (g == "placebo") 1 else 3,
              pch = if (g == "placebo") 16 else 1) }
      legend("topleft", unique(R$Model), col = COLS[unique(R$Model)], lty = 1, pch = 16, bty = "n", cex = .6)
      dev.off() }
    NULL })

  ## --------------------------------------------------- worked examples ---
  step("worked example patients", {
    M <- D$MARDER
    cand_d <- as.character(M$surv$PatientID[M$surv$Dropout == 1 & M$surv$nVisits >= 4])
    cand_c <- as.character(M$surv$PatientID[M$surv$Dropout == 0])
    pick <- c(head(cand_d, 1), head(cand_c, 1)); rows <- list()
    for (pid in pick) {
      g <- M$long[as.character(M$long$PatientID) == pid, ]; zz <- PD[PD$Trial == "MARDER" & PD$PatientID == pid, ]
      if (nrow(zz)) rows[[length(rows) + 1]] <- data.frame(PatientID = pid, Treatment = M$surv$Treatment[M$surv$PatientID == pid],
        Dropout = g$Dropout[1], Model = zz$Model, Landmark = zz$Landmark, risk = zz$pred)
      png_open(paste0("E1_example_", gsub("[^A-Za-z0-9]", "_", pid))); par(mar = c(4, 4, 3, 5))
      plot(g$week, g$PANSS, type = "b", pch = 16, xlim = c(0, 8), xlab = "Weeks from baseline", ylab = "Total PANSS",
           main = paste0("Patient ", pid, ", ", M$surv$Treatment[M$surv$PatientID == pid],
                         if (g$Dropout[1] == 1) ", missed a visit" else ", attended every visit"))
      if (nrow(zz)) { par(new = TRUE); plot(NA, xlim = c(0, 8), ylim = 0:1, axes = FALSE, xlab = "", ylab = "")
        for (m in unique(zz$Model)) { q <- zz[zz$Model == m, ]; q <- q[order(q$Landmark), ]
          lines(q$Landmark, q$pred, type = "b", pch = 17, lty = 2, col = COLS[m]) }
        axis(4); mtext("Predicted risk of missing a visit before week 8", side = 4, line = 2.5, cex = .8)
        legend("topleft", unique(zz$Model), col = COLS[unique(zz$Model)], lty = 2, pch = 17, bty = "n", cex = .6) }
      dev.off() }
    if (length(rows)) wcsv(do.call(rbind, rows), "T16_worked_examples")
    NULL })

  step("observed attendance by trial", {
    png_open("M5_attendance_KM"); par(mar = c(4, 4, 3, 1))
    plot(NA, xlim = c(0, 8.2), ylim = c(0, 1), xlab = "Weeks from baseline", ylab = "Still attending (Kaplan-Meier)",
         main = "Time to first missed visit")
    for (i in seq_along(D)) { km <- survfit(Surv(evtime, Dropout) ~ 1, data = D[[i]]$surv)
      lines(km, col = i, lwd = 2, conf.int = FALSE) }
    legend("bottomleft", names(D), col = seq_along(D), lwd = 2, bty = "n"); dev.off()
    NULL })

  ## -------------------------------------------- run status and manifest ---
  step("run status, timings and manifest", {
    st <- do.call(rbind, lapply(c("m00_smoke", "m01_data_lme", "m02_JM", "m03_JMbayes2", "m04_INLAjoint",
                                  "m05_lcmm", "m06_cox", "m07_exactML", "m10_placebo", "m11_examples_app"), function(m) {
      d <- .status_file(m, "done"); f <- .status_file(m, "failed")
      x <- if (file.exists(d)) readLines(d) else if (file.exists(f)) readLines(f) else c("NOT RUN", "", NA)
      data.frame(module = m, status = x[1], message = x[2], minutes = suppressWarnings(as.numeric(x[3]))) }))
    wcsv(st, "T97_module_status")
    tf <- list.files(file.path(OUT, "logs"), pattern = "_timings\\.csv$", full.names = TRUE)
    if (length(tf)) wcsv(do.call(rbind, lapply(tf, utils::read.csv)), "T98_section_timings")
    writeLines(capture.output(sessionInfo()), file.path(OUT, "logs", "sessionInfo_report.txt"))
    fs <- list.files(OUT, recursive = TRUE); inf <- file.info(file.path(OUT, fs))
    wcsv(data.frame(file = fs, bytes = inf$size, modified = format(inf$mtime, "%Y-%m-%d %H:%M")), "T99_manifest")
    NULL })
})
