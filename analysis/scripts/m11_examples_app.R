## ===========================================================================
##  m11_examples_app.R  -  five example patients, their dynamic predictions
##  (JMbayes2, the reported model), the example figures, and the bundle for the
##  Shiny app in <figures_final>/PANSS_Dynamic_App/.
##
##  Runs after m09. Needs the cached JMbayes2 fit written by m03 and the
##  app files app.R / app_functions.R in PANSS_Dynamic_App (the prediction and
##  plotting code is shared with the app, so figure and app cannot disagree).
##
##  The examples are chosen by a fixed rule (closest to the group median change
##  in PANSS), NOT by how well the model predicted them.
##  Tables T17, T18; figures E2_dynamic_<example>_<PatientID>.png, E3_example_risk_paths.png.
## ===========================================================================
MODULE <- "m11_examples_app"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
source(file.path(SCRIPTS, "jmb_versions.R"))

APP_DIR <- file.path(DATA_DIR, "PANSS_Dynamic_App")
M_EVENT <- 500L                          # Monte Carlo samples per prediction
EV_N    <- 33                            # points of the event-time grid
LONG_GRID <- seq(0, HORIZON, by = 0.1)

module_main({
  use_pkg("JMbayes2")
  set.seed(SEED)
  dir.create(APP_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(APP_DIR, "examples"), showWarnings = FALSE, recursive = TRUE)
  fn <- file.path(APP_DIR, "app_functions.R")
  if (!file.exists(fn)) stop("app_functions.R not found in ", APP_DIR,
                             ": copy the PANSS_Dynamic_App files (app.R, app_functions.R, README.txt) there first")
  source(fn, local = FALSE)

  ## ------------------------------------------------ the cached fit ---------
  vc <- utils::read.csv(file.path(OUT, "tables", "JMbayes2_version_check.csv"))
  vn <- as.character(vc$version[vc$passed %in% c(TRUE, "TRUE")])[1]
  if (is.na(vn)) stop("no JMbayes2 version passed the prediction check (tables/JMbayes2_version_check.csv): run m03 first")
  fit_name <- paste0("JMbayes2_", vn, "_pwc_", EVTIME_MODE, "_", PROFILE)
  fit <- load_fit(fit_name)
  if (is.null(fit)) stop("cached fit fits/", fit_name, ".rds not found: run m03_JMbayes2 with the same PROFILE (", PROFILE, ")")
  ver <- jmb_versions[[vn]]
  say("  fit: fits/", fit_name, ".rds   (version '", vn, "')")
  rh <- file.path(OUT, "tables", "JMbayes2_Rhat.csv")
  if (file.exists(rh)) say("  largest R-hat in the fit: ", round(max(utils::read.csv(rh)$Rhat, na.rm = TRUE), 4))

  D <- get_data(); dose_flex <- attr(D, "dose_flex")

  ## ------------------------------------------------ 1a. the examples -------
  ex_tab <- NULL; ex_data <- list(); ex_info <- list()
  step("select the five example patients", {
    prep <- function(trial) {
      sv <- D[[trial]]$surv; lg <- D[[trial]]$long
      sv$PatientID <- as.character(sv$PatientID); lg$PatientID <- as.character(lg$PatientID)
      lg <- lg[order(lg$PatientID, lg$week), ]
      last <- lg[!duplicated(lg$PatientID, fromLast = TRUE), ]
      sv$last_PANSS <- last$PANSS[match(sv$PatientID, last$PatientID)]
      sv$chg <- sv$last_PANSS - sv$BaselinePANSS
      sv$active <- sv$Treatment != "PLACEBO"
      list(sv = sv, lg = lg)
    }
    ## the k candidates closest to the median change; ties -> smallest PatientID
    pick <- function(cand, k) {
      med <- stats::median(cand$chg)
      cand <- cand[order(abs(cand$chg - med), cand$PatientID), ]
      list(id = head(cand$PatientID, k), median = med, n = nrow(cand))
    }
    Mr <- prep("MARDER"); Rv <- prep("REMVIG")
    say("  eligible dropout = Dropout 1, >= 3 attended visits, PANSS at the last visit above baseline")
    sel <- list()
    ## E1, E2
    s <- Mr$sv
    el <- s[s$Dropout == 1 & s$nVisits >= 3 & s$chg > 0, ]
    p1 <- pick(el[!el$active, ], 1); p2 <- pick(el[el$active, ], 1)
    sel$E1 <- list(trial = "MARDER", id = p1$id, group = "MARDER placebo dropout",
                   rule = sprintf("placebo dropout, >=3 visits, worsening; change closest to group median %+.1f (n=%d eligible)", p1$median, p1$n))
    sel$E2 <- list(trial = "MARDER", id = p2$id, group = "MARDER active dropout",
                   rule = sprintf("active-drug dropout, >=3 visits, worsening; change closest to group median %+.1f (n=%d eligible)", p2$median, p2$n))
    ## E3, E4 with relaxation
    s <- Rv$sv; lvl <- 1
    cand <- s[s$Dropout == 1 & s$nVisits >= 3 & s$chg > 0, ]
    desc <- ">=3 visits, worsening"
    if (nrow(cand) < 2) { lvl <- 2; say("  RELAXATION: REMVIG has ", nrow(cand), " eligible dropout(s); relaxing to >= 2 visits")
      cand <- s[s$Dropout == 1 & s$nVisits >= 2 & s$chg > 0, ]; desc <- ">=2 visits (relaxed), worsening" }
    if (nrow(cand) < 2) { lvl <- 3; say("  RELAXATION: still only ", nrow(cand), "; dropping the worsening condition")
      cand <- s[s$Dropout == 1 & s$nVisits >= 2, ]; desc <- ">=2 visits (relaxed), any change (relaxed)" }
    if (lvl == 1) say("  REMVIG: ", nrow(cand), " eligible dropouts; no relaxation needed")
    p34 <- pick(cand, 2)
    if (length(p34$id) < 2) stop("fewer than two REMVIG dropouts available")
    for (j in 1:2) sel[[paste0("E", 2 + j)]] <- list(trial = "REMVIG", id = p34$id[j], group = "REMVIG dropout",
      rule = sprintf("dropout, %s; change closest to group median %+.1f (n=%d eligible); rank %d", desc, p34$median, p34$n, j))
    ## E5
    s <- Mr$sv; cc <- s[s$Dropout == 0 & s$nVisits == 6 & s$active, ]
    p5 <- pick(cc, 1)
    sel$E5 <- list(trial = "MARDER", id = p5$id, group = "MARDER active completer",
                   rule = sprintf("active-drug completer, all 6 visits; week-8 change closest to completer median %+.1f (n=%d)", p5$median, p5$n))

    rows <- list()
    for (e in names(sel)) {
      z <- sel[[e]]; TT <- if (z$trial == "MARDER") Mr else Rv
      sv <- TT$sv[TT$sv$PatientID == z$id, ]; lg <- TT$lg[TT$lg$PatientID == z$id, ]
      lab <- sprintf("%s %s (%s)", e, z$group, z$id)
      ex_data[[lab]] <- data.frame(PatientID = z$id, week = lg$week, PANSS = lg$PANSS, Hal = lg$Hal, Dose = lg$Dose)
      outc <- if (sv$Dropout == 1) sprintf("missed a visit in (%g, %g]", sv$IntStart, sv$IntEnd) else "completed"
      ex_info[[e]] <- list(label = lab, id = z$id, trial = z$trial, treatment = sv$Treatment, dose = sv$Dose,
                           dropout = sv$Dropout, L = sv$IntStart, R = sv$IntEnd, outcome = outc, lg = lg, sv = sv)
      rows[[e]] <- data.frame(example = e, PatientID = z$id, trial = z$trial, treatment = sv$Treatment, dose = sv$Dose,
        baseline_PANSS = sv$BaselinePANSS,
        PANSS_by_visit = paste0("w", format(lg$week, trim = TRUE), ": ", lg$PANSS, collapse = "; "),
        n_visits = nrow(lg), last_attended_week = max(lg$week), outcome = outc, selection_rule = z$rule,
        extrapolation_note = paste(dp_extrapolation_note(sv$Hal, sv$Dose, dose_flex), collapse = " "))
    }
    ex_tab <- do.call(rbind, rows)
    wcsv(ex_tab, "T17_example_patients")
    for (i in seq_len(nrow(ex_tab))) say("  ", ex_tab$example[i], " ", ex_tab$PatientID[i], " ", ex_tab$treatment[i], " | ", ex_tab$PANSS_by_visit[i], " | ", ex_tab$outcome[i])
    NULL })
  if (is.null(ex_tab)) stop("example selection failed (see the log above)")

  ## ------------------------------------------------ 1b. predictions --------
  preds <- list(); res <- list()
  step("dynamic predictions for each example", {
    for (e in names(ex_info)) {
      x <- ex_info[[e]]; lg <- x$lg
      for (s in LANDMARKS[LANDMARKS %in% lg$week]) {
        obs <- lg[lg$week <= s, c("week", "PANSS", "Hal", "Dose")]
        tt <- seq(max(s, CENS_EPS), HORIZON, length.out = EV_N)
        ev <- tryCatch(dp_predict_event(fit, obs, s, tt, M = M_EVENT, id = x$id),
                       error = function(err) { say("  event prediction FAILED ", e, " s=", s, " :: ", conditionMessage(err)); NULL })
        if (is.null(ev)) next
        lo <- dp_predict_long(fit, obs, s, grid = LONG_GRID, M = M_EVENT, id = x$id)
        if (is.null(lo$traj)) say("  ", e, " s=", s, ": ", lo$note)
        r8 <- ev[nrow(ev), ]
        ## the same prediction through the pipeline's own function, as a cross-check
        hist <- history_at(D[[x$trial]], s, x$id)
        chk <- tryCatch(jmb_risk(fit, ver, hist, s, x$id, times = HORIZON, n_samples = M_EVENT), error = function(err) NA_real_)
        res[[length(res) + 1]] <- list(e = e, s = s, obs = obs, ev = ev, lo = lo, chk = chk)
        preds[[length(preds) + 1]] <- data.frame(example = e, PatientID = x$id, trial = x$trial, landmark = s,
          PANSS_at_landmark = lg$PANSS[lg$week == s], risk_week8 = r8$cif, risk_low = r8$cif_low, risk_upp = r8$cif_upp,
          observed_outcome = x$outcome, dropout_after_landmark = x$dropout)
        say(sprintf("  %s s=%g  risk by week 8 %.3f (%.3f-%.3f)   pipeline jmb_risk() %.3f   trajectory %s",
                    e, s, r8$cif, r8$cif_low, r8$cif_upp, chk, if (is.null(lo$traj)) "not available" else "ok"))
      }
    }
    T18 <- do.call(rbind, preds); wcsv(T18, "T18_example_predictions")
    d <- vapply(res, function(z) abs(z$ev$cif[nrow(z$ev)] - z$chk), 0)
    say(sprintf("  check: app function vs pipeline jmb_risk(): max |difference| in risk by week 8 = %.4f over %d predictions%s",
                max(d, na.rm = TRUE), sum(is.finite(d)), if (any(!is.finite(d))) "  (some pipeline checks failed)" else ""))
    NULL })
  if (!length(res)) stop("no predictions were produced")

  ## ------------------------------------------------ figures ----------------
  step("figure E2: dynamic prediction per example", {
    for (e in names(ex_info)) {
      x <- ex_info[[e]]; rr <- Filter(function(z) z$e == e, res); if (!length(rr)) next
      png_open(paste0("E2_dynamic_", e, "_", x$id), w = 2400, h = 1500, res = 200)
      op <- par(mfrow = c(2, 3), mar = c(4.6, 4.2, 3, 4.2), oma = c(0, 0, 3.2, 0));
      for (z in rr) {
        r8 <- z$ev[nrow(z$ev), ]
        dp_plot_dynamic(z$obs, z$lo$traj, z$ev, z$s, type = "surv",
                        main = sprintf("Week %g: risk by week 8 = %.0f%% (%.0f\u2013%.0f%%)", z$s, 100 * r8$cif, 100 * r8$cif_low, 100 * r8$cif_upp),
                        long_note = if (is.null(z$lo$traj)) "fitted trajectory not available" else NULL)
      }
      for (k in seq_len(6 - length(rr))) {
        if (k == 1) { plot.new(); legend("center", c("Observed PANSS (to the landmark)", "Fitted subject-specific trajectory", "Probability of still attending (95% band)", "Landmark"),
               pch = c(16, NA, NA, NA), lty = c(NA, 1, 1, 3), lwd = c(NA, 2, 2.5, 1), col = c("black", "#1f4e9c", "black", "black"), bty = "n", cex = 0.9) }
        else plot.new() }
      mtext(sprintf("%s: %s, %s %s mg, baseline PANSS %g. Outcome: %s", e, x$trial, tolower(x$treatment), format(round(x$dose, 1)),
                    x$sv$BaselinePANSS, x$outcome), outer = TRUE, line = 0.8, font = 2, cex = 0.9)
      par(op); dev.off()
      say("  wrote figures/E2_dynamic_", e, "_", x$id, ".png")
    }
    NULL })

  step("figure E3: risk paths", {
    T18 <- do.call(rbind, preds); cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")
    names(cols) <- names(ex_info)
    png_open("E3_example_risk_paths", w = 2000, h = 1400, res = 200)
    par(mar = c(5.6, 4.6, 3.2, 1)); off <- setNames(seq(-0.12, 0.12, length.out = 5), names(ex_info))
    plot(NA, xlim = c(-0.4, 8.4), ylim = c(-0.16, 1), xlab = "Landmark (week)", ylab = "Predicted risk of dropout by week 8",
         xaxt = "n", yaxt = "n", main = "Predicted risk by week 8 for the five example patients")
    axis(1, at = 0:8); axis(2, at = seq(0, 1, 0.2)); abline(h = 0, col = "grey80")
    for (e in names(ex_info)) {
      p <- T18[T18$example == e, ]; x <- p$landmark + off[e]
      segments(x, p$risk_low, x, p$risk_upp, col = cols[e], lwd = 1.5)
      lines(x, p$risk_week8, col = cols[e], lwd = 2); points(x, p$risk_week8, pch = 16, col = cols[e], cex = 1.2)
      ## the interval in which a dropout missed a visit: a bar below the axis
      if (ex_info[[e]]$dropout == 1) {
        yy <- -0.03 - 0.025 * (match(e, names(ex_info)) - 1)
        segments(ex_info[[e]]$L, yy, ex_info[[e]]$R, yy, col = cols[e], lwd = 5, lend = 1)
        points(ex_info[[e]]$R, yy, pch = 4, col = cols[e], cex = 1.1, lwd = 2) }
    }
    legend("topleft", sprintf("%s  %s", names(ex_info), vapply(ex_info, function(z) z$outcome, "")), col = cols, lwd = 2, pch = 16, bty = "n", cex = 0.8)
    mtext("bars at the bottom: interval in which the patient missed a visit (x = the missed visit)", side = 1, line = 4.2, cex = 0.65, col = "grey30")
    dev.off(); say("  wrote figures/E3_example_risk_paths.png")
    NULL })

  ## ------------------------------------------------ 1c. the bundle ---------
  step("app bundle", {
    t8 <- utils::read.csv(file.path(OUT, "tables", "T08_validation_by_landmark.csv"), check.names = FALSE)
    keep <- c("Trial", "Setting", "Landmark", "n", "events", "observed", "mean_predicted", "AUC", "AUC_low",
              "AUC_high", "CITL", "Cal_slope", "IPA")
    perf <- t8[t8$Model == "JMbayes2 (MCMC)", keep]
    if (!nrow(perf)) stop("no JMbayes2 rows in T08_validation_by_landmark.csv (run m09)")
    rownames(perf) <- NULL
    template <- ex_data[[1]][, c("week", "PANSS", "Hal", "Dose")]
    meta <- list(model_label = "JMbayes2: PANSS spline + dropout hazard on value and slope (reported model, fitted to PEUSKENS)",
                 knots = KNOTS, boundary_knots = BOUND, landmarks = LANDMARKS, horizon = HORIZON,
                 ref_dose = dose_flex, flex_dose_rule = FLEX_DOSE,
                 jmbayes2_version = as.character(utils::packageVersion("JMbayes2")),
                 fit_file = paste0(fit_name, ".rds"), profile = PROFILE,
                 evtime_rule = "interval midpoint", created = Sys.Date())
    bundle <- list(fit = fit, meta = meta, examples = ex_data, performance = perf, template = template)
    save_atomic(bundle, file.path(APP_DIR, "app_bundle.rds"))
    say("  wrote ", file.path(APP_DIR, "app_bundle.rds"), "  (", round(file.size(file.path(APP_DIR, "app_bundle.rds")) / 1e6, 1), " MB)")
    for (e in names(ex_info)) {
      f <- file.path(APP_DIR, "examples", paste0(e, "_", gsub("[^A-Za-z0-9]+", "_", sub("^E[0-9] ", "", sub(" \\(.*$", "", ex_info[[e]]$label))), ".csv"))
      utils::write.csv(ex_data[[ex_info[[e]]$label]][, c("week", "PANSS", "Hal", "Dose")], f, row.names = FALSE)
      say("  wrote ", f)
    }
    say("  ", length(ex_data), " examples, ", nrow(perf), " performance rows")
    say("  WARNING: the bundle contains the fitted model with trial data (data-access agreement): do not publish it")
    NULL })
})
