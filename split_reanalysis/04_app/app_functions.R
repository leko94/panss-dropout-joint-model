## ===========================================================================
##  app_functions.R  -  prediction and plotting functions for the PANSS
##  dynamic-prediction app (split-sample re-analysis, Peuskens trial only).
##  Sourced by app.R, and ALSO by R/40_examples_app.R, so the example patients,
##  the app test and the app use exactly the same code.
##
##  Prediction rule (the one validated in 31_validation.R; do not change):
##    newdata = the patient's visits up to the last time s used, with
##              <id> = a factor, Tfit = s (exactly, also when s = 0), Event = 0
##    predict(fit, newdata, process = "event", times = <times after s>,
##            n_samples = 4000, seed = 2028)
##  pred is P(dropout by each time | no dropout up to s, PANSS history to s).
##  Its 95% band is (low, upp); "still attending" = 1 - pred, band (1 - upp, 1 - low).
##  The validated quantity is the value at week 8 from landmarks 0, 1, 2, 4, 6.
##
##  Base R graphics only. All functions are prefixed dp_ (dynamic prediction).
## ===========================================================================

DP_HORIZON   <- 8               # end of follow-up in the trial
DP_LANDMARKS <- c(0, 1, 2, 4, 6)  # landmarks at which the rule was validated
DP_VISITS    <- c(0, 1, 2, 4, 6, 8)
DP_NGRID     <- 25              # points in the plotted prediction grid
DP_PANSS     <- c(30, 210)      # PANSS total score limits
DP_COLS      <- c("week", "PANSS", "Hal", "Dose")
## defaults; the bundle's meta overrides them (dp_meta())
DP_META0 <- list(seed = 2028L, n_samples = 4000L, id_var = "PatientKey", time_var = "week",
                 tfit_var = "Tfit", event_var = "Event")
dp_meta <- function(meta) { m <- DP_META0; if (!is.null(meta)) m[names(meta)] <- meta; m }

DP_RESEARCH_NOTE <- paste("Research tool, not a clinical decision aid. The predictions come from a model developed",
  "in one trial (Peuskens; risperidone 1-16 mg or haloperidol 10 mg, 8 weeks, no placebo arm) and validated in the",
  "held-out half of the same trial, where it discriminated weakly (AUC about 0.50 at baseline and below 0.60 at later visits).")

## ---------------------------------------------------------------- input ---

## Read a subject CSV with the separator, decimal and quote chosen in the UI.
dp_read_csv <- function(path, sep = ",", dec = ".", quote = "\"") {
  utils::read.table(path, header = TRUE, sep = sep, dec = dec, quote = quote,
                    stringsAsFactors = FALSE, strip.white = TRUE, check.names = FALSE,
                    comment.char = "", fill = FALSE)
}

## Check a subject's data. Returns list(data = cleaned data frame or NULL,
## error = readable message or NULL). Required columns: week, PANSS, Hal, Dose.
## Weeks outside 0-8 and PANSS outside 30-210 are refused, with the reason: the
## model is not defined there (beyond the end of follow-up, or outside the scale).
dp_validate_patient <- function(d) {
  fail <- function(...) list(data = NULL, error = paste0(...))
  if (!is.data.frame(d) || !nrow(d)) return(fail("The data file has no rows."))
  names(d) <- trimws(names(d))
  miss <- setdiff(DP_COLS, names(d))
  if (length(miss))
    return(fail("Missing column(s): ", paste(miss, collapse = ", "),
                ". The file must have the columns week, PANSS, Hal and Dose (see the template). ",
                "If the columns look merged, change the Separator or Decimal setting."))
  for (v in DP_COLS) {
    x <- suppressWarnings(as.numeric(as.character(d[[v]])))
    if (any(!is.finite(x))) return(fail("Column '", v, "' must be numeric with no missing or infinite values (check the Separator and Decimal settings)."))
    d[[v]] <- x
  }
  if ("PatientID" %in% names(d) && length(unique(d$PatientID)) > 1)
    return(fail("The file holds more than one patient (several PatientID values). Load one patient at a time."))
  if (any(d$week < 0 | d$week > DP_HORIZON))
    return(fail("Weeks must lie between 0 and ", DP_HORIZON, ": the trial, and so the model, covers weeks 0 to ", DP_HORIZON, " only."))
  if (nrow(d) > 1 && any(diff(d$week) <= 0)) return(fail("Weeks must be strictly increasing (one row per visit, in time order)."))
  if (any(d$PANSS < DP_PANSS[1] | d$PANSS > DP_PANSS[2]))
    return(fail("PANSS total scores must lie between ", DP_PANSS[1], " and ", DP_PANSS[2], " (the limits of the scale)."))
  if (any(!d$Hal %in% c(0, 1))) return(fail("Hal must be 0 (risperidone) or 1 (haloperidol)."))
  if (any(d$Dose < 0)) return(fail("Dose must be 0 or larger (mg)."))
  if (length(unique(d$Hal)) > 1 || length(unique(d$Dose)) > 1)
    return(fail("Hal and Dose are treatment characteristics and must be the same on every row."))
  keep <- intersect(c("PatientID", DP_COLS), names(d))
  list(data = d[, keep, drop = FALSE], error = NULL)
}

## Placebo (not haloperidol, dose 0): the trial had no placebo arm, so no prediction is given.
dp_is_placebo <- function(Hal, Dose) isTRUE(Hal[1] == 0 && Dose[1] == 0)
DP_PLACEBO_MSG <- paste("No prediction for placebo. The model was developed in a trial without a placebo arm,",
  "so the effect of no active treatment on dropout is unknown to it. Its dose effect would be extrapolated to dose 0,",
  "and an earlier analysis showed that such predictions can be wrong in direction.")

## Warnings for treatments and times the trial did not cover (character vector or NULL).
dp_extrapolation_note <- function(Hal, Dose, last = NA, weeks = NULL) {
  Hal <- Hal[1]; Dose <- Dose[1]; out <- character(0)
  if (Dose == 0 && Hal == 0) out <- c(out, DP_PLACEBO_MSG)
  if (Hal == 1 && abs(Dose - 10) > 1e-6)
    out <- c(out, "Haloperidol was given at 10 mg only in the trial; other haloperidol doses are extrapolated.")
  if (Hal == 0 && Dose > 0 && (Dose < 1 || Dose > 16))
    out <- c(out, "Risperidone dose outside the trial range (1-16 mg); the prediction is extrapolated.")
  if (Hal == 0 && Dose >= 1 && Dose <= 16 && !any(abs(Dose - c(1, 4, 8, 12, 16)) < 1e-6))
    out <- c(out, "The trial used risperidone 1, 4, 8, 12 or 16 mg; other doses in between are interpolated.")
  if (!is.na(last) && !any(abs(last - DP_LANDMARKS) < 1e-9))
    out <- c(out, paste0("The last time used (week ", signif(last, 4), ") is not a scheduled visit week. The prediction rule was validated ",
                         "only from weeks 0, 1, 2, 4 and 6, with every scheduled visit up to then attended."))
  if (!is.na(last) && !is.null(weeks) && length(weeks)) {
    due <- DP_VISITS[DP_VISITS <= last + 1e-9]
    miss <- due[!vapply(due, function(v) any(abs(weeks - v) < 1e-9), TRUE)]
    if (length(miss))
      out <- c(out, paste0("Scheduled visit(s) at week ", paste(miss, collapse = ", "), " are not in the data used. The rule was validated ",
                           "for patients who attended every scheduled visit up to the landmark; with a missed visit the patient would have counted as a dropout."))
    if (last > max(weeks) + 1e-9)
      out <- c(out, paste0("The last time without dropout (week ", signif(last, 4), ") is after the last observation (week ", max(weeks),
                           "); this setting was not validated."))
  }
  if (length(out)) out else NULL
}

## ---------------------------------------------------------- the settings ---

## Which rows and which "last time" a prediction uses.
##   obs        number of observations (first obs rows, in week order)
##   lasttime   user value or NA; force_after as in the original app
## Returns list(nd = rows used, last_data = last data time, last = last time, note = optional message)
dp_prepare <- function(pat, obs, lasttime = NA, force_after = FALSE) {
  pat <- pat[order(pat$week), ]
  obs <- max(1L, min(as.integer(obs), nrow(pat)))
  nd  <- pat[seq_len(obs), , drop = FALSE]
  last_data <- max(nd$week)
  note <- NULL
  if (!is.na(lasttime) && lasttime < 0) stop("'Last time point without event' must be 0 or larger.")
  last <- if (is.na(lasttime)) last_data else if (isTRUE(force_after)) lasttime else min(lasttime, last_data)
  if (last < last_data) {
    nd <- nd[nd$week <= last, , drop = FALSE]
    if (!nrow(nd)) stop("No observation at or before the last time point without event (", last, ").")
    note <- paste0("Observations after week ", last, " were not used (last time without event = ", last, ").")
  }
  if (last >= DP_HORIZON) stop("The last time point must be before week ", DP_HORIZON,
                               " (the end of follow-up); use fewer observations.")
  list(nd = nd, last_data = last_data, last = last, note = note)
}

## The prediction grid: from the last time to max(horizon, window target), capped
## at week 8; the horizon, the target and week 8 are always in it.
## Returns list(times, H, target, warn).
dp_grid <- function(last, horizon = DP_HORIZON, window = NA, n = DP_NGRID) {
  if (is.na(horizon) || horizon <= 0) stop("'Target horizon time' must be a positive number of weeks.")
  if (!is.na(window) && window <= 0) stop("'Target window time' must be positive.")
  warn <- NULL
  target <- if (is.na(window)) NA_real_ else last + window
  want <- max(horizon, target, na.rm = TRUE)
  if (want > DP_HORIZON + 1e-9) {
    warn <- paste0("Predictions beyond week ", DP_HORIZON, " are not available (end of follow-up in the trial); the horizon was capped at week ", DP_HORIZON, ".")
    horizon <- min(horizon, DP_HORIZON); if (!is.na(target)) target <- min(target, DP_HORIZON)
  }
  if (horizon <= last + 1e-9)
    stop("The target time (week ", signif(horizon, 4), ") must be after the last time point (week ", signif(last, 4),
         "). Increase the horizon or use fewer observations.")
  times <- sort(unique(round(c(seq(last, DP_HORIZON, length.out = n), horizon, target[!is.na(target)], DP_HORIZON), 8)))
  times <- times[times > last + 1e-9]
  list(times = times, H = horizon, target = target, warn = warn)
}

## --------------------------------------------------------------- predict ---

## newdata exactly as in the validation (31_validation.R, pred_jmb)
dp_newdata <- function(nd, last, meta = NULL, id = "patient") {
  m <- dp_meta(meta)
  out <- data.frame(id = factor(id), week = nd$week, PANSS = nd$PANSS, Hal = nd$Hal, Dose = nd$Dose,
                    tf = last, ev = 0)
  names(out) <- c(m$id_var, m$time_var, "PANSS", "Hal", "Dose", m$tfit_var, m$event_var)
  out
}

## Event prediction. Returns a data frame time, cif, cif_low, cif_upp, surv, surv_low,
## surv_upp, starting with a row at the last time (cif = 0).
dp_predict_event <- function(fit, nd, last, times, M = NULL, meta = NULL, seed = NULL, id = "patient") {
  m <- dp_meta(meta); if (is.null(M)) M <- m$n_samples; if (is.null(seed)) seed <- m$seed
  newd <- dp_newdata(nd, last, meta, id)
  tt <- sort(unique(times[times > last + 1e-9]))
  if (!length(tt)) stop("no prediction times after the last time point")
  r <- predict(fit, newdata = newd, process = "event", times = tt, n_samples = as.integer(M),
               cores = 1L, seed = as.integer(seed))
  d <- data.frame(id = as.character(r$id), time = as.numeric(r$times), cif = as.numeric(r$pred),
                  low = as.numeric(r$low), upp = as.numeric(r$upp))
  d <- d[d$id == id & d$time > last + 1e-9, , drop = FALSE]
  d <- d[order(d$time), ]; d <- d[!duplicated(round(d$time, 8)), ]
  if (!nrow(d) || max(d$time) < max(tt) - 1e-6) stop("the prediction did not reach the requested time (week ", max(tt), ")")
  d <- rbind(data.frame(id = id, time = last, cif = 0, low = 0, upp = 0), d)
  d[, c("cif", "low", "upp")] <- lapply(d[, c("cif", "low", "upp")], function(x) pmin(pmax(x, 0), 1))
  data.frame(time = d$time, cif = d$cif, cif_low = d$low, cif_upp = d$upp,
             surv = 1 - d$cif, surv_low = 1 - d$upp, surv_upp = 1 - d$low)
}

## A single-time prediction: P(dropout by time t | history to s), with times = t ONLY.
## With t = 8 this is exactly the call validated in 31 (pred_jmb). JMbayes2's value at
## a time depends somewhat on the other times requested in the same call (found in the
## stage-4 app test: up to 0.015 at week 8), so every number the app REPORTS comes from
## a single-time call; the grid call is used only to draw the curve.
dp_risk_at <- function(fit, nd, last, t, M = NULL, meta = NULL, seed = NULL, id = "patient") {
  ev <- dp_predict_event(fit, nd, last, t, M = M, meta = meta, seed = seed, id = id)
  ev[nrow(ev), c("time", "cif", "cif_low", "cif_upp")]
}
dp_risk8 <- function(fit, nd, last, M = NULL, meta = NULL, seed = NULL, id = "patient")
  dp_risk_at(fit, nd, last, DP_HORIZON, M = M, meta = meta, seed = seed, id = id)

## Pull a longitudinal prediction apart without assuming exact column names.
dp_parse_long <- function(r, time_var = "week") {
  frames <- if (is.data.frame(r)) list(r) else Filter(is.data.frame, as.list(r))
  out <- lapply(frames, function(f) {
    nm <- names(f); has <- function(p) { i <- grep(paste0("^", p), nm); i <- i[grepl("PANSS", nm[i])]; if (length(i)) nm[i[1]] else NA }
    cp <- has("pred"); cl <- has("low"); cu <- has("upp")
    if (is.na(cp) || !time_var %in% nm) return(NULL)
    data.frame(week = as.numeric(f[[time_var]]), fit = as.numeric(f[[cp]]),
               low = if (is.na(cl)) NA_real_ else as.numeric(f[[cl]]),
               upp = if (is.na(cu)) NA_real_ else as.numeric(f[[cu]]))
  })
  d <- do.call(rbind, out)
  if (is.null(d) || !nrow(d)) stop("no PANSS prediction columns (pred*, low*, upp*) found in the result")
  d <- d[is.finite(d$week) & is.finite(d$fit), ]
  d <- d[order(d$week), ]; d[!duplicated(round(d$week, 6)), ]
}

## Fitted subject-specific PANSS trajectory. Never fails the caller:
## returns list(traj = data frame or NULL, note = message or NULL).
dp_predict_long <- function(fit, nd, last, grid = seq(0, DP_HORIZON, by = 0.1), M = 1000, meta = NULL, id = "patient") {
  m <- dp_meta(meta); newd <- dp_newdata(nd, last, meta, id)
  try_times <- list(grid, grid[grid > last])
  err <- NULL
  for (tt in try_times) {
    r <- tryCatch(predict(fit, newdata = newd, process = "longitudinal", times = tt,
                          return_newdata = TRUE, n_samples = as.integer(M), seed = as.integer(m$seed)),
                  error = function(e) { err <<- conditionMessage(e); NULL })
    if (is.null(r)) next
    d <- tryCatch(dp_parse_long(r, m$time_var), error = function(e) { err <<- conditionMessage(e); NULL })
    if (!is.null(d)) return(list(traj = d, note = NULL))
  }
  list(traj = NULL, note = paste0("The fitted trajectory is not available (", err, "); only the observed points are drawn."))
}

## ----------------------------------------------------------------- plots ---

.dp_col <- list(obs = "black", fit = "#1f4e9c", band = grDevices::adjustcolor("grey50", 0.35),
                prob = "black", target = "red3", fitband = grDevices::adjustcolor("#1f4e9c", 0.15))

## The classic dynamic-prediction figure: PANSS (left axis) up to the last time,
## probability (right axis, 0-1) after it.
dp_plot_dynamic <- function(obs, traj, ev, last, type = "surv", target = NA, main = "",
                            long_note = NULL, cex = 1, point = NULL) {
  tl <- if (is.null(traj)) NULL else traj[traj$week <= last + 1e-9, ]
  yv <- c(obs$PANSS, if (!is.null(tl) && nrow(tl)) c(tl$fit, tl$low, tl$upp))
  yv <- yv[is.finite(yv)]
  ylo <- floor((min(yv) - 5) / 10) * 10; yhi <- ceiling((max(yv) + 5) / 10) * 10
  if (yhi - ylo < 30) yhi <- ylo + 30
  mp <- function(p) ylo + p * (yhi - ylo)
  plot(NA, xlim = c(0, DP_HORIZON), ylim = c(ylo, yhi), xlab = "Week", ylab = "", main = main,
       axes = FALSE, cex.main = 0.95 * cex, cex.lab = cex, cex.axis = cex)
  axis(1, at = 0:DP_HORIZON, cex.axis = cex); axis(2, cex.axis = cex); box()
  mtext("PANSS total score", side = 2, line = 2.6, cex = 0.85 * cex)
  axis(4, at = mp(seq(0, 1, 0.2)), labels = seq(0, 1, 0.2), cex.axis = cex)
  mtext(if (type == "surv") "Probability of still attending" else "Probability of dropping out",
        side = 4, line = 2.6, cex = 0.85 * cex)
  if (!is.null(tl) && nrow(tl)) {
    if (all(is.finite(c(tl$low, tl$upp))))
      graphics::polygon(c(tl$week, rev(tl$week)), c(tl$low, rev(tl$upp)), col = .dp_col$fitband, border = NA)
    lines(tl$week, tl$fit, col = .dp_col$fit, lwd = 2)
  }
  points(obs$week, obs$PANSS, pch = 16, cex = 1.1 * cex, col = .dp_col$obs)
  abline(v = last, lty = 3)
  y  <- if (type == "surv") ev$surv else ev$cif
  yl <- if (type == "surv") ev$surv_low else ev$cif_low
  yu <- if (type == "surv") ev$surv_upp else ev$cif_upp
  graphics::polygon(c(ev$time, rev(ev$time)), mp(c(yl, rev(yu))), col = .dp_col$band, border = NA)
  lines(ev$time, mp(y), lwd = 2.5, col = .dp_col$prob)
  if (!is.na(target)) abline(v = target, lty = 2, col = .dp_col$target, lwd = 1.5)
  if (!is.null(point)) {               # the reported (single-time) prediction, with its 95% interval
    pv <- if (type == "surv") 1 - unlist(point[c("cif", "cif_upp", "cif_low")]) else unlist(point[c("cif", "cif_low", "cif_upp")])
    graphics::segments(point$time, mp(pv[2]), point$time, mp(pv[3]), col = .dp_col$target, lwd = 2)
    graphics::points(point$time, mp(pv[1]), pch = 18, cex = 1.6 * cex, col = .dp_col$target)
  }
  if (!is.null(long_note)) mtext(long_note, side = 1, line = 3.4, cex = 0.6 * cex, col = "grey30")
  invisible(NULL)
}

dp_plot_longitudinal <- function(obs, traj, last, main = "Fitted PANSS trajectory", long_note = NULL) {
  yv <- c(obs$PANSS, if (!is.null(traj)) c(traj$fit, traj$low, traj$upp)); yv <- yv[is.finite(yv)]
  plot(NA, xlim = c(0, DP_HORIZON), ylim = range(yv) + c(-3, 3), xlab = "Week", ylab = "PANSS total score",
       main = main, xaxt = "n")
  axis(1, at = 0:DP_HORIZON)
  if (!is.null(traj)) {
    if (all(is.finite(c(traj$low, traj$upp))))
      graphics::polygon(c(traj$week, rev(traj$week)), c(traj$low, rev(traj$upp)), col = .dp_col$band, border = NA)
    lines(traj$week, traj$fit, col = .dp_col$fit, lwd = 2.5)
  }
  points(obs$week, obs$PANSS, pch = 16, cex = 1.2)
  abline(v = last, lty = 3)
  legend("topleft", c("Observed", "Fitted (subject-specific)"), pch = c(16, NA), lty = c(NA, 1),
         col = c("black", .dp_col$fit), lwd = c(NA, 2.5), bty = "n", cex = 0.85)
  if (!is.null(long_note)) mtext(long_note, side = 1, line = 3.4, cex = 0.6, col = "grey30")
}

## 100 faces; round(100 * risk) in red with a frown, the rest in blue with a smile.
dp_plot_smiley <- function(risk, window_label = "") {
  n_red <- round(100 * risk)
  op <- par(mar = c(1, 1, 3.2, 1)); on.exit(par(op))
  plot(NA, xlim = c(0, 10), ylim = c(0, 10), asp = 1, axes = FALSE, xlab = "", ylab = "",
       main = sprintf("Risk = %s%%", format(round(100 * risk, 1), nsmall = 0)))
  if (nzchar(window_label)) mtext(window_label, side = 3, line = 0.2, cex = 0.8)
  th <- seq(0, 2 * pi, length.out = 60)
  for (k in 0:99) {
    cx <- (k %% 10) + 0.5; cy <- 9.5 - (k %/% 10)
    red <- k < n_red
    col <- if (red) "#d73027" else "#4575b4"
    graphics::polygon(cx + 0.42 * cos(th), cy + 0.42 * sin(th), col = col, border = "grey25")
    points(cx + c(-0.15, 0.15), cy + c(0.12, 0.12), pch = 16, cex = 0.45, col = "white")
    ph <- seq(pi * 1.15, pi * 1.85, length.out = 15)
    if (red) lines(cx + 0.22 * cos(ph), cy - 0.22 - 0.2 * sin(ph), col = "white", lwd = 1.5)
    else     lines(cx + 0.22 * cos(ph), cy + 0.1 + 0.2 * sin(ph), col = "white", lwd = 1.5)
  }
  invisible(NULL)
}

## AUC against landmark: validation half (with 95% CI) and apparent (development half).
dp_plot_auc <- function(perf) {
  v <- perf[perf$Half == "Validation", ]; a <- perf[perf$Half == "Apparent (development)", ]
  v <- v[order(v$Landmark), ]; a <- a[order(a$Landmark), ]
  plot(NA, xlim = c(-0.5, 6.5), ylim = c(0.4, 0.75), xlab = "Landmark (week)", ylab = "AUC for dropout by week 8",
       xaxt = "n", main = "Discrimination by landmark (JMbayes2)")
  axis(1, at = DP_LANDMARKS); abline(h = 0.5, lty = 3, col = "grey50")
  segments(v$Landmark, v$AUC_low, v$Landmark, v$AUC_high, col = "#2ca02c", lwd = 2)
  lines(v$Landmark, v$AUC, col = "#2ca02c", lwd = 1.5); points(v$Landmark, v$AUC, pch = 16, col = "#2ca02c", cex = 1.2)
  lines(a$Landmark, a$AUC, col = "grey40", lty = 2); points(a$Landmark, a$AUC, pch = 4, col = "grey40", cex = 1.2)
  legend("topleft", c("Validation half (95% CI)", "Apparent (development half)"), col = c("#2ca02c", "grey40"),
         pch = c(16, 4), lty = c(1, 2), bty = "n", cex = 0.9)
}

## ----------------------------------------------------------- the bundle ---
dp_check_bundle <- function(b) {
  need <- c("fit", "meta", "examples", "performance", "template")
  if (!is.list(b) || !all(need %in% names(b)))
    stop("This is not an app bundle: it must be a list with ", paste(need, collapse = ", "),
         ". Create it with R/40_examples_app.R.")
  if (!inherits(b$fit, "jm")) stop("The 'fit' in the bundle is not a JMbayes2 'jm' object.")
  b
}
