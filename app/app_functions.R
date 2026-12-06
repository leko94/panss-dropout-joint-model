## ===========================================================================
##  app_functions.R  -  prediction and plotting functions for the PANSS
##  dynamic-prediction app. Sourced by app.R, and ALSO by the pipeline module
##  refit_v3/scripts/m11_examples_app.R, so the example figures and the app
##  use exactly the same code.
##
##  Prediction rule (the one the validation evaluated; do not change):
##    newdata  = the patient's visits up to the last time used
##    evtime   = that last time (1e-3 if it is 0)
##    Dropout  = 0
##    PatientID = a factor
##    predict(fit, newdata, process = "event", times = <grid>, n_samples = M,
##            cores = 1, seed = 2026)
##  pred is the cumulative incidence of dropout by each time, given no dropout
##  up to the last time. Event-free probability = 1 - pred; its 95% band is
##  (1 - upp, 1 - low).
##
##  Base R graphics only. All functions are prefixed dp_ (dynamic prediction).
## ===========================================================================

DP_HORIZON  <- 8        # end of follow-up in the training trial
DP_SEED     <- 2026
DP_EPS      <- 1e-3     # evtime used when the last time is 0
DP_NGRID    <- 25       # points in the prediction grid
DP_PANSS    <- c(30, 210)   # admissible PANSS total scores
DP_COLS     <- c("week", "PANSS", "Hal", "Dose")

## ---------------------------------------------------------------- input ---

## Read a subject CSV with the separator, decimal and quote chosen in the UI.
dp_read_csv <- function(path, sep = ",", dec = ".", quote = "\"") {
  utils::read.table(path, header = TRUE, sep = sep, dec = dec, quote = quote,
                    stringsAsFactors = FALSE, strip.white = TRUE, check.names = FALSE,
                    comment.char = "", fill = FALSE)
}

## Check a subject's data. Returns list(data = cleaned data frame or NULL,
## error = readable message or NULL). Required columns: week, PANSS, Hal, Dose.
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
    if (any(is.na(x))) return(fail("Column '", v, "' must be numeric with no missing values (check the Separator and Decimal settings)."))
    d[[v]] <- x
  }
  if (any(d$week < 0)) return(fail("Weeks must be 0 or larger."))
  if (nrow(d) > 1 && any(diff(d$week) <= 0)) return(fail("Weeks must be strictly increasing (one row per visit, in time order)."))
  if (any(d$PANSS < DP_PANSS[1] | d$PANSS > DP_PANSS[2]))
    return(fail("PANSS total scores must be between ", DP_PANSS[1], " and ", DP_PANSS[2], "."))
  if (any(!d$Hal %in% c(0, 1))) return(fail("Hal must be 0 (not haloperidol) or 1 (haloperidol)."))
  if (any(d$Dose < 0)) return(fail("Dose must be 0 or larger (mg; 0 for placebo)."))
  if (length(unique(d$Hal)) > 1 || length(unique(d$Dose)) > 1)
    return(fail("Hal and Dose are treatment characteristics and must be the same on every row."))
  if (max(d$week) > DP_HORIZON)
    return(fail("Visits after week ", DP_HORIZON, " are outside the follow-up of the training data."))
  keep <- intersect(c("PatientID", DP_COLS), names(d))
  list(data = d[, keep, drop = FALSE], error = NULL)
}

## Warnings for treatments the training trial (PEUSKENS: risperidone 1, 4, 8, 12,
## 16 mg and haloperidol 10 mg; no placebo) did not cover. Returns a character
## vector of notes (one per rule that applies) or NULL.
## Placebo (dose 0, not haloperidol) lies outside the development data AND the fitted dose effect
## points the wrong way for it (placebo gets the LOWEST risk although placebo patients left most
## often), so the application gives no prediction for it at all.
dp_is_placebo <- function(Hal, Dose) isTRUE(Hal[1] == 0 && Dose[1] == 0)
DP_PLACEBO_MSG <- paste("No prediction for placebo. The model was developed in a trial without a placebo arm,",
  "and its dose effect gives placebo (dose 0) the lowest predicted risk, whereas in the external trial with a",
  "placebo arm 67% of placebo patients left before week 8 against a mean prediction of 24%. A prediction for a",
  "placebo patient would be wrong in direction, not merely too low.")
dp_extrapolation_note <- function(Hal, Dose, ref_dose = NULL) {
  Hal <- Hal[1]; Dose <- Dose[1]; out <- character(0)
  if (Dose == 0 && Hal == 0)
    out <- c(out, DP_PLACEBO_MSG)
  if (Hal == 1 && abs(Dose - 10) > 1e-6)
    out <- c(out, "Haloperidol was trained at 10 mg only; other doses are extrapolated.")
  if (Hal == 0 && Dose > 0 && (Dose < 1 || Dose > 16))
    out <- c(out, "Dose outside the training range (1-16 mg); the prediction is extrapolated.")
  if (Hal == 0 && !is.null(ref_dose) && length(ref_dose) == 1 && is.finite(ref_dose) && abs(Dose - ref_dose) < 1e-6)
    out <- c(out, paste0("Flexible-dose arm: dose set to the training mean (", round(ref_dose, 2), " mg)."))
  if (length(out)) out else NULL
}

## ---------------------------------------------------------- the settings ---

## Which rows and which "last time" a prediction uses.
##   obs        number of observations (first obs rows, in week order)
##   lasttime   user value or NA; force_after as in the original app
## Returns list(nd = rows used, last_data = last data time, last = last time,
##              note = optional message)
dp_prepare <- function(pat, obs, lasttime = NA, force_after = FALSE) {
  pat <- pat[order(pat$week), ]
  obs <- max(1L, min(as.integer(obs), nrow(pat)))
  nd  <- pat[seq_len(obs), , drop = FALSE]
  last_data <- max(nd$week)
  note <- NULL
  last <- if (is.na(lasttime)) last_data else if (isTRUE(force_after)) lasttime else min(lasttime, last_data)
  if (!is.na(lasttime) && lasttime < 0) stop("'Last time point without event' must be 0 or larger.")
  if (last < last_data) {
    ## the patient is event-free up to `last` only; later visits are not used
    nd <- nd[nd$week <= last, , drop = FALSE]
    if (!nrow(nd)) stop("No observation at or before the last time point without event (", last, ").")
    note <- paste0("Observations after week ", last, " were not used (last time without event = ", last, ").")
  }
  if (last > DP_HORIZON) stop("The last time point cannot be after week ", DP_HORIZON, ".")
  list(nd = nd, last_data = last_data, last = last, note = note)
}

## The prediction grid. Starts at the last time, ends at max(horizon, window
## target), capped at DP_HORIZON; the horizon and the target are always in it.
## Returns list(times, H, target, warn).
dp_grid <- function(last, horizon = DP_HORIZON, window = NA, n = DP_NGRID) {
  if (is.na(horizon) || horizon <= 0) stop("'Target horizon time' must be a positive number of weeks.")
  if (!is.na(window) && window <= 0) stop("'Target window time' must be positive.")
  warn <- NULL
  target <- if (is.na(window)) NA_real_ else last + window
  want <- max(horizon, target, na.rm = TRUE)
  if (want > DP_HORIZON + 1e-9) {
    warn <- paste0("Predictions beyond week ", DP_HORIZON, " are not available (end of follow-up in the training data); the horizon was capped at week ", DP_HORIZON, ".")
    horizon <- min(horizon, DP_HORIZON); if (!is.na(target)) target <- min(target, DP_HORIZON)
    want <- DP_HORIZON
  }
  if (want <= last + 1e-9)
    stop("The target time (week ", signif(want, 4), ") must be after the last time point (week ", signif(last, 4),
         "). Increase the horizon or window, or use fewer observations.")
  t0 <- max(last, DP_EPS)
  times <- sort(unique(round(c(seq(t0, want, length.out = n), horizon, target[!is.na(target)]), 8)))
  list(times = times, H = horizon, target = target, warn = warn)
}

## --------------------------------------------------------------- predict ---

## Event prediction. `nd` = the patient's rows used (week, PANSS, Hal, Dose, optional PatientID),
## `last` = the last time. Returns data frame time, cif, cif_low, cif_upp, surv,
## surv_low, surv_upp, starting with a row at the last time (cif = 0).
dp_predict_event <- function(fit, nd, last, times, M = 200, id = "patient") {
  evt <- max(last, DP_EPS)
  nd <- data.frame(PatientID = factor(id), week = nd$week, PANSS = nd$PANSS,
                   Hal = nd$Hal, Dose = nd$Dose, evtime = evt, Dropout = 0)
  tt <- sort(unique(times[times > evt + 1e-9]))     # strictly after the last time
  if (!length(tt)) stop("no prediction times after the last time point")
  r <- predict(fit, newdata = nd, process = "event", times = tt, n_samples = as.integer(M),
               cores = 1, seed = DP_SEED)
  d <- data.frame(id = as.character(r$id), time = as.numeric(r$times), cif = as.numeric(r$pred),
                  low = as.numeric(r$low), upp = as.numeric(r$upp))
  d <- d[d$id == id & d$time > evt + 1e-9, , drop = FALSE]
  d <- d[order(d$time), ]; d <- d[!duplicated(d$time), ]
  if (!nrow(d) || max(d$time) < max(tt) - 1e-6) stop("the prediction did not reach the requested time (week ", max(tt), ")")
  d <- rbind(data.frame(id = id, time = evt, cif = 0, low = 0, upp = 0), d)
  d[, c("cif", "low", "upp")] <- lapply(d[, c("cif", "low", "upp")], function(x) pmin(pmax(x, 0), 1))
  data.frame(time = d$time, cif = d$cif, cif_low = d$low, cif_upp = d$upp,
             surv = 1 - d$cif, surv_low = 1 - d$upp, surv_upp = 1 - d$low)
}

## Pull a longitudinal prediction apart without assuming exact column names:
## accepts a data frame or a list of data frames (newdata, newdata2).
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

## Fitted subject-specific PANSS trajectory. Never fails the caller: returns
## list(traj = data frame or NULL, note = message or NULL).
dp_predict_long <- function(fit, nd, last, grid = seq(0, DP_HORIZON, by = 0.1), M = 200, id = "patient") {
  evt <- max(last, DP_EPS)
  nd <- data.frame(PatientID = factor(id), week = nd$week, PANSS = nd$PANSS,
                   Hal = nd$Hal, Dose = nd$Dose, evtime = evt, Dropout = 0)
  tv <- tryCatch(fit$model_info$var_names$time_var, error = function(e) NULL)
  if (is.null(tv) || !length(tv)) tv <- "week"
  try_times <- list(grid, grid[grid > evt])           # some versions only accept future times
  err <- NULL
  for (tt in try_times) {
    r <- tryCatch(predict(fit, newdata = nd, process = "longitudinal", times = tt,
                          return_newdata = TRUE, n_samples = as.integer(M)),
                  error = function(e) { err <<- conditionMessage(e); NULL })
    if (is.null(r)) next
    d <- tryCatch(dp_parse_long(r, tv), error = function(e) { err <<- conditionMessage(e); NULL })
    if (!is.null(d)) return(list(traj = d, note = NULL))
  }
  list(traj = NULL, note = paste0("The fitted trajectory is not available (", err, "); only the observed points are drawn."))
}

## ----------------------------------------------------------------- plots ---

.dp_col <- list(obs = "black", fit = "#1f4e9c", band = grDevices::adjustcolor("grey50", 0.35),
                prob = "black", target = "red3", fitband = grDevices::adjustcolor("#1f4e9c", 0.15))

## The classic dynamic-prediction figure: PANSS (left axis) up to the last
## time, event-free probability (right axis, 0-1) after it.
##   obs   data frame week, PANSS (rows used)
##   traj  fitted trajectory (dp_predict_long()$traj) or NULL
##   ev    dp_predict_event() result;  type "surv" or "cumInc"
##   last  last time;  target optional time for the red dashed line
dp_plot_dynamic <- function(obs, traj, ev, last, type = "surv", target = NA, main = "",
                            long_note = NULL, cex = 1) {
  tl <- traj[traj$week <= last + 1e-9, ]
  yv <- c(obs$PANSS, if (!is.null(tl) && nrow(tl)) c(tl$fit, tl$low, tl$upp))
  yv <- yv[is.finite(yv)]
  ylo <- floor((min(yv) - 5) / 10) * 10; yhi <- ceiling((max(yv) + 5) / 10) * 10
  if (yhi - ylo < 30) yhi <- ylo + 30
  mp <- function(p) ylo + p * (yhi - ylo)            # probability -> left-axis units
  plot(NA, xlim = c(0, DP_HORIZON), ylim = c(ylo, yhi), xlab = "Week", ylab = "", main = main,
       axes = FALSE, cex.main = 0.95 * cex, cex.lab = cex, cex.axis = cex)
  axis(1, at = 0:DP_HORIZON, cex.axis = cex); axis(2, cex.axis = cex); box()
  mtext("PANSS total score", side = 2, line = 2.6, cex = 0.85 * cex)
  axis(4, at = mp(seq(0, 1, 0.2)), labels = seq(0, 1, 0.2), cex.axis = cex)
  mtext(if (type == "surv") "Probability of still attending" else "Probability of dropping out",
        side = 4, line = 2.6, cex = 0.85 * cex)
  ## fitted trajectory up to the last time
  if (!is.null(tl) && nrow(tl)) {
    if (all(is.finite(c(tl$low, tl$upp))))
      graphics::polygon(c(tl$week, rev(tl$week)), c(tl$low, rev(tl$upp)), col = .dp_col$fitband, border = NA)
    lines(tl$week, tl$fit, col = .dp_col$fit, lwd = 2)
  }
  points(obs$week, obs$PANSS, pch = 16, cex = 1.1 * cex, col = .dp_col$obs)
  abline(v = last, lty = 3)
  ## event-free probability (or its complement) after the last time
  y  <- if (type == "surv") ev$surv else ev$cif
  yl <- if (type == "surv") ev$surv_low else ev$cif_low
  yu <- if (type == "surv") ev$surv_upp else ev$cif_upp
  graphics::polygon(c(ev$time, rev(ev$time)), mp(c(yl, rev(yu))), col = .dp_col$band, border = NA)
  lines(ev$time, mp(y), lwd = 2.5, col = .dp_col$prob)
  if (!is.na(target)) abline(v = target, lty = 2, col = .dp_col$target, lwd = 1.5)
  if (!is.null(long_note)) mtext(long_note, side = 1, line = 3.4, cex = 0.6 * cex, col = "grey30")
  invisible(NULL)
}

## Fitted subject trajectory with a band, observed points, dotted line at the last time.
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
    ph <- seq(pi * 1.15, pi * 1.85, length.out = 15)          # lower half-circle angles
    if (red) lines(cx + 0.22 * cos(ph), cy - 0.22 - 0.2 * sin(ph), col = "white", lwd = 1.5)   # frown (n-shaped)
    else     lines(cx + 0.22 * cos(ph), cy + 0.1 + 0.2 * sin(ph), col = "white", lwd = 1.5)    # smile (u-shaped)
  }
  invisible(NULL)
}

## AUC against landmark by trial with 95% CI bars (performance table of the bundle).
dp_plot_auc <- function(perf) {
  trials <- unique(perf$Trial); cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")[seq_along(trials)]
  lm <- sort(unique(perf$Landmark)); off <- (seq_along(trials) - mean(seq_along(trials))) * 0.12
  ylim <- range(c(0.4, 1, perf$AUC_low, perf$AUC_high), na.rm = TRUE)
  plot(NA, xlim = range(lm) + c(-0.5, 0.5), ylim = c(min(0.4, ylim[1]), min(1, ylim[2])),
       xlab = "Landmark (week)", ylab = "AUC for dropout by week 8", xaxt = "n", main = "Discrimination by landmark")
  axis(1, at = lm); abline(h = 0.5, lty = 3, col = "grey50")
  for (i in seq_along(trials)) {
    p <- perf[perf$Trial == trials[i], ]; p <- p[order(p$Landmark), ]
    x <- p$Landmark + off[i]
    ok <- is.finite(p$AUC_low) & is.finite(p$AUC_high)
    if (any(ok)) segments(x[ok], p$AUC_low[ok], x[ok], p$AUC_high[ok], col = cols[i], lwd = 1.5)
    lines(x, p$AUC, col = cols[i], lwd = 1.5); points(x, p$AUC, pch = 16, col = cols[i], cex = 1.1)
  }
  legend("topright", trials, col = cols, pch = 16, lwd = 1.5, bty = "n", cex = 0.9)
}

## ----------------------------------------------------------- the bundle ---
dp_check_bundle <- function(b) {
  need <- c("fit", "meta", "examples", "performance", "template")
  if (!is.list(b) || !all(need %in% names(b)))
    stop("This is not an app bundle: it must be a list with ", paste(need, collapse = ", "),
         ". Create it with refit_v3/scripts/m11_examples_app.R.")
  if (!inherits(b$fit, "jm")) stop("The 'fit' in the bundle is not a JMbayes2 'jm' object.")
  b
}
