## ===========================================================================
##  m10_placebo.R  -  MARDER only: when and why placebo / active patients drop
##  out. Descriptive timing, discrete-time cloglog hazard models, last-visit
##  symptom status, time-dependent symptom association, early non-response.
##  Base R + survival only. Tables PL*, figure PL*.
## ===========================================================================
MODULE <- "m10_placebo"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

wilson <- function(x, n, z = 1.959964) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p <- x / n; d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(max(0, ctr - hw), min(1, ctr + hw))
}
pct <- function(x, n) 100 * x / n
## cloglog GLM that records convergence / warnings
fit_cll <- function(formula, data, label) {
  wn <- character(0)
  m <- withCallingHandlers(
    stats::glm(formula, data = data, family = stats::binomial(link = "cloglog")),
    warning = function(w) { wn <<- c(wn, conditionMessage(w)); invokeRestart("muffleWarning") })
  note <- character(0)
  if (!m$converged) note <- c(note, "NOT CONVERGED")
  if (m$boundary) note <- c(note, "fit on boundary")
  if (length(wn)) note <- c(note, paste("warnings:", paste(unique(wn), collapse = " | ")))
  se <- sqrt(diag(stats::vcov(m)))
  if (any(!is.finite(se)) || any(se > 20, na.rm = TRUE)) note <- c(note, "very large/undefined SE (sparse cells or separation)")
  say("  ", label, ": converged=", m$converged, " iter=", m$iter, " n=", nobs(m),
      " events=", sum(m$y), if (length(note)) paste0("  NOTES: ", paste(note, collapse = "; ")) else "")
  attr(m, "note") <- if (length(note)) paste(note, collapse = "; ") else ""
  m
}
hr_tab <- function(m, extra = "") {
  s <- summary(m)$coefficients
  data.frame(Term = rownames(s), HR = exp(s[, 1]), HR_low = exp(s[, 1] - 1.959964 * s[, 2]),
             HR_high = exp(s[, 1] + 1.959964 * s[, 2]), logHR = s[, 1], SE = s[, 2], p = s[, 4],
             row.names = NULL)
}
lin_hr <- function(m, w) {            # HR for a linear combination of coefficients
  b <- stats::coef(m); V <- stats::vcov(m); w <- w[names(b)]; w[is.na(w)] <- 0
  est <- sum(w * b); se <- sqrt(as.numeric(t(w) %*% V %*% w))
  c(HR = exp(est), low = exp(est - 1.959964 * se), high = exp(est + 1.959964 * se), logHR = est, SE = se)
}

module_main({
  M <- get_data()$MARDER; sv <- M$surv; lg <- M$long
  lg$PatientID <- as.character(lg$PatientID); sv$PatientID <- as.character(sv$PatientID)
  say("MARDER: n=", nrow(sv), "; dropouts=", sum(sv$Dropout))
  sv$arm <- ifelse(sv$Treatment == "PLACEBO", "Placebo",
            ifelse(sv$Treatment == "HALOPERIDOL", "Haloperidol", "Risperidone"))
  sv$arm <- factor(sv$arm, levels = c("Placebo", "Haloperidol", "Risperidone"))
  sv$pbo <- as.integer(sv$arm == "Placebo")
  sv$grp <- factor(ifelse(sv$pbo == 1, "Placebo", "Active pooled"), levels = c("Placebo", "Active pooled"))
  print(table(sv$RandGroup, sv$arm))
  stopifnot(sum(sv$arm == "Placebo") == 88, sum(sv$arm == "Haloperidol") == 87, sum(sv$arm == "Risperidone") == 345)
  ## own change-from-baseline (PANSS - baseline) so week 0 is defined
  lg$chg <- lg$PANSS - lg$BaselinePANSS
  chk <- lg$week > 0 & !is.na(lg$PANSSChangeFromBaseline)
  say("check: max |PANSSChangeFromBaseline - (PANSS - Baseline)| over visits = ",
      max(abs(lg$PANSSChangeFromBaseline[chk] - lg$chg[chk]), na.rm = TRUE))
  lg$arm <- sv$arm[match(lg$PatientID, sv$PatientID)]
  lg$grp <- sv$grp[match(lg$PatientID, sv$PatientID)]
  lg <- lg[order(lg$PatientID, lg$week), ]
  ARMS <- levels(sv$arm)

  ## ------------------------------------------------------------- A1 -------
  step("A1 dropout by arm", {
    units <- list(
      list("Placebo", sv$arm == "Placebo"),
      list("Haloperidol 20 mg", sv$arm == "Haloperidol"),
      list("Risperidone pooled", sv$arm == "Risperidone"),
      list("Risperidone 2 mg", sv$RandGroup == "RISP 2 MG"),
      list("Risperidone 6 mg", sv$RandGroup == "RISP 6 MG"),
      list("Risperidone 10 mg", sv$RandGroup == "RISP 10 MG"),
      list("Risperidone 16 mg", sv$RandGroup == "RISP 16 MG"))
    A1 <- do.call(rbind, lapply(units, function(u) {
      n <- sum(u[[2]]); x <- sum(sv$Dropout[u[[2]]]); ci <- wilson(x, n)
      data.frame(Arm = u[[1]], n = n, dropouts = x, pct_dropout = pct(x, n),
                 CI_low = 100 * ci[1], CI_high = 100 * ci[2]) }))
    wcsv(A1, "PL1_dropout_by_arm")
  })

  ## ------------------------------------------------------------- A2 -------
  IV <- data.frame(start = c(0, 1, 2, 4, 6), end = c(1, 2, 4, 6, 8))
  IV$label <- sprintf("(%g-%g]", IV$start, IV$end); IV$width <- IV$end - IV$start
  step("A2 timing", {
    A2 <- list()
    for (a in ARMS) {
      d <- sv[sv$arm == a, ]; tot <- sum(d$Dropout); cumS <- 1; cumx <- 0
      for (k in seq_len(nrow(IV))) {
        nr <- sum(d$LastAttended >= IV$start[k]); x <- sum(d$Dropout == 1 & d$IntStart == IV$start[k])
        p <- if (nr) x / nr else NA; ci <- wilson(x, nr)
        cumS <- cumS * (1 - p); cumx <- cumx + x
        A2[[length(A2) + 1]] <- data.frame(Arm = a, Interval = IV$label[k], n_at_risk = nr, dropouts = x,
          cond_prob_pct = 100 * p, CI_low = 100 * ci[1], CI_high = 100 * ci[2],
          share_of_arm_dropouts_pct = if (tot) pct(x, tot) else NA,
          hazard_per_week_pct = 100 * p / IV$width[k],
          cum_dropout_pct_KM = 100 * (1 - cumS), cum_dropout_pct_crude = pct(cumx, nrow(d)),
          Note = if (nr < 20 || x < 5) "sparse (<20 at risk or <5 events)" else "")
      }
    }
    A2 <- do.call(rbind, A2); wcsv(A2, "PL2_timing")
  })

  ## person-interval data ----------------------------------------------------
  pi_list <- list()
  lgk <- split(lg, lg$PatientID)
  for (i in seq_len(nrow(sv))) {
    s <- sv[i, ]; g <- lgk[[s$PatientID]]
    for (k in seq_len(nrow(IV))) {
      if (s$LastAttended < IV$start[k]) next
      r <- g[g$week == IV$start[k], ]
      prev <- g[g$week < IV$start[k], ]; prev <- if (nrow(prev)) prev[nrow(prev), ] else NULL
      if (nrow(r) != 1) { say("  missing visit row for ", s$PatientID, " week ", IV$start[k]); next }
      pi_list[[length(pi_list) + 1]] <- data.frame(PatientID = s$PatientID, arm = s$arm, pbo = s$pbo,
        interval = IV$label[k], event = as.integer(s$Dropout == 1 && s$IntStart == IV$start[k]),
        chg10 = r$chg / 10, recent10 = if (is.null(prev)) 0 else (r$PANSS - prev$PANSS) / 10,
        base10 = s$BaselinePANSS / 10, PANSS = r$PANSS)
    }
  }
  PI <- do.call(rbind, pi_list)
  PI$interval <- factor(PI$interval, levels = IV$label)
  PI$arm <- factor(PI$arm, levels = c("Risperidone", "Haloperidol", "Placebo"))
  say("person-interval rows=", nrow(PI), " events=", sum(PI$event), " (surv dropouts=", sum(sv$Dropout), ")")
  stopifnot(sum(PI$event) == sum(sv$Dropout))
  say("events by interval x arm:"); print(table(PI$interval, PI$arm, PI$event)[, , "1"])
  sparse_note <- if (any(table(PI$interval[PI$event == 1], PI$arm[PI$event == 1]) < 5))
    "some interval x arm cells have <5 events" else ""
  if (nzchar(sparse_note)) say("  sparse cells: ", sparse_note)
  PI$pboF <- PI$pbo

  ## ------------------------------------------------------------- A3 -------
  step("A3 hazard models", {
    m1 <- fit_cll(event ~ interval + arm, PI, "A3 main model")
    t1 <- hr_tab(m1); t1$Note <- attr(m1, "note"); t1$n_rows <- nobs(m1); t1$events <- sum(m1$y)
    t1$Note[t1$Note == "" & nzchar(sparse_note)] <- ""
    t1$Model_note <- sparse_note
    wcsv(t1, "PL3_hazard_model")
    m0 <- fit_cll(event ~ interval + pboF, PI, "A3 additive placebo-vs-active")
    m2 <- fit_cll(event ~ interval * pboF, PI, "A3 interaction")
    lr <- stats::anova(m0, m2, test = "Chisq")
    LRc <- lr$Deviance[2]; LRdf <- lr$Df[2]; LRp <- lr$`Pr(>Chi)`[2]
    say(sprintf("  LR test interval x placebo: chisq=%.3f df=%d p=%.4f", LRc, LRdf, LRp))
    b <- stats::coef(m2); rows <- list()
    for (k in seq_len(nrow(IV))) {
      w <- setNames(rep(0, length(b)), names(b)); w["pboF"] <- 1
      if (k > 1) w[paste0("interval", IV$label[k], ":pboF")] <- 1
      h <- lin_hr(m2, w)
      nP <- sum(PI$interval == IV$label[k] & PI$pbo == 1); eP <- sum(PI$event[PI$interval == IV$label[k] & PI$pbo == 1])
      nA <- sum(PI$interval == IV$label[k] & PI$pbo == 0); eA <- sum(PI$event[PI$interval == IV$label[k] & PI$pbo == 0])
      rows[[k]] <- data.frame(Interval = IV$label[k], placebo_at_risk = nP, placebo_events = eP,
        active_at_risk = nA, active_events = eA, HR_placebo_vs_active = h["HR"], HR_low = h["low"], HR_high = h["high"],
        logHR = h["logHR"], SE = h["SE"], LR_chisq = LRc, LR_df = LRdf, LR_p = LRp,
        Note = paste(c(attr(m2, "note"), if (eP < 5) "placebo events <5: unstable"), collapse = "; "), row.names = NULL)
    }
    wcsv(do.call(rbind, rows), "PL3b_placebo_HR_by_interval")
    ## reference: single placebo HR vs active pooled
    h0 <- hr_tab(m0); say("  additive placebo-vs-active HR: ", sprintf("%.2f (%.2f-%.2f)", h0$HR[h0$Term == "pboF"],
        h0$HR_low[h0$Term == "pboF"], h0$HR_high[h0$Term == "pboF"]))
  })

  ## ------------------------------------------------------------- A4 -------
  step("A4 attendance figure + log-rank", {
    wk <- BRK
    cols <- c(Placebo = "#C0392B", Haloperidol = "#2C7FB8", Risperidone = "#2E8B57")
    prop <- sapply(ARMS, function(a) sapply(wk, function(w) mean(sv$LastAttended[sv$arm == a] >= w)))
    rownames(prop) <- wk; print(round(prop, 3))
    png_open("PL1_attendance")
    par(mar = c(4.5, 4.5, 3, 1))
    plot(NA, xlim = c(0, 8), ylim = c(min(prop) - 0.05, 1), xlab = "Week", ylab = "Proportion still attending",
         main = "MARDER: attendance by arm", xaxt = "n")
    axis(1, at = wk)
    for (a in ARMS) lines(wk, prop[, a], type = "s", col = cols[a], lwd = 2.5)
    for (a in ARMS) points(wk, prop[, a], pch = 16, col = cols[a], cex = 0.8)
    legend("bottomleft", legend = sprintf("%s (n=%d)", ARMS, as.integer(table(sv$arm))), col = cols, lwd = 2.5, bty = "n")
    et <- if ("evtime" %in% names(sv)) sv$evtime else ifelse(sv$Dropout == 1, (sv$IntStart + sv$IntEnd) / 2, 8)
    say("  log-rank event-time column: evtime (EVTIME_MODE=", EVTIME_MODE, ")")
    sd <- survival::survdiff(survival::Surv(et, sv$Dropout) ~ sv$pbo)
    p <- 1 - stats::pchisq(sd$chisq, 1)
    say(sprintf("  LOG-RANK placebo vs pooled active (midpoint times): chi-square=%.3f df=1 p=%.4g; obs/exp placebo=%d/%.1f active=%d/%.1f",
                sd$chisq, p, sd$obs[2], sd$exp[2], sd$obs[1], sd$exp[1]))
    ## sd groups sorted by pbo value: 0 (active) then 1 (placebo)
    mtext(sprintf("Log-rank placebo vs active: chi2 = %.2f, p = %.3g", sd$chisq, p), 3, 0, cex = 0.8)
    dev.off()
    pt <- data.frame(week = wk, prop)
    wcsv(data.frame(Week = wk, Placebo = prop[, 1], Haloperidol = prop[, 2], Risperidone = prop[, 3],
                    LogRank_chisq = sd$chisq, LogRank_p = p), "PL1_attendance_data")
  })

  ## ------------------------------------------------------------- B1 -------
  step("B1 last visit status", {
    lastv <- lapply(split(lg, lg$PatientID), function(g) {
      g <- g[order(g$week), ]; n <- nrow(g)
      if (n < 2) return(data.frame(PatientID = g$PatientID[1], has_post = FALSE))
      data.frame(PatientID = g$PatientID[1], has_post = TRUE, base = g$BaselinePANSS[n], chg = g$chg[n],
                 cgi = g$CGI_Severity[n], step = g$PANSS[n] - g$PANSS[n - 1], lastwk = g$week[n])
    })
    L <- do.call(rbind, lapply(lastv, function(z) merge(z, data.frame(base = NA, chg = NA, cgi = NA, step = NA, lastwk = NA)[0, ], all = TRUE)))
    L <- do.call(rbind, lapply(lastv, function(z) { for (nm in c("base","chg","cgi","step","lastwk")) if (!nm %in% names(z)) z[[nm]] <- NA; z[, c("PatientID","has_post","base","chg","cgi","step","lastwk")] }))
    L <- merge(L, sv[, c("PatientID", "arm", "Dropout")], by = "PatientID")
    L$grp <- ifelse(L$arm == "Placebo", "Placebo", ifelse(L$arm == "Haloperidol", "Haloperidol", "Risperidone pooled"))
    rows <- list()
    for (a in c("Placebo", "Haloperidol", "Risperidone pooled")) for (dr in c(1, 0)) {
      g <- L[L$grp == a & L$Dropout == dr, ]; h <- g[g$has_post, ]
      rows[[length(rows) + 1]] <- data.frame(Arm = a, Status = if (dr) "Dropout" else "Completer",
        n_total = nrow(g), n_left_after_baseline_only = sum(!g$has_post), n_analysed = nrow(h),
        mean_baseline_PANSS = mean(h$base), mean_chg_last = mean(h$chg), SD_chg_last = sd(h$chg),
        pct_worse_than_baseline = pct(sum(h$chg > 0), nrow(h)),
        pct_responder_ge20 = pct(sum(h$chg <= -0.2 * h$base), nrow(h)),
        mean_CGI_last = mean(h$cgi, na.rm = TRUE), mean_change_last_two_visits = mean(h$step),
        SD_change_last_two_visits = sd(h$step), mean_last_week = mean(h$lastwk))
    }
    B1 <- do.call(rbind, rows)
    wcsv(B1, "PL4_last_visit_status")
  })

  ## ------------------------------------------------------------- B2 -------
  step("B2 trajectories", {
    lg$status <- ifelse(lg$arm == "Placebo", "P", "A")
    lg$dr <- sv$Dropout[match(lg$PatientID, sv$PatientID)]
    png_open("PL2_trajectories", w = 2400, h = 1200)
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
    allm <- tapply(lg$PANSS, list(lg$week, lg$status, lg$dr), mean, na.rm = TRUE)
    yr <- range(allm, na.rm = TRUE); yr <- yr + c(-4, 4)
    for (pn in c("P", "A")) {
      d <- lg[lg$status == pn, ]
      plot(NA, xlim = c(0, 8.4), ylim = yr, xlab = "Week", ylab = "Mean PANSS (observed visits)", xaxt = "n",
           main = if (pn == "P") "Placebo" else "Active pooled (haloperidol + risperidone)")
      axis(1, at = BRK)
      for (dr in c(1, 0)) {
        dd <- d[d$dr == dr, ]; mu <- tapply(dd$PANSS, dd$week, mean); nn <- tapply(dd$PANSS, dd$week, length)
        col <- if (dr) "#C0392B" else "#2E8B57"; w <- as.numeric(names(mu))
        lines(w, mu, col = col, lwd = 2.5, type = "b", pch = 16)
        text(w, mu + if (dr) -2.5 else 2.5, nn, cex = 0.55, col = col)
      }
      legend("topright", c("Dropouts", "Completers"), col = c("#C0392B", "#2E8B57"), lwd = 2.5, pch = 16, bty = "n")
    }
    dev.off()
    ## data behind the figure
    out <- aggregate(PANSS ~ week + status + dr, lg, function(x) c(mean = mean(x), n = length(x)))
    out <- data.frame(week = out$week, arm = ifelse(out$status == "P", "Placebo", "Active pooled"),
                      dropout = out$dr, mean_PANSS = out$PANSS[, "mean"], n = out$PANSS[, "n"])
    wcsv(out, "PL2_trajectories_data")
  })

  ## ------------------------------------------------------------- B3 -------
  step("B3 symptom hazard", {
    m <- fit_cll(event ~ interval + pboF + chg10 + recent10 + base10 + pboF:chg10, PI, "B3 symptom model")
    mr <- fit_cll(event ~ interval + pboF + chg10 + recent10 + base10, PI, "B3 no interaction")
    lr <- stats::anova(mr, m, test = "Chisq")
    LRc <- lr$Deviance[2]; LRp <- lr$`Pr(>Chi)`[2]
    say(sprintf("  LR test placebo:chg10 interaction: chisq=%.3f df=1 p=%.4f", LRc, LRp))
    t <- hr_tab(m); t$Note <- attr(m, "note"); t$events <- sum(m$y); t$n_rows <- nobs(m)
    t$Row_type <- "coefficient"
    b <- stats::coef(m)
    ww <- function(nm) { w <- setNames(rep(0, length(b)), names(b)); w[nm] <- 1; w }
    ha <- lin_hr(m, ww("chg10")); hp <- lin_hr(m, ww(c("chg10", "pboF:chg10")))
    sp <- function(lbl, h) data.frame(Term = lbl, HR = h["HR"], HR_low = h["low"], HR_high = h["high"], logHR = h["logHR"],
                                      SE = h["SE"], p = 2 * stats::pnorm(-abs(h["logHR"] / h["SE"])),
                                      Note = attr(m, "note"), events = sum(m$y), n_rows = nobs(m),
                                      Row_type = "derived: HR per +10 PANSS worse change", row.names = NULL)
    t <- rbind(t, sp("chg10 within ACTIVE", ha), sp("chg10 within PLACEBO", hp))
    t$LR_interaction_chisq <- LRc; t$LR_interaction_df <- 1; t$LR_interaction_p <- LRp
    wcsv(t, "PL5_symptom_hazard")
    say(sprintf("  HR per +10 change: active %.2f (%.2f-%.2f); placebo %.2f (%.2f-%.2f)",
                ha["HR"], ha["low"], ha["high"], hp["HR"], hp["low"], hp["high"]))
  })

  ## ------------------------------------------------------------- B4 -------
  step("B4 early response", {
    w2 <- lg[lg$week == 2, c("PatientID", "chg", "BaselinePANSS")]
    d <- merge(sv[sv$LastAttended >= 2, c("PatientID", "grp", "Dropout")], w2, by = "PatientID")
    d$resp <- d$chg <= -0.2 * d$BaselinePANSS
    say("  week-2 attendees: ", nrow(d))
    rows <- list()
    for (g in levels(sv$grp)) {
      dg <- d[d$grp == g, ]; N <- nrow(dg)
      for (cl in c("Non-responder", "Responder")) {
        x <- dg[dg$resp == (cl == "Responder"), ]; n <- nrow(x); ci <- wilson(n, N)
        dd <- sum(x$Dropout); cj <- wilson(dd, n)
        rows[[length(rows) + 1]] <- data.frame(Group = g, Week2_class = cl, n_attending_wk2_in_group = N,
          n = n, pct_of_group = pct(n, N), pct_CI_low = 100 * ci[1], pct_CI_high = 100 * ci[2],
          later_dropouts = dd, pct_later_dropout = pct(dd, n), dropout_CI_low = 100 * cj[1], dropout_CI_high = 100 * cj[2],
          Note = if (n < 20 || dd < 5) "sparse" else "")
      }
      ft <- tryCatch(stats::fisher.test(table(dg$resp, dg$Dropout))$p.value, error = function(e) NA)
      rows[[length(rows)]]$Fisher_p_resp_vs_nonresp_dropout <- ft
      rows[[length(rows) - 1]]$Fisher_p_resp_vs_nonresp_dropout <- ft
    }
    wcsv(do.call(rbind, rows), "PL6_early_response")
  })
})
