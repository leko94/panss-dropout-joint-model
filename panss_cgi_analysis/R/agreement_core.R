## ===========================================================================
## agreement_core.R  -  PANSS and CGI-Severity agreement (plan section 4, A1-A4).
## run_agreement(ag, tag, link = NULL): ag has PatientKey, Trial, Site, week, PANSS, CGI.
## If link is NULL the equipercentile linking is estimated from ag (pooled over its
## trials) and saved; otherwise the given linking is used (stage 4, external trials).
## Tables go to 06_report/tables with the suffix tag; figures to 06_report/figures.
## ===========================================================================
cluster_boot <- function(dat, stat, B = N_BOOT, seed = SEED_BOOT) {
  ids <- split(seq_len(nrow(dat)), dat$PatientKey); n <- length(ids)
  set.seed(seed)
  est <- stat(dat)
  bs <- replicate(B, { i <- unlist(ids[sample.int(n, n, replace = TRUE)], use.names = FALSE); stat(dat[i, , drop = FALSE]) })
  bs <- matrix(bs, ncol = B)
  ci <- apply(bs, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  data.frame(est = est, lo = ci[1, ], hi = ci[2, ])
}
sp <- function(x, y) suppressWarnings(stats::cor(x, y, method = "spearman", use = "complete.obs"))
kappa2 <- function(a, b, lev) {              # Cohen's kappa (unweighted) for two factors
  t <- table(factor(a, lev), factor(b, lev)); n <- sum(t); if (n == 0) return(NA_real_)
  po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2; (po - pe) / (1 - pe)
}
fmt3 <- function(x) sprintf("%.3f", x)
ci_txt <- function(r) sprintf("%.3f (%.3f to %.3f)", r$est, r$lo, r$hi)

## equipercentile linking: PANSS value at the CGI level's mid-percentile rank
link_fit <- function(P, C) {
  ok <- !is.na(P) & !is.na(C); P <- P[ok]; C <- C[ok]
  f <- tabulate(C, nbins = 7) / length(C); Fc <- cumsum(f)
  mid <- c(0, Fc[-7]) + f / 2
  e <- as.numeric(stats::quantile(P, mid, type = 7))
  e[f == 0] <- NA
  e
}
expected_cgi <- function(P, link) {          # inverse of the linking, interpolated, kept within 1-7
  k <- which(!is.na(link)); stats::approx(link[k], k, xout = P, rule = 2, ties = "ordered")$y
}

add_changes <- function(ag) {
  ag <- ag[order(ag$PatientKey, ag$week), ]
  first <- !duplicated(ag$PatientKey)
  b <- ag[first, c("PatientKey", "PANSS", "CGI")]; names(b) <- c("PatientKey", "P0", "C0")
  ag <- merge(ag, b, by = "PatientKey", sort = FALSE); ag <- ag[order(ag$PatientKey, ag$week), ]
  ag$dP_prev <- ag$PANSS - c(NA, head(ag$PANSS, -1)); ag$dC_prev <- ag$CGI - c(NA, head(ag$CGI, -1))
  f2 <- !duplicated(ag$PatientKey); ag$dP_prev[f2] <- NA; ag$dC_prev[f2] <- NA
  ag$dP_base <- ifelse(ag$week > 0, ag$PANSS - ag$P0, NA); ag$dC_base <- ifelse(ag$week > 0, ag$CGI - ag$C0, NA)
  ag
}
dirP <- function(d) ifelse(is.na(d), NA, ifelse(d <= -5, "better", ifelse(d >= 5, "worse", "same")))
dirC <- function(d) ifelse(is.na(d), NA, ifelse(d < 0, "better", ifelse(d > 0, "worse", "same")))

run_agreement <- function(ag, tag, link = NULL) {
  say("---- agreement study: ", tag, " (", length(unique(ag$PatientKey)), " patients, ", nrow(ag), " visits)")
  ag <- add_changes(ag)
  groups <- c(sort(unique(ag$Trial)), if (length(unique(ag$Trial)) > 1) "Pooled")
  sub_of <- function(g) if (g == "Pooled") ag else ag[ag$Trial == g, ]

  ## A1 cross-sectional Spearman, by trial x week and all visits
  a1 <- list()
  for (g in groups) { s <- sub_of(g)
    for (w in c(sort(unique(s$week)), Inf)) {
      ss <- if (is.finite(w)) s[s$week == w, ] else s
      if (sum(!is.na(ss$CGI)) < 20) next
      r <- cluster_boot(ss, function(x) sp(x$PANSS, x$CGI))
      a1[[length(a1) + 1]] <- data.frame(Trial = g, Week = if (is.finite(w)) as.character(w) else "all visits",
        Visits = sum(!is.na(ss$CGI)), Spearman = ci_txt(r))
    } }
  a1 <- do.call(rbind, a1); write_table(a1, paste0("T2a_spearman_", tag),
    caption = paste0("Cross-sectional Spearman correlation of PANSS and CGI-Severity (95% patient-bootstrap interval), ", tag))

  ## A2 equipercentile linking
  if (is.null(link)) {
    link <- link_fit(ag$PANSS, ag$CGI)
    lb <- cluster_boot(ag, function(x) link_fit(x$PANSS, x$CGI))
    bytr <- sapply(sort(unique(ag$Trial)), function(t) { s <- ag[ag$Trial == t, ]; link_fit(s$PANSS, s$CGI) })
    a2 <- data.frame(CGI = 1:7, Label = c("normal", "borderline", "mildly ill", "moderately ill", "markedly ill", "severely ill", "extremely ill"),
                     Visits = tabulate(ag$CGI[!is.na(ag$CGI)], 7),
                     PANSS_pooled = ifelse(is.na(lb$est), "", sprintf("%.0f (%.0f to %.0f)", lb$est, lb$lo, lb$hi)))
    for (t in colnames(bytr)) a2[[paste0("PANSS_", t)]] <- ifelse(is.na(bytr[, t]), "", sprintf("%.0f", bytr[, t]))
    write_table(a2, paste0("T2b_linking_", tag), caption = paste0("Equipercentile linking: PANSS total matching each CGI-Severity level (pooled 95% bootstrap interval), ", tag))
    utils::write.csv(data.frame(CGI = 1:7, PANSS = link), file.path(DIR_AGR, "linking_pooled_stage2.csv"), row.names = FALSE)
  }

  ## A3 change agreement
  a3 <- list(); a3d <- list(); a3r <- list()
  for (g in groups) { s <- sub_of(g)
    for (what in c("prev", "base")) {
      x <- s[!is.na(s[[paste0("dP_", what)]]) & !is.na(s[[paste0("dC_", what)]]), ]
      if (nrow(x) < 20) next
      r <- cluster_boot(x, function(z) sp(z[[paste0("dP_", what)]], z[[paste0("dC_", what)]]))
      dp <- dirP(x[[paste0("dP_", what)]]); dc <- dirC(x[[paste0("dC_", what)]])
      lev <- c("better", "same", "worse")
      k <- cluster_boot(x, function(z) kappa2(dirP(z[[paste0("dP_", what)]]), dirC(z[[paste0("dC_", what)]]), lev))
      opp <- mean((dp == "better" & dc == "worse") | (dp == "worse" & dc == "better"))
      a3[[length(a3) + 1]] <- data.frame(Trial = g, Change = if (what == "prev") "since previous visit" else "since baseline",
        Visits = nrow(x), Spearman = ci_txt(r), SameDirection_pct = sprintf("%.1f", 100 * mean(dp == dc)),
        OppositeDirection_pct = sprintf("%.1f", 100 * opp), Kappa = ci_txt(k))
      tb <- as.data.frame.matrix(table(PANSS = factor(dp, lev), CGI = factor(dc, lev)))
      a3d[[length(a3d) + 1]] <- cbind(Trial = g, Change = what, PANSS_direction = lev, tb)
    }
    last <- s[!duplicated(s$PatientKey, fromLast = TRUE) & s$week > 0, ]
    last <- last[!is.na(last$CGI) & !is.na(last$C0), ]
    if (nrow(last) >= 20) {
      rp <- (last$P0 - last$PANSS) / (last$P0 - 30) >= 0.2; rc <- (last$C0 - last$CGI) >= 1
      k <- cluster_boot(last, function(z) kappa2((z$P0 - z$PANSS) / (z$P0 - 30) >= 0.2, (z$C0 - z$CGI) >= 1, c(FALSE, TRUE)))
      a3r[[length(a3r) + 1]] <- data.frame(Trial = g, Patients = nrow(last),
        PANSS_responders_pct = sprintf("%.1f", 100 * mean(rp)), CGI_improved_pct = sprintf("%.1f", 100 * mean(rc)),
        Both_pct = sprintf("%.1f", 100 * mean(rp & rc)), Neither_pct = sprintf("%.1f", 100 * mean(!rp & !rc)),
        PANSS_only_pct = sprintf("%.1f", 100 * mean(rp & !rc)), CGI_only_pct = sprintf("%.1f", 100 * mean(!rp & rc)),
        Kappa = ci_txt(k))
    } }
  write_table(do.call(rbind, a3), paste0("T2c_change_agreement_", tag),
    caption = paste0("Agreement of PANSS and CGI changes (Spearman and direction kappa, 95% patient-bootstrap intervals), ", tag))
  write_table(do.call(rbind, a3d), paste0("T2d_direction_tables_", tag),
    caption = paste0("Direction of change: PANSS (5-point band) against CGI, ", tag))
  if (length(a3r)) write_table(do.call(rbind, a3r), paste0("T2e_response_agreement_", tag),
    caption = paste0("Response at the last visit: PANSS reduction >= 20% (after subtracting 30) against CGI improvement >= 1, ", tag))

  ## A4 discordant visits
  ag$CGI_expected <- expected_cgi(ag$PANSS, link)
  ag$Discordant <- as.integer(abs(ag$CGI - ag$CGI_expected) >= DISCORDANT_CGI)
  x <- ag[!is.na(ag$CGI), ]
  a4 <- do.call(rbind, lapply(groups, function(g) { s <- if (g == "Pooled") x else x[x$Trial == g, ]
    data.frame(Trial = g, Visits = nrow(s), Discordant = sum(s$Discordant), Rate_pct = sprintf("%.2f", 100 * mean(s$Discordant)),
               CGI_higher = sum(s$Discordant & s$CGI > s$CGI_expected), CGI_lower = sum(s$Discordant & s$CGI < s$CGI_expected)) }))
  write_table(a4, paste0("T2f_discordance_", tag), caption = paste0("Visits whose CGI differs by 2 points or more from the CGI expected from the PANSS, ", tag))
  st <- do.call(rbind, lapply(split(x, paste(x$Trial, x$Site)), function(s) data.frame(Trial = s$Trial[1], Site = s$Site[1],
          Visits = nrow(s), Discordant = sum(s$Discordant), Rate = mean(s$Discordant),
          CGI_higher = sum(s$Discordant & s$CGI > s$CGI_expected), CGI_lower = sum(s$Discordant & s$CGI < s$CGI_expected),
          MeanCGIminusExpected = mean(s$CGI - s$CGI_expected))))
  tr <- tapply(x$Discordant, x$Trial, mean); st$TrialRate <- tr[st$Trial]
  st$Flag <- st$Visits >= MIN_SITE_VISITS & st$Rate > SITE_FLAG_RATIO * st$TrialRate & st$Discordant >= 3
  fl <- st[st$Flag, ]; fl$Rate_pct <- sprintf("%.1f", 100 * fl$Rate); fl$TrialRate_pct <- sprintf("%.2f", 100 * fl$TrialRate)
  write_table(if (nrow(fl)) transform(fl, MeanCGIminusExpected = round(MeanCGIminusExpected, 2))[, c("Trial", "Site", "Visits", "Discordant", "Rate_pct", "TrialRate_pct", "CGI_higher", "CGI_lower", "MeanCGIminusExpected")] else
                data.frame(Note = "no site met the flag rule"),
              paste0("T2g_sites_flagged_", tag), caption = paste0("Sites with a discordance rate over 3 times their trial's rate (at least 30 visits), ", tag))
  say("discordant visits: ", sum(x$Discordant), " of ", nrow(x), "; sites flagged: ", nrow(fl))

  ## figures
  grDevices::png(file.path(DIR_REP, "figures", paste0("F2a_PANSS_by_CGI_", tag, ".png")), width = 1800, height = 1100, res = 200)
  graphics::par(mar = c(4.5, 4.5, 1, 1))
  graphics::boxplot(PANSS ~ factor(CGI, 1:7), data = x, xlab = "CGI-Severity", ylab = "PANSS total", col = "grey90", outline = FALSE, ylim = c(30, 180))
  graphics::points(1:7, link, pch = 19, col = "firebrick", cex = 1.3); graphics::lines(1:7, link, col = "firebrick", lwd = 2)
  graphics::legend("topleft", c("PANSS distribution at each CGI level", "equipercentile linking"), fill = c("grey90", NA),
                   border = c("black", NA), pch = c(NA, 19), col = c(NA, "firebrick"), bty = "n")
  grDevices::dev.off()
  y <- ag[!is.na(ag$dP_prev) & !is.na(ag$dC_prev), ]
  grDevices::png(file.path(DIR_REP, "figures", paste0("F2b_change_agreement_", tag, ".png")), width = 1800, height = 1100, res = 200)
  graphics::par(mar = c(4.5, 4.5, 1, 1))
  graphics::boxplot(dP_prev ~ factor(dC_prev, -4:4), data = y[abs(y$dC_prev) <= 4, ], xlab = "CGI change since the previous visit",
                    ylab = "PANSS change since the previous visit", col = "grey90", outline = FALSE)
  graphics::abline(h = c(-5, 0, 5), lty = c(3, 1, 3), col = "grey40")
  grDevices::dev.off()
  invisible(list(link = link, data = ag))
}
