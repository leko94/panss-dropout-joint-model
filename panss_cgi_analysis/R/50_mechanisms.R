## ===========================================================================
## 50_mechanisms.R  -  Addendum 5 (post hoc): why a robust association gives weak prediction.
##   1. mixture of dropout causes: one multiplicative hazard (M) against a background +
##      symptom-driven additive hazard (A), patient-interval data, Peuskens and pooled external;
##   2. the tail of deteriorations: where the signal sits;
##   3. shrinkage of extremes: model-estimated slope against observed change, and calibration
##      of J1 / J3 / L3 by decile of the observed change.
## Output: tables T7a-T7f and figures F7a-F7b (aggregates only).
## ===========================================================================
SCRIPT <- "50_mechanisms"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
for (f in c("pred_core.R", "landmark_core.R", "validation_core.R")) source(file.path("R", f))
say("==== ", SCRIPT, " started (post hoc, Addendum 5)")
NBOOT_MIX <- 500L

## ---- data: one record per attended visit and the interval to the next scheduled visit ----------
intervals <- function(long, surv) {
  v <- c(0, 1, 2, 4, 6); out <- list()
  for (k in seq_along(v)) { s <- v[k]; nxt <- VISITS[k + 1]
    at <- surv[surv$Event == 0 | (surv$Event == 1 & surv$L >= s), ]
    cur <- long[long$week == s & long$PatientKey %in% at$PatientKey, ]
    prv <- if (k > 1) long[long$week == v[k - 1], c("PatientKey", "PANSS", "CGI")] else NULL
    d <- data.frame(PatientKey = cur$PatientKey, k = k, week = s, P = cur$PANSS, C = cur$CGI)
    if (!is.null(prv)) { m <- match(d$PatientKey, prv$PatientKey); d$dP <- d$P - prv$PANSS[m]; d$dC <- d$C - prv$CGI[m] } else { d$dP <- 0; d$dC <- 0 }
    sv <- at[match(d$PatientKey, at$PatientKey), ]
    d$event <- as.integer(sv$Event == 1 & sv$R == nxt)
    out[[k]] <- d }
  d <- do.call(rbind, out)
  d$dP[is.na(d$dP)] <- 0; d$dC[is.na(d$dC)] <- 0
  d
}
dv <- read_dev(); DEV <- intervals(dv$long, dv$surv); DEV$Set <- "Peuskens"
rl <- function(p, t) utils::read.csv(file.path(DIR_LOCK, paste0(p, t, ".csv")))
EXT <- do.call(rbind, lapply(EXT_TRIALS, function(t) { s <- rl("ext_patients_", t); s <- s[s$Placebo == 0, ]
  l <- rl("ext_long_", t); l <- l[l$PatientKey %in% s$PatientKey, ]; d <- intervals(l, s); d$Set <- "External (Marder active + Remvig)"; d }))
say(sprintf("intervals: Peuskens %d (%d dropouts); external %d (%d dropouts)", nrow(DEV), sum(DEV$event), nrow(EXT), sum(EXT$event)))

## covariates (per 10 PANSS points; CGI per point; centred)
zmat <- function(d, cgi = FALSE) { z <- cbind(P = (d$P - 80) / 10, dP = d$dP / 10)
  if (cgi) { cg <- ifelse(is.na(d$C), 4, d$C); dc <- ifelse(is.na(d$dC), 0, d$dC); z <- cbind(z, C = cg - 4, dC = dc) }
  z }
## (M) one multiplicative component (grouped proportional hazards)
fit_M <- function(d, cgi = FALSE) { z <- zmat(d, cgi)
  stats::glm(d$event ~ 0 + factor(d$k) + z, family = stats::binomial(link = "cloglog")) }
## (A) background (per interval) + symptom-driven exp(delta + beta'z)
nll_A <- function(par, d, z) { K <- 5; g <- par[1:K]; de <- par[K + 1]; b <- par[-(1:(K + 1))]
  H <- exp(g[d$k]) + exp(de + as.numeric(z %*% b)); p <- 1 - exp(-H); p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  -sum(d$event * log(p) + (1 - d$event) * log(1 - p)) }
fit_A <- function(d, cgi = FALSE, start = NULL) { z <- zmat(d, cgi)
  if (is.null(start)) { m <- fit_M(d, cgi); cm <- stats::coef(m)
    start <- c(cm[1:5] + log(0.5), log(0.5) + mean(cm[1:5]), cm[-(1:5)]) }
  best <- NULL
  for (sh in c(0, -1, 1)) { st <- start; st[1:5] <- st[1:5] + sh * 0.5; st[6] <- st[6] - sh * 0.5
    o <- try(stats::optim(st, nll_A, d = d, z = z, method = "BFGS", control = list(maxit = 2000, reltol = 1e-10)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o }
  best$z <- z; best }
share_sym <- function(o, d) { K <- 5; g <- o$par[1:K]; de <- o$par[K + 1]; b <- o$par[-(1:(K + 1))]
  hb <- exp(g[d$k]); hs <- exp(de + as.numeric(o$z %*% b)); w <- hs / (hb + hs)
  c(share_dropouts = sum(w * d$event) / sum(d$event), share_hazard = sum(hs) / sum(hb + hs)) }

## ---- 1. mixture of causes --------------------------------------------------------------------------
MIX <- list(); BOOTS <- list()
for (set in c("Peuskens", "External (Marder active + Remvig)")) for (cgi in c(FALSE, TRUE)) {
  d <- if (set == "Peuskens") DEV else EXT
  m <- fit_M(d, cgi); a <- fit_A(d, cgi); sh <- share_sym(a, d)
  set.seed(SEED_BOOT); ids <- unique(d$PatientKey); by <- split(seq_len(nrow(d)), d$PatientKey)
  bs <- t(vapply(seq_len(NBOOT_MIX), function(r) { pick <- sample(ids, length(ids), replace = TRUE)
    db <- d[unlist(by[pick], use.names = FALSE), ]; ab <- try(fit_A(db, cgi, start = a$par), silent = TRUE)
    if (inherits(ab, "try-error") || is.null(ab)) return(c(NA_real_, NA_real_)); share_sym(ab, db) }, c(0, 0)))
  ci <- apply(bs, 2, stats::quantile, c(0.025, 0.975), na.rm = TRUE)
  K <- 5; b <- a$par[-(1:(K + 1))]
  MIX[[length(MIX) + 1]] <- data.frame(Set = set, Markers = if (cgi) "PANSS + CGI" else "PANSS",
    Intervals = nrow(d), Dropouts = sum(d$event), AIC_M = round(stats::AIC(m), 1), AIC_A = round(2 * a$value + 2 * length(a$par), 1),
    HR_change_M = sprintf("%.2f", exp(stats::coef(m)[["zdP"]])), Symptom_term_change_A = sprintf("%.2f", exp(b[2])),
    Share_symptom_driven = sprintf("%.2f (%.2f to %.2f)", sh[1], ci[1, 1], ci[2, 1]),
    Share_of_hazard = sprintf("%.2f (%.2f to %.2f)", sh[2], ci[1, 2], ci[2, 2]), Boot_ok = sum(stats::complete.cases(bs)))
  say(sprintf("%s, %s: share symptom-driven %.2f", set, if (cgi) "PANSS+CGI" else "PANSS", sh[1]))
}
MIX <- do.call(rbind, MIX); print(MIX, row.names = FALSE)
write_table(MIX, "T7a_mixture_of_causes", caption = "Dropout as a background hazard plus a symptom-driven hazard (A) against one multiplicative hazard (M): estimated share of symptom-driven dropout (post hoc)")

## ---- 2. the tail of deteriorations -----------------------------------------------------------------
kurt <- function(x) { x <- x - mean(x); mean(x^4) / mean(x^2)^2 - 3 }
TAIL <- list(); CAP <- list(); TRIM <- list()
for (set in c("Peuskens", "External (Marder active + Remvig)")) {
  d <- if (set == "Peuskens") DEV else EXT; d1 <- d[d$k > 1, ]
  for (g in c("left in the interval", "stayed")) { x <- d1$dP[d1$event == (g == "left in the interval")]
    q <- stats::quantile(x, c(0.1, 0.25, 0.5, 0.75, 0.9, 0.95))
    TAIL[[length(TAIL) + 1]] <- data.frame(Set = set, Group = g, Intervals = length(x), Q10 = q[[1]], Q25 = q[[2]], Median = q[[3]],
      Q75 = q[[4]], Q90 = q[[5]], Q95 = q[[6]], Worse_by_10_pct = round(100 * mean(x >= 10), 1), Better_by_10_pct = round(100 * mean(x <= -10), 1),
      Excess_kurtosis = round(kurt(x), 2)) }
  m <- fit_M(d); lp <- stats::predict(m, type = "link")
  top <- lp >= stats::quantile(lp, 0.9)
  CAP[[length(CAP) + 1]] <- data.frame(Set = set, Dropouts = sum(d$event), In_top10pct_risk = sum(d$event[top]),
    Share_captured = round(mean(d$event[top] == 1) * sum(top) / sum(d$event), 3),
    Dropouts_after_worsening10 = sum(d1$event == 1 & d1$dP >= 10), Share_after_worsening10 = round(sum(d1$event == 1 & d1$dP >= 10) / sum(d1$event), 3))
  for (cut in c(1, 0.95, 0.90)) { keep <- d$k == 1 | d$dP <= stats::quantile(d1$dP, cut)
    mm <- fit_M(d[keep, ]); lpk <- stats::predict(mm, type = "link"); a <- auc_delong(lpk[d$k[keep] > 1], d$event[keep][d$k[keep] > 1])
    TRIM[[length(TRIM) + 1]] <- data.frame(Set = set, Kept = if (cut == 1) "all intervals" else sprintf("largest %d%% of deteriorations removed", round(100 * (1 - cut))),
      Intervals = sum(keep), Dropouts = sum(d$event[keep]), HR_level_per10 = round(exp(stats::coef(mm)[["zP"]]), 3),
      HR_change_per10 = round(exp(stats::coef(mm)[["zdP"]]), 3), AUC_weeks1to6 = round(a[["AUC"]], 3)) }
}
TAIL <- do.call(rbind, TAIL); CAP <- do.call(rbind, CAP); TRIM <- do.call(rbind, TRIM)
print(TAIL, row.names = FALSE); print(CAP, row.names = FALSE); print(TRIM, row.names = FALSE)
write_table(TAIL, "T7b_change_before_dropout", caption = "PANSS change since the previous visit: intervals that ended in dropout against the rest (weeks 1-6)")
write_table(CAP, "T7c_dropouts_captured", caption = "Dropouts captured by the 10% of intervals with the highest fitted risk, and dropouts preceded by a worsening of 10 points or more")
write_table(TRIM, "T7d_trimming_deteriorations", caption = "Association and discrimination when the largest deteriorations are removed (grouped proportional hazards, PANSS level and change)")
grDevices::png(file.path(DIR_REP, "figures", "F7a_change_before_dropout.png"), width = 2000, height = 900, res = 200)
graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
for (set in c("Peuskens", "External (Marder active + Remvig)")) { d1 <- (if (set == "Peuskens") DEV else EXT); d1 <- d1[d1$k > 1, ]
  br <- seq(floor(min(d1$dP) / 5) * 5, ceiling(max(d1$dP) / 5) * 5, by = 5)
  h0 <- graphics::hist(d1$dP[d1$event == 0], breaks = br, plot = FALSE); h1 <- graphics::hist(d1$dP[d1$event == 1], breaks = br, plot = FALSE)
  graphics::plot(h0$mids, h0$density, type = "s", lwd = 2, col = "grey40", xlim = c(-40, 50), ylim = c(0, max(h0$density, h1$density)),
                 xlab = "PANSS change since the previous visit", ylab = "Density", main = set)
  graphics::lines(h1$mids, h1$density, type = "s", lwd = 2, col = "#d62728"); graphics::abline(v = 0, lty = 3)
  graphics::legend("topright", c("stayed", "left before the next visit"), col = c("grey40", "#d62728"), lwd = 2, bty = "n", cex = 0.8) }
grDevices::dev.off()

## ---- 3. shrinkage of extremes ---------------------------------------------------------------------
TH1 <- readRDS(file.path(DIR_MOD, "th_J1_full.rds")); TH3 <- readRDS(file.path(DIR_MOD, "th_J3_full.rds"))
model_slope <- function(th, hist, s) { pb <- post_b(th, hist); b <- matrix(pb$mean, 1)
  a <- list(marker = "PANSS", type = "slope"); as.numeric(assoc_term(th, a, b, s)) }
SH <- list()
for (set in c("Peuskens", "External (Marder active + Remvig)")) {
  long <- if (set == "Peuskens") dv$long else do.call(rbind, lapply(EXT_TRIALS, function(t) rl("ext_long_", t)))
  d <- (if (set == "Peuskens") DEV else EXT); d <- d[d$week %in% c(1, 2, 4, 6), ]
  ds <- d[, c("PatientKey", "week", "dP", "event")]
  gap <- c(`1` = 1, `2` = 1, `4` = 2, `6` = 2)[as.character(ds$week)]
  ds$obs_rate <- ds$dP / gap                                    # observed change per week over the last interval
  ds$J1_slope <- vapply(seq_len(nrow(ds)), function(i) model_slope(TH1, history_to(long, ds$PatientKey[i], ds$week[i]), ds$week[i]), 0)
  ds$J3_slope <- vapply(seq_len(nrow(ds)), function(i) model_slope(TH3, history_to(long, ds$PatientKey[i], ds$week[i]), ds$week[i]), 0)
  ds$decile <- cut(ds$obs_rate, unique(stats::quantile(ds$obs_rate, seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE)
  SH[[set]] <- ds }
SHR <- do.call(rbind, lapply(names(SH), function(set) { x <- SH[[set]]
  do.call(rbind, lapply(c("J1_slope", "J3_slope"), function(v) { f <- stats::lm(x[[v]] ~ x$obs_rate); top <- x$decile == max(x$decile)
    data.frame(Set = set, Model = sub("_slope", "", v), Regression_on_observed = round(stats::coef(f)[2], 3),
      Top_decile_observed_per_week = round(mean(x$obs_rate[top]), 2), Top_decile_model_slope = round(mean(x[[v]][top]), 2),
      Ratio_top_decile = round(mean(x[[v]][top]) / mean(x$obs_rate[top]), 2)) })) }))
print(SHR, row.names = FALSE)
write_table(SHR, "T7e_shrinkage_of_slopes", caption = "Model-estimated PANSS slope at the landmark against the observed change per week over the last interval (weeks 1-6)")
## calibration by decile of the observed change: cross-validated (Peuskens) and external predictions
pcv <- rbind(utils::read.csv(file.path(DIR_MOD, "pred_cv_joint.csv")), utils::read.csv(file.path(DIR_MOD, "pred_cv_landmark.csv")))
pex <- utils::read.csv(file.path(DIR_VAL, "predictions_external.csv")); pex <- pex[pex$Placebo == 0, ]
CAL <- list()
for (set in names(SH)) { x <- SH[[set]]; pr <- if (set == "Peuskens") pcv else pex
  for (m in c("J1", "JS", "L3")) { p <- pr[pr$model == m, ]
    y <- merge(x, p[, c("PatientKey", "landmark", "pred", "Event")], by.x = c("PatientKey", "week"), by.y = c("PatientKey", "landmark"))
    g <- ifelse(y$decile == max(y$decile), "top decile (largest worsening)", ifelse(y$decile == 1, "bottom decile (largest improvement)", "middle 80%"))
    for (gg in unique(g)) { z <- y[g == gg, ]
      CAL[[length(CAL) + 1]] <- data.frame(Set = set, Model = m, Group = gg, n = nrow(z), Observed = round(mean(z$Event), 3), Mean_predicted = round(mean(z$pred), 3),
                                           OE_ratio = round(mean(z$Event) / mean(z$pred), 2)) } } }
CAL <- do.call(rbind, CAL); CAL <- CAL[order(CAL$Set, CAL$Model, CAL$Group), ]; print(CAL, row.names = FALSE)
write_table(CAL, "T7f_calibration_by_change", caption = "Observed dropout against mean predicted risk by group of the observed PANSS change at the landmark (weeks 1-6; Peuskens cross-validated, external pooled)")
grDevices::png(file.path(DIR_REP, "figures", "F7b_shrinkage.png"), width = 2000, height = 900, res = 200)
graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
for (set in names(SH)) { x <- SH[[set]]
  graphics::plot(x$obs_rate, x$J1_slope, pch = 16, cex = 0.4, col = grDevices::adjustcolor("#1f77b4", 0.35), xlim = c(-20, 25), ylim = c(-20, 25),
                 xlab = "Observed PANSS change per week (last interval)", ylab = "Joint-model slope at the landmark (J1)", main = set)
  graphics::abline(0, 1, lty = 2); graphics::abline(h = 0, v = 0, lty = 3, col = "grey60") }
grDevices::dev.off()
save_session(); say("==== ", SCRIPT, " finished")
