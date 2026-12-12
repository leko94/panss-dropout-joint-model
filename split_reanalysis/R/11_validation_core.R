## ===========================================================================
## 11_validation_core.R  -  landmark data, package predictions and performance
## measures (own code; no pROC). Sourced by the 3x scripts.
## ===========================================================================

## patients still attending at landmark s: completers, and dropouts whose last
## attended visit L is at or after s. Their outcome: dropout before week 8.
at_risk <- function(surv, s) surv[surv$Event == 0 | (surv$Event == 1 & surv$L >= s), ]
history_to <- function(long, keys, s) {
  h <- long[long$PatientKey %in% keys & long$week <= s, ]
  h[order(match(h$PatientKey, keys), h$week), ]
}

## ---- package prediction functions -------------------------------------------------
## JMbayes2: P(T <= 8 | T > s, history) from its own predict(), Monte Carlo over
## parameters and random effects, seed SEED_MCMC
pred_jmb <- function(fit, at, hist, s, n_samples, cores = 1L) {
  nd <- data.frame(PatientKey = factor(hist$PatientKey, levels = at$PatientKey), week = hist$week,
                   PANSS = hist$PANSS, Hal = hist$Hal, Dose = hist$Dose, Tfit = s, Event = 0)
  r <- predict(fit, newdata = nd, process = "event", times = HORIZON, n_samples = n_samples,
               cores = cores, seed = SEED_MCMC)
  d <- data.frame(id = as.character(r$id), t = as.numeric(r$times), p = as.numeric(r$pred))
  d <- d[abs(d$t - HORIZON) < 1e-8, ]
  stopifnot(nrow(d) == nrow(at))
  d$p[match(at$PatientKey, d$id)]
}
## JM: survfitJM, with the landmark as last.time
pred_survfitJM <- function(fit, at, hist, s, simulate, M = 500) {
  nd <- hist; nd$PatientKey <- factor(nd$PatientKey, levels = at$PatientKey)
  set.seed(SEED_MCMC)
  r <- suppressWarnings(JM::survfitJM(fit, newdata = nd, idVar = "PatientKey", survTimes = HORIZON,
                                      last.time = rep(s, nrow(at)), simulate = simulate, M = M))
  S <- r$summaries
  ## summaries are named by id in some JM versions and only ordered in others
  if (!is.null(names(S)) && all(as.character(at$PatientKey) %in% names(S))) S <- S[as.character(at$PatientKey)]
  stopifnot(length(S) == nrow(at))
  vapply(S, function(m) { m <- as.matrix(m); cn <- intersect(c("Mean", "predSurv"), colnames(m))[1]
    if (is.na(cn)) cn <- colnames(m)[2]
    1 - m[which.min(abs(m[, 1] - HORIZON)), cn] }, 0)
}
## INLAjoint: its own predict(), survival from s to 8
pred_inla <- function(fit, at, hist, s) {
  nd <- data.frame(num = match(hist$PatientKey, at$PatientKey), week = hist$week,
                   PANSS_s = (hist$PANSS - PANSS_CENTRE) / PANSS_SCALE, Hal = hist$Hal, Dose = hist$Dose,
                   Tfit = s, Event = 0)
  set.seed(SEED_MCMC)
  r <- predict(fit, newData = nd, id = "num", horizon = HORIZON, Csurv = s, survival = TRUE)
  ps <- r$PredS; ps <- ps[order(ps$num, ps$week), ]; last <- ps[!duplicated(ps$num, fromLast = TRUE), ]
  stopifnot(all(abs(last$week - HORIZON) < 0.3))
  1 - last$Surv_Mean[match(seq_len(nrow(at)), last$num)]
}

## ---- performance measures --------------------------------------------------------
.midrank_parts <- function(p, y) {
  x <- p[y == 1]; z <- p[y == 0]; n1 <- length(x); n0 <- length(z)
  ra <- rank(c(x, z)); V10 <- (ra[seq_len(n1)] - rank(x)) / n0
  V01 <- 1 - (ra[n1 + seq_len(n0)] - rank(z)) / n1
  list(V10 = V10, V01 = V01, n1 = n1, n0 = n0)
}
auc <- function(p, y) mean(.midrank_parts(p, y)$V10)
## DeLong variance; interval on the logit scale
auc_delong <- function(p, y) {
  v <- .midrank_parts(p, y); a <- mean(v$V10)
  se <- sqrt(stats::var(v$V10) / v$n1 + stats::var(v$V01) / v$n0)
  sl <- se / (a * (1 - a))
  c(AUC = a, SE = se, low = stats::plogis(stats::qlogis(a) - 1.96 * sl), high = stats::plogis(stats::qlogis(a) + 1.96 * sl))
}
## paired DeLong test of two predictions on the same patients
auc_paired <- function(p1, p2, y) {
  a <- .midrank_parts(p1, y); b <- .midrank_parts(p2, y)
  d <- mean(a$V10) - mean(b$V10)
  se <- sqrt(stats::var(a$V10 - b$V10) / a$n1 + stats::var(a$V01 - b$V01) / a$n0)
  c(diff = d, low = d - 1.96 * se, high = d + 1.96 * se, p = 2 * stats::pnorm(-abs(d / se)))
}
lgt <- function(p) stats::qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
citl <- function(p, y) unname(stats::coef(suppressWarnings(stats::glm(y ~ 1, offset = lgt(p), family = stats::binomial)))[1])
cslope <- function(p, y) unname(stats::coef(suppressWarnings(stats::glm(y ~ lgt(p), family = stats::binomial)))[2])
brier <- function(p, y) mean((p - y)^2)
ipa <- function(p, y) 1 - brier(p, y) / brier(rep(mean(y), length(y)), y)   # null model: observed proportion
point_measures <- function(p, y) {
  a <- auc_delong(p, y)
  c(n = length(y), events = sum(y), observed = mean(y), mean_predicted = mean(p), AUC = a[["AUC"]],
    AUC_low = a[["low"]], AUC_high = a[["high"]], CITL = citl(p, y), slope = cslope(p, y),
    Brier = brier(p, y), IPA = ipa(p, y))
}
## Riley et al. precision of a validation sample, from the predicted risks
## (assumed calibrated): SE of ln(O/E), of the calibration slope, and of the C-statistic
riley_precision <- function(p, y) {
  n <- length(y); phi <- mean(y); C <- auc(p, y)
  se_lnOE <- sqrt((1 - phi) / (n * phi))
  LP <- lgt(p); w <- p * (1 - p); I <- matrix(c(sum(w), sum(w * LP), sum(w * LP), sum(w * LP^2)), 2)
  se_slope <- sqrt(solve(I)[2, 2])
  se_C <- sqrt(C * (1 - C) * (1 + (n / 2 - 1) * (1 - C) / (2 - C) + (n / 2 - 1) * C / (1 + C)) / (n^2 * phi * (1 - phi)))
  c(events = sum(y), CI_width_OE = exp(1.96 * se_lnOE) - exp(-1.96 * se_lnOE), CI_width_slope = 2 * 1.96 * se_slope,
    CI_width_C = 2 * 1.96 * se_C)
}

## INLAjoint's predict() re-evaluates the call of the fit (24_INLAjoint.R), which named
## INT_STRATEGY, CUTS and the data `lo` and `sv` (development half, INLA-shaped). This puts
## them in the global environment for the duration of one prediction, then restores `lo`/`sv`.
inla_context <- function(dev) {
  s0 <- dev$surv; s0$Tfit <- ifelse(s0$Event == 1, s0$T, HORIZON + CENS_EPS); s0$num <- seq_len(nrow(s0))
  x <- dev$long; x$num <- s0$num[match(x$PatientKey, s0$PatientKey)]; x <- x[order(x$num, x$week), ]
  x$PANSS_s <- (x$PANSS - PANSS_CENTRE) / PANSS_SCALE
  assign("INT_STRATEGY", "eb", envir = globalenv())
  assign("CUTS", c(0, 1, 2, 4, 6, HORIZON + 2 * CENS_EPS), envir = globalenv())
  NSOBJ <- splines::ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8))
  assign("f1", function(x) stats::predict(NSOBJ, x)[, 1], envir = globalenv())
  assign("f2", function(x) stats::predict(NSOBJ, x)[, 2], envir = globalenv())
  assign("f3", function(x) stats::predict(NSOBJ, x)[, 3], envir = globalenv())
  list(lo = x, sv = s0)
}
with_inla <- function(ctx, expr) {
  g <- globalenv(); had <- list(lo = if (exists("lo", g)) get("lo", g), sv = if (exists("sv", g)) get("sv", g))
  assign("lo", ctx$lo, envir = g); assign("sv", ctx$sv, envir = g)
  on.exit({ if (is.null(had$lo)) rm("lo", envir = g) else assign("lo", had$lo, envir = g)
            if (is.null(had$sv)) rm("sv", envir = g) else assign("sv", had$sv, envir = g) })
  force(expr)
}
