## ===========================================================================
## validation_core.R  -  performance measures (own code; no pROC), recalibration
## and net benefit. Same measures as the split-sample analysis (Paper 6).
## ===========================================================================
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


## logistic recalibration on the logit of the predicted risk (intercept and slope)
recal_fit <- function(p, y) { m <- suppressWarnings(stats::glm(y ~ lgt(p), family = stats::binomial)); unname(stats::coef(m)) }
recal_apply <- function(p, co) stats::plogis(co[1] + co[2] * lgt(p))
## net benefit of treating patients with risk >= threshold, against treat-all and treat-none
net_benefit <- function(p, y, thr) { n <- length(y)
  vapply(thr, function(t) { tp <- sum(p >= t & y == 1); fp <- sum(p >= t & y == 0); tp / n - fp / n * t / (1 - t) }, 0) }
nb_all <- function(y, thr) { pr <- mean(y); pr - (1 - pr) * thr / (1 - thr) }
## patient-level bootstrap interval of a statistic of (p, y)
boot_ci <- function(p, y, stat, B = N_BOOT, seed = SEED_BOOT) { set.seed(seed); n <- length(y)
  v <- replicate(B, { i <- sample.int(n, n, replace = TRUE); stat(p[i], y[i]) })
  stats::quantile(v, c(0.025, 0.975), na.rm = TRUE) }
