## ===========================================================================
##  jmb_versions.R  -  JMbayes2 set-up shared by m00_smoke and m03_JMbayes2.
## ===========================================================================

## piecewise-constant baseline on the visit grid; the outer knots follow
## JMbayes2's own convention (just above 0, just above the last time)
JMB_KNOTS <- c(sqrt(.Machine$double.eps), 1, 2, 4, 6, 8 + 2 * CENS_EPS)

## the survival data, survival model and prediction newdata for each version
jmb_versions <- list(
  interval = list(
    label = "interval censored, piecewise-constant baseline",
    surv  = function(sv) { sv$ICL <- ifelse(sv$Dropout == 1, pmax(sv$IntStart, 1e-3), sv$FinalWeek + CENS_EPS)
                           sv$ICR <- ifelse(sv$Dropout == 1, sv$IntEnd, NA_real_); sv },
    model = function(d) survival::survreg(Surv(ICL, ICR, type = "interval2") ~ Hal + Dose, data = d, dist = "weibull"),
    prep  = function(nd, s) { nd$ICL <- max(s, 1e-3); nd$ICR <- Inf; nd }),  # Inf, not NA: Surv(L, Inf, type = "interval2") is right-censored at L
  midpoint = list(
    label = "dropout at the interval midpoint, piecewise-constant baseline",
    surv  = function(sv) sv,
    model = function(d) coxph(Surv(evtime, Dropout) ~ Hal + Dose, data = d),
    prep  = function(nd, s) { nd$evtime <- max(s, 1e-3); nd$Dropout <- 0; nd }))

## fit one version. The survival model's data must be called `d` here:
## jm() re-reads it by that name from this function's frame.
jmb_fit <- function(ver, TR, lme_fit, ...) {
  d <- ver$surv(TR$surv)
  sm <- ver$model(d)
  jm(sm, lme_fit, time_var = "week",
     functional_forms = list("PANSS" = ~ value(PANSS) + slope(PANSS)),
     Bsplines_degree = 0, base_hazard_segments = length(JMB_KNOTS) - 1, knots = list(JMB_KNOTS),
     seed = SEED, ...)
}

## P(dropout before the horizon | event-free at s) for each patient in `ids`,
## from predict()'s list output (pred, times, id run in parallel)
jmb_risk <- function(fit, ver, hist, s, ids, times = HORIZON, n_samples = P$jmb_samples, cores = 1L) {
  nd <- ver$prep(hist, s)
  nd$PatientID <- factor(as.character(nd$PatientID), levels = as.character(ids))
  r <- predict(fit, newdata = nd, process = "event", times = times, n_samples = n_samples,
               cores = cores, seed = SEED)
  d <- data.frame(id = as.character(r$id), t = as.numeric(r$times), p = as.numeric(r$pred))
  d <- d[order(d$id, d$t), ]; d <- d[!duplicated(d$id, fromLast = TRUE), ]
  if (any(abs(d$t - max(times)) > 1e-6)) stop("prediction did not reach the requested horizon")
  d$p[match(as.character(ids), d$id)]
}

## the prediction check: one horizon and a fine grid must agree, values in
## [0, 1], and the mean risks must be plausible
jmb_check <- function(fit, ver, TR, n = 20) {
  s <- 2; at <- at_risk(TR, s); ids <- head(as.character(at$PatientID), n)
  h <- history_at(TR, s, ids)
  a <- jmb_risk(fit, ver, h, s, ids, times = HORIZON, n_samples = 100L)
  b <- jmb_risk(fit, ver, h, s, ids, times = seq(s + 0.5, HORIZON, by = 0.5), n_samples = 100L)
  at0 <- at_risk(TR, 0); ids0 <- head(as.character(at0$PatientID), n)
  c0 <- jmb_risk(fit, ver, history_at(TR, 0, ids0), 0, ids0, n_samples = 100L)
  msg <- sprintf("week 2: mean risk %.3f (one horizon) vs %.3f (grid), max difference %.3f; week 0 mean risk %.3f",
                 mean(a), mean(b), max(abs(a - b)), mean(c0))
  v <- c(a, b, c0)
  ok <- all(is.finite(v)) && all(v >= -1e-6 & v <= 1 + 1e-6) &&
        max(abs(a - b)) < 0.02 && mean(c0) > 0.05 && mean(c0) < 0.7 && mean(a) > 0.02
  list(ok = ok, msg = msg)
}
