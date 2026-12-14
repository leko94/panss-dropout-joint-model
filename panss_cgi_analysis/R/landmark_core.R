## ===========================================================================
## landmark_core.R  -  landmark data and the landmark logistic models L1-L3
## (plan section 5). Used for Peuskens (stage 3) and the validation trials (stage 4).
## ===========================================================================
## patients attending at landmark s (completers, and dropouts whose last attended visit L >= s);
## outcome: dropout before week 8 (Event)
at_risk <- function(surv, s) surv[surv$Event == 0 | (surv$Event == 1 & surv$L >= s), ]
history_to <- function(long, keys, s) {
  h <- long[long$PatientKey %in% keys & long$week <= s, ]
  h[order(match(h$PatientKey, keys), h$week), ]
}
## one row per patient at risk at s: marker values at s and at the previous scheduled visit
lm_data <- function(long, surv, s) {
  at <- at_risk(surv, s)
  cur <- long[long$week == s & long$PatientKey %in% at$PatientKey, c("PatientKey", "PANSS", "CGI")]
  x <- merge(at[, c("PatientKey", "Event")], cur, by = "PatientKey", all.x = TRUE, sort = FALSE)
  if (s > 0) {
    pw <- VISITS[match(s, VISITS) - 1]
    pr <- long[long$week == pw, c("PatientKey", "PANSS", "CGI")]; names(pr) <- c("PatientKey", "PANSS_prev", "CGI_prev")
    x <- merge(x, pr, by = "PatientKey", all.x = TRUE, sort = FALSE)
    x$dP <- x$PANSS - x$PANSS_prev; x$dC <- x$CGI - x$CGI_prev
  } else { x$dP <- 0; x$dC <- 0 }
  x <- x[match(at$PatientKey, x$PatientKey), ]
  stopifnot(!any(is.na(x$PANSS)), !any(is.na(x$dP)))
  x$landmark <- s; rownames(x) <- NULL
  x
}
## L1: last PANSS. L2: + restricted cubic spline (3 knots at the 10th, 50th, 90th percentiles of
## the training data) of the PANSS change since the previous visit. L3: L2 + last CGI + CGI change.
## At s = 0 there is no change, so L2 = L1 and L3 = L1 + baseline CGI.
lm_fit <- function(train, model, s) {
  kn <- if (s > 0) stats::quantile(train$dP, c(0.1, 0.5, 0.9)) else NULL
  if (!is.null(kn) && length(unique(kn)) < 3) kn <- stats::quantile(train$dP, c(0.05, 0.5, 0.95))
  KIN <- if (!is.null(kn)) unname(kn[2]); KBD <- if (!is.null(kn)) unname(kn[c(1, 3)])
  f <- switch(model,
    L1 = Event ~ PANSS,
    L2 = if (s > 0) Event ~ PANSS + splines::ns(dP, knots = KIN, Boundary.knots = KBD) else Event ~ PANSS,
    L3 = if (s > 0) Event ~ PANSS + splines::ns(dP, knots = KIN, Boundary.knots = KBD) + CGI + dC else Event ~ PANSS + CGI)
  dat <- if (model == "L3") train[stats::complete.cases(train[, c("CGI", "dC")]), ] else train
  environment(f) <- environment()
  m <- stats::glm(f, family = stats::binomial, data = dat)
  m$lm_knots <- kn; m$lm_model <- model; m$lm_s <- s
  m
}
## predictions; for L3, a patient with a missing CGI (at s or at the previous visit) gets the L2
## prediction from the same training data (rule stated in the report)
lm_predict <- function(fit, newdata, fallback = NULL) {
  p <- rep(NA_real_, nrow(newdata))
  ok <- if (fit$lm_model == "L3") stats::complete.cases(newdata[, c("CGI", "dC")]) else rep(TRUE, nrow(newdata))
  p[ok] <- stats::predict(fit, newdata = newdata[ok, , drop = FALSE], type = "response")
  if (any(!ok)) { stopifnot(!is.null(fallback)); p[!ok] <- stats::predict(fallback, newdata = newdata[!ok, , drop = FALSE], type = "response") }
  p
}
