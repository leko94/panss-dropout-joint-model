## ===========================================================================
## app_functions.R  -  everything the app computes (copied from the analysis code:
## pred_core.R and landmark_core.R), so the app gives exactly the validated predictions.
## ===========================================================================
HORIZON <- 8; VISITS <- c(0, 1, 2, 4, 6, 8); LANDMARKS <- c(0, 1, 2, 4, 6); SEED_MCMC <- 3028
NS_P <- function(t) splines::ns(t, knots = c(1, 4), Boundary.knots = c(0, 8))
NS_C <- function(t) splines::ns(t, knots = 2, Boundary.knots = c(0, 8))
X_P <- function(t) cbind(1, NS_P(t))
X_C3 <- function(t) cbind(1, NS_C(t))

GL7 <- local({ x <- c(-0.9491079123427585, -0.7415311855993945, -0.4058451513773972, 0,
                     0.4058451513773972, 0.7415311855993945, 0.9491079123427585)
               w <- c(0.1294849661688697, 0.2797053914892766, 0.3818300505051189, 0.4179591836734694,
                      0.3818300505051189, 0.2797053914892766, 0.1294849661688697); list(x = x, w = w) })
## quadrature nodes and weights on (a, b] split at the baseline pieces
quad_nodes <- function(a, b, cuts) {
  br <- sort(unique(c(a, b, cuts[cuts > a & cuts < b]))); u <- c(); w <- c(); piece <- c()
  for (i in seq_len(length(br) - 1)) { l <- br[i]; r <- br[i + 1]
    u <- c(u, (r - l) / 2 * GL7$x + (r + l) / 2); w <- c(w, (r - l) / 2 * GL7$w) }
  list(u = u, w = w, piece = findInterval(u, cuts))
}
## m_k(t) for N draws of b: N x length(t)
traj <- function(mk, b, t) {
  f <- as.numeric(mk$X(t) %*% mk$beta)
  matrix(f, nrow(b), length(t), byrow = TRUE) + b[, mk$re, drop = FALSE] %*% t(mk$Z(t))
}
assoc_term <- function(th, a, b, t) {
  mk <- th$markers[[a$marker]]
  switch(a$type,
    value = traj(mk, b, t),
    slope = { h <- 1e-4; (traj(mk, b, t + h) - traj(mk, b, t - h)) / (2 * h) },
    back  = { e <- a$eps; (traj(mk, b, t) - traj(mk, b, t - e)) / e })
}
log_hazard <- function(th, b, t) {
  eta <- matrix(th$lh0[findInterval(t, th$cuts)], nrow(b), length(t), byrow = TRUE)
  for (a in th$assoc) eta <- eta + a$alpha * assoc_term(th, a, b, t)
  eta
}
cumhaz <- function(th, b, a, bnd) {          # N-vector of integral_a^bnd h
  if (bnd <= a) return(rep(0, nrow(b)))
  q <- quad_nodes(a, bnd, th$cuts)
  as.numeric(exp(log_hazard(th, b, q$u)) %*% q$w)
}
## posterior of b given the history (all markers, Gaussian), then the prediction
post_b <- function(th, hist) {
  q <- nrow(th$D); ZtRiZ <- matrix(0, q, q); ZtRir <- rep(0, q)
  for (nm in names(th$markers)) { mk <- th$markers[[nm]]; y <- hist[[nm]]; if (!is.null(mk$tf)) y <- mk$tf(y); ok <- !is.na(y)
    if (!any(ok)) next
    t <- hist$week[ok]; Z <- matrix(0, sum(ok), q); Z[, mk$re] <- mk$Z(t)
    r <- y[ok] - as.numeric(mk$X(t) %*% mk$beta)
    ZtRiZ <- ZtRiZ + crossprod(Z) / mk$sigma^2; ZtRir <- ZtRir + as.numeric(crossprod(Z, r)) / mk$sigma^2 }
  V <- solve(solve(th$D) + ZtRiZ); V <- (V + t(V)) / 2
  list(mean = as.numeric(V %*% ZtRir), V = V)
}
ex_predict <- function(th, hist, s, horizon = HORIZON, N = 20000L, seed = SEED_MCMC) {
  pb <- post_b(th, hist)
  set.seed(seed)
  b <- matrix(stats::rnorm(N * length(pb$mean)), N) %*% chol(pb$V) + matrix(pb$mean, N, length(pb$mean), byrow = TRUE)
  Hs <- cumhaz(th, b, 0, s); Ht <- Hs + cumhaz(th, b, s, horizon)
  Ss <- exp(-Hs); St <- exp(-Ht)
  sum(Ss - St) / sum(Ss)
}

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

lgt <- function(p) stats::qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))

## a patient's history must start at week 0, use the scheduled weeks, and have no gap
check_history <- function(h) {
  if (!all(c("week", "PANSS", "CGI") %in% names(h))) return("The table needs the columns week, PANSS and CGI.")
  h <- h[order(h$week), ]
  if (!all(h$week %in% VISITS)) return("Visits must be at the scheduled weeks 0, 1, 2, 4, 6 (and 8).")
  if (h$week[1] != 0) return("The first visit must be at week 0 (baseline).")
  if (!identical(as.numeric(h$week), VISITS[seq_len(nrow(h))])) return("The visits must follow the schedule without a missed visit (a missed visit is a dropout).")
  if (any(is.na(h$PANSS)) || any(h$PANSS < 30 | h$PANSS > 210)) return("PANSS total must be present and between 30 and 210 at every visit.")
  if (any(!is.na(h$CGI) & (h$CGI < 1 | h$CGI > 7 | h$CGI != round(h$CGI)))) return("CGI-Severity must be an integer from 1 to 7.")
  NULL
}
## risk of dropout by week 8 at landmark s, from L3, the selected joint model and the ensemble
app_predict <- function(bundle, hist, s) {
  hist <- hist[order(hist$week), ]; hist <- hist[hist$week <= s, ]; hist$PatientKey <- "patient"
  sv <- data.frame(PatientKey = "patient", Event = 0, L = NA)
  ld <- lm_data(hist, sv, s)
  f2 <- bundle$lmf[[paste("L2", s)]]; f3 <- bundle$lmf[[paste("L3", s)]]
  pL3 <- lm_predict(f3, ld, fallback = f2)
  pJS <- ex_predict(bundle$th$JS, hist, s, N = bundle$N, seed = bundle$seed)
  r <- data.frame(model = c("L3", "JS", "E"), risk = c(pL3, pJS, (pL3 + pJS) / 2))
  rc <- bundle$recal[match(paste(r$model, s), paste(bundle$recal$model, bundle$recal$landmark)), ]
  r$risk_recalibrated <- stats::plogis(rc$intercept + rc$slope * lgt(r$risk))
  r
}
## risk path from the joint model (risk of leaving by each time t, given attendance at s)
app_path <- function(bundle, hist, s, times = seq(s + 0.25, HORIZON, by = 0.25)) {
  hist <- hist[order(hist$week), ]; hist <- hist[hist$week <= s, ]
  data.frame(t = times, risk = vapply(times, function(t) ex_predict(bundle$th$JS, hist, s, horizon = t, N = 5000L, seed = bundle$seed), 0))
}
