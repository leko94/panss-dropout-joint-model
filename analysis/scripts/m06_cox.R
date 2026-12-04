## ===========================================================================
##  m06_cox.R  -  the comparators: a landmark Cox model at each landmark, and a
##  baseline Cox model. Base R and survival only.
## ===========================================================================
MODULE <- "m06_cox"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

## A Cox fit stored together with its uncentred Breslow baseline hazard,
## computed while the fitting data still exist: basehaz() looks the data up by
## name, so calling it later (or after reloading from disk) can silently use
## the wrong data frame.
cox_store <- function(fit) { fit$bh0 <- basehaz(fit, centered = FALSE); fit }
## S(t | x) from a stored Cox fit
cox_surv <- function(fit, newx, t) {
  bh <- fit$bh0; if (is.null(bh)) stop("Cox fit stored without its baseline hazard")
  H0 <- vapply(t, function(tt) if (tt < min(bh$time)) 0 else
          stats::approx(bh$time, bh$hazard, xout = tt, method = "constant", rule = 2, f = 0)$y, 0)
  lp <- as.numeric(as.matrix(newx[, names(coef(fit)), drop = FALSE]) %*% coef(fit))
  exp(-outer(exp(lp), H0))
}
## landmark covariates: last PANSS at s, and its change since the previous visit
lm_cov <- function(hist) {
  sp <- split(hist, factor(as.character(hist$PatientID), levels = unique(as.character(hist$PatientID))))
  do.call(rbind, lapply(sp, function(g) { n <- nrow(g)
    data.frame(PatientID = as.character(g$PatientID[1]), last = g$PANSS[n],
               chg = if (n > 1) g$PANSS[n] - g$PANSS[n - 1] else 0) }))
}

module_main({
  D <- get_data(); TR <- D$PEUSKENS

  LM <- cached(paste0("cox_landmark_v3_", EVTIME_MODE), {
    out <- list()
    for (s in LANDMARKS) {
      at <- at_risk(TR, s); hist <- history_at(TR, s, at$PatientID)
      dd <- merge(at, lm_cov(hist), by = "PatientID")
      dd$tres <- dd$evtime - s
      ## at landmark 0 there is no previous visit, so no change term
      fm <- if (s == 0) Surv(tres, Dropout) ~ last + Hal + Dose else Surv(tres, Dropout) ~ last + chg + Hal + Dose
      out[[paste0("s", s)]] <- cox_store(coxph(fm, data = dd))
    }
    out })
  BASE <- cached(paste0("cox_baseline_v3_", EVTIME_MODE),
                 cox_store(coxph(Surv(evtime, Dropout) ~ BaselinePANSS + Hal + Dose, data = TR$surv)))
  if (is.null(LM) || is.null(BASE)) stop("Cox fits failed")

  step("parameter tables", {
    rows <- list()
    for (nm in names(LM)) { cf <- summary(LM[[nm]])$coefficients
      for (r in rownames(cf)) rows[[length(rows) + 1]] <- param_row("Landmark Cox", paste0(nm, ": ", r),
        cf[r, "coef"], cf[r, "se(coef)"], cf[r, "coef"] - 1.96 * cf[r, "se(coef)"],
        cf[r, "coef"] + 1.96 * cf[r, "se(coef)"], note = "log hazard ratio") }
    cf <- summary(BASE)$coefficients
    for (r in rownames(cf)) rows[[length(rows) + 1]] <- param_row("Baseline Cox", r,
      cf[r, "coef"], cf[r, "se(coef)"], cf[r, "coef"] - 1.96 * cf[r, "se(coef)"],
      cf[r, "coef"] + 1.96 * cf[r, "se(coef)"], note = "log hazard ratio")
    wcsv(do.call(rbind, rows), "params_Cox")
    NULL })

  step("dynamic predictions, landmark Cox", {
    predict_all("Landmark Cox", function(dat, s, at, hist) {
      fit <- LM[[paste0("s", s)]]
      nd <- merge(at, lm_cov(hist), by = "PatientID", sort = FALSE)
      nd <- nd[match(as.character(at$PatientID), nd$PatientID), ]
      1 - as.numeric(cox_surv(fit, nd, HORIZON - s)) })
    NULL })

  step("dynamic predictions, baseline Cox", {
    ## conditional on still attending at s: 1 - S(8) / S(s)
    predict_all("Baseline Cox", function(dat, s, at, hist) {
      S <- cox_surv(BASE, at, c(s, HORIZON))
      1 - S[, 2] / S[, 1] })
    NULL })
})
