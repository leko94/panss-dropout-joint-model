## ===========================================================================
##  m03_JMbayes2.R  -  shared-parameter joint model by MCMC (JMbayes2).
##
##  Baseline hazard. JMbayes2's default is a penalised quadratic B-spline. With
##  dropout known only to the visit grid, every event time falls on one of five
##  values, and that spline collapses into spikes at those values (seen in the
##  first run: coefficients from -278 to +58, predicted risk jumping from 0.43
##  to 0.9995 between weeks 5 and 5.5). Here the baseline is piecewise constant
##  on the visit grid (B-spline degree 0, knots at 0, 1, 2, 4, 6, 8), the same
##  baseline as the JM and exact ML fits, which cannot spike.
##
##  Versions tried in order, the first that fits AND passes the prediction
##  check is used:
##    "interval"  dropout interval censored in (last visit, missed visit]
##    "midpoint"  dropout at the interval midpoint (as JM)
##  The check predicts 20 patients two ways (one horizon, and a fine grid of
##  horizons) and requires the same answer, values in [0, 1], and a sensible
##  mean, so a fit whose predictions are not trustworthy is never reported.
## ===========================================================================
MODULE <- "m03_JMbayes2"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
source(file.path(SCRIPTS, "jmb_versions.R"))
MODEL <- "JMbayes2 (MCMC)"

module_main({
  use_pkg("JMbayes2")
  D <- get_data(); TR <- D$PEUSKENS
  LME_JM <- load_fit("lme_long_inline")
  if (is.null(LME_JM)) stop("lme_long_inline not found: run m01_data_lme first")
  cores_fit <- max(1L, min(3L, ncores() - 1L))

  ## versions the smoke test found unusable on this machine are skipped
  order <- names(jmb_versions)
  sf <- file.path(OUT, "status", "smoke_JMbayes2_versions")
  if (file.exists(sf)) { okv <- readLines(sf, warn = FALSE); okv <- okv[nzchar(okv)]
    if (length(okv)) order <- intersect(order, okv) }
  say("  versions to try, in order: ", paste(order, collapse = ", "))

  fit <- NULL; ver <- NULL; checks <- list()
  for (vn in order) {
    v <- jmb_versions[[vn]]
    f <- cached(paste0("JMbayes2_", vn, "_pwc_", EVTIME_MODE, "_", PROFILE), {
      say("  ", v$label, ": 3 chains x ", P$it, " iterations, burn-in ", P$bn, ", thin ", P$th, ", ", cores_fit, " cores")
      jmb_fit(v, TR, LME_JM, n_iter = P$it, n_burnin = P$bn, n_thin = P$th, n_chains = 3, cores = cores_fit) })
    if (is.null(f)) { checks[[vn]] <- data.frame(version = vn, fitted = FALSE, passed = FALSE, detail = "fit failed", knots = NA); next }
    kn <- tryCatch(f$control$knots[[1]], error = function(e) NULL)
    say("  baseline knots used: ", paste(signif(kn, 4), collapse = ", "), "   degree ", f$control$Bsplines_degree)
    ck <- tryCatch(jmb_check(f, v, TR), error = function(e) list(ok = FALSE, msg = paste("check failed:", conditionMessage(e))))
    say("  prediction check (", vn, "): ", if (ck$ok) "PASSED" else "FAILED", " - ", ck$msg)
    checks[[vn]] <- data.frame(version = vn, fitted = TRUE, passed = ck$ok, detail = ck$msg,
                               knots = paste(signif(kn, 4), collapse = " "))
    if (ck$ok) { fit <- f; ver <- v; break }
  }
  if (length(checks)) wcsv(do.call(rbind, checks), "JMbayes2_version_check")
  if (is.null(fit)) stop("no JMbayes2 version passed the prediction check (see tables/JMbayes2_version_check.csv)")
  say("  using: ", ver$label)
  NOTE <- paste0("JMbayes2, ", ver$label)

  step("parameters, convergence and fit statistics", {
    s <- summary(fit)
    rows <- list(); rh <- list()
    for (blk in c("Outcome1", "Survival")) {
      tb <- s[[blk]]; if (is.null(tb)) next; tb <- as.matrix(tb)
      for (r in rownames(tb)) {
        rows[[length(rows) + 1]] <- param_row(MODEL, paste0(blk, ": ", r), tb[r, "Mean"], tb[r, "StDev"],
                                              tb[r, "2.5%"], tb[r, "97.5%"], note = paste0(NOTE, "; posterior mean, SD, 95% CrI"))
        if ("Rhat" %in% colnames(tb)) rh[[length(rh) + 1]] <- data.frame(block = blk, term = r, Rhat = tb[r, "Rhat"]) }
    }
    wcsv(do.call(rbind, rows), "params_JMbayes2")
    if (length(rh)) { R <- do.call(rbind, rh); wcsv(R, "JMbayes2_Rhat")
      say("  largest R-hat ", round(max(R$Rhat, na.rm = TRUE), 4),
          if (max(R$Rhat, na.rm = TRUE) < 1.05) "  (all below 1.05: chains agree)" else "  *** above 1.05: run longer (profile standard) ***") }

    sv <- as.matrix(s$Survival)
    iv <- which(rownames(sv) == "value(PANSS)"); is <- which(rownames(sv) == "slope(PANSS)")
    if (!length(iv)) iv <- grep("value", rownames(sv)); if (!length(is)) is <- grep("slope", rownames(sv))
    if (length(iv) && length(is))
      wcsv(assoc_row(MODEL, sv[iv, "Mean"], sv[iv, "2.5%"], sv[iv, "97.5%"],
                     sv[is, "Mean"], sv[is, "2.5%"], sv[is, "97.5%"],
                     note = paste0(NOTE, "; posterior means, 95% credible intervals")), "assoc_JMbayes2")

    fs <- fit$fit_stats; g <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)[1]
    wcsv(data.frame(Model = MODEL, logLik = NA, npar = NA, AIC = NA, BIC = NA,
      logLik_longitudinal = NA, logLik_dropout_given_PANSS = NA,
      WAIC = g(fs$marginal$WAIC), DIC = g(fs$marginal$DIC), LPML = g(fs$marginal$LPML),
      event_time = if (grepl("interval censored", ver$label, fixed = TRUE)) "interval" else "midpoint",
      note = paste0(NOTE, "; WAIC, DIC, LPML marginal")), "fit_JMbayes2")
    NULL })

  step("trace plots", {
    for (p in c("alphas", "gammas", "betas", "bs_gammas")) {
      png_open(paste0("M4_JMbayes2_trace_", p), w = 2200, h = 1500)
      ok <- try(traceplot(fit, parm = p), silent = TRUE)
      dev.off()
      if (inherits(ok, "try-error")) { unlink(file.path(OUT, "figures", paste0("M4_JMbayes2_trace_", p, ".png")))
        say("  trace plot for ", p, " not available: ", conditionMessage(attr(ok, "condition"))) } }
    NULL })

  step("dynamic predictions", {
    cores_pred <- max(1L, min(4L, ncores() - 1L))
    predict_all(MODEL, function(dat, s, at, hist)
      jmb_risk(fit, ver, hist, s, as.character(at$PatientID), cores = cores_pred))
    NULL })
})
