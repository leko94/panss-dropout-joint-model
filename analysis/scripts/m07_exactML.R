## ===========================================================================
##  m07_exactML.R  -  exact interval-censored maximum likelihood, base R only.
##  The reference fit: no imputed dropout time, no Monte Carlo, no package API.
## ===========================================================================
MODULE <- "m07_exactML"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
source(file.path(SCRIPTS, "exactml_core.R"))
MODEL <- "Exact ML (interval censored)"

## Estimates from an earlier fit of this model to the same data, used ONLY as a
## starting point so the optimiser has less ground to cover. The fit is
## re-run to convergence from here.
V_START <- c(89.879789, -10.892716, -25.562297, -10.071761, -0.59960819, -0.0088661174,
  1.9019021, 2.8195587, -4.9173306, -6.0720491, -5.0723056, 2.822915, 27.185974,
  14.312046, 2.612947, -1.7324478, 2.0518927, 0.07040608, 0.021315083, 0.020152139,
  0.15767408, -6.1253942, -4.6066171, -4.8704795, -4.8927001, -4.865016)

module_main({
  D <- get_data(); TR <- D$PEUSKENS
  EM <- em_setup(TR, k = 3)            # 81 nodes: agrees with 625 to 0.03 log-likelihood units

  v0 <- step("starting values", {
    ll0 <- em_loglik(V_START, EM)
    if (is.finite(ll0)) { say("  starting from the earlier estimates, logLik ", round(ll0, 3)); V_START }
    else { say("  earlier estimates not usable here; starting from the mixed model")
           em_start(EM, load_fit("lme_long")) } })

  ## only a converged fit is kept as final; otherwise the checkpoint is kept and
  ## the next run continues from it, while this run reports the current values
  fit <- load_fit("ExactML_fit")
  if (is.null(fit)) {
    say("  fitting ExactML_fit (checkpointed every 25 iterations)")
    fit <- tryCatch(em_fit(EM, v0, checkpoint = file.path(OUT, "fits", "ExactML_checkpoint.rds"),
                           chunk = 25, max_chunks = 40, say = say),
                    error = function(e) { say("  FAILED: ", conditionMessage(e)); NULL })
    if (is.null(fit)) stop("the exact ML fit failed")
    if (isTRUE(fit$conv == 0)) save_atomic(fit, fit_path("ExactML_fit"))
    else say("  *** not converged within the iteration budget: results below are provisional;",
             " run again to continue from the checkpoint ***")
  } else say("  using cached ExactML_fit")
  say("  converged: ", isTRUE(fit$conv == 0), "   iterations ", fit$it, "   logLik ", round(fit$ll, 3))

  inf <- if (isTRUE(fit$conv == 0)) cached("ExactML_se", em_se(EM, fit$v, hessian = TRUE))
         else em_se(EM, fit$v, hessian = TRUE)

  step("parameter tables", {
    se <- inf$se; v <- fit$v
    say("  convergence: max |gradient| x SE = ", signif(max(abs(inf$grad * se)), 3),
        "  (well below 1 means converged)")
    tb <- do.call(rbind, lapply(seq_along(v), function(j)
      param_row(MODEL, EM_LABELS[j], v[j], se[j], v[j] - 1.96 * se[j], v[j] + 1.96 * se[j],
                note = sprintf("BHHH SE %.4g", inf$se_bhhh[j]))))
    wcsv(tb, "params_ExactML")
    a1 <- which(EM_LABELS == "alpha1, current PANSS"); a2 <- which(EM_LABELS == "alpha2, current slope")
    wcsv(assoc_row(MODEL, v[a1], v[a1] - 1.96 * se[a1], v[a1] + 1.96 * se[a1],
                   v[a2], v[a2] - 1.96 * se[a2], v[a2] + 1.96 * se[a2],
                   note = "per raw PANSS point and per PANSS point per week; observed-information SEs"),
         "assoc_ExactML")
    EM5 <- em_setup(TR, k = 5)
    ll5 <- em_loglik(v, EM5)
    parts_long <- sum(vapply(EM5$pre, function(p) {  # closed-form marginal of PANSS
      th <- em_unpack(v); mu <- sum(p$u * th$bcov)
      V <- p$Z %*% th$Dm %*% t(p$Z) + th$sigma^2 * diag(length(p$y)); cv <- chol(V)
      r <- p$y - mu - as.numeric(p$Z %*% th$beta)
      -0.5 * (length(p$y) * EM_LOG2PI + 2 * sum(log(diag(cv))) + sum(backsolve(cv, r, transpose = TRUE)^2)) }, 0))
    wcsv(data.frame(Model = MODEL, logLik = ll5, npar = EM_NPAR,
                    AIC = -2 * ll5 + 2 * EM_NPAR, BIC = -2 * ll5 + EM_NPAR * log(EM$n),
                    logLik_longitudinal = parts_long, logLik_dropout_given_PANSS = ll5 - parts_long,
                    event_time = "interval",
                    note = "observed-data log-likelihood, adaptive Gauss-Hermite 625 nodes"),
         "fit_ExactML")
    NULL })

  step("dynamic predictions", {
    predict_all(MODEL, function(dat, s, at, hist) em_predict(fit$v, at, hist, s, HORIZON, k = 5))
    ## provisional predictions are reported but not kept for reuse
    if (!isTRUE(fit$conv == 0))
      unlink(list.files(file.path(PRED_DIR, "blocks"), pattern = "^Exact_ML", full.names = TRUE))
    NULL })
})
