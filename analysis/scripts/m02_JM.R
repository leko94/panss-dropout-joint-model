## ===========================================================================
##  m02_JM.R  -  shared-parameter joint model by maximum likelihood (JM).
##  Fitted at each GHk in the profile so the quadrature question is answered
##  with evidence, then dynamic predictions from the most accurate fit.
## ===========================================================================
MODULE <- "m02_JM"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
source(file.path(SCRIPTS, "exactml_core.R"))
MODEL <- "JM (maximum likelihood)"

module_main({
  use_pkg("JM")
  D <- get_data(); TR <- D$PEUSKENS
  LME_JM <- load_fit("lme_long_inline")
  if (is.null(LME_JM)) stop("lme_long_inline not found: run m01_data_lme first")

  ## JM builds start-stop intervals from each patient's visit times to their
  ## event time; a visit AT the event time gives a zero-length interval and the
  ## fit fails ("Stop time must be > start time"). Completers are therefore
  ## censored just after their week-8 visit. Check it holds for everyone.
  lastv <- tapply(TR$long$week, TR$long$PatientID, max)
  gap <- TR$surv$evtime - lastv[as.character(TR$surv$PatientID)]
  if (any(gap <= 0)) stop(sum(gap <= 0), " patients have a visit at or after their event time")
  say("  every patient's last visit is before their event time (min gap ", signif(min(gap), 3), ")")

  cox <- coxph(Surv(evtime, Dropout) ~ Hal + Dose, data = TR$surv, x = TRUE)

  fit_jm <- function(gh) {
    ctl <- list(GHk = gh, knots = JM_BREAKS, iter.EM = P$emit, iter.qN = P$qnit, verbose = FALSE)
    ## piecewise-constant baseline on the visit grid: dropout is interval
    ## censored on that grid, so this is the exactly identified baseline
    f <- try(jointModel(LME_JM, cox, timeVar = "week", method = "piecewise-PH-aGH",
                        parameterization = "both", derivForm = dForm, control = ctl), silent = TRUE)
    if (!inherits(f, "try-error")) { attr(f, "variant") <- "piecewise-PH-aGH"; return(f) }
    say("  piecewise baseline failed (", conditionMessage(attr(f, "condition")),
        "); trying a B-spline baseline with 2 interior knots")
    ctl$knots <- NULL; ctl$lng.in.kn <- 2
    f <- jointModel(LME_JM, cox, timeVar = "week", method = "spline-PH-aGH",
                    parameterization = "both", derivForm = dForm, control = ctl)
    attr(f, "variant") <- "spline-PH-aGH"; f
  }

  fits <- list(); mins <- c()
  for (gh in sort(unique(P$ghk))) {
    nm <- paste0("JM_", EVTIME_MODE, "_", PROFILE, "_ghk", gh); t0 <- Sys.time()
    f <- cached(nm, fit_jm(gh))
    if (!is.null(f)) { fits[[as.character(gh)]] <- f
      mins[as.character(gh)] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1) }
  }
  if (!length(fits)) stop("every JM fit failed")
  best <- fits[[length(fits)]]; best_gh <- names(fits)[length(fits)]
  say("  using the GHk = ", best_gh, " fit (", attr(best, "variant"), ") for predictions")

  ## pull a coefficient table out of summary(); names follow JM's conventions
  event_table <- function(f) {
    s <- try(summary(f), silent = TRUE); if (inherits(s, "try-error")) return(NULL)
    tb <- s[["CoefTable-Event"]]; if (is.null(tb)) return(NULL); as.matrix(tb) }
  long_table <- function(f) {
    s <- try(summary(f), silent = TRUE); if (inherits(s, "try-error")) return(NULL)
    tb <- s[["CoefTable-Long"]]; if (is.null(tb)) return(NULL); as.matrix(tb) }
  assoc_of <- function(f) {
    ev <- event_table(f); co <- f$coefficients
    a1 <- as.numeric(co$alpha); a2 <- as.numeric(co$Dalpha); s1 <- s2 <- NA
    if (!is.null(ev)) {
      r1 <- which(rownames(ev) == "Assoct"); r2 <- which(rownames(ev) == "Assoct.s")
      if (length(r1)) s1 <- ev[r1, 2]; if (length(r2)) s2 <- ev[r2, 2] }
    c(a1 = a1, se1 = s1, a2 = a2, se2 = s2) }

  step("parameter and quadrature tables", {
    q <- do.call(rbind, lapply(names(fits), function(g) { f <- fits[[g]]; a <- assoc_of(f)
      data.frame(Model = MODEL, GHk = as.integer(g), nodes_per_patient = as.integer(g)^4,
                 baseline = attr(f, "variant"), logLik = as.numeric(f$logLik),
                 AIC = tryCatch(AIC(f), error = function(e) NA), BIC = tryCatch(BIC(f), error = function(e) NA),
                 alpha_value = a[["a1"]], alpha_slope = a[["a2"]],
                 HR_per10_PANSS = exp(10 * a[["a1"]]), HR_per_unit_slope = exp(a[["a2"]]),
                 minutes = unname(mins[g]), converged = isTRUE(as.numeric(f$convergence)[1] == 0)) }))
    wcsv(q, "JM_quadrature_comparison")

    rows <- list()
    for (nm in c("long", "event")) {
      tb <- if (nm == "long") long_table(best) else event_table(best)
      if (is.null(tb)) next
      for (r in rownames(tb)) rows[[length(rows) + 1]] <- param_row(MODEL, paste0(nm, ": ", r),
        tb[r, 1], tb[r, 2], tb[r, 1] - 1.96 * tb[r, 2], tb[r, 1] + 1.96 * tb[r, 2],
        note = paste0("GHk=", best_gh, ", ", attr(best, "variant")))
    }
    if (length(rows)) wcsv(do.call(rbind, rows), "params_JM")
    a <- assoc_of(best)
    wcsv(assoc_row(MODEL, a[["a1"]], a[["a1"]] - 1.96 * a[["se1"]], a[["a1"]] + 1.96 * a[["se1"]],
                   a[["a2"]], a[["a2"]] - 1.96 * a[["se2"]], a[["a2"]] + 1.96 * a[["se2"]],
                   note = paste0("GHk=", best_gh, "; per raw PANSS point and per point per week")), "assoc_JM")
    wcsv(data.frame(Model = MODEL, logLik = as.numeric(best$logLik),
                    npar = tryCatch(attr(logLik(best), "df"), error = function(e) NA),
                    AIC = tryCatch(AIC(best), error = function(e) NA), BIC = tryCatch(BIC(best), error = function(e) NA),
                    logLik_longitudinal = NA, logLik_dropout_given_PANSS = NA,
                    event_time = "midpoint",
                    note = paste0("JM's own value at GHk=", best_gh, " (pseudo-adaptive quadrature)")), "fit_JM")
    NULL })

  ## JM's estimates in the parameter layout of exactml_core.R: the same spline,
  ## random effects, covariates, association and piecewise baseline (pieces
  ## 0-1, 1-2, 2-4, 4-6, 6-8), so the exact predictor applies unchanged
  jm_to_em <- function(f) {
    co <- f$coefficients
    if (length(co$betas) != 6 || length(co$xi) != 5 || !all(dim(co$D) == 4))
      stop("JM fit does not have the expected structure (6 betas, 5 baseline pieces, 4x4 D)")
    L <- t(chol(as.matrix(co$D))); diag(L) <- log(diag(L))
    v <- c(co$betas, log(co$sigma), L[lower.tri(L, TRUE)], co$gammas[c("Hal", "Dose")],
           co$alpha, co$Dalpha, log(co$xi))
    if (length(v) != EM_NPAR || any(!is.finite(v))) stop("could not map the JM estimates")
    unname(v) }

  ## JM 1.5.2's survfitJM mis-weights the piecewise baseline (it warns
  ## "longer object length is not a multiple of shorter object length" at
  ## wk * rep(P, each = kn)) and under-predicts: about 0.04 too low at week 0.
  ## Dynamic predictions therefore use JM's estimates with exact numerical
  ## integration over the random effects (adaptive Gauss-Hermite, 625 nodes).
  ## survfitJM's own values are kept, for a sample, as a documented check.
  v_jm <- jm_to_em(best)
  step("survfitJM against the exact predictor (check)", {
    rows <- list()
    for (s in c(0, 2, 4)) {
      at <- at_risk(TR, s); at <- at[seq_len(min(40, nrow(at))), ]
      h <- history_at(TR, s, at$PatientID); h$num <- match(as.character(h$PatientID), as.character(at$PatientID))
      r <- tryCatch(suppressWarnings(survfitJM(best, newdata = h, idVar = "num", survTimes = HORIZON, simulate = FALSE)),
                    error = function(e) NULL)
      sj <- if (is.null(r)) rep(NA_real_, nrow(at)) else vapply(seq_len(nrow(at)), function(i) {
        z <- r$summaries[[as.character(i)]]; if (is.null(z)) NA_real_ else 1 - as.numeric(z[nrow(z), 2]) }, 0)
      ex <- em_predict(v_jm, at, h, s, HORIZON, k = 5)
      rows[[length(rows) + 1]] <- data.frame(Landmark = s, PatientID = as.character(at$PatientID),
                                             risk_survfitJM = sj, risk_exact = ex) }
    tb <- do.call(rbind, rows); wcsv(tb, "JM_survfitJM_check")
    say("  mean risk, survfitJM ", round(mean(tb$risk_survfitJM, na.rm = TRUE), 4),
        "   exact integration with the same estimates ", round(mean(tb$risk_exact), 4))
    NULL })

  step("dynamic predictions", {
    predict_all(MODEL, function(dat, s, at, hist) em_predict(v_jm, at, hist, s, HORIZON, k = 5))
    NULL })
})
