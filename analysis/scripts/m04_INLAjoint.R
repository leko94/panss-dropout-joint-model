## ===========================================================================
##  m04_INLAjoint.R  -  shared-parameter joint model by INLA (INLAjoint).
##
##  Two things INLAjoint needs that the other packages do not:
##   - the spline of time must be written as functions named f1, f2, f3 of
##     week (defined in common.R). Precomputed columns would freeze the current
##     value and leave the current slope with no time input at all.
##   - inla.surv() must name COLUMNS of dataSurv. Writing sv$evtime makes
##     predict() rebuild the survival part from the wrong data.
##  PANSS is fitted on the scale (PANSS - 90) / 10, which suits INLA's default
##  priors; every coefficient is converted back to raw PANSS units in the tables.
## ===========================================================================
MODULE <- "m04_INLAjoint"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))
source(file.path(SCRIPTS, "exactml_core.R"))
MODEL <- "INLAjoint (INLA)"

module_main({
  use_pkg("INLAjoint")
  try(INLA::inla.setOption(num.threads = "2:1"), silent = TRUE)
  try(INLA::inla.setOption(inla.timeout = INLA_TIMEOUT), silent = TRUE)
  D <- get_data(); TR <- D$PEUSKENS
  lo <- TR$long; sv <- TR$surv

  ## safemode = FALSE: INLA's safe mode silently reruns a crashed fit, which is
  ## how an earlier attempt spent thirteen hours before reporting failure
  ## The baseline is cut at the visit grid (pieces 0-1, 1-2, 2-4, 4-6, 6-8),
  ## as in JM and the exact ML fit. If this INLAjoint version does not take
  ## cutpoints, its default grid is used; the plug-in predictor handles both.
  fit <- cached(paste0("INLAjoint_visitgrid_", EVTIME_MODE), joint(
    formSurv = INLA::inla.surv(time = evtime, event = Dropout) ~ Hal + Dose,
    formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
               (1 + f1(week) + f2(week) + f3(week) | num),
    dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
    family = "gaussian", basRisk = "rw1", assoc = "CV_CS", cutpoints = c(0, 1, 2, 4, 6, 8 + 2 * CENS_EPS),
    control = list(int.strategy = "eb", safemode = FALSE)))
  if (is.null(fit)) { say("  visit-grid baseline not accepted; using INLAjoint's default baseline grid")
    fit <- cached(paste0("INLAjoint_", EVTIME_MODE), joint(
      formSurv = INLA::inla.surv(time = evtime, event = Dropout) ~ Hal + Dose,
      formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
                 (1 + f1(week) + f2(week) + f3(week) | num),
      dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
      family = "gaussian", basRisk = "rw1", assoc = "CV_CS",
      control = list(int.strategy = "eb", safemode = FALSE))) }
  if (is.null(fit)) stop("INLAjoint fit failed")

  fit_ic <- if (!INLA_PARAMETRIC) NULL else cached(paste0("INLAjoint_interval_exp"), joint(
    formSurv = INLA::inla.surv(time = IC_L, time2 = IC_U, event = IC_E) ~ Hal + Dose,
    formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
               (1 + f1(week) + f2(week) + f3(week) | num),
    dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
    family = "gaussian", basRisk = "exponentialsurv", assoc = "CV_CS",
    control = list(int.strategy = "eb", safemode = FALSE)))

  ## summary tables: find the mean and the 2.5% / 97.5% columns by name
  cols <- function(tb) { cn <- colnames(tb)
    c(m = 1L, lo = grep("0\\.025", cn)[1], hi = grep("0\\.975", cn)[1]) }
  extract <- function(f, label) {
    s <- summary(f); rows <- list(); a1 <- a2 <- NULL
    se <- s$SurvEff; if (is.list(se) && !is.data.frame(se)) se <- se[[1]]
    if (!is.null(se)) { se <- as.matrix(se); k <- cols(se)
      for (r in rownames(se)) rows[[length(rows) + 1]] <- param_row(label, paste0("hazard: ", r),
        se[r, k["m"]], NA, se[r, k["lo"]], se[r, k["hi"]], note = "log hazard ratio") }
    al <- s$AssocLS
    if (!is.null(al)) { al <- as.matrix(al); k <- cols(al)
      for (r in rownames(al)) {
        div <- 10                     # both associations are per 10 raw PANSS points on this scale
        rows[[length(rows) + 1]] <- param_row(label, paste0("association: ", r),
          al[r, k["m"]] / div, NA, al[r, k["lo"]] / div, al[r, k["hi"]] / div,
          note = "converted to raw PANSS units: fitted coefficient divided by 10")
        if (grepl("^CV", r)) a1 <- al[r, c(k["m"], k["lo"], k["hi"])] / div
        if (grepl("^CS", r)) a2 <- al[r, c(k["m"], k["lo"], k["hi"])] / div } }
    fe <- s$FixedEff; if (is.list(fe) && !is.data.frame(fe)) fe <- fe[[1]]
    if (!is.null(fe)) { fe <- as.matrix(fe); k <- cols(fe)
      for (r in rownames(fe)) { m <- 10; add <- if (grepl("Intercept", r)) 90 else 0
        rows[[length(rows) + 1]] <- param_row(label, paste0("longitudinal: ", r),
          fe[r, k["m"]] * m + add, NA, fe[r, k["lo"]] * m + add, fe[r, k["hi"]] * m + add,
          note = "converted to raw PANSS: x10, intercept +90") } }
    list(rows = rows, a1 = a1, a2 = a2) }

  step("parameter tables", {
    e <- extract(fit, MODEL); rows <- e$rows
    if (!is.null(fit_ic)) { e2 <- extract(fit_ic, "INLAjoint, interval censored, exponential baseline")
      rows <- c(rows, e2$rows)
      if (!is.null(e2$a1) && !is.null(e2$a2))
        wcsv(assoc_row("INLAjoint (interval censored, exponential baseline)",
             e2$a1[1], e2$a1[2], e2$a1[3], e2$a2[1], e2$a2[2], e2$a2[3],
             note = "interval-censored likelihood"), "assoc_INLAjoint_interval") }
    wcsv(do.call(rbind, rows), "params_INLAjoint")
    if (!is.null(e$a1) && !is.null(e$a2))
      wcsv(assoc_row(MODEL, e$a1[1], e$a1[2], e$a1[3], e$a2[1], e$a2[2], e$a2[3],
                     note = "posterior means and 95% credible intervals, converted to raw PANSS units"),
           "assoc_INLAjoint")
    else say("  *** association parameters not found in summary(fit)$AssocLS")
    mlik <- tryCatch(as.numeric(fit$mlik[1, 1]), error = function(e) NA)
    wcsv(data.frame(Model = MODEL, logLik = NA, npar = NA, AIC = NA, BIC = NA,
                    logLik_longitudinal = NA, logLik_dropout_given_PANSS = NA,
                    log_marginal_likelihood_INLA = mlik,
                    event_time = "midpoint",
                    note = "INLA log marginal likelihood (includes priors; PANSS modelled as (PANSS-90)/10); not comparable with the log-likelihoods of the other methods"),
         "fit_INLAjoint")
    NULL })

  ## ---------------------------------------------------------------------
  ## INLAjoint's own predict() samples and re-runs INLA for every patient: about
  ## 18 s per patient here, more than a day for all landmarks. Its posterior
  ## means are therefore turned into predictions by the exact predictor (the
  ## same one used for JM and exact ML), after checking on five patients that
  ## the two agree. Everything extracted is written to logs/INLAjoint_plugin.txt.
  inla_theta <- function(f) {
    sm <- summary(f)
    tbl <- function(x) { if (is.null(x)) return(NULL); if (is.list(x) && !is.data.frame(x)) x <- x[[1]]; as.data.frame(x) }
    FE <- rbind(tbl(sm$FixedEff), tbl(sm$SurvEff))
    pick <- function(pat, required = TRUE) {
      r <- grep(pat, rownames(FE), perl = TRUE)
      if (length(r) != 1) { if (required) stop("expected one row matching ", pat, " in the fixed effects, found ", length(r)); return(0) }
      FE[r, 1] }
    b_s  <- c(pick("^Intercept_L1$|^\\(Intercept\\)_L1$"), pick("^f1.*_L1$"), pick("^f2.*_L1$"), pick("^f3.*_L1$"))
    bc_s <- c(pick("^Hal_L1$"), pick("^Dose_L1$"))
    gam  <- c(pick("^Hal_S1$"), pick("^Dose_S1$"))
    intS <- pick("^Intercept_S1$|^\\(Intercept\\)_S1$", required = FALSE)
    ## residual SD (scaled units)
    rv <- grep("^Res\\. ?err", rownames(FE))
    sig_s <- if (length(rv) == 1) { if (grepl("variance", rownames(FE)[rv])) sqrt(FE[rv, 1]) else FE[rv, 1] } else {
      hp <- f$summary.hyperpar; r <- grep("Gaussian", rownames(hp))
      if (length(r) < 1) stop("residual variance not found"); 1 / sqrt(hp[r[1], 1]) }
    ## random-effects covariance (scaled units): variances and covariances by name
    RE <- tbl(sm$ReffList); if (is.null(RE)) stop("ReffList not found in summary()")
    rn <- rownames(RE); key <- c("Intercept", "f1", "f2", "f3")
    idx <- function(z) which(vapply(key, function(k) grepl(paste0("^\\(?", k), z), TRUE))[1]
    Dm <- matrix(NA_real_, 4, 4)
    for (r in seq_along(rn)) { parts <- strsplit(rn[r], ":", fixed = TRUE)[[1]]
      if (length(parts) == 1) { i <- idx(parts[1]); if (!is.na(i)) Dm[i, i] <- RE[r, 1] }
      else { i <- idx(parts[1]); j <- idx(parts[2]); if (!is.na(i) && !is.na(j)) Dm[i, j] <- Dm[j, i] <- RE[r, 1] } }
    if (any(is.na(Dm))) stop("could not read the 4x4 random-effects covariance from: ", paste(rn, collapse = ", "))
    if (any(grepl("SD|sd|corr|Corr", rn))) stop("ReffList is on the SD/correlation scale; expected variances")
    ## association (scaled units)
    al <- as.data.frame(sm$AssocLS); cv <- al[grep("^CV", rownames(al)), 1]; cs <- al[grep("^CS", rownames(al)), 1]
    if (length(cv) != 1 || length(cs) != 1) stop("association rows not found")
    ## baseline: log hazard on its cutpoints
    rnm <- names(f$summary.random); bn <- grep("baseline", rnm, value = TRUE)[1]
    if (is.na(bn)) stop("baseline hazard not found in summary.random (", paste(rnm, collapse = ", "), ")")
    bh <- f$summary.random[[bn]]; cuts <- as.numeric(bh$ID); lb <- as.numeric(bh$mean)
    keep <- cuts < 8; cuts <- cuts[keep]; lb <- lb[keep]
    if (cuts[1] > 1e-6) stop("baseline cutpoints do not start at 0")
    ## back to raw PANSS units: PANSS_s = (PANSS - 90) / 10
    th <- list(beta = 10 * b_s + c(90, 0, 0, 0), bcov = 10 * bc_s, sigma = 10 * sig_s, Dm = 100 * Dm,
               gam = gam, a1 = cv / 10, a2 = cs / 10, bsg = lb + intS - 9 * cv)
    list(th = th, cuts = cuts, rows_fixed = rownames(FE), rows_re = rn, baseline = bn, intS = intS)
  }

  plug <- step("INLAjoint estimates for the exact predictor", {
    e <- tryCatch(inla_theta(fit), error = function(err) {
      ## record what the fit holds, so the mapping can be corrected
      sm <- try(summary(fit), silent = TRUE)
      writeLines(c(paste("EXTRACTION FAILED:", conditionMessage(err)),
                   capture.output(try(str(sm, max.level = 2), silent = TRUE)),
                   capture.output(try(print(lapply(unclass(sm)[c("FixedEff", "SurvEff", "ReffList", "AssocLS")], head, 30)), silent = TRUE)),
                   "summary.random:", capture.output(try(print(lapply(fit$summary.random, head, 20)), silent = TRUE)),
                   "summary.hyperpar:", capture.output(try(print(fit$summary.hyperpar), silent = TRUE))),
                 file.path(OUT, "logs", "INLAjoint_plugin.txt"))
      stop(err) })
    txt <- c(paste("fixed-effect rows:", paste(e$rows_fixed, collapse = " | ")),
             paste("random-effect rows:", paste(e$rows_re, collapse = " | ")),
             paste("baseline:", e$baseline, "  cutpoints:", paste(signif(e$cuts, 4), collapse = ", "),
                   "  survival intercept:", signif(e$intS, 4)),
             capture.output(str(e$th)))
    writeLines(txt, file.path(OUT, "logs", "INLAjoint_plugin.txt"))
    say("  baseline pieces start at ", paste(signif(e$cuts, 3), collapse = ", "))
    e })

  ## check: INLAjoint's own predict() against the plug-in, five patients, two landmarks
  use_plugin <- step("check the plug-in against INLAjoint's predict()", {
    if (is.null(plug)) stop("no plug-in estimates")
    rows <- list()
    for (s in c(0, 2)) {
      at <- at_risk(TR, s); at <- at[seq_len(5), ]; hist <- history_at(TR, s, at$PatientID)
      nd <- hist; nd$num <- match(as.character(nd$PatientID), as.character(at$PatientID))
      nd$evtime <- max(s, 1e-3); nd$Dropout <- 0
      r <- predict(fit, newData = nd, id = "num", horizon = HORIZON, Csurv = s, survival = TRUE,
                   NtimePoints = 33, NsampleHY = 20, NsampleFE = 30, NsampleRE = 50)
      ps <- r$PredS; ps <- ps[order(ps$num, ps$week), ]; last <- ps[!duplicated(ps$num, fromLast = TRUE), ]
      own <- 1 - last$Surv_Mean[match(seq_len(nrow(at)), last$num)]
      pl <- em_predict_th(plug$th, at, hist, s, HORIZON, cuts = plug$cuts, k = 5)
      rows[[length(rows) + 1]] <- data.frame(Landmark = s, PatientID = as.character(at$PatientID),
                                             risk_INLAjoint_predict = own, risk_plugin = pl) }
    tb <- do.call(rbind, rows); wcsv(tb, "INLAjoint_plugin_check")
    d <- max(abs(tb$risk_INLAjoint_predict - tb$risk_plugin))
    say("  largest difference, INLAjoint predict() vs plug-in: ", round(d, 4),
        if (d < 0.03) "  -> plug-in used" else "  -> TOO LARGE: INLAjoint's own predict() is used on a sample")
    d < 0.03 })

  step("dynamic predictions", {
    if (isTRUE(use_plugin)) {
      predict_all(MODEL, function(dat, s, at, hist)
        em_predict_th(plug$th, at, hist, s, HORIZON, cuts = plug$cuts, k = 5))
    } else {
      ## fallback: the package's own predictions for a random sample of 25
      ## at-risk patients per trial and landmark (the rest are left out)
      predict_all(MODEL, function(dat, s, at, hist) {
        set.seed(SEED + s); k <- sort(sample(nrow(at), min(25, nrow(at))))
        out <- rep(NA_real_, nrow(at)); ids <- at$PatientID[k]
        nd <- hist[hist$PatientID %in% ids, ]; nd$num <- match(as.character(nd$PatientID), as.character(ids))
        nd$evtime <- max(s, 1e-3); nd$Dropout <- 0
        r <- predict(fit, newData = nd, id = "num", horizon = HORIZON, Csurv = s, survival = TRUE,
                     NtimePoints = 33, NsampleHY = 10, NsampleFE = 10, NsampleRE = 20)
        ps <- r$PredS; ps <- ps[order(ps$num, ps$week), ]; last <- ps[!duplicated(ps$num, fromLast = TRUE), ]
        out[k] <- 1 - last$Surv_Mean[match(seq_along(ids), last$num)]; out })
    }
    NULL })
})
