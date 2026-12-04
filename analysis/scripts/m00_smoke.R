## ===========================================================================
##  m00_smoke.R  -  one-minute check of every package API, on 150 patients.
##  Fits are tiny and nothing is kept. It tells the driver which model modules
##  can be launched, and records the exact failure message for any that cannot.
## ===========================================================================
MODULE <- "m00_smoke"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

module_main({
  D <- step("build the analysis data", {
    d <- get_data()
    for (n in names(d)) say(sprintf("  %-9s patients %5d  observations %5d  dropouts %4d (%.1f%%)",
      n, nrow(d[[n]]$surv), nrow(d[[n]]$long), sum(d[[n]]$surv$Dropout), 100 * mean(d[[n]]$surv$Dropout)))
    say("  flexible-dose arms given dose ", round(attr(d, "dose_flex"), 2), " mg (", FLEX_DOSE, ")")
    d })
  if (is.null(D)) stop("could not build the analysis data")
  TR <- D$PEUSKENS

  ## the condition JM's starting-value step needs: every subject's last PANSS
  ## visit strictly before their event or censoring time
  lastv <- tapply(TR$long$week, TR$long$PatientID, max)
  gap <- TR$surv$evtime - lastv[as.character(TR$surv$PatientID)]
  say("  min (event time - last visit) = ", signif(min(gap), 3),
      if (min(gap) > 0) "  OK: strictly positive for every patient" else "  *** NOT positive ***")

  ids <- head(TR$surv$PatientID, 150)
  sv <- TR$surv[TR$surv$PatientID %in% ids, ]
  lo <- TR$long[TR$long$PatientID %in% ids, ]
  lo$PatientID <- factor(as.character(lo$PatientID), levels = sv$PatientID)
  sv$num <- seq_len(nrow(sv)); lo$num <- match(as.character(lo$PatientID), sv$PatientID)

  res <- list()
  check <- function(pkg, what, ex, pass_if = NULL) {
    t0 <- Sys.time()
    r <- try(suppressWarnings(eval(ex)), silent = TRUE)
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    bad <- inherits(r, "try-error")
    msg <- if (bad) conditionMessage(attr(r, "condition")) else ""
    if (!bad && !is.null(pass_if)) { v <- try(pass_if(r), silent = TRUE)
      if (inherits(v, "try-error") || !isTRUE(v)) { bad <- TRUE
        msg <- if (inherits(v, "try-error")) conditionMessage(attr(v, "condition")) else "returned an unexpected structure" } }
    res[[length(res) + 1]] <<- data.frame(package = pkg, check = what,
      result = if (bad) "FAIL" else "PASS", seconds = secs, message = substr(msg, 1, 200))
    say(sprintf("  %-10s %-44s %s %5.1fs %s", pkg, what, if (bad) "FAIL" else "PASS", secs, substr(msg, 1, 80)))
    if (secs > 180) say("     *** slow: about ", round(secs * 9 / 60), " min on the full data")
    if (bad) NULL else r }

  ## ---------------- shared pieces ----------------
  sl <- check("core", "lme with the spline written inline", quote(
    lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
        random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientID,
        data = lo, method = "ML", control = lmeControl(opt = "optim", msMaxIter = 200))))
  scx <- check("core", "coxph", quote(
    coxph(Surv(evtime, Dropout) ~ Hal + Dose, data = sv, x = TRUE, model = TRUE)))
  nd2 <- lo[lo$num <= 5 & lo$week <= 2, ]          # five patients, history to week 2

  ## ---------------- JM ----------------
  if (RUN["JM"]) {
    if (!have_pkg("JM")) check("JM", "package installed", quote(stop("JM is not installed")))
    else if (!is.null(sl) && !is.null(scx)) {
      use_pkg("JM")
      sj <- check("JM", "jointModel, piecewise baseline, value+slope", quote(
        jointModel(sl, scx, timeVar = "week", method = "piecewise-PH-aGH",
                   parameterization = "both", derivForm = dForm,
                   control = list(GHk = 3, knots = JM_BREAKS, iter.EM = 3, iter.qN = 3))),
        pass_if = function(f) !is.null(f$coefficients$Dalpha))
      if (!is.null(sj)) check("JM", "survfitJM at landmark week 2", quote(
        survfitJM(sj, newdata = nd2, idVar = "num", survTimes = HORIZON, simulate = FALSE)),
        pass_if = function(r) length(r$summaries) == length(unique(nd2$num)))
    }
  }

  ## ---------------- JMbayes2 ----------------
  ## both versions (interval censored, midpoint), each with the piecewise-
  ## constant baseline; the full run uses only the versions that pass here
  jmb_ok <- character()
  if (RUN["JMbayes2"]) {
    if (!have_pkg("JMbayes2")) check("JMbayes2", "package installed", quote(stop("JMbayes2 is not installed")))
    else if (!is.null(sl)) {
      use_pkg("JMbayes2"); source(file.path(SCRIPTS, "jmb_versions.R"), local = FALSE)
      TRs <- list(long = lo, surv = sv)
      for (vn in names(jmb_versions)) {
        v <- jmb_versions[[vn]]
        fb <- check("JMbayes2", paste0(vn, ": jm, piecewise-constant baseline"), quote(
          jmb_fit(v, TRs, sl, n_iter = 1500L, n_burnin = 500L, n_chains = 1L, cores = 1L)),
          pass_if = function(f) length(f$control$knots[[1]]) == length(JMB_KNOTS) &&
                                isTRUE(all.equal(as.numeric(f$control$knots[[1]]), JMB_KNOTS, tolerance = 1e-6)))
        if (is.null(fb)) next
        ck <- check("JMbayes2", paste0(vn, ": prediction check"), quote({
          r <- jmb_check(fb, v, TRs); say("     ", r$msg); if (!r$ok) stop(r$msg); r }))
        if (!is.null(ck)) jmb_ok <- c(jmb_ok, vn)
      }
      writeLines(jmb_ok, file.path(OUT, "status", "smoke_JMbayes2_versions"))
      say("  JMbayes2 versions usable here: ", if (length(jmb_ok)) paste(jmb_ok, collapse = ", ") else "none")
    }
  }

  ## ---------------- INLAjoint ----------------
  if (RUN["INLAjoint"]) {
    if (!have_pkg("INLAjoint")) check("INLAjoint", "package installed", quote(stop("INLAjoint is not installed")))
    else {
      use_pkg("INLAjoint")
      try(INLA::inla.setOption(num.threads = "2:1"), silent = TRUE)
      try(INLA::inla.setOption(inla.timeout = 300), silent = TRUE)
      si <- check("INLAjoint", "joint, f1-f3(week), bare column names", quote(
        joint(formSurv = INLA::inla.surv(time = evtime, event = Dropout) ~ Hal + Dose,
              formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
                         (1 + f1(week) + f2(week) + f3(week) | num),
              dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
              family = "gaussian", basRisk = "rw1", assoc = "CV_CS",
              control = list(int.strategy = "eb", safemode = FALSE))),
        pass_if = function(f) !is.null(summary(f)$AssocLS))
      if (!is.null(si)) check("INLAjoint", "predict, Csurv = landmark, survival = TRUE", quote(
        predict(si, newData = nd2, id = "num", horizon = HORIZON, Csurv = 2, survival = TRUE)),
        pass_if = function(r) !is.null(r$PredS) && "Surv_Mean" %in% names(r$PredS))
      if (INLA_PARAMETRIC) check("INLAjoint", "interval censored, exponential baseline", quote(
        joint(formSurv = INLA::inla.surv(time = IC_L, time2 = IC_U, event = IC_E) ~ Hal + Dose,
              formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
                         (1 + f1(week) + f2(week) + f3(week) | num),
              dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
              family = "gaussian", basRisk = "exponentialsurv", assoc = "CV_CS",
              control = list(int.strategy = "eb", safemode = FALSE))))
    }
  }

  ## ---------------- lcmm ----------------
  ## This tests the API, not convergence: 150 patients cannot support a
  ## two-class model with several random effects, so the smallest model is used.
  if (RUN["lcmm"]) {
    if (!have_pkg("lcmm")) check("lcmm", "package installed", quote(stop("lcmm is not installed")))
    else {
      use_pkg("lcmm")
      dd <- lo; dd$num <- as.integer(dd$num)
      m1 <- check("lcmm", "Jointlcmm, 1 class", quote(
        Jointlcmm(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, random = ~ 1, subject = "num",
                  ng = 1, data = dd, survival = Surv(evtime, Dropout) ~ Hal + Dose,
                  hazard = "Weibull")),
        pass_if = function(m) m$conv %in% 1:3)
      if (!is.null(m1) && m1$conv == 1) {
        set.seed(1)
        m2 <- check("lcmm", "Jointlcmm, 2 classes from random(m1)", quote(
          Jointlcmm(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, mixture = ~ ns1 + ns2 + ns3,
                    random = ~ 1, subject = "num", ng = 2, data = dd,
                    survival = Surv(evtime, Dropout) ~ Hal + Dose, hazard = "Weibull",
                    classmb = ~ bP, B = random(m1), maxiter = 60)),
          pass_if = function(m) !is.null(m$conv))
        if (!is.null(m2) && m2$conv %in% 1:3) check("lcmm", "dynpred at landmark 2", quote(
          dynpred(m2, newdata = dd[dd$num <= 5, ], event = 1, landmark = 2,
                  horizon = HORIZON - 2, var.time = "week", draws = FALSE)),
          pass_if = function(r) all(c("pred", "num") %in% names(r$pred)))
        else say("  lcmm 2-class did not converge on 150 patients (expected); dynpred API not tested here")
      }
    }
  }

  ## ---------------- ExactML (base R) ----------------
  if (RUN["ExactML"]) check("ExactML", "likelihood on the subset", quote({
    source(file.path(SCRIPTS, "exactml_core.R"), local = TRUE)
    EM <- em_setup(list(long = lo, surv = sv)); ll <- em_loglik(em_start(EM), EM)
    if (!is.finite(ll)) stop("non-finite log-likelihood"); ll }))

  ## ---------------- verdict ----------------
  tb <- do.call(rbind, res); wcsv(tb, "T00b_smoke_test")
  for (pk in unique(tb$package)) {
    ok <- all(tb$result[tb$package == pk] == "PASS")
    if (pk == "JMbayes2") ok <- length(jmb_ok) > 0        # one working version is enough
    writeLines(if (ok) "PASS" else "FAIL", file.path(OUT, "status", paste0("smoke_", pk)))
  }
  nf <- sum(tb$result == "FAIL")
  if (nf) say("SMOKE TEST: ", nf, " check(s) FAILED. See tables/T00b_smoke_test.csv.")
  else say("SMOKE TEST: every enabled package works.")
})
