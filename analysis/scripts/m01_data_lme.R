## ===========================================================================
##  m01_data_lme.R  -  analysis sets, descriptive figures, the trajectory and
##  random-effects choices, and the longitudinal mixed models every joint
##  model starts from. Runs before the model modules.
## ===========================================================================
MODULE <- "m01_data_lme"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

module_main({
  D <- get_data(); TR <- D$PEUSKENS

  step("analysis sets", {
    wcsv(do.call(rbind, lapply(names(D), function(n) { s <- D[[n]]$surv
      data.frame(Trial = n, patients = nrow(s), observations = nrow(D[[n]]$long),
                 dropouts = sum(s$Dropout), dropout_pct = round(100 * mean(s$Dropout), 1),
                 dose_imputed = sum(s$DoseImputed),
                 arms = paste(sort(unique(s$Treatment)), collapse = "; ")) })), "T00_analysis_sets")
    wcsv(do.call(rbind, lapply(names(D), function(n) { s <- D[[n]]$surv
      a <- aggregate(cbind(Dropout, BaselinePANSS, nVisits) ~ Treatment, s, mean)
      a$n <- as.numeric(table(s$Treatment)[a$Treatment]); a$Trial <- n
      a$Dropout <- round(100 * a$Dropout, 1); names(a)[names(a) == "Dropout"] <- "dropout_pct"; a })),
      "T00a_by_arm")
    NULL })

  step("descriptive figures", {
    d <- TR$long; sv <- TR$surv
    png_open("D1_spaghetti_by_outcome"); par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    for (k in 0:1) {
      ids <- sv$PatientID[sv$Dropout == k]
      plot(NA, xlim = c(0, 8), ylim = range(d$PANSS), xlab = "Weeks from baseline", ylab = "Total PANSS",
           main = if (k == 0) "Attended every visit" else "Missed a visit")
      for (i in head(sample(ids), 250)) { g <- d[d$PatientID == i, ]; lines(g$week, g$PANSS, col = rgb(0, 0, 0, .12)) }
      mw <- tapply(d$PANSS[d$Dropout == k], d$week[d$Dropout == k], mean)
      lines(as.numeric(names(mw)), mw, col = "red", lwd = 3) }
    dev.off()

    png_open("D2_mean_trajectory"); par(mar = c(4, 4, 2, 1))
    m0 <- tapply(d$PANSS[d$Dropout == 0], d$week[d$Dropout == 0], mean)
    m1 <- tapply(d$PANSS[d$Dropout == 1], d$week[d$Dropout == 1], mean)
    plot(as.numeric(names(m0)), m0, type = "b", pch = 16, ylim = range(c(m0, m1)),
         xlab = "Weeks from baseline", ylab = "Mean total PANSS",
         main = "Mean PANSS by whether the patient later missed a visit (training trial)")
    lines(as.numeric(names(m1)), m1, type = "b", pch = 17, col = "red")
    legend("topright", c("attended every visit", "missed a visit"), pch = c(16, 17),
           col = c("black", "red"), bty = "n"); dev.off()

    png_open("D3_dropout_by_arm", w = 2200); par(mar = c(9, 4, 2, 1))
    tb <- do.call(rbind, lapply(names(D), function(n) data.frame(lab = paste(n, D[[n]]$surv$Treatment),
                                                                  d = D[[n]]$surv$Dropout)))
    pr <- tapply(tb$d, tb$lab, mean); nn <- tapply(tb$d, tb$lab, length)
    bp <- barplot(100 * pr, las = 2, ylab = "Missed a visit (%)", cex.names = .7,
                  main = "First missed visit by trial and arm", ylim = c(0, 80))
    text(bp, 100 * pr + 3, paste0("n=", nn), cex = .6); dev.off()

    png_open("D4_visit_attrition"); par(mar = c(4, 4, 2, 1))
    plot(NA, xlim = c(0, 8), ylim = c(0, 100), xlab = "Weeks from baseline",
         ylab = "Still attending (%)", main = "Attendance by visit")
    cols <- c("black", "red", "blue")
    for (i in seq_along(D)) { s <- D[[i]]; g <- s$grid
      lines(g, vapply(g, function(w) 100 * mean(s$surv$LastAttended >= w), 0), type = "b", pch = 16, col = cols[i]) }
    legend("bottomleft", names(D), col = cols, pch = 16, lty = 1, bty = "n"); dev.off()
    NULL })

  step("trajectory shape: linear to saturated", {
    d <- TR$long; d$ID <- d$PatientID
    cmp <- function(lab, fm) {
      m <- try(lme(fm, random = ~ 1 | ID, data = d, method = "ML", control = lmeControl(opt = "optim")), silent = TRUE)
      if (inherits(m, "try-error")) { say("  ", lab, " failed"); return(NULL) }
      data.frame(shape = lab, logLik = as.numeric(logLik(m)), df = attr(logLik(m), "df"), AIC = AIC(m), BIC = BIC(m)) }
    wcsv(rbind(
      cmp("linear", PANSS ~ week + Hal + Dose),
      cmp("quadratic", PANSS ~ poly(week, 2) + Hal + Dose),
      cmp("ns 2 df, knot 2", PANSS ~ ns(week, knots = 2, Boundary.knots = c(0, 8)) + Hal + Dose),
      cmp("ns 3 df, knots 1 and 4 (chosen)", PANSS ~ ns1 + ns2 + ns3 + Hal + Dose),
      cmp("ns 4 df, knots 1, 2, 4", PANSS ~ ns(week, knots = c(1, 2, 4), Boundary.knots = c(0, 8)) + Hal + Dose),
      cmp("saturated factor(week)", PANSS ~ factor(week) + Hal + Dose)), "T01_trajectory_shape")
    NULL })

  ## The fits from the previous run (refit_v2) are reused only if they were made
  ## on exactly these patients, in exactly this order, with these observations.
  import_v2 <- function(name) {
    if (file.exists(fit_path(name))) return(invisible(TRUE))
    src <- file.path(DATA_DIR, "refit_v2", "fits", paste0(name, ".rds"))
    if (!file.exists(src)) return(invisible(FALSE))
    f <- try(readRDS(src), silent = TRUE); if (inherits(f, "try-error")) return(invisible(FALSE))
    same <- identical(levels(f$groups[[1]]), as.character(TR$surv$PatientID)) &&
            length(f$residuals[, 1]) == nrow(TR$long) &&
            isTRUE(all.equal(as.numeric(fitted(f) + resid(f)), as.numeric(TR$long$PANSS)))
    if (same) { save_atomic(f, fit_path(name)); say("  reused ", name, " from refit_v2 (verified identical data)") }
    else say("  refit_v2 copy of ", name, " is not for these data; refitting")
    invisible(same)
  }
  import_v2("lme_long"); import_v2("lme_long_inline")

  LME <- cached("lme_long",
    lme(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, random = ~ ns1 + ns2 + ns3 | PatientID,
        data = TR$long, method = "ML", control = lmeControl(opt = "optim", msMaxIter = 400, maxIter = 400)))
  ## JM and JMbayes2 re-evaluate the trajectory at arbitrary times, so they need
  ## week itself in the formula. Numerically identical to the fit above.
  LME_JM <- cached("lme_long_inline",
    lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
        random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientID,
        data = TR$long, method = "ML", control = lmeControl(opt = "optim", msMaxIter = 400, maxIter = 400)))
  if (is.null(LME) || is.null(LME_JM)) stop("the longitudinal mixed model could not be fitted")
  say("  logLik: column basis ", round(as.numeric(logLik(LME)), 3),
      "   inline basis ", round(as.numeric(logLik(LME_JM)), 3), "  (must agree)")

  step("random-effects structure", {
    d <- TR$long
    f <- function(lab, rnd) {
      m <- try(lme(PANSS ~ ns1 + ns2 + ns3 + Hal + Dose, random = rnd, data = d, method = "ML",
                   control = lmeControl(opt = "optim", msMaxIter = 300)), silent = TRUE)
      if (inherits(m, "try-error")) return(NULL)
      ev <- eigen(as.matrix(getVarCov(m)), only.values = TRUE)$values
      data.frame(structure = lab, logLik = as.numeric(logLik(m)), df = attr(logLik(m), "df"),
                 AIC = AIC(m), BIC = BIC(m), sigma = m$sigma, condition_number = max(ev) / min(ev)) }
    wcsv(do.call(rbind, list(f("intercept", ~ 1 | PatientID), f("intercept + week", ~ week | PatientID),
      f("intercept + ns1", ~ ns1 | PatientID), f("intercept + ns1 + ns2", ~ ns1 + ns2 | PatientID),
      f("intercept + ns1 + ns2 + ns3 (chosen)", ~ ns1 + ns2 + ns3 | PatientID))), "T02_random_effects")
    NULL })

  step("longitudinal diagnostics", {
    png_open("M1_longitudinal_residuals"); par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    r <- resid(LME, type = "normalized"); fv <- fitted(LME)
    plot(fv, r, pch = 16, col = rgb(0, 0, 0, .2), xlab = "Fitted", ylab = "Normalised residual",
         main = "Residuals against fitted"); abline(h = 0, col = "red")
    qqnorm(r, pch = 16, col = rgb(0, 0, 0, .2), main = "Residual Q-Q"); qqline(r, col = "red")
    boxplot(split(r, TR$long$week), xlab = "Week", ylab = "Normalised residual", main = "Residuals by visit")
    abline(h = 0, col = "red")
    plot(TR$long$PANSS, fv, pch = 16, col = rgb(0, 0, 0, .2), xlab = "Observed PANSS", ylab = "Fitted",
         main = "Observed against fitted"); abline(0, 1, col = "red"); dev.off()

    png_open("M2_random_effects_qq"); B <- as.matrix(ranef(LME)); par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    for (j in seq_len(ncol(B))) { qqnorm(B[, j], main = colnames(B)[j], pch = 16, col = rgb(0, 0, 0, .3))
      qqline(B[, j], col = "red") }
    dev.off()

    png_open("M3_fitted_population_trajectory"); par(mar = c(4, 4, 2, 1))
    tt <- seq(0, 8, length.out = 200); fx <- fixef(LME)
    mu <- fx[1] + NSB(tt) %*% fx[2:4] + fx["Dose"] * mean(TR$surv$Dose)
    obs <- tapply(TR$long$PANSS, TR$long$week, mean)
    plot(tt, mu, type = "l", lwd = 2, ylim = range(c(mu, obs)), xlab = "Weeks from baseline",
         ylab = "Total PANSS", main = "Fitted population trajectory, natural spline with knots at weeks 1 and 4")
    points(as.numeric(names(obs)), obs, pch = 16, col = "red")
    legend("topright", c("fitted", "observed mean"), lty = c(1, NA), pch = c(NA, 16),
           col = c("black", "red"), bty = "n"); dev.off()
    NULL })
})
