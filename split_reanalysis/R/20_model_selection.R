## ===========================================================================
## 20_model_selection.R  -  longitudinal model selection on the DEVELOPMENT half.
## 5 mean shapes x 3 random-effects structures, maximum likelihood (nlme).
## Every model also has haloperidol and randomised dose as level shifts.
## Decision rule (plan 6.1): the starting model (natural spline, knots 1 and 4,
## random intercept + spline coefficients) is kept unless AIC and BIC both rank
## the same other model first; then the run stops for Leko.
## ===========================================================================
SCRIPT <- "20_model_selection"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({ library(nlme); library(splines) })
say("==== ", SCRIPT, " started")
d <- read_dev(); long <- d$long
long$PatientKey <- factor(long$PatientKey)
say("development half: ", nlevels(long$PatientKey), " patients, ", nrow(long), " visits")

## formulas use literal knots: nlme mistakes a variable in a formula for a data column
means <- list(
  linear     = PANSS ~ week + Hal + Dose,
  quadratic  = PANSS ~ week + I(week^2) + Hal + Dose,
  spline_1_4 = PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
  spline_1_2_4 = PANSS ~ ns(week, knots = c(1, 2, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
  saturated  = PANSS ~ factor(week) + Hal + Dose)
randoms <- list(
  intercept       = ~ 1 | PatientKey,
  intercept_slope = ~ week | PatientKey,
  intercept_spline = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey)
START <- c("spline_1_4", "intercept_spline")

fit_one <- function(fm, rf) {
  for (ctl in list(lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500),
                   lmeControl(opt = "nlminb", maxIter = 500, msMaxIter = 500, niterEM = 100))) {
    f <- tryCatch(lme(fm, random = rf, data = long, method = "ML", control = ctl), error = function(e) e)
    if (!inherits(f, "error")) return(f)
  }
  f
}
res <- list(); fits <- list()
for (m in names(means)) for (r in names(randoms)) {
  t0 <- Sys.time(); f <- fit_one(means[[m]], randoms[[r]])
  key <- paste(m, r, sep = " | ")
  if (inherits(f, "error")) { say("  FAILED ", key, ": ", conditionMessage(f))
    res[[key]] <- data.frame(Mean = m, Random = r, converged = FALSE, df = NA, logLik = NA, AIC = NA,
                             BIC = NA, sigma = NA, condD = NA); next }
  fits[[key]] <- f
  D <- as.matrix(getVarCov(f)); ev <- eigen(D, symmetric = TRUE, only.values = TRUE)$values
  ll <- logLik(f)
  res[[key]] <- data.frame(Mean = m, Random = r, converged = TRUE, df = attr(ll, "df"),
                           logLik = round(as.numeric(ll), 2), AIC = round(AIC(f), 2), BIC = round(BIC(f), 2),
                           sigma = round(f$sigma, 3), condD = round(max(ev) / min(ev), 1))
  say(sprintf("  %-34s logLik %10.2f  AIC %9.2f  BIC %9.2f  sigma %.2f  cond(D) %.1f  [%.1f s]",
              key, as.numeric(ll), AIC(f), BIC(f), f$sigma, max(ev) / min(ev),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
T2 <- do.call(rbind, res); rownames(T2) <- NULL
T2$rank_AIC <- rank(T2$AIC, na.last = "keep"); T2$rank_BIC <- rank(T2$BIC, na.last = "keep")
T2$dAIC <- round(T2$AIC - min(T2$AIC, na.rm = TRUE), 2); T2$dBIC <- round(T2$BIC - min(T2$BIC, na.rm = TRUE), 2)
write_table(T2, "T2_model_selection", caption = "Table 2. Longitudinal model selection, development half (ML)")

## ---- likelihood-ratio tests of a common shape (starting model) -------------------
base <- fits[[paste(START, collapse = " | ")]]
must(!is.null(base), "the starting model converged")
long$Arm <- factor(long$Arm, ARM_ORDER)
lr <- function(f0, f1, what) {
  l0 <- logLik(f0); l1 <- logLik(f1); st <- 2 * (as.numeric(l1) - as.numeric(l0))
  df <- attr(l1, "df") - attr(l0, "df")
  data.frame(Test = what, df = df, LR = round(st, 2), p = signif(stats::pchisq(st, df, lower.tail = FALSE), 3))
}
rS <- randoms$intercept_spline
a0 <- fit_one(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Arm, rS)
a1 <- fit_one(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) * Arm, rS)
d1 <- fit_one(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) * Dose + Hal, rS)
h1 <- fit_one(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) * Hal + Dose, rS)
LRT <- rbind(
  if (!inherits(a0, "error") && !inherits(a1, "error")) lr(a0, a1, "arm x spline (common shape across the 6 arms)"),
  if (!inherits(d1, "error")) lr(base, d1, "dose x spline"),
  if (!inherits(h1, "error")) lr(base, h1, "haloperidol x spline"))
print(LRT, row.names = FALSE)
write_table(LRT, "T2b_common_shape_tests", caption = "Likelihood-ratio tests of a common trajectory shape, development half")

## ---- decision --------------------------------------------------------------------
top_aic <- T2[which.min(T2$AIC), c("Mean", "Random")]; top_bic <- T2[which.min(T2$BIC), c("Mean", "Random")]
is_start <- function(x) identical(unname(unlist(x)), START)
same_other <- identical(unname(unlist(top_aic)), unname(unlist(top_bic))) && !is_start(top_aic)
dec <- c(paste("AIC ranks first:", paste(unlist(top_aic), collapse = " | ")),
         paste("BIC ranks first:", paste(unlist(top_bic), collapse = " | ")),
         paste("Starting model:", paste(START, collapse = " | "),
               "  AIC rank", T2$rank_AIC[T2$Mean == START[1] & T2$Random == START[2]],
               "  BIC rank", T2$rank_BIC[T2$Mean == START[1] & T2$Random == START[2]]),
         if (same_other) "DECISION: AIC and BIC both prefer the same other model -> STOP for Leko (plan 6.1)"
         else "DECISION: the starting model is kept (plan 6.1)")
writeLines(dec, file.path(DIR_MOD, "model_selection_decision.txt")); cat(dec, sep = "\n")
saveRDS(base, file.path(DIR_MOD, "lme_start_dev.rds"))
must(!same_other, "model selection keeps the starting model (otherwise stop and ask Leko)")
say("==== ", SCRIPT, " finished")
