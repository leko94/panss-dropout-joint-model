## ===========================================================================
## 22_JM.R  -  route B: JM (maximum likelihood) with the seed-2026 imputed dropout
## times, DEVELOPMENT half. Piecewise-PH baseline with knots at weeks 1, 2, 4, 6;
## current value and current slope of the spline trajectory ("both"); fitted
## with 3 and with 5 Gauss-Hermite nodes per dimension.
## ===========================================================================
SCRIPT <- "22_JM"
source("CONFIG.R"); source(file.path("R", "00_utils.R")); source(file.path("R", "10_exact_core.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JM) })
say("==== ", SCRIPT, " started; JM ", as.character(utils::packageVersion("JM")))
d <- read_dev()
sv <- d$surv; sv$Tfit <- ifelse(sv$Event == 1, sv$T, HORIZON + CENS_EPS)
lo <- d$long; lo$PatientKey <- factor(lo$PatientKey, levels = sv$PatientKey)
lo <- lo[order(lo$PatientKey, lo$week), ]
must(all(tapply(lo$week, lo$PatientKey, max) < sv$Tfit), "every visit is before the (imputed) event or censoring time")

## derivative of the spline basis, as a function of week (JM re-evaluates it at
## its own quadrature times); literal knots, as nlme requires
dnsW <- function(week) { h <- 1e-4
  (ns(week + h, knots = c(1, 4), Boundary.knots = c(0, 8)) - ns(week - h, knots = c(1, 4), Boundary.knots = c(0, 8))) / (2 * h) }
dForm <- list(fixed = ~ -1 + dnsW(week), indFixed = 2:4, random = ~ -1 + dnsW(week), indRandom = 2:4)

lmeFit <- lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
              random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey,
              data = lo, method = "ML", control = lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500))
coxFit <- coxph(Surv(Tfit, Event) ~ Hal + Dose, data = sv, x = TRUE)

fits <- list()
for (k in JM_GHK) {
  f <- file.path(DIR_MOD, paste0("JM_GHk", k, ".rds"))
  if (file.exists(f)) { fits[[as.character(k)]] <- readRDS(f); say("  using saved JM GHk=", k); next }
  t0 <- Sys.time()
  fit <- jointModel(lmeFit, coxFit, timeVar = "week", method = "piecewise-PH-aGH",
                    parameterization = "both", derivForm = dForm,
                    control = list(GHk = k, knots = JM_KNOTS, iter.EM = 150, iter.qN = 400, verbose = FALSE))
  attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(fit, f); fits[[as.character(k)]] <- fit
  say(sprintf("  JM GHk=%d: logLik %.3f, convergence code %s, %.1f min", k, fit$logLik,
              paste(fit$convergence, collapse = ","), attr(fit, "minutes")))
}

tab <- function(fit, k) {
  s <- summary(fit)
  L <- as.data.frame(s[["CoefTable-Long"]]); E <- as.data.frame(s[["CoefTable-Event"]])
  mk <- function(T, blk) data.frame(Method = paste0("JM (GHk ", k, ")"), Parameter = paste0(blk, ": ", rownames(T)),
                                    Estimate = T[, 1], SE = T[, 2], Lower = T[, 1] - 1.96 * T[, 2], Upper = T[, 1] + 1.96 * T[, 2])
  D <- fit$coefficients$D
  rbind(mk(L, "long"), mk(E, "event"),
        data.frame(Method = paste0("JM (GHk ", k, ")"),
                   Parameter = paste0("D[", row(D)[lower.tri(D, TRUE)], ",", col(D)[lower.tri(D, TRUE)], "]"),
                   Estimate = D[lower.tri(D, TRUE)], SE = NA, Lower = NA, Upper = NA),
        data.frame(Method = paste0("JM (GHk ", k, ")"), Parameter = "sigma", Estimate = fit$coefficients$sigma,
                   SE = NA, Lower = NA, Upper = NA))
}
PT <- do.call(rbind, lapply(names(fits), function(k) tab(fits[[k]], k)))
utils::write.csv(PT, file.path(DIR_MOD, "params_JM.csv"), row.names = FALSE)
writeLines(capture.output(for (k in names(fits)) { cat("==== GHk", k, "\n"); print(summary(fits[[k]])) }),
           file.path(DIR_MOD, "JM_summary.txt"))

q <- do.call(rbind, lapply(names(fits), function(k) { f <- fits[[k]]; E <- summary(f)[["CoefTable-Event"]]
  data.frame(GHk = as.integer(k), logLik = f$logLik, AIC = AIC(f), BIC = BIC(f),
             converged = isTRUE(all(f$convergence == 0)), minutes = attr(f, "minutes"),
             alpha_value = E["Assoct", 1], alpha_slope = E["Assoct.s", 1]) }))
print(q, row.names = FALSE)
write_table(q, "T_JM_quadrature", caption = "JM fitted with 3 and 5 Gauss-Hermite nodes per dimension")
must(all(q$converged), "both JM fits report convergence")

rep_fit <- fits[[as.character(max(JM_GHK))]]          # reported: GHk 5
E <- summary(rep_fit)[["CoefTable-Event"]]
hr <- function(r, m = 1) c(exp(m * E[r, 1]), exp(m * (E[r, 1] - 1.96 * E[r, 2])), exp(m * (E[r, 1] + 1.96 * E[r, 2])))
HR <- data.frame(Method = paste0("JM (GHk ", max(JM_GHK), ")"),
  t(setNames(c(hr("Assoct", 10), hr("Assoct.s"), hr("Hal"), hr("Dose")),
    c("HR_per10_PANSS", "HR10_low", "HR10_high", "HR_slope", "HRs_low", "HRs_high",
      "HR_haloperidol", "HRh_low", "HRh_high", "HR_dose", "HRd_low", "HRd_high"))))
utils::write.csv(HR, file.path(DIR_MOD, "assoc_JM.csv"), row.names = FALSE); print(HR)

## plug-in parameters for the prediction integral (raw PANSS scale)
cf <- rep_fit$coefficients
xi <- cf$xi; must(length(xi) == 5 && all(xi > 0), "JM returns five positive baseline pieces")
saveRDS(list(th = list(beta = unname(cf$betas[1:4]), bcov = unname(cf$betas[c("Hal", "Dose")]), sigma = cf$sigma,
                       D = unname(as.matrix(cf$D)), gam = unname(cf$gammas[c("Hal", "Dose")]),
                       a1 = unname(cf$alpha), a2 = unname(cf$Dalpha), lh0 = unname(log(xi))),
             cuts = c(0, JM_KNOTS), method = paste0("JM (GHk ", max(JM_GHK), ")")),
        file.path(DIR_MOD, "plugin_JM.rds"))
say("JM baseline hazard pieces (per week): ", paste(signif(xi, 4), collapse = ", "))
say("==== ", SCRIPT, " finished")
