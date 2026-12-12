## ===========================================================================
## 26_sensitivity_JM.R  -  sensitivity to the random dropout-time draw.
## JM (GHk 3, same model as 22_JM.R) refitted on the 20 further draws
## (seeds 2101-2120, same procedure), DEVELOPMENT half; spread of the association
## estimates and values pooled by Rubin's rules. The primary analysis stays on 2026.
## ===========================================================================
SCRIPT <- "26_sensitivity_JM"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started")
SD <- file.path(DIR_MOD, "sensitivity_JM"); dir.create(SD, showWarnings = FALSE)
d <- read_dev(); ds <- read_dev_sensitivity()
must(setequal(unique(ds$PatientKey), d$surv$PatientKey), "the sensitivity draws cover exactly the development patients")

one_draw <- function(seed, d, ds, out_dir) {
  f <- file.path(out_dir, paste0("JM_seed", seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JM) })
  sv <- d$surv; x <- ds[ds$Seed == seed, ]
  sv$T <- x$T[match(sv$PatientKey, x$PatientKey)]
  stopifnot(all(x$Event[match(sv$PatientKey, x$PatientKey)] == sv$Event))
  sv$Tfit <- ifelse(sv$Event == 1, sv$T, HORIZON + CENS_EPS)
  lo <- d$long; lo$PatientKey <- factor(lo$PatientKey, levels = sv$PatientKey); lo <- lo[order(lo$PatientKey, lo$week), ]
  dnsW <- function(week) { h <- 1e-4
    (ns(week + h, knots = c(1, 4), Boundary.knots = c(0, 8)) - ns(week - h, knots = c(1, 4), Boundary.knots = c(0, 8))) / (2 * h) }
  environment(dnsW) <- globalenv(); assign("dnsW", dnsW, envir = globalenv())
  dForm <- list(fixed = ~ -1 + dnsW(week), indFixed = 2:4, random = ~ -1 + dnsW(week), indRandom = 2:4)
  lmeFit <- lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) + Hal + Dose,
                random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey,
                data = lo, method = "ML", control = lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500))
  coxFit <- coxph(Surv(Tfit, Event) ~ Hal + Dose, data = sv, x = TRUE)
  fit <- jointModel(lmeFit, coxFit, timeVar = "week", method = "piecewise-PH-aGH", parameterization = "both",
                    derivForm = dForm, control = list(GHk = 3, knots = JM_KNOTS, iter.EM = 150, iter.qN = 400))
  E <- summary(fit)[["CoefTable-Event"]]
  r <- data.frame(seed = seed, logLik = fit$logLik, converged = all(fit$convergence == 0),
                  a1 = E["Assoct", 1], se1 = E["Assoct", 2], a2 = E["Assoct.s", 1], se2 = E["Assoct.s", 2],
                  gH = E["Hal", 1], seH = E["Hal", 2], gD = E["Dose", 1], seD = E["Dose", 2])
  saveRDS(r, f); r
}
cl <- parallel::makeCluster(SENS_WORKERS); on.exit(parallel::stopCluster(cl), add = TRUE)
parallel::clusterCall(cl, function(root) { setwd(root); source("CONFIG.R"); NULL }, ROOT)
R <- do.call(rbind, parallel::parLapply(cl, SEEDS_SENSITIVITY, one_draw, d = d, ds = ds, out_dir = SD))
must(all(R$converged), "all 20 sensitivity fits converged")
utils::write.csv(R, file.path(DIR_MOD, "sensitivity_JM_by_seed.csv"), row.names = FALSE)

rubin <- function(est, se, scale = 1) {
  m <- length(est); qbar <- mean(est); W <- mean(se^2); B <- stats::var(est); Tv <- W + (1 + 1 / m) * B
  r <- (1 + 1 / m) * B / W; df <- (m - 1) * (1 + 1 / r)^2
  tq <- stats::qt(0.975, df)
  c(pooled = exp(scale * qbar), low = exp(scale * (qbar - tq * sqrt(Tv))), high = exp(scale * (qbar + tq * sqrt(Tv))),
    min = exp(scale * min(est)), max = exp(scale * max(est)), sd_between = scale * sqrt(B),
    within_se = scale * sqrt(W), frac_missing_info = ((1 + 1 / m) * B) / Tv)
}
Rb <- rbind(`HR per 10 points of current PANSS` = rubin(R$a1, R$se1, 10),
            `HR per 1 point/week of current slope` = rubin(R$a2, R$se2),
            `HR haloperidol` = rubin(R$gH, R$seH), `HR per mg dose` = rubin(R$gD, R$seD))
Rb <- data.frame(Quantity = rownames(Rb), round(Rb, 4), row.names = NULL)
print(Rb, row.names = FALSE)
write_table(Rb, "T_sensitivity_dropout_draws_JM",
            caption = "JM (GHk 3) over 20 further dropout-time draws: range and Rubin's-rules pooled hazard ratios")
say("==== ", SCRIPT, " finished")
