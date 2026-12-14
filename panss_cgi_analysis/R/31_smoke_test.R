## ===========================================================================
## 31_smoke_test.R  -  short test of the planned package calls on 300 Peuskens
## patients (short chains), before the long fits: does JMbayes2 accept the
## no-covariate Cox model, two markers and the backward slope; does INLAjoint fit
## the two-marker model; what do the fitted objects hold; does predict() work.
## Nothing here is a result. Output: 03_models/smoke/*.txt
## ===========================================================================
SCRIPT <- "31_smoke_test"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({ library(nlme); library(survival); library(splines); library(JMbayes2) })
out <- file.path(DIR_MOD, "smoke"); dir.create(out, showWarnings = FALSE)
cs <- readRDS(file.path(DIR_MOD, "cgi_structure.rds"))
d <- read_dev(); set.seed(1)
keys <- sample(d$surv$PatientKey, 300)
sv <- d$surv[d$surv$PatientKey %in% keys, ]; sv$Tfit <- ifelse(sv$Event == 1, sv$T, HORIZON + 1e-3)
lo <- d$long[d$long$PatientKey %in% keys, ]; lo <- lo[order(lo$PatientKey, lo$week), ]
lo$PatientKey <- factor(lo$PatientKey, levels = sv$PatientKey); sv$PatientKey <- factor(sv$PatientKey, levels = levels(lo$PatientKey))
loC <- lo[!is.na(lo$CGI), ]
ctl <- lmeControl(opt = "optim", maxIter = 500, msMaxIter = 500)
KN <- c(sqrt(.Machine$double.eps), 1, 2, 4, 6, HORIZON + 2e-3)
log_txt <- function(name, x) writeLines(capture.output(x), file.path(out, name))
tm <- function(expr) { t0 <- Sys.time(); r <- try(expr, silent = TRUE); attr(r, "sec") <- as.numeric(difftime(Sys.time(), t0, units = "secs")); r }

lP <- lme(PANSS ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)),
          random = ~ ns(week, knots = c(1, 4), Boundary.knots = c(0, 8)) | PatientKey, data = lo, method = "ML", control = ctl)
lC <- do.call(lme, list(fixed = cs$fixed, random = cs$random, data = lo, method = "ML", control = ctl, na.action = na.exclude))
cx <- tm(coxph(Surv(Tfit, Event) ~ 1, data = sv, x = TRUE))
say("coxph(~1): ", if (inherits(cx, "try-error")) conditionMessage(attr(cx, "condition")) else "ok")
FF <- list(J1 = list("PANSS" = ~ value(PANSS) + slope(PANSS)),
           J2 = list("PANSS" = ~ value(PANSS) + slope(PANSS, eps = 2, direction = "back")),
           J3 = list("PANSS" = ~ value(PANSS) + slope(PANSS), "CGI" = ~ value(CGI) + slope(CGI)))
res <- list()
for (m in names(FF)) {
  if (file.exists(file.path(out, paste0(m, "_summary.txt")))) { say(m, ": done in an earlier run"); next }
  lm_ <- if (m == "J3") list(lP, lC) else lP
  f <- tm(jm(cx, lm_, time_var = "week", functional_forms = FF[[m]], Bsplines_degree = 0,
             base_hazard_segments = length(KN) - 1, knots = list(KN), n_chains = 3, n_iter = 1500, n_burnin = 500,
             n_thin = 1, cores = 3, seed = SEED_MCMC))
  if (inherits(f, "try-error")) { say(m, " FAILED: ", conditionMessage(attr(f, "condition"))); res[[m]] <- data.frame(model = m, ok = FALSE, sec = attr(f, "sec"), note = conditionMessage(attr(f, "condition"))); next }
  say(sprintf("%s fitted in %.0f s", m, attr(f, "sec")))
  log_txt(paste0(m, "_summary.txt"), summary(f))
  log_txt(paste0(m, "_statistics_Mean.txt"), str(f$statistics$Mean))
  log_txt(paste0(m, "_model_info.txt"), str(f$model_info[setdiff(names(f$model_info), c("terms", "frames"))], max.level = 2, give.attr = FALSE))
  log_txt(paste0(m, "_model_data_names.txt"), list(names(f$model_data), str(f$model_data[intersect(c("W_bar", "W_sds", "Wlong_bar", "Wlong_sds", "knots"), names(f$model_data))])))
  ## predict(): 5 patients at landmark 2, time 8 alone
  k5 <- head(sv$PatientKey[sv$Event == 0 | sv$L >= 2], 5)
  nd <- lo[lo$PatientKey %in% k5 & lo$week <= 2, ]; nd$PatientKey <- factor(as.character(nd$PatientKey))
  nd$Tfit <- 2; nd$Event <- 0
  if (m != "J3") nd$CGI <- NULL
  p <- tm(predict(f, newdata = nd, process = "event", times = HORIZON, n_samples = 500L, seed = SEED_MCMC))
  note <- if (inherits(p, "try-error")) paste("predict FAILED:", conditionMessage(attr(p, "condition"))) else
    paste("predict ok:", paste(sprintf("%.3f", as.numeric(p$pred)[abs(as.numeric(p$times) - 8) < 1e-8]), collapse = " "))
  say(m, " ", note); log_txt(paste0(m, "_predict.txt"), if (inherits(p, "try-error")) p else str(p))
  res[[m]] <- data.frame(model = m, ok = TRUE, sec = round(attr(f, "sec")), note = note)
}

## INLAjoint, two markers
if (requireNamespace("INLAjoint", quietly = TRUE)) {
  suppressPackageStartupMessages({ library(INLA); library(INLAjoint) })
  INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
  NSP <- ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8)); NSC <- ns(c(0, 8), knots = 2, Boundary.knots = c(0, 8))
  assign("f1", function(x) predict(NSP, x)[, 1], envir = globalenv()); assign("f2", function(x) predict(NSP, x)[, 2], envir = globalenv())
  assign("f3", function(x) predict(NSP, x)[, 3], envir = globalenv()); assign("f4", function(x) predict(NSC, x)[, 1], envir = globalenv())
  assign("f5", function(x) predict(NSC, x)[, 2], envir = globalenv())
  s2 <- data.frame(num = seq_len(nrow(sv)), Tfit = sv$Tfit, Event = sv$Event)
  l2 <- data.frame(num = match(as.character(lo$PatientKey), as.character(sv$PatientKey)), week = lo$week,
                   PANSS_s = (lo$PANSS - 90) / 10, CGI = lo$CGI)
  CUTS <- c(0, 1, 2, 4, 6, HORIZON + 2e-3)
  for (m in c("I1", "I3")) {
    if (file.exists(file.path(out, paste0(m, "_summary.txt")))) { say(m, ": done in an earlier run"); next }
    fl <- if (m == "I1") PANSS_s ~ f1(week) + f2(week) + f3(week) + (1 + f1(week) + f2(week) + f3(week) | num) else
      list(PANSS_s ~ f1(week) + f2(week) + f3(week) + (1 + f1(week) + f2(week) + f3(week) | num),
           CGI ~ f1(week) + f2(week) + f3(week) + (1 + f4(week) + f5(week) | num))
    f <- tm(joint(formSurv = INLA::inla.surv(time = Tfit, event = Event) ~ 1, formLong = fl, dataLong = l2, dataSurv = s2,
                  id = "num", timeVar = "week", family = if (m == "I1") "gaussian" else c("gaussian", "gaussian"),
                  basRisk = "rw1", assoc = if (m == "I1") "CV_CS" else list("CV_CS", "CV_CS"), cutpoints = CUTS,
                  corLong = (m == "I3"), control = list(int.strategy = "eb", safemode = FALSE)))
    if (inherits(f, "try-error")) { say(m, " FAILED: ", conditionMessage(attr(f, "condition")))
      res[[m]] <- data.frame(model = m, ok = FALSE, sec = round(attr(f, "sec")), note = conditionMessage(attr(f, "condition"))); next }
    say(sprintf("%s fitted in %.0f s", m, attr(f, "sec")))
    sm <- summary(f); log_txt(paste0(m, "_summary.txt"), sm)
    log_txt(paste0(m, "_summary_rownames.txt"), lapply(sm[intersect(c("FixedEff", "SurvEff", "ReffList", "AssocLS", "AssocLL"), names(sm))],
                                                       function(x) if (is.list(x) && !is.data.frame(x)) lapply(x, rownames) else rownames(x)))
    log_txt(paste0(m, "_random_names.txt"), names(f$summary.random))
    res[[m]] <- data.frame(model = m, ok = TRUE, sec = round(attr(f, "sec")), note = "fitted")
  }
}
r <- do.call(rbind, res); print(r, row.names = FALSE)
utils::write.csv(r, file.path(out, "smoke_results2.csv"), row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
