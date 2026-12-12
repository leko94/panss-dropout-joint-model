## ===========================================================================
## 24_INLAjoint.R  -  route D: INLAjoint (INLA) with the seed-2026 imputed dropout
## times, DEVELOPMENT half. Piecewise-constant baseline with cut points at the
## visit grid and a first-order random-walk prior; PANSS rescaled as (y - 90)/10,
## every estimate converted back to the raw scale. Integration strategy: "eb"
## (empirical Bayes: hyperparameters at their posterior mode), recorded below.
## ===========================================================================
SCRIPT <- "24_INLAjoint"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages({ library(INLA); library(INLAjoint); library(splines) })
say("==== ", SCRIPT, " started; INLAjoint ", as.character(utils::packageVersion("INLAjoint")),
    ", INLA ", as.character(utils::packageVersion("INLA")))
INLA::inla.setOption(num.threads = paste0(INLA_THREADS, ":1"))
INT_STRATEGY <- "eb"
d <- read_dev()
sv <- d$surv; sv$Tfit <- ifelse(sv$Event == 1, sv$T, HORIZON + CENS_EPS); sv$num <- seq_len(nrow(sv))
lo <- d$long; lo$num <- sv$num[match(lo$PatientKey, sv$PatientKey)]
lo <- lo[order(lo$num, lo$week), ]; lo$PANSS_s <- (lo$PANSS - PANSS_CENTRE) / PANSS_SCALE
## INLAjoint treats week, or functions NAMED f1..f20 of week (found in the global
## environment), as time-varying: the spline basis must be given that way so that
## the current value and the current slope move with time
NSOBJ <- ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8))
f1 <- function(x) predict(NSOBJ, x)[, 1]
f2 <- function(x) predict(NSOBJ, x)[, 2]
f3 <- function(x) predict(NSOBJ, x)[, 3]
CUTS <- c(0, 1, 2, 4, 6, HORIZON + 2 * CENS_EPS)

ff <- file.path(DIR_MOD, "INLAjoint_fit.rds")
if (file.exists(ff)) { fit <- readRDS(ff); say("  using saved fit") } else {
  t0 <- Sys.time()
  fit <- joint(formSurv = INLA::inla.surv(time = Tfit, event = Event) ~ Hal + Dose,
               formLong = PANSS_s ~ f1(week) + f2(week) + f3(week) + Hal + Dose +
                          (1 + f1(week) + f2(week) + f3(week) | num),
               dataLong = lo, dataSurv = sv, id = "num", timeVar = "week",
               family = "gaussian", basRisk = "rw1", assoc = "CV_CS", cutpoints = CUTS,
               control = list(int.strategy = INT_STRATEGY, safemode = FALSE))
  attr(fit, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(fit, ff)
}
say(sprintf("  fitted in %.1f min with int.strategy = \"%s\"", attr(fit, "minutes"), INT_STRATEGY))
sm <- summary(fit)
writeLines(capture.output(print(sm)), file.path(DIR_MOD, "INLAjoint_summary.txt"))
must(isTRUE(fit$ok) || is.null(fit$ok), "INLA reports a successful fit")

## ---- read the estimates (scaled units) and convert to the raw PANSS scale -------------
tbl <- function(x) { if (is.null(x)) return(NULL); if (is.list(x) && !is.data.frame(x)) x <- x[[1]]; as.data.frame(x) }
FE <- rbind(tbl(sm$FixedEff), tbl(sm$SurvEff))
row1 <- function(pat, required = TRUE) {
  r <- grep(pat, rownames(FE), perl = TRUE)
  if (length(r) != 1) { if (required) stop("expected one row matching ", pat, ", found ", length(r), ": ",
                                            paste(rownames(FE), collapse = " | ")); return(NULL) }
  FE[r, ] }
qcols <- function(x) c(mean = x[[1]], lo = x[[grep("0.025", names(x))[1]]], hi = x[[grep("0.975", names(x))[1]]])
b_s  <- rbind(qcols(row1("^Intercept_L1$|^\\(Intercept\\)_L1$")), qcols(row1("^f1.*_L1$")),
              qcols(row1("^f2.*_L1$")), qcols(row1("^f3.*_L1$")))
bc_s <- rbind(qcols(row1("^Hal_L1$")), qcols(row1("^Dose_L1$")))
gam  <- rbind(qcols(row1("^Hal_S1$")), qcols(row1("^Dose_S1$")))
ri <- row1("^Intercept_S1$|^\\(Intercept\\)_S1$", required = FALSE)
intS <- if (is.null(ri)) 0 else ri[[1]]
rv <- grep("^Res\\. ?err", rownames(FE))
sig_s <- if (length(rv) == 1) { x <- FE[rv, 1]; if (grepl("variance", rownames(FE)[rv])) sqrt(x) else x } else
  stop("residual error row not found in: ", paste(rownames(FE), collapse = " | "))
RE <- tbl(sm$ReffList); rn <- rownames(RE); key <- c("Intercept", "f1", "f2", "f3")
must(!any(grepl("SD|sd|corr|Corr", rn)), "the random-effects summary is on the variance scale")
idx <- function(z) which(vapply(key, function(k) grepl(paste0("^\\(?", k), z), TRUE))[1]
Ds <- matrix(NA_real_, 4, 4)
for (r in seq_along(rn)) { pr <- strsplit(rn[r], ":", fixed = TRUE)[[1]]
  if (length(pr) == 1) { i <- idx(pr[1]); Ds[i, i] <- RE[r, 1] } else {
    i <- idx(pr[1]); j <- idx(pr[2]); Ds[i, j] <- Ds[j, i] <- RE[r, 1] } }
must(!any(is.na(Ds)), "the 4 x 4 random-effects covariance was read")
AL <- as.data.frame(sm$AssocLS)
cv <- qcols(AL[grep("^CV", rownames(AL)), ]); cs <- qcols(AL[grep("^CS", rownames(AL)), ])
bn <- grep("baseline", names(fit$summary.random), value = TRUE)[1]
bh <- fit$summary.random[[bn]]; cuts <- as.numeric(bh$ID); lb <- as.numeric(bh$mean)
keep <- cuts < HORIZON; cuts <- cuts[keep]; lb <- lb[keep]
must(length(cuts) == 5 && abs(cuts[1]) < 1e-8, "five baseline pieces starting at week 0")

## raw scale: PANSS = 90 + 10 * PANSS_s. Value association a_s * PANSS_s = (a_s/10) PANSS - 9 a_s,
## so the raw-scale log baseline is lb + intercept - 9 * a_s(CV); slope association a_s/10.
th <- list(beta = PANSS_SCALE * b_s[, "mean"] + c(PANSS_CENTRE, 0, 0, 0), bcov = PANSS_SCALE * bc_s[, "mean"],
           sigma = PANSS_SCALE * sig_s, D = PANSS_SCALE^2 * Ds, gam = unname(gam[, "mean"]),
           a1 = unname(cv["mean"]) / PANSS_SCALE, a2 = unname(cs["mean"]) / PANSS_SCALE,
           lh0 = lb + intS - (PANSS_CENTRE / PANSS_SCALE) * unname(cv["mean"]))
saveRDS(list(th = th, cuts = cuts, method = "INLAjoint", int_strategy = INT_STRATEGY), file.path(DIR_MOD, "plugin_INLAjoint.rds"))
lab4 <- c("intercept", "spline 1", "spline 2", "spline 3")
PT <- rbind(
  data.frame(Parameter = paste0("beta: ", lab4), Estimate = th$beta,
             Lower = PANSS_SCALE * b_s[, "lo"] + c(PANSS_CENTRE, 0, 0, 0), Upper = PANSS_SCALE * b_s[, "hi"] + c(PANSS_CENTRE, 0, 0, 0)),
  data.frame(Parameter = c("beta: haloperidol", "beta: dose (mg)"), Estimate = th$bcov,
             Lower = PANSS_SCALE * bc_s[, "lo"], Upper = PANSS_SCALE * bc_s[, "hi"]),
  data.frame(Parameter = "sigma", Estimate = th$sigma, Lower = NA, Upper = NA),
  data.frame(Parameter = paste0("D[", row(Ds)[lower.tri(Ds, TRUE)], ",", col(Ds)[lower.tri(Ds, TRUE)], "]"),
             Estimate = th$D[lower.tri(Ds, TRUE)], Lower = NA, Upper = NA),
  data.frame(Parameter = c("gamma: haloperidol", "gamma: dose (mg)"), Estimate = th$gam, Lower = gam[, "lo"], Upper = gam[, "hi"]),
  data.frame(Parameter = c("alpha1: current PANSS", "alpha2: current slope"), Estimate = c(th$a1, th$a2),
             Lower = c(cv["lo"], cs["lo"]) / PANSS_SCALE, Upper = c(cv["hi"], cs["hi"]) / PANSS_SCALE),
  data.frame(Parameter = paste0("log h0: weeks ", c("0-1", "1-2", "2-4", "4-6", "6-8")), Estimate = th$lh0, Lower = NA, Upper = NA))
PT <- cbind(Method = "INLAjoint", PT[, 1:2], SE = NA, PT[, 3:4])
utils::write.csv(PT, file.path(DIR_MOD, "params_INLAjoint.csv"), row.names = FALSE)
HR <- data.frame(Method = "INLAjoint",
  HR_per10_PANSS = exp(cv[["mean"]]), HR10_low = exp(cv[["lo"]]), HR10_high = exp(cv[["hi"]]),   # per 10 raw points = per scaled unit
  HR_slope = exp(cs[["mean"]] / 10), HRs_low = exp(cs[["lo"]] / 10), HRs_high = exp(cs[["hi"]] / 10),
  HR_haloperidol = exp(gam[1, "mean"]), HRh_low = exp(gam[1, "lo"]), HRh_high = exp(gam[1, "hi"]),
  HR_dose = exp(gam[2, "mean"]), HRd_low = exp(gam[2, "lo"]), HRd_high = exp(gam[2, "hi"]))
utils::write.csv(HR, file.path(DIR_MOD, "assoc_INLAjoint.csv"), row.names = FALSE); print(HR)
writeLines(c(paste("int.strategy:", INT_STRATEGY), paste("cut points:", paste(CUTS, collapse = ", ")),
             paste("baseline:", bn, "(rw1 prior)"), paste("rows read:", paste(rownames(FE), collapse = " | ")),
             paste("random effects:", paste(rn, collapse = " | "))), file.path(DIR_MOD, "INLAjoint_settings.txt"))
say("==== ", SCRIPT, " finished")
