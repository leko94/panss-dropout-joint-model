## ===========================================================================
##  common.R  -  shared by every module. Do not edit; settings are in CONFIG.R.
##
##  A module sets MODULE and .here, sources this file, then calls
##  module_main({ ... }). That gives it: the configuration, a log file in
##  logs/, a status file in status/ that the driver watches, crash-proof
##  helpers, the analysis data, and the spline bases each package needs.
## ===========================================================================

## Never drop into the debugger. RStudio's "break on error" and options(error =
## browser) both trap a long run at a Browse[1]> prompt; a script must not.
options(error = NULL, warn = 1, stringsAsFactors = FALSE, scipen = 6)

if (!exists("MODULE")) MODULE <- "interactive"
if (!exists(".here"))  stop("set .here to the scripts folder before sourcing common.R")
SCRIPTS  <- normalizePath(.here, winslash = "/")
OUT      <- dirname(SCRIPTS)                 # .../figures_final/refit_v3
DATA_DIR <- dirname(OUT)                     # .../figures_final
source(file.path(OUT, "CONFIG.R"), local = FALSE)

## ---------------------------------------------------------------- profile --
.prof <- list(
  trial    = list(it =  2000, bn =  500, th =  2, ghk = 3,          lc_rep = 2,
                  lc_g = 3, boot =  200, emit = 30,  qnit = 60,  jmb_samples = 100),
  fast     = list(it = 10000, bn = 2000, th =  5, ghk = 3,          lc_rep = 6,
                  lc_g = 5, boot =  500, emit = 100, qnit = 200, jmb_samples = 200),
  standard = list(it = 30000, bn = 5000, th = 10, ghk = c(3, 5),    lc_rep = 10,
                  lc_g = 6, boot = 2000, emit = 100, qnit = 300, jmb_samples = 300),
  full     = list(it = 30000, bn = 5000, th = 10, ghk = c(3, 5, 7), lc_rep = 20,
                  lc_g = 6, boot = 2000, emit = 150, qnit = 400, jmb_samples = 500))
if (!PROFILE %in% names(.prof)) stop("PROFILE must be one of: ", paste(names(.prof), collapse = ", "))
P <- .prof[[PROFILE]]

LANDMARKS <- c(0, 1, 2, 4, 6)
HORIZON   <- 8
SEED      <- 2026
CENS_EPS  <- 1e-3     # completers are censored just AFTER their week-8 visit
KNOTS     <- c(1, 4); BOUND <- c(0, 8)   # trajectory basis, chosen by AIC and BIC
BRK       <- c(0, 1, 2, 4, 6, 8)         # the visit grid
JM_BREAKS <- if (EVTIME_MODE == "mid") c(1, 2, 4, 6) else c(1, 2, 4, 6) + 1e-3
## Every saved prediction is labelled with the settings that produced it, so a
## run with another profile, event-time rule or dose rule never reuses them.
PRED_VERSION <- "p2"   # raise when prediction code changes, so old predictions are not reused
TAG <- paste(EVTIME_MODE, FLEX_DOSE, PROFILE, PRED_VERSION, sep = "_")
PRED_DIR <- file.path(OUT, "preds", TAG)

for (d in c("logs", "status", "fits", "preds", "tables", "figures"))
  dir.create(file.path(OUT, d), showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- logging --
LOGF <- file.path(OUT, "logs", paste0(MODULE, ".log"))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(msg, "\n", sep = "")
  cat(msg, "\n", sep = "", file = LOGF, append = TRUE)
  utils::flush.console()
  invisible(msg)
}
.wseen <- new.env(parent = emptyenv())
say_warn <- function(where, msg) {            # each distinct warning at most 3 times
  key <- paste(where, msg)
  n <- if (exists(key, envir = .wseen, inherits = FALSE)) get(key, envir = .wseen) else 0L
  assign(key, n + 1L, envir = .wseen)
  if (n < 3L) say("  warning in ", where, ": ", msg)
  else if (n == 3L) say("  (further identical warnings in ", where, " suppressed)")
}

## ------------------------------------------------- status for the driver --
.status_file <- function(m, ext) file.path(OUT, "status", paste0(m, ".", ext))
.timings <- list()

module_main <- function(expr) {
  ex <- substitute(expr); env <- parent.frame()
  cat("", file = LOGF)
  for (e in c("done", "failed")) unlink(.status_file(MODULE, e))
  writeLines(as.character(Sys.getpid()), .status_file(MODULE, "pid"))
  say("==== ", MODULE, " started   profile=", PROFILE, "   event time=", EVTIME_MODE,
      "   R ", R.version$major, ".", R.version$minor, "   pid ", Sys.getpid())
  t0 <- Sys.time(); ok <- TRUE; msg <- "OK"
  tryCatch(
    withCallingHandlers(eval(ex, env),
      warning = function(w) { say_warn(MODULE, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) { ok <<- FALSE; msg <<- conditionMessage(e)
                          say("MODULE FAILED: ", msg) })
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  if (length(.timings)) {
    tt <- do.call(rbind, .timings); tt$module <- MODULE
    utils::write.csv(tt, file.path(OUT, "logs", paste0(MODULE, "_timings.csv")), row.names = FALSE) }
  say("==== ", MODULE, if (ok) " finished" else " FAILED", " in ", mins, " min")
  writeLines(c(if (ok) "OK" else "FAILED", msg, as.character(mins)),
             .status_file(MODULE, if (ok) "done" else "failed"))
  invisible(ok)
}

## Run a block; never let it stop the module. An early return() works inside.
step <- function(label, expr) {
  say("---- ", label); t0 <- Sys.time()
  ex <- substitute(expr); env <- parent.frame()
  runner <- function() eval(ex, env)
  out <- tryCatch(
    withCallingHandlers(runner(),
      warning = function(w) { say_warn(label, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) { say("FAILED: ", label, " :: ", conditionMessage(e)); NULL })
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  .timings[[length(.timings) + 1]] <<- data.frame(section = label, minutes = round(mins, 2))
  say("     ", label, " took ", round(mins, 2), " min")
  invisible(out)
}

## Compute once, reuse afterwards. Writes atomically, so a crash mid-save never
## leaves a half-written file that a later run would mistake for a finished fit.
## On failure the call stack is written to the log.
fit_path <- function(name) file.path(OUT, "fits", paste0(name, ".rds"))
save_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp", Sys.getpid())
  saveRDS(obj, tmp); file.rename(tmp, path)
}
load_fit <- function(name) { f <- fit_path(name); if (file.exists(f)) readRDS(f) else NULL }
cached <- function(name, expr) {
  f <- fit_path(name)
  if (file.exists(f)) { say("  using cached ", name); return(readRDS(f)) }
  say("  fitting ", name); t0 <- Sys.time(); stack <- NULL
  val <- tryCatch(
    withCallingHandlers(force(expr),
      warning = function(w) { say_warn(name, conditionMessage(w)); invokeRestart("muffleWarning") },
      error   = function(e) stack <<- sys.calls()),
    error = function(e) {
      say("  FAILED to fit ", name, " :: ", conditionMessage(e))
      if (length(stack)) {
        calls <- vapply(stack, function(z) paste(deparse(z, nlines = 1L, width.cutoff = 100L), collapse = ""), "")
        calls <- calls[!grepl("^(tryCatch|withCallingHandlers|doTryCatch|tryCatchList|tryCatchOne|force|eval|cached|step|module_main|runner|stack <<-)", calls)]
        say("  call stack (innermost last):"); for (z in tail(calls, 8)) say("     ", substr(z, 1, 150))
      }
      NULL })
  if (!is.null(val)) {
    save_atomic(val, f)
    say("  saved ", name, " after ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min")
  }
  val
}

wcsv <- function(x, name) {
  if (is.null(x) || !nrow(x)) { say("  (nothing to write for ", name, ")"); return(invisible(NULL)) }
  utils::write.csv(x, file.path(OUT, "tables", paste0(name, ".csv")), row.names = FALSE)
  say("  wrote tables/", name, ".csv (", nrow(x), " rows)")
}
png_open <- function(name, w = 2000, h = 1300, res = 200)
  grDevices::png(file.path(OUT, "figures", paste0(name, ".png")), width = w, height = h, res = res)

## --------------------------------------------------------------- packages --
for (p in c("splines", "nlme", "survival"))
  if (!requireNamespace(p, quietly = TRUE)) stop("required package missing: ", p)
suppressPackageStartupMessages({ library(splines); library(nlme); library(survival) })
## Optional packages are attached only by the module that uses them. They must
## be ATTACHED, not just loaded: JMbayes2's value() and slope() and INLAjoint's
## formula handling are only found on the search path.
have_pkg <- function(p) requireNamespace(p, quietly = TRUE)
use_pkg  <- function(p) {
  if (!have_pkg(p)) stop("package ", p, " is not installed")
  suppressPackageStartupMessages(library(p, character.only = TRUE))
  say("  attached ", p, " ", as.character(utils::packageVersion(p)))
}
ncores <- function() { n <- suppressWarnings(parallel::detectCores()); if (is.na(n)) 1L else n }

## ------------------------------------------------------------ the bases ----
## The same natural cubic spline, written the way each package needs it.
## (1) precomputed columns ns1..ns3 and dns1..dns3: lcmm, Cox, ExactML
NSB  <- function(t) ns(t, knots = KNOTS, Boundary.knots = BOUND)
dNSB <- function(t) { h <- 1e-5; (NSB(t + h) - NSB(t - h)) / (2 * h) }
## (2) JM evaluates the derivative form against the mixed model's model frame at
##     its quadrature times, so it must be a function of week. Literal numbers:
##     nlme mistakes any variable named in a formula for a data column.
dnsW <- function(t) { h <- 1e-5
  (ns(t + h, knots = c(1, 4), Boundary.knots = c(0, 8)) -
   ns(t - h, knots = c(1, 4), Boundary.knots = c(0, 8))) / (2 * h) }
dForm <- list(fixed  = ~ -1 + dnsW(week), indFixed  = 2:4,     # coefficients 2-4 are the spline
              random = ~ -1 + dnsW(week), indRandom = 2:4)
## (3) INLAjoint only treats week itself, or functions NAMED f1..f20 of week, as
##     time-varying, and finds them with get() in the global environment. With
##     precomputed columns its current value would be frozen and its current
##     slope would have no time input at all.
NSOBJ <- ns(c(0, 8), knots = c(1, 4), Boundary.knots = c(0, 8))
f1 <- function(x) predict(NSOBJ, x)[, 1]
f2 <- function(x) predict(NSOBJ, x)[, 2]
f3 <- function(x) predict(NSOBJ, x)[, 3]

## -------------------------------------------------------------- the data ---
## Dropout = first missed scheduled visit; the PANSS history ends at the last
## visit before that gap. The dropout time lies in (IntStart, IntEnd].
build_trial <- function(long_all, trial, dose_flex) {
  L <- long_all[long_all$Trial == trial & long_all$OnSchedule %in% c(TRUE, "True", "TRUE"), ]
  L <- L[order(L$PatientID, L$WeeksFromBaseline), ]
  grid <- sort(unique(L$WeeksFromBaseline))
  sp <- split(seq_len(nrow(L)), L$PatientID)
  keep <- vector("list", length(sp)); rows <- vector("list", length(sp))
  for (k in seq_along(sp)) {
    g <- L[sp[[k]], ]
    idx <- match(g$WeeksFromBaseline, grid)
    cut <- length(idx)
    if (cut > 1) for (j in 2:cut) if (idx[j] - idx[j - 1] > 1) { cut <- j - 1; break }
    used <- g[seq_len(cut), ]
    li   <- match(max(used$WeeksFromBaseline), grid)
    done <- li == length(grid)
    trt  <- g$Treatment[1]
    dose <- g$DoseRandomised_mg[1]
    if (is.na(dose)) dose <- if (trt == "PLACEBO") 0 else dose_flex
    keep[[k]] <- used
    rows[[k]] <- data.frame(
      PatientID = g$PatientID[1], Trial = trial, Treatment = trt, RandGroup = g$RandGroup[1],
      Dose = dose, DoseImputed = is.na(g$DoseRandomised_mg[1]) && trt != "PLACEBO",
      Hal = as.numeric(trt == "HALOPERIDOL"), Pbo = as.numeric(trt == "PLACEBO"),
      BaselinePANSS = g$BaselinePANSS[1], LastAttended = grid[li],
      Dropout = as.integer(!done),
      IntStart = if (done) NA_real_ else grid[li],
      IntEnd   = if (done) NA_real_ else grid[li + 1],
      FinalWeek = grid[length(grid)], nVisits = cut)
  }
  lo <- do.call(rbind, keep); sv <- do.call(rbind, rows)
  sv$evtime_mid   <- ifelse(sv$Dropout == 1, (sv$IntStart + sv$IntEnd) / 2, sv$FinalWeek + CENS_EPS)
  sv$evtime_right <- ifelse(sv$Dropout == 1, sv$IntEnd, sv$FinalWeek + CENS_EPS)
  sv$evtime <- if (EVTIME_MODE == "mid") sv$evtime_mid else sv$evtime_right
  ## interval coding for an interval-censored INLA fit: 0 right, 2 left, 3 interval
  sv$IC_E <- ifelse(sv$Dropout == 0, 0, ifelse(sv$IntStart == 0, 2, 3))
  sv$IC_L <- ifelse(sv$Dropout == 0, sv$FinalWeek + CENS_EPS, ifelse(sv$IntStart == 0, sv$IntEnd, sv$IntStart))
  sv$IC_U <- ifelse(sv$Dropout == 1 & sv$IntStart > 0, sv$IntEnd, sv$IC_L)
  sv$bP   <- (sv$BaselinePANSS - 90) / 10          # scaled, for lcmm class membership
  sv$num  <- seq_len(nrow(sv))
  lo$num  <- sv$num[match(lo$PatientID, sv$PatientID)]
  keepcols <- c("PatientID", "Hal", "Pbo", "Dose", "Dropout", "evtime", "evtime_mid",
                "evtime_right", "IntStart", "IntEnd", "FinalWeek", "bP", "num")
  lo <- lo[, setdiff(names(lo), setdiff(keepcols, "PatientID"))]
  lo <- merge(lo, sv[, keepcols], by = "PatientID", sort = FALSE)
  lo <- lo[order(lo$num, lo$WeeksFromBaseline), ]
  lo$week    <- lo$WeeksFromBaseline
  lo$PANSS_s <- (lo$PANSS - 90) / 10                # scaled, for INLA
  B  <- NSB(lo$week);  lo$ns1  <- B[, 1];  lo$ns2  <- B[, 2];  lo$ns3  <- B[, 3]
  dB <- dNSB(lo$week); lo$dns1 <- dB[, 1]; lo$dns2 <- dB[, 2]; lo$dns3 <- dB[, 3]
  lo$PatientID <- factor(lo$PatientID, levels = sv$PatientID)
  rownames(lo) <- NULL; rownames(sv) <- NULL
  list(long = lo, surv = sv, grid = grid)
}

get_data <- function() {
  f <- fit_path(paste0("data_", EVTIME_MODE, "_", FLEX_DOSE))
  if (file.exists(f)) return(readRDS(f))
  la <- utils::read.csv(file.path(DATA_DIR, "panss_long.csv"))
  pa <- utils::read.csv(file.path(DATA_DIR, "panss_patient.csv"))
  tp <- pa[pa$Trial == "PEUSKENS", ]
  dose_flex <- if (FLEX_DOSE == "zero") 0 else mean(tp$DoseRandomised_mg, na.rm = TRUE)
  d <- list(PEUSKENS = build_trial(la, "PEUSKENS", dose_flex),
            MARDER   = build_trial(la, "MARDER",   dose_flex),
            REMVIG   = build_trial(la, "REMVIG",   dose_flex))
  attr(d, "dose_flex") <- dose_flex
  save_atomic(d, f)
  d
}

## the patients still in the study at landmark s (they attended the visit at s),
## and their PANSS history up to and including s
at_risk <- function(dat, s) {
  sv <- dat$surv
  sv[(sv$Dropout == 0 & sv$FinalWeek > s) | (sv$Dropout == 1 & sv$IntStart >= s), ]
}
history_at <- function(dat, s, ids) {
  h <- dat$long[dat$long$PatientID %in% ids & dat$long$week <= s, ]
  h$PatientID <- factor(as.character(h$PatientID), levels = as.character(ids))
  h[order(h$PatientID, h$week), ]
}

## ------------------------------------------------------- validation tools --
## DeLong via midranks: exact, and fast enough for thousands of patients.
.place <- function(p, y) {
  x <- p[y == 1]; z <- p[y == 0]; n1 <- length(x); n0 <- length(z)
  ra <- rank(c(x, z)); rx <- rank(x); rz <- rank(z)
  list(V10 = (ra[seq_len(n1)] - rx) / n0, V01 = 1 - (ra[n1 + seq_len(n0)] - rz) / n1, n1 = n1, n0 = n0)
}
auc_fun <- function(p, y) {
  n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA_real_)
  mean(.place(p, y)$V10)
}
auc_ci <- function(p, y) {
  if (sum(y == 1) < 2 || sum(y == 0) < 2) return(c(AUC = NA, low = NA, high = NA))
  v <- .place(p, y); a <- mean(v$V10)
  se <- sqrt(stats::var(v$V10) / v$n1 + stats::var(v$V01) / v$n0)
  if (a <= 0 || a >= 1) return(c(AUC = a, low = NA, high = NA))
  sl <- se / (a * (1 - a))                       # delta method: interval on the logit scale stays in (0, 1)
  c(AUC = a, low = stats::plogis(stats::qlogis(a) - 1.96 * sl), high = stats::plogis(stats::qlogis(a) + 1.96 * sl))
}
auc_paired <- function(p1, p2, y) {
  a <- .place(p1, y); b <- .place(p2, y)
  d <- mean(a$V10) - mean(b$V10)
  se <- sqrt(stats::var(a$V10 - b$V10) / a$n1 + stats::var(a$V01 - b$V01) / a$n0)
  c(diff = d, low = d - 1.96 * se, high = d + 1.96 * se, p = 2 * stats::pnorm(-abs(d / max(se, 1e-12))))
}
ipa <- function(p, y) 1 - mean((p - y)^2) / mean((mean(y) - y)^2)
lgt <- function(p) stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
## calibration-in-the-large: intercept of the logistic model with the logit of
## the prediction as an offset (slope fixed at 1); 0 = right on average
citl <- function(p, y) {
  m <- try(suppressWarnings(stats::glm(y ~ 1, offset = lgt(p), family = stats::binomial)), silent = TRUE)
  if (inherits(m, "try-error")) return(rep(NA_real_, 3))
  s <- summary(m)$coefficients; c(s[1, 1], s[1, 1] - 1.96 * s[1, 2], s[1, 1] + 1.96 * s[1, 2])
}
## calibration slope: from glm(y ~ logit(p)); 1 = right spread. Its intercept is
## returned too but is NOT calibration-in-the-large (use citl() for that).
cal_fit <- function(p, y) {
  m <- try(suppressWarnings(stats::glm(y ~ lgt(p), family = stats::binomial)), silent = TRUE)
  if (inherits(m, "try-error")) return(rep(NA_real_, 6))
  s <- summary(m)$coefficients; if (nrow(s) < 2) return(rep(NA_real_, 6))
  c(s[1, 1], s[1, 1] - 1.96 * s[1, 2], s[1, 1] + 1.96 * s[1, 2],
    s[2, 1], s[2, 1] - 1.96 * s[2, 2], s[2, 1] + 1.96 * s[2, 2])
}

set.seed(SEED)

## --------------------------------------------------- prediction harness ---
## Every model module calls predict_all() with its own risk function. The risk
## function receives the trial data, the landmark s, the at-risk patients and
## their history up to s, and returns P(dropout before week 8 | at risk at s,
## history) for each at-risk patient, in the order of at$PatientID. Each
## trial-by-landmark block is cached, so a crash part-way resumes where it was.
predict_all <- function(model, riskfun, trials = c("PEUSKENS", "MARDER", "REMVIG"),
                        landmarks = LANDMARKS) {
  D <- get_data(); out <- list()
  bdir <- file.path(PRED_DIR, "blocks"); dir.create(bdir, showWarnings = FALSE, recursive = TRUE)
  for (tn in trials) for (s in landmarks) {
    bf <- file.path(bdir, paste0(gsub("[^A-Za-z0-9]", "_", model), "__", tn, "__s", s, ".rds"))
    if (file.exists(bf)) { out[[length(out) + 1]] <- readRDS(bf); next }
    dat <- D[[tn]]; at <- at_risk(dat, s)
    hist <- history_at(dat, s, at$PatientID)
    at <- at[at$PatientID %in% unique(as.character(hist$PatientID)), ]
    if (!nrow(at)) next
    t0 <- Sys.time()
    r <- tryCatch(withCallingHandlers(riskfun(dat, s, at, hist),
                    warning = function(w) { say_warn(paste(model, tn, s), conditionMessage(w))
                                            invokeRestart("muffleWarning") }),
                  error = function(e) { say("  prediction FAILED ", model, " ", tn, " s=", s, " :: ",
                                            conditionMessage(e)); NULL })
    if (is.null(r) || length(r) != nrow(at)) {
      if (!is.null(r)) say("  prediction returned ", length(r), " values for ", nrow(at), " patients: discarded")
      next }
    blk <- data.frame(Trial = tn, Landmark = s, PatientID = as.character(at$PatientID),
                      Model = model, pred = as.numeric(r), y = at$Dropout,
                      Treatment = at$Treatment, Pbo = at$Pbo)
    nbad <- sum(!is.finite(blk$pred))
    say(sprintf("  %-22s %-9s s=%d  n=%4d  NA=%d  mean risk %.3f  observed %.3f  [%.1f s]",
                model, tn, s, nrow(blk), nbad, mean(blk$pred, na.rm = TRUE), mean(blk$y),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    save_atomic(blk, bf); out[[length(out) + 1]] <- blk
  }
  P <- if (length(out)) do.call(rbind, out) else NULL
  if (!is.null(P)) save_atomic(P, file.path(PRED_DIR, paste0(gsub("[^A-Za-z0-9]", "_", model), ".rds")))
  invisible(P)
}

## standard parameter table: one row per term
param_row <- function(model, term, est, se = NA, lo = NA, hi = NA, note = "")
  data.frame(Model = model, Term = term, Estimate = as.numeric(est), SE = as.numeric(se),
             CI_low = as.numeric(lo), CI_high = as.numeric(hi), Note = note)
## association on the hazard-ratio scale, per 10 PANSS points and per unit slope
assoc_row <- function(model, a1, a1_lo, a1_hi, a2, a2_lo, a2_hi, note = "")
  data.frame(Model = model,
             HR_per10_PANSS = exp(10 * a1), HR_per10_low = exp(10 * a1_lo), HR_per10_high = exp(10 * a1_hi),
             HR_per_unit_slope = exp(a2), HR_slope_low = exp(a2_lo), HR_slope_high = exp(a2_hi),
             Note = note)
