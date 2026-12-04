## ===========================================================================
##  RUN_ALL.R  -  runs the whole refit.
##
##    From a terminal:  Rscript RUN_ALL.R               (everything)
##                      Rscript RUN_ALL.R m04 m09       (only these modules)
##    Only some, from RStudio:  ONLY <- c("m04", "m09"); source(".../RUN_ALL.R")
##    From RStudio:     source("C:/path/to/figures_final/refit_v3/RUN_ALL.R")
##    On Windows:       double-click RUN_REFIT_V3.bat
##
##  Order:  m00 smoke test (1-3 min)  ->  m01 data and mixed models  ->
##          m02 JM, m03 JMbayes2, m04 INLAjoint, m05 lcmm, m06 Cox, m07 exact ML
##          IN PARALLEL, each in its own R process  ->  m10 placebo dropout analysis
##          ->  m09 validation report  ->  m11 example patients and the Shiny app bundle.
##
##  Every module writes logs/<module>.log as it goes. Finished fits are kept in
##  fits/ and reused, so re-running after a crash only redoes what is missing.
##  To refit a model from scratch, delete its file in fits/.
## ===========================================================================
options(error = NULL, warn = 1)

.top <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3" })()
source(file.path(.top, "CONFIG.R"))
SCR <- file.path(.top, "scripts")
for (d in c("logs", "status", "fits", "preds", "tables", "figures"))
  dir.create(file.path(.top, d), showWarnings = FALSE, recursive = TRUE)

IS_WIN  <- .Platform$OS.type == "windows"
RSCRIPT <- file.path(R.home("bin"), if (IS_WIN) "Rscript.exe" else "Rscript")
## children inherit the library paths of this R session, including a personal
## library set up in RStudio
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

DLOG <- file.path(.top, "logs", "RUN_ALL.log")
note <- function(...) {
  m <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(m, "\n", sep = ""); cat(m, "\n", sep = "", file = DLOG, append = TRUE)
  utils::flush.console() }

## module -> which smoke-test package it needs, whether it needs m01, its cost
## in cores, and its expected share of the run (longest launched first)
MODS <- data.frame(
  module = c("m02_JM", "m03_JMbayes2", "m04_INLAjoint", "m05_lcmm", "m06_cox", "m07_exactML"),
  key    = c("JM",     "JMbayes2",     "INLAjoint",     "lcmm",     "Cox",     "ExactML"),
  smoke  = c("JM",     "JMbayes2",     "INLAjoint",     "lcmm",     "core",    "ExactML"),
  needs_lme = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
  cores  = c(1, 3, 2, 1, 1, 1),
  order  = c(3, 1, 4, 2, 6, 5))
MODS <- MODS[order(MODS$order), ]

TIMEOUT_H <- if (!is.na(MODULE_TIMEOUT_HOURS)) MODULE_TIMEOUT_HOURS else
  c(trial = 3, fast = 8, standard = 16, full = 30)[[PROFILE]]

## which modules to run: all, or the ones named on the command line
## From RStudio, set ONLY first, e.g.  ONLY <- c("m04", "m09"); source(".../RUN_ALL.R")
## ONLY is removed after it is read, so the next run is a full run again.
args <- commandArgs(TRUE)
if (exists("ONLY", envir = globalenv(), inherits = FALSE)) {
  args <- as.character(get("ONLY", envir = globalenv())); rm("ONLY", envir = globalenv()) }
want <- function(m) !length(args) || any(startsWith(m, args)) || m %in% args

st_file <- function(m, ext) file.path(.top, "status", paste0(m, ".", ext))
status_of <- function(m) {
  if (file.exists(st_file(m, "done"))) return("done")
  if (file.exists(st_file(m, "failed"))) return("failed")
  "running" }
read_pid <- function(m) { f <- st_file(m, "pid")
  if (!file.exists(f)) return(NA_integer_)
  suppressWarnings(as.integer(tryCatch(readLines(f, warn = FALSE)[1], error = function(e) NA))) }
status_msg <- function(m) { x <- tryCatch(readLines(st_file(m, "failed"), warn = FALSE), error = function(e) "")
  paste(head(x, 2), collapse = ": ") }
pid_alive <- function(pid) {
  if (is.na(pid)) return(NA)
  if (IS_WIN) {
    ## The image name differs between R versions (Rterm.exe, Rscript.exe, R.exe),
    ## so only the process number is matched. A recycled number can only make a
    ## dead module look alive, never the reverse, and the watchdog still applies.
    x <- suppressWarnings(tryCatch(system2("tasklist", c("/FI", shQuote(paste("PID eq", pid)), "/NH", "/FO", "CSV"),
                                           stdout = TRUE, stderr = FALSE), error = function(e) NULL))
    if (is.null(x) || !is.null(attr(x, "status"))) return(NA)    # tasklist itself failed: unknown, not dead
    ## useBytes: the memory column is written in the regional format, which
    ## may not be valid text in R's locale; only the number matters here
    any(grepl(paste0(",\"", pid, "\","), x, fixed = TRUE, useBytes = TRUE))
  } else {
    suppressWarnings(system2("ps", c("-p", pid), stdout = FALSE, stderr = FALSE)) == 0
  } }
kill_tree <- function(pid) {
  if (is.na(pid) || !isTRUE(pid_alive(pid))) return(invisible())
  if (IS_WIN) {                       # never end a program that is not R
    x <- suppressWarnings(tryCatch(system2("tasklist", c("/FI", shQuote(paste("PID eq", pid)), "/NH", "/FO", "CSV"),
                                           stdout = TRUE, stderr = FALSE), error = function(e) ""))
    if (!any(grepl("^\"R", x, useBytes = TRUE))) return(invisible()) }
  ## /T also ends INLA's own inla.mkl.exe and any MCMC worker processes
  if (IS_WIN) system2("taskkill", c("/T", "/F", "/PID", pid), stdout = FALSE, stderr = FALSE)
  else { system2("pkill", c("-TERM", "-P", pid), stdout = FALSE, stderr = FALSE)
         tools::pskill(pid, tools::SIGTERM) }
  invisible() }

launch <- function(m, wait = FALSE) {
  ## a copy still running from an earlier start may be using older code:
  ## stop it, so only one copy runs and it runs the current scripts
  if (already_running(m)) {
    note("  ", m, " was still running from an earlier start (pid ", read_pid(m), "): stopping it and starting afresh")
    kill_tree(read_pid(m)); Sys.sleep(3) }
  for (e in c("done", "failed", "pid")) unlink(st_file(m, e))
  out <- file.path(.top, "logs", paste0(m, ".console.txt"))
  err <- file.path(.top, "logs", paste0(m, ".errors.txt"))
  system2(RSCRIPT, c("--no-save", "--no-restore", shQuote(file.path(SCR, paste0(m, ".R")))),
          stdout = out, stderr = err, wait = wait)
}
## a module that ended without writing its status file crashed R itself
## (a segfault in compiled code, or the watchdog): record that
mark_crashed <- function(m, why) {
  writeLines(c("FAILED", why, NA), st_file(m, "failed"))
  note("  ", m, ": ", why) }
## Windows keeps a running module's console and error files locked, so every
## read is protected: a file that cannot be read yet is simply skipped
safe_lines <- function(f) {
  if (!file.exists(f)) return(character())
  tryCatch(suppressWarnings(readLines(f, warn = FALSE)), error = function(e) character()) }
tail_log <- function(m, n = 1) { x <- safe_lines(file.path(.top, "logs", paste0(m, ".log")))
  if (!length(x)) "" else tail(x, n) }
## a module has written its status file; give its R process time to exit and
## release its files before anything reads them
wait_exit <- function(m, secs = 60) {
  pid <- read_pid(m); t0 <- Sys.time()
  while (isTRUE(pid_alive(pid)) && difftime(Sys.time(), t0, units = "secs") < secs) Sys.sleep(2) }
show_errors <- function(m) {
  x <- safe_lines(file.path(.top, "logs", paste0(m, ".errors.txt")))
  if (!length(x)) return(invisible())
  x <- x[nzchar(trimws(x))]
  x <- x[grepl("^Error|Execution halted|Fatal|segfault|caught", x)]
  for (z in tail(x, 5)) note("     ", substr(z, 1, 160)) }

## run one module in the foreground, with the watchdog
## a module counts as crashed only when its process has been missing on three
## checks in a row and it still has not written its status file
MISSES <- list()
log_idle_min <- function(m) { f <- file.path(.top, "logs", paste0(m, ".log"))
  if (!file.exists(f)) return(Inf); as.numeric(difftime(Sys.time(), file.mtime(f), units = "mins")) }
gone <- function(m, pid) {
  a <- pid_alive(pid)
  MISSES[[m]] <<- if (isFALSE(a)) (if (is.null(MISSES[[m]])) 1 else MISSES[[m]] + 1) else 0
  ## both signals must agree: the process is not found AND the module has
  ## written nothing to its log for 10 minutes
  MISSES[[m]] >= 3 && log_idle_min(m) > 10 && status_of(m) == "running" }
## a module still running from an earlier start (for instance after the
## driver was stopped) is waited for, never started a second time
already_running <- function(m) {
  pid <- read_pid(m)
  if (file.exists(st_file(m, "done")) || !isTRUE(pid_alive(pid))) return(FALSE)
  if (!IS_WIN) return(TRUE)
  x <- suppressWarnings(tryCatch(system2("tasklist", c("/FI", shQuote(paste("PID eq", pid)), "/NH", "/FO", "CSV"),
                                         stdout = TRUE, stderr = FALSE), error = function(e) ""))
  any(grepl("^\"R", x, useBytes = TRUE)) }            # the process with that number is an R process
run_sync <- function(m, hours) {
  note(">>> ", m); t0 <- Sys.time(); MISSES[[m]] <<- 0
  launch(m, wait = FALSE)
  repeat {
    Sys.sleep(5)
    s <- status_of(m)
    if (s != "running") break
    el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
    pid <- read_pid(m)
    if (el > 20 / 3600 && gone(m, pid)) { mark_crashed(m, "R process ended without finishing (crash)"); break }
    if (el > 2 / 60 && is.na(pid)) { mark_crashed(m, "R process never started: see logs/ errors file"); break }
    if (el > hours) { kill_tree(pid); mark_crashed(m, paste("stopped by the watchdog after", hours, "h")); break }
  }
  s <- status_of(m); wait_exit(m)
  note("<<< ", m, "  ", toupper(s), "  (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  if (s == "failed") { note("     ", status_msg(m)); show_errors(m) }
  s
}

## ---------------------------------------------------------------- start ---
T_START <- Sys.time()
cat("", file = DLOG)
note("refit_v3   profile ", PROFILE, "   event time ", EVTIME_MODE, "   R ", R.version$major, ".", R.version$minor,
     "   ", parallel::detectCores(), " cores   watchdog ", TIMEOUT_H, " h per model")
note("folder ", .top)
if (length(args)) note("running only: ", paste(args, collapse = ", "))
if (!file.exists(RSCRIPT)) stop("Rscript not found at ", RSCRIPT)
if (!file.exists(file.path(dirname(.top), "panss_long.csv")))
  stop("panss_long.csv not found in ", dirname(.top), ": put the clean data files there")

## 1. smoke test
smoke <- c()
if (want("m00_smoke")) {
  for (f in list.files(file.path(.top, "status"), pattern = "^smoke_", full.names = TRUE)) unlink(f)
  invisible(run_sync("m00_smoke", hours = 1))
}
for (k in unique(MODS$smoke)) { x <- safe_lines(file.path(.top, "status", paste0("smoke_", k)))
  smoke[k] <- if (length(x)) x[1] else "UNTESTED" }
smoke["core"] <- if (is.na(smoke["core"]) || smoke["core"] == "UNTESTED") "PASS" else smoke["core"]
note("smoke test: ", paste(names(smoke), smoke, sep = "=", collapse = "  "))

## 2. data and mixed models
lme_ok <- file.exists(file.path(.top, "fits", "lme_long_inline.rds"))
if (want("m01_data_lme")) lme_ok <- run_sync("m01_data_lme", hours = 2) == "done" &&
  file.exists(file.path(.top, "fits", "lme_long_inline.rds"))

## 3. the models, in parallel
todo <- MODS[vapply(MODS$module, want, TRUE) & vapply(MODS$key, function(k) isTRUE(RUN[k]), TRUE), ]
skip <- function(i, why) { note("  skipping ", todo$module[i], ": ", why); FALSE }
keep <- vapply(seq_len(nrow(todo)), function(i) {
  if (todo$needs_lme[i] && !lme_ok) return(skip(i, "the mixed model (m01) is missing"))
  sm <- smoke[todo$smoke[i]]
  if (SKIP_ON_SMOKE_FAIL && !is.na(sm) && sm == "FAIL")
    return(skip(i, "it failed the smoke test (tables/T00b_smoke_test.csv); set SKIP_ON_SMOKE_FAIL <- FALSE to force"))
  TRUE }, TRUE)
todo <- todo[keep, ]

if (nrow(todo)) {
  nc <- max(1L, parallel::detectCores() - 1L)
  slots <- nc
  maxn  <- if (!is.na(MAX_PARALLEL)) MAX_PARALLEL else nrow(todo)
  note("launching ", nrow(todo), " model module(s); ", nc, " cores available",
       if (!is.na(MAX_PARALLEL)) paste0(", at most ", MAX_PARALLEL, " at a time") else "")
  queue <- todo$module; running <- list(); finished <- c(); last_report <- Sys.time()
  cost <- setNames(pmin(todo$cores, slots), todo$module)
  repeat {
    ## start every queued module that fits in the free cores, longest first;
    ## a smaller one may go ahead of a larger one that has to wait
    used <- sum(cost[names(running)])
    repeat {
      if (!length(queue) || length(running) >= maxn) break
      fit <- which(used + cost[queue] <= slots)
      if (!length(fit)) { if (length(running)) break else fit <- 1L }
      m <- queue[fit[1]]
      launch(m, wait = FALSE); running[[m]] <- Sys.time(); MISSES[[m]] <- 0; used <- used + cost[m]
      queue <- queue[-fit[1]]; note(">>> started ", m)
    }
    if (!length(running) && !length(queue)) break
    Sys.sleep(10)
    for (m in names(running)) {
      t0 <- running[[m]]; s <- status_of(m); el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
      pid <- read_pid(m)
      if (s == "running") {
        if (el > 30 / 3600 && gone(m, pid)) mark_crashed(m, "R process ended without finishing (crash)")
        else if (el > 3 / 60 && is.na(pid)) mark_crashed(m, "R process never started: see logs/ errors file")
        else if (el > TIMEOUT_H) { kill_tree(pid); mark_crashed(m, paste("stopped by the watchdog after", TIMEOUT_H, "h")) }
        s <- status_of(m) }
      if (s != "running") {
        note("<<< ", m, "  ", toupper(s), "  (", round(el * 60, 1), " min)")
        if (s == "failed") { note("     ", status_msg(m)); show_errors(m) }
        running[[m]] <- NULL; finished <- c(finished, m) }
    }
    if (difftime(Sys.time(), last_report, units = "mins") > 5 && length(running)) {
      last_report <- Sys.time()
      note("still running: ", paste(names(running), collapse = ", "),
           if (length(queue)) paste0("   waiting: ", paste(queue, collapse = ", ")) else "")
      for (m in names(running)) note("   ", m, " | ", substr(sub("^\\S+ \\S+\\s+", "", tail_log(m)), 1, 120))
    }
  }
}

## 4. placebo dropout analysis (base R only), then the report
if (want("m10_placebo")) invisible(run_sync("m10_placebo", hours = 1))
if (want("m09_report")) invisible(run_sync("m09_report", hours = 3))

## 5. example patients, their dynamic predictions, and the bundle for the Shiny app
##    (writes into figures_final/PANSS_Dynamic_App; needs the JMbayes2 fit from m03)
if (want("m11_examples_app")) invisible(run_sync("m11_examples_app", hours = 2))

## ---------------------------------------------------------------- summary ---
note("==================== SUMMARY ====================")
for (m in c("m00_smoke", "m01_data_lme", MODS$module, "m10_placebo", "m09_report", "m11_examples_app")) {
  s <- if (file.exists(st_file(m, "done"))) safe_lines(st_file(m, "done"))
       else if (file.exists(st_file(m, "failed"))) safe_lines(st_file(m, "failed")) else character()
  if (length(s) < 3) s <- c(s, rep("", 3 - length(s))); if (!nzchar(s[1])) s[1] <- "not run"
  sf <- c(st_file(m, "done"), st_file(m, "failed")); sf <- sf[file.exists(sf)]
  old <- length(sf) && file.mtime(sf[1]) < T_START
  note(sprintf("  %-15s %-8s %6s min  %s%s", m, s[1], if (length(s) >= 3 && !is.na(s[3]) && s[3] != "NA") s[3] else "-",
               if (old) "(from an earlier run) " else "", substr(s[2], 1, 90)))
}
note("tables:  ", file.path(.top, "tables"))
note("figures: ", file.path(.top, "figures"))
note("logs:    ", file.path(.top, "logs"), "   (send RUN_ALL.log and any FAILED module's .log if something went wrong)")
