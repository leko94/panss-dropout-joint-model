## ===========================================================================
##  diag_predict.R  -  one-off check of how JMbayes2 and JM return dynamic
##  predictions. Uses the fits already saved in fits/; takes about a minute.
##  Run in the RStudio console:
##    source("C:/path/to/figures_final/refit_v3/scripts/diag_predict.R")
##  Writes logs/diag_predict.txt
## ===========================================================================
MODULE <- "diag_predict"
.here <- (function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1], winslash = "/")))
  for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/"))) }
  "C:/path/to/figures_final/refit_v3/scripts" })()
source(file.path(.here, "common.R"))

OUTF <- file.path(OUT, "logs", "diag_predict.txt")
con <- file(OUTF, open = "wt"); sink(con); sink(con, type = "message")
hdr <- function(...) cat("\n==========", ..., "==========\n")
latest <- function(pat) { f <- list.files(file.path(OUT, "fits"), pattern = pat, full.names = TRUE)
  if (!length(f)) return(NULL); f <- f[order(file.mtime(f), decreasing = TRUE)][1]
  cat("using", basename(f), "\n"); readRDS(f) }
first_warning_stack <- function(expr) {
  calls <- NULL; msg <- NULL
  val <- withCallingHandlers(expr, warning = function(w) {
    if (is.null(calls)) { calls <<- sys.calls(); msg <<- conditionMessage(w) }
    invokeRestart("muffleWarning") })
  if (!is.null(msg)) { cat("FIRST WARNING:", msg, "\nraised inside (innermost last):\n")
    z <- vapply(calls, function(k) paste(deparse(k, nlines = 1L, width.cutoff = 120L), collapse = ""), "")
    z <- z[!grepl("^(withCallingHandlers|first_warning_stack|tryCatch|doTryCatch|tryCatchList|tryCatchOne|invokeRestart|\\.handleSimpleError|h\\(|warning\\()", z)]
    for (k in tail(z, 8)) cat("   ", substr(k, 1, 200), "\n") }
  val }

D <- get_data(); TR <- D$PEUSKENS
hdr("observed: Kaplan-Meier attendance in PEUSKENS")
km <- survfit(Surv(evtime, Dropout) ~ 1, data = TR$surv)
print(summary(km, times = c(1, 2, 4, 6, 8), extend = TRUE)[c("time", "surv", "n.risk")])

## ---------------------------------------------------------------- JMbayes2 --
try({
  suppressPackageStartupMessages(library(JMbayes2))
  hdr("JMbayes2", as.character(packageVersion("JMbayes2")))
  fit <- latest("^JMbayes2_.*\\.rds$")
  info <- function(lab, ex) { cat(lab, ":\n"); v <- try(ex, silent = TRUE); if (inherits(v, "try-error")) cat("  (not available)\n") else print(v) }
  info("names(fit)", names(fit))
  info("Time_right range", range(fit$model_data$Time_right))
  info("distinct event times", table(round(fit$model_data$Time_right[fit$model_data$delta == 1], 3)))
  info("baseline knots", fit$control$knots)
  info("Bsplines_degree / base_hazard_segments", c(fit$control$Bsplines_degree, fit$control$base_hazard_segments))
  info("posterior mean bs_gammas", round(fit$statistics$Mean$bs_gammas, 3))
  info("posterior mean gammas", fit$statistics$Mean$gammas)
  info("posterior mean alphas", fit$statistics$Mean$alphas)
  for (s in c(0, 2, 4)) {
    at <- at_risk(TR, s); ids <- head(as.character(at$PatientID), 3)
    nd <- history_at(TR, s, ids); nd$evtime <- max(s, 1e-3); nd$Dropout <- 0
    nd$PatientID <- factor(as.character(nd$PatientID), levels = ids)
    hdr("JMbayes2 landmark", s, ": horizon grid, return_newdata = TRUE")
    r <- try(predict(fit, newdata = nd, process = "event", times = seq(s + 0.5, 8, by = 0.5),
                     return_newdata = TRUE, n_samples = 100L, seed = SEED), silent = TRUE)
    if (inherits(r, "try-error")) cat("ERROR:", r) else {
      cat("columns:", names(r), "\n")
      keep <- intersect(c("PatientID", "week", "evtime", "Dropout", "pred_CIF", "low_CIF", "upp_CIF"), names(r))
      print(r[, keep], row.names = FALSE) }
    hdr("JMbayes2 landmark", s, ": times = 8, return_newdata = FALSE (structure)")
    r2 <- try(predict(fit, newdata = nd, process = "event", times = 8, n_samples = 100L, seed = SEED), silent = TRUE)
    if (inherits(r2, "try-error")) cat("ERROR:", r2) else str(unclass(r2), give.attr = FALSE)
  }
})

## ---------------------------------------------------------------------- JM --
try({
  suppressPackageStartupMessages(library(JM))
  hdr("JM", as.character(packageVersion("JM")))
  jf <- latest("^JM_.*ghk.*\\.rds$")
  cat("method:", jf$method, "  convergence:", jf$convergence, "\n")
  for (s in c(0, 2)) {
    at <- at_risk(TR, s); ids <- head(as.character(at$PatientID), 3)
    h <- history_at(TR, s, ids); h$num <- match(as.character(h$PatientID), ids)
    hdr("JM survfitJM landmark", s)
    r <- try(first_warning_stack(survfitJM(jf, newdata = h, idVar = "num", survTimes = HORIZON, simulate = FALSE)), silent = TRUE)
    if (inherits(r, "try-error")) cat("ERROR:", r) else {
      cat("last.time:", r$last.time, "\n"); print(r$summaries) }
    hdr("JM survfitJM landmark", s, "with last.time given explicitly")
    r3 <- try(suppressWarnings(survfitJM(jf, newdata = h, idVar = "num", survTimes = HORIZON, simulate = FALSE,
                                         last.time = rep(max(s, 1e-3), length(ids)))), silent = TRUE)
    if (inherits(r3, "try-error")) cat("ERROR:", r3) else print(r3$summaries)
  }
})

sink(type = "message"); sink(); close(con)
cat("Done. Results written to", OUTF, "\n")
