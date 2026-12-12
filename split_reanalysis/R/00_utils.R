## Shared helpers. Sourced after CONFIG.R by every script.
options(warn = 1, stringsAsFactors = FALSE, scipen = 6, error = NULL)
for (d in c(DIR_PLAN, DIR_DATA, DIR_MOD, DIR_VAL, DIR_APP, DIR_REP, DIR_LOG,
            file.path(DIR_REP, "tables"), file.path(DIR_REP, "figures")))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

if (!exists("SCRIPT")) SCRIPT <- "interactive"
## sessionInfo is written as soon as a script starts, so a failed run has one too.
writeLines(c(paste("Run at", format(Sys.time())), capture.output(sessionInfo())),
           file.path(DIR_LOG, paste0("sessionInfo_", SCRIPT, ".txt")))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(msg, "\n", sep = ""); utils::flush.console(); invisible(msg)
}
## A check that must hold. On failure it records a STOP file and halts the run.
must <- function(cond, what) {
  if (isTRUE(all(cond))) { say("CHECK OK    ", what); return(invisible(TRUE)) }
  say("CHECK FAILED  ", what)
  cat(format(Sys.time()), " ", SCRIPT, ": ", what, "\n", sep = "",
      file = file.path(DIR_LOG, "STOP.txt"), append = TRUE)
  stop("check failed: ", what, call. = FALSE)
}
## A check that is reported but does not halt (differences are listed for Leko).
report <- function(cond, what) {
  say(if (isTRUE(all(cond))) "CHECK OK    " else "CHECK DIFFERS ", what)
  invisible(isTRUE(all(cond)))
}

save_session <- function() {
  f <- file.path(DIR_LOG, paste0("sessionInfo_", SCRIPT, ".txt"))
  writeLines(c(paste("Run at", format(Sys.time())), capture.output(sessionInfo())), f)
}

## LaTeX table writer with no package dependency.
.tex_escape <- function(x) {
  x <- gsub("\\\\", "\001", x)                      # placeholder for backslash
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x <- gsub("\001", "\\textbackslash{}", x, fixed = TRUE)
  x <- gsub("~", "\\\\textasciitilde{}", x)
  x <- gsub("\\^", "\\\\textasciicircum{}", x)
  x
}
write_tex <- function(df, file, caption = "", label = "") {
  al <- paste(ifelse(vapply(df, is.numeric, TRUE), "r", "l"), collapse = "")
  fmt <- function(v) if (is.numeric(v)) ifelse(is.na(v), "", format(v, trim = TRUE)) else ifelse(is.na(v), "", .tex_escape(as.character(v)))
  body <- do.call(cbind, lapply(df, fmt))
  if (is.null(dim(body))) body <- matrix(body, nrow = nrow(df))
  lines <- c("\\begin{table}[ht]", "\\centering", "\\small",
             if (nzchar(caption)) paste0("\\caption{", .tex_escape(caption), "}"),
             if (nzchar(label)) paste0("\\label{", label, "}"),
             paste0("\\begin{tabular}{", al, "}"), "\\hline",
             paste(paste(.tex_escape(names(df)), collapse = " & "), "\\\\"), "\\hline",
             apply(body, 1, function(r) paste(paste(r, collapse = " & "), "\\\\")),
             "\\hline", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file)
}
## Every table: CSV and LaTeX, side by side.
write_table <- function(df, name, dir = file.path(DIR_REP, "tables"), caption = "") {
  utils::write.csv(df, file.path(dir, paste0(name, ".csv")), row.names = FALSE)
  write_tex(df, file.path(dir, paste0(name, ".tex")), caption = caption, label = paste0("tab:", name))
  say("  wrote ", name, ".csv/.tex (", nrow(df), " rows)")
}

## Development-half loaders. Model-fitting scripts use ONLY these.
read_dev <- function() {
  x <- list(long = utils::read.csv(file.path(DIR_DATA, "dev_long.csv")),
            surv = utils::read.csv(file.path(DIR_DATA, "dev_patients.csv")))
  stopifnot(all(c("PatientKey", "week", "PANSS", "Hal", "Dose", "Arm") %in% names(x$long)),
            all(c("PatientKey", "Hal", "Dose", "Event", "L", "R", "T") %in% names(x$surv)),
            setequal(unique(x$long$PatientKey), x$surv$PatientKey))
  x
}
read_dev_sensitivity <- function()
  utils::read.csv(file.path(DIR_DATA, "dev_dropout_times_sensitivity.csv"))
## Guard run by RUN_ALL before any model-fitting script: the script text may not
## refer to any file that holds validation patients.
check_fitting_script <- function(f) {
  txt <- readLines(f, warn = FALSE)
  txt <- sub("#.*$", "", txt)                       # comments may mention them
  hit <- BANNED_IN_FITTING[vapply(BANNED_IN_FITTING, function(b) any(grepl(b, txt, fixed = TRUE)), TRUE)]
  if (length(hit)) stop("model-fitting script ", basename(f), " refers to ", paste(hit, collapse = ", "),
                        "; fitting scripts may read only the development half (read_dev)")
  invisible(TRUE)
}
## Exact decimal text for doubles, so a re-read gives bit-identical numbers.
exact <- function(x) ifelse(is.na(x), NA_character_, sprintf("%.17g", x))
## Natural cubic spline basis of the starting model
NSB <- function(t) splines::ns(t, knots = KNOTS, Boundary.knots = BOUND)
