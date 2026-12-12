## ===========================================================================
## RUN_ALL.R  -  runs the whole pipeline, stage by stage.
##   Rscript RUN_ALL.R stage1        data, dropout times, split, versions (Checkpoint 1)
##   Rscript RUN_ALL.R stage2        model selection and the four joint-model fits (Checkpoint 2)
##   Rscript RUN_ALL.R stage3        predictions and validation on the validation half
##   Rscript RUN_ALL.R stage4        example patients and the Shiny app
##   Rscript RUN_ALL.R               every stage that has scripts, in order
## Each script runs in its own R process with its own log in logs/. A script
## whose output already exists is redone (they are quick) unless it is a model
## fit, which saves itself to 02_models and resumes. The run stops at the first
## failed script, and logs/STATUS.txt says where.
## ===========================================================================
source("CONFIG.R")
SCRIPT <- "RUN_ALL"
GROUP_TIMEOUT_HOURS <- 36
dir.create(DIR_LOG, showWarnings = FALSE, recursive = TRUE)
STAGES <- list(
  stage1 = list("01_build_data.R", "02_dropout_times.R", "03_split.R", "04_versions.R"),
  ## a vector of several scripts is run IN PARALLEL, each in its own R process
  stage2 = list("20_model_selection.R",
                c("21_exactML.R", "22_JM.R", "23_JMbayes2.R", "24_INLAjoint.R", "26_sensitivity_JM.R"),
                "25_compare.R"),
  stage3 = list("30_agreement.R", "31_validation.R"),
  stage4 = list("32_tables_figures.R", "40_examples_app.R", "41_app_screens.R"),
  stage4b = list("41_app_screens.R"))   # app screenshots only (after app-only fixes)
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) args else names(STAGES)
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
st <- file.path(DIR_LOG, "STATUS.txt"); master <- file.path(DIR_LOG, "RUN_ALL.log")
note <- function(...) { m <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", ...)
  cat(m, "\n"); cat(m, "\n", file = master, append = TRUE) }
unlink(file.path(DIR_LOG, "STOP.txt"))
writeLines(paste("RUNNING", paste(todo, collapse = " "), "started", format(Sys.time())), st)
note("==== RUN_ALL ", paste(todo, collapse = " "), "  (", R.version.string, ")")
ok <- TRUE
for (stg in todo) {
  if (!stg %in% names(STAGES)) { note("unknown stage ", stg)
    writeLines(paste("FAILED unknown stage", stg, format(Sys.time())), st); ok <- FALSE; break }
  for (grp in STAGES[[stg]]) {
    for (s in grp) if (grepl("^2", s)) {     # model-fitting script: may read the development half only
      g <- try({ source(file.path("R", "00_utils.R")); check_fitting_script(file.path("R", s)) }, silent = TRUE)
      if (inherits(g, "try-error")) { note("GUARD FAILED ", s, ": ", conditionMessage(attr(g, "condition")))
        writeLines(paste("FAILED guard", s, format(Sys.time())), st); ok <- FALSE; break }
    }
    if (!ok) break
    t0 <- Sys.time()
    ex <- file.path(DIR_LOG, paste0("exit_", sub("\\.R$", "", grp), ".txt")); unlink(ex)
    for (s in grp) {
      lf <- file.path(DIR_LOG, sub("\\.R$", ".log", s))
      note("running ", s, "  (log: logs/", basename(lf), ")")
      system2(rs, c("--no-save", "--no-restore", shQuote(file.path("R", "run_one.R")), s), wait = length(grp) == 1)
    }
    writeLines(c(paste("RUNNING", stg, ":", paste(grp, collapse = " + "), "since", format(t0))), st)
    repeat {                                  # wait for every script of the group
      done <- file.exists(ex); if (all(done)) break
      if (difftime(Sys.time(), t0, units = "hours") > GROUP_TIMEOUT_HOURS) {   # a child that died without an exit file
        for (f in ex[!done]) writeLines("124", f); note("TIMEOUT after ", GROUP_TIMEOUT_HOURS, " h"); break }
      Sys.sleep(30)
      writeLines(c(paste("RUNNING", stg, ":", paste(grp, collapse = " + "), "since", format(t0)),
                   paste("  finished:", paste(grp[done], collapse = ", ")),
                   paste("  still running:", paste(grp[!done], collapse = ", "))), st)
    }
    codes <- unname(vapply(ex, function(f) suppressWarnings(as.integer(readLines(f, warn = FALSE)[1])), 0L))
    mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
    for (i in seq_along(grp)) note(if (identical(codes[i], 0L)) "done " else "FAILED ", grp[i], " (exit ", codes[i], ")")
    note("group finished in ", mins, " min")
    if (any(codes != 0L | is.na(codes))) {
      bad <- grp[codes != 0L | is.na(codes)]
      tl <- unlist(lapply(bad, function(b) c(paste("----", b), tail(readLines(file.path(DIR_LOG, sub("\\.R$", ".log", b)), warn = FALSE), 12))))
      for (z in tl) note("   | ", z)
      writeLines(c(paste("FAILED", paste(bad, collapse = ", "), format(Sys.time())), tl), st); ok <- FALSE; break
    }
  }
  if (!ok) break
}
if (ok) { writeLines(paste("DONE", paste(todo, collapse = " "), format(Sys.time())), st); note("==== RUN_ALL finished") }
quit(save = "no", status = if (ok) 0 else 1)
