## run_one.R - runs one script in its own R process, logging to logs/<script>.log,
## and records its exit code in logs/exit_<script>.txt (read by RUN_ALL.R).
a <- commandArgs(trailingOnly = TRUE); s <- a[1]
source("CONFIG.R")
if (grepl("^2", s)) { SCRIPT <- "run_one"; source(file.path("R", "00_utils.R")); check_fitting_script(file.path("R", s)) }
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
lf <- file.path(DIR_LOG, sub("\\.R$", ".log", s))
code <- system2(rs, c("--no-save", "--no-restore", shQuote(file.path("R", s))), stdout = lf, stderr = lf)
writeLines(as.character(code), file.path(DIR_LOG, paste0("exit_", sub("\\.R$", "", s), ".txt")))
