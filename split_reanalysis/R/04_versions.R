## 04_versions.R - exact versions of R and every package the analysis uses,
## written to 00_plan before any model is fitted. The first record is part of the
## plan and is never overwritten; a later run with different versions writes a
## dated file next to it and says so.
SCRIPT <- "04_versions"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
pk <- c("nlme", "survival", "splines", "JM", "JMbayes2", "INLAjoint", "INLA", "shiny",
        "haven", "foreign", "chromote")
v <- vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE))
  as.character(utils::packageVersion(p)) else "not installed", "")
body <- c(R.version.string, paste(R.version$platform), paste0(pk, " ", v))
f <- file.path(DIR_PLAN, "package_versions.txt")
if (!file.exists(f)) {
  writeLines(c(paste("Recorded", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), body,
               paste("cores", parallel::detectCores())), f)
} else {
  old <- readLines(f); old <- old[!grepl("^(Recorded|cores)", old)]
  old <- old[!grepl("^(pROC)", old)]
  same <- identical(old, body)
  if (same) say("package versions unchanged since ", readLines(f, n = 1)) else {
    g <- file.path(DIR_PLAN, paste0("package_versions_", format(Sys.Date()), ".txt"))
    writeLines(c(paste("Recorded", format(Sys.time())), body), g)
    say("NOTE: package versions differ from the plan's record; written to ", basename(g))
  }
}
cat(body, sep = "\n")
must(v[c("nlme", "survival", "JM", "JMbayes2", "INLAjoint", "INLA")] != "not installed",
     "the packages for the four estimation routes are installed")
