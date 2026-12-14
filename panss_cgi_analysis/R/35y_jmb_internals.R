## 35y_jmb_internals.R - diagnostic only: writes JMbayes2's own code for the slope / centring /
## prediction steps, and the names of the centring constants stored in the J3 fit, to
## logs/jmb_internals.txt (package code and fit structure only; no patient data).
SCRIPT <- "35y_jmb_internals"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
suppressPackageStartupMessages(library(JMbayes2))
out <- file.path(DIR_LOG, "jmb_internals.txt"); sink(out)
fit <- readRDS(file.path(DIR_MOD, "jmb_J3_full.rds"))
cat("names(fit):", names(fit), "\n")
walk <- function(x, path, depth = 0) { if (depth > 3 || !is.list(x)) return(invisible())
  for (n in names(x)) { p <- paste0(path, "$", n)
    if (grepl("bar|sds|std|cent|mean_|scale", n, ignore.case = TRUE)) { cat("\n--", p, "\n"); utils::str(x[[n]], max.level = 2, vec.len = 6) }
    walk(x[[n]], p, depth + 1) } }
walk(fit[setdiff(names(fit), c("mcmc", "statistics"))], "fit")
cat("\nnames(fit$model_info):", names(fit$model_info), "\n")
cat("names(fit$model_data):", names(fit$model_data), "\n")
cat("\nfit$model_info$fun_forms / FunForms:\n"); utils::str(fit$model_info[grep("fun|form|eps|direction", names(fit$model_info), ignore.case = TRUE)], max.level = 3)
ns <- asNamespace("JMbayes2")
for (f in sort(ls(ns, all.names = TRUE))) { obj <- get(f, ns)
  if (!is.function(obj)) next
  txt <- deparse(obj, width.cutoff = 150L)
  if (f %in% c("predict.jm", "jm") || any(grepl("Xbar|eps|deriv|slope|direction|bs_gammas", txt))) {
    cat("\n\n######## ", f, " (", length(txt), " lines)\n", sep = ""); writeLines(txt) } }
sink(); say("==== ", SCRIPT, " finished")
