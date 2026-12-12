## ===========================================================================
## 03_split.R  -  stratified random split of Peuskens, at patient level, into a
## development half and a validation half; balance table; validation lock.
##   Strata: arm (6, in ARM_ORDER) x outcome (dropout in each of the 5 visit
##   intervals, or completed; in OUTCOME_ORDER), processed in that fixed order.
##   set.seed(SEED_SPLIT) once, immediately before the loop. In each stratum the
##   patients are sorted by trial code and CRF identifier; floor(n/2) labels of
##   each half are made, the spare label of an odd stratum is drawn with
##   sample(c("dev", "val"), 1), and the labels are permuted with sample.int(n).
##   If any non-empty stratum has fewer than MIN_STRATUM patients, the five
##   interval categories are collapsed to dropout yes/no (pre-specified).
## ===========================================================================
SCRIPT <- "03_split"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started")

pat  <- utils::read.csv(file.path(DIR_DATA, "build", "peuskens_patients_all.csv"))
long <- utils::read.csv(file.path(DIR_DATA, "build", "peuskens_long_all.csv"))
dt   <- utils::read.csv(file.path(DIR_DATA, "dropout_times_seed2026.csv"))
pat  <- pat[order(pat$TrialCode, pat$CRFID), ]

## ---- strata --------------------------------------------------------------------
tab <- table(factor(pat$Arm, ARM_ORDER), factor(pat$Outcome, OUTCOME_ORDER))
print(tab)
small <- tab > 0 & tab < MIN_STRATUM
collapsed <- any(small)
if (collapsed) {
  say("NOTE: ", sum(small), " non-empty strata have fewer than ", MIN_STRATUM,
      " patients; the dropout intervals are collapsed to dropout yes/no for the split")
  pat$SplitOutcome <- ifelse(pat$Event == 1, "Dropout", "Completed")
  out_levels <- c("Dropout", "Completed")
} else {
  say("all non-empty strata have at least ", MIN_STRATUM, " patients; 36 strata (arm x outcome) used")
  pat$SplitOutcome <- pat$Outcome
  out_levels <- OUTCOME_ORDER
}
pat$Stratum <- paste(pat$Arm, pat$SplitOutcome, sep = " | ")

## ---- the split -----------------------------------------------------------------
split_once <- function(pat, seed) {
  set.seed(seed)
  half <- setNames(rep(NA_character_, nrow(pat)), pat$PatientKey)
  for (a in ARM_ORDER) for (o in out_levels) {
    ids <- pat$PatientKey[pat$Arm == a & pat$SplitOutcome == o]   # already sorted by trial, CRFID
    n <- length(ids); if (n == 0) next
    m <- n %/% 2
    lab <- c(rep("dev", m), rep("val", m))
    if (n %% 2 == 1) lab <- c(lab, sample(c("dev", "val"), 1))
    lab <- lab[sample.int(n)]
    half[ids] <- lab
  }
  half
}
half <- split_once(pat, SEED_SPLIT)
must(identical(half, split_once(pat, SEED_SPLIT)), "the split is reproducible")
must(!any(is.na(half)), "every patient is assigned to a half")
pat$Half <- ifelse(half[pat$PatientKey] == "dev", "Development", "Validation")
by_stratum <- table(pat$Stratum, pat$Half)
must(all(abs(by_stratum[, 1] - by_stratum[, 2]) <= 1), "each stratum is split within one patient")

sp <- pat[, c("PatientKey", "TrialCode", "CRFID", "Arm", "SplitOutcome", "Stratum", "Half")]
utils::write.csv(sp, file.path(DIR_DATA, "split_seed2027.csv"), row.names = FALSE)
say("wrote 01_data/split_seed2027.csv: development ", sum(pat$Half == "Development"),
    ", validation ", sum(pat$Half == "Validation"), if (collapsed) " (dropout yes/no strata)" else " (36 strata)")

## ---- balance table ---------------------------------------------------------------
pat$VisitsUsed <- as.numeric(table(factor(long$PatientKey, pat$PatientKey)))
pat$VisitsAll  <- pat$nVisitsAll
msd <- function(x) sprintf("%.1f (%.1f)", mean(x), stats::sd(x))
npc <- function(x, n) sprintf("%d (%.1f%%)", x, 100 * x / n)
bal_col <- function(g) {
  n <- nrow(g)
  c(Patients = as.character(n),
    Dropouts = npc(sum(g$Event), n),
    setNames(vapply(OUTCOME_ORDER[1:5], function(o) npc(sum(g$Outcome == o), n), ""),
             paste0("  dropout in ", sub("D", "", OUTCOME_ORDER[1:5]))),
    `Completed week 8` = npc(sum(g$Event == 0), n),
    setNames(vapply(ARM_ORDER, function(a) npc(sum(g$Arm == a), n), ""), paste0("Arm ", ARM_ORDER)),
    `Risperidone dose, mg, mean (SD)` = msd(g$Dose[g$Hal == 0]),
    `Baseline PANSS, mean (SD)` = msd(g$BaselinePANSS),
    `Visits attended, all scheduled, mean (SD)` = msd(g$VisitsAll),
    `Visits in the history used (to first gap), mean (SD)` = msd(g$VisitsUsed),
    NULL)
}
bal <- data.frame(Characteristic = names(bal_col(pat)),
                  Development = unname(bal_col(pat[pat$Half == "Development", ])),
                  Validation  = unname(bal_col(pat[pat$Half == "Validation", ])),
                  `Whole trial` = unname(bal_col(pat)), check.names = FALSE)
## standardised differences for the continuous characteristics
sdiff <- function(x, h) { a <- x[h == "Development"]; b <- x[h == "Validation"]
  (mean(a) - mean(b)) / sqrt((stats::var(a) + stats::var(b)) / 2) }
bal$`Std. difference` <- ""
bal$`Std. difference`[bal$Characteristic == "Baseline PANSS, mean (SD)"] <- sprintf("%.3f", sdiff(pat$BaselinePANSS, pat$Half))
bal$`Std. difference`[bal$Characteristic == "Visits in the history used (to first gap), mean (SD)"] <- sprintf("%.3f", sdiff(pat$VisitsUsed, pat$Half))
bal$`Std. difference`[bal$Characteristic == "Visits attended, all scheduled, mean (SD)"] <- sprintf("%.3f", sdiff(pat$VisitsAll, pat$Half))
rr <- pat$Hal == 0
bal$`Std. difference`[bal$Characteristic == "Risperidone dose, mg, mean (SD)"] <- sprintf("%.3f", sdiff(pat$Dose[rr], pat$Half[rr]))
bal$`Std. difference`[bal$Characteristic == "Dropouts"] <- sprintf("%.3f",
  sdiff(pat$Event, pat$Half))
print(bal, row.names = FALSE)
## Returners: internal check only (Leko, Checkpoint 1: the first-gap rule is applied
## and their later visits are treated as unobserved, but this is not reported in the paper)
ret <- data.frame(Half = c("Development", "Validation", "Whole trial"),
  Returners_all = c(sum(pat$Returner[pat$Half == "Development"]), sum(pat$Returner[pat$Half == "Validation"]), sum(pat$Returner)),
  Returners_reached_week8 = c(sum(pat$ReturnerToWeek8[pat$Half == "Development"]), sum(pat$ReturnerToWeek8[pat$Half == "Validation"]), sum(pat$ReturnerToWeek8)))
write_table(ret, "T0e_returners_by_half_internal", caption = "Returners by half (internal check, not for the paper)")
write_table(bal, "T1_balance_by_half", caption = "Table 1. Peuskens trial by half (development, validation)")
write_table(bal, "T1_balance_by_half", dir = DIR_DATA, caption = "Table 1. Peuskens trial by half")

## ---- analysis files; the validation half is locked away -------------------------------
keep <- c("PatientKey", "TrialCode", "CRFID", "Arm", "Hal", "Dose", "BaselinePANSS",
          "Returner", "ReturnerToWeek8", "Event", "L", "R", "Outcome")
mk <- function(h) {
  s <- pat[pat$Half == h, keep]
  s <- merge(s, dt[, c("PatientKey", "U", "T")], by = "PatientKey", sort = FALSE)
  s <- s[order(s$TrialCode, s$CRFID), ]; rownames(s) <- NULL
  l <- long[long$PatientKey %in% s$PatientKey, ]
  l <- merge(l, s[, c("PatientKey", "Arm", "Hal", "Dose")], by = "PatientKey", sort = FALSE)
  l <- l[order(match(l$PatientKey, s$PatientKey), l$week), ]; rownames(l) <- NULL
  list(surv = s, long = l)
}
dev <- mk("Development"); val <- mk("Validation")
must(length(intersect(dev$surv$PatientKey, val$surv$PatientKey)) == 0, "the halves share no patient")
must(nrow(dev$surv) + nrow(val$surv) == nrow(pat), "the halves together are the whole trial")
utils::write.csv(dev$long, file.path(DIR_DATA, "dev_long.csv"), row.names = FALSE)
## development half of the 20 sensitivity draws (the full file goes into the lock)
sens <- utils::read.csv(file.path(DIR_DATA, "dropout_times_sensitivity_seeds2101_2120.csv"))
ds <- sens[sens$PatientKey %in% dev$surv$PatientKey, ]
ds$U <- exact(ds$U); ds$T <- exact(ds$T)
utils::write.csv(ds, file.path(DIR_DATA, "dev_dropout_times_sensitivity.csv"), row.names = FALSE)
dev$surv$U <- exact(dev$surv$U); dev$surv$T <- exact(dev$surv$T)
utils::write.csv(dev$surv, file.path(DIR_DATA, "dev_patients.csv"), row.names = FALSE)

dir.create(DIR_LOCK, showWarnings = FALSE)
vf <- c(file.path(DIR_LOCK, "val_patients_LOCKED.csv"), file.path(DIR_LOCK, "val_long_LOCKED.csv"))
md5f <- file.path(DIR_PLAN, "validation_lock_md5.txt")
val$surv$U <- exact(val$surv$U); val$surv$T <- exact(val$surv$T)
tmp <- paste0(vf, ".new")
utils::write.csv(val$surv, tmp[1], row.names = FALSE)
utils::write.csv(val$long, tmp[2], row.names = FALSE)
reset <- file.exists(md5f) && grepl("^RESET", readLines(md5f, n = 1))
history <- if (reset) readLines(md5f) else character(0)
if (file.exists(md5f) && !reset && all(file.exists(vf))) {
  ## a re-run must reproduce the locked files exactly; they are never silently replaced
  rec <- utils::tail(readLines(md5f), 2); rec <- setNames(sub(".* ", "", rec), sub(" .*", "", rec))
  must(all(unname(tools::md5sum(vf)) == rec[basename(vf)]), "the locked validation files are unchanged since locking")
  must(all(unname(tools::md5sum(tmp)) == rec[basename(vf)]), "a re-run reproduces the locked validation files exactly")
  unlink(tmp); say("validation half already locked; re-run reproduced it exactly")
} else {
  if (reset) say("lock RESET found (before any model was fitted): the validation half is locked afresh")
  Sys.chmod(vf[file.exists(vf)], "666"); unlink(vf); file.rename(tmp, vf)
  md5 <- tools::md5sum(vf)
  writeLines(c(if (length(history)) paste("history:", history),
               paste("Validation files locked on", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
               paste(basename(vf), unname(md5))), md5f)
}
## files holding every patient (validation included) go into the lock too
bf <- c(list.files(file.path(DIR_DATA, "build"), full.names = TRUE),
        file.path(DIR_DATA, "dropout_times_sensitivity_seeds2101_2120.csv"))
dir.create(file.path(DIR_LOCK, "all_patients"), showWarnings = FALSE)
for (f in bf) { dest <- file.path(DIR_LOCK, "all_patients", basename(f))
  if (file.exists(dest)) Sys.chmod(dest, "666"); file.copy(f, dest, overwrite = TRUE); unlink(f) }
unlink(file.path(DIR_DATA, "build"), recursive = TRUE)
Sys.chmod(c(vf, list.files(file.path(DIR_LOCK, "all_patients"), full.names = TRUE)), "444")   # read-only
writeLines(c("VALIDATION HALF - LOCKED (files are read-only)",
             "Read only by the scripts in R/ that start with 3 (validation), after the models are final.",
             "No model-fitting script reads this folder. Its checksums are in 00_plan/validation_lock_md5.txt;",
             "they are rechecked before validation, so any change to these files would be detected."),
           file.path(DIR_LOCK, "README_LOCKED.txt"))
say("development: ", nrow(dev$surv), " patients, ", nrow(dev$long), " visit rows; validation (locked): ",
    nrow(val$surv), " patients, ", nrow(val$long), " visit rows")

## the guard that RUN_ALL applies before every model-fitting script, applied now to any that exist
for (f in list.files("R", pattern = "^2[0-9].*\\.R$", full.names = TRUE)) check_fitting_script(f)
save_session()
say("==== ", SCRIPT, " finished")
