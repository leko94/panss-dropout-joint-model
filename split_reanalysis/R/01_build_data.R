## ===========================================================================
## 01_build_data.R  -  rebuild the Peuskens analysis data from the SPSS file
## and check it against the earlier cleaned files and the paper's counts.
##
## Data rules (brief, section 3):
##  * total PANSS = baseline PANSS (week 0) or baseline + change from baseline;
##  * patient key = trial code + CRF identifier (CRFID alone repeats across trials);
##  * the endpoint records (XTIME == 99, last observation carried forward) are removed;
##  * dose = randomised dose parsed from the randomisation group, not the dose taken;
##  * scheduled visits 0, 1, 2, 4, 6, 8 weeks; dropout = first scheduled visit
##    missed before week 8; interval (L, R] with L the last visit attended and R
##    the first visit missed; completers censored at week 8;
##  * a patient who missed a visit and came back: history stops at the first gap.
## ===========================================================================
SCRIPT <- "01_build_data"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started; R ", R.version.string)
must(file.exists(SAV_FILE), paste("SPSS file found:", SAV_FILE))

## ---- read the SPSS file -----------------------------------------------------
if (requireNamespace("haven", quietly = TRUE)) {
  raw <- as.data.frame(haven::zap_labels(haven::read_sav(SAV_FILE)))
  say("read with haven ", as.character(utils::packageVersion("haven")))
} else {
  raw <- suppressWarnings(foreign::read.spss(SAV_FILE, to.data.frame = TRUE,
                                             use.value.labels = FALSE))
  say("read with foreign ", as.character(utils::packageVersion("foreign")))
}
for (v in names(raw)) if (is.character(raw[[v]]) || is.factor(raw[[v]])) raw[[v]] <- trimws(as.character(raw[[v]]))
say("source rows ", nrow(raw), ", columns ", ncol(raw))
need <- c("TRIAL", "CRFID", "XTIME", "BASPANSS", "PANSS_CH", "RANDGRP", "XTREAT", "MAININVS")
must(all(need %in% names(raw)), paste("variables present:", paste(need, collapse = ", ")))

raw$CRFID <- as.integer(round(as.numeric(raw$CRFID)))
raw$PatientKey <- paste0(raw$TRIAL, "-", raw$CRFID)
say("distinct CRFID ", length(unique(raw$CRFID)), "; distinct TRIAL+CRFID ",
    length(unique(raw$PatientKey)))
say("trials (MAININVS): ", paste(names(table(raw$MAININVS)), table(raw$MAININVS), sep = "=", collapse = ", "))

## ---- endpoint (LOCF) records --------------------------------------------------
is_ep <- !is.na(raw$XTIME) & raw$XTIME == 99
n_ep_all <- sum(is_ep)
n_ep_peu <- sum(is_ep & raw$MAININVS == TRIAL_NAME)
say("endpoint (XTIME = 99) rows: all trials ", n_ep_all, "; Peuskens ", n_ep_peu)

d <- raw[!is_ep & raw$MAININVS == TRIAL_NAME, ]
ep <- raw[is_ep & raw$MAININVS == TRIAL_NAME, ]
say("Peuskens rows other than the endpoint record: ", nrow(d))

## ---- total PANSS ------------------------------------------------------------
d$PANSS <- ifelse(d$XTIME == 0, d$BASPANSS, d$BASPANSS + d$PANSS_CH)
say("baseline rows with PANSS_CH present: ", sum(d$XTIME == 0 & !is.na(d$PANSS_CH)))
n0 <- nrow(d)
d <- d[!is.na(d$PANSS), ]
n_missing <- n0 - nrow(d)
## A scheduled visit without a PANSS score counts as not attended (as in the earlier files).
say("rows without a usable PANSS removed (visit treated as not attended): ", n_missing)
must(all(d$PANSS >= 30 & d$PANSS <= 210), "every PANSS value lies within the scale limits 30-210")

## evidence that the endpoint record is carried forward
ep$PANSS <- ep$BASPANSS + ep$PANSS_CH
lastv <- do.call(rbind, lapply(split(d, d$PatientKey), function(g) {
  g <- g[order(g$XTIME), ]; data.frame(PatientKey = g$PatientKey[1], lw = max(g$XTIME), lp = g$PANSS[nrow(g)]) }))
chk <- merge(lastv, ep[, c("PatientKey", "PANSS")], by = "PatientKey")
chk <- chk[!is.na(chk$PANSS), ]
say(sprintf("endpoint record equals the last real visit for %.1f%% of Peuskens patients (n = %d)",
            100 * mean(abs(chk$lp - chk$PANSS) < 1e-8), nrow(chk)))

## ---- randomised dose and arm ------------------------------------------------
dose_of <- function(g) { m <- regmatches(toupper(g), regexpr("[0-9]+(\\.[0-9]+)?\\s*MG", toupper(g)))
  ifelse(nchar(m) > 0, as.numeric(gsub("[^0-9.]", "", m)), NA_real_) }
grp <- unique(d[, c("RANDGRP", "XTREAT")])
grp$Dose <- vapply(grp$RANDGRP, function(g) { x <- dose_of(g); if (length(x)) x else NA_real_ }, 0)
say("randomisation groups: ", paste0(grp$RANDGRP, " [", grp$XTREAT, "] -> ", grp$Dose, " mg", collapse = "; "))
must(!any(is.na(grp$Dose)), "every Peuskens randomisation group has a randomised dose")
d$Dose <- grp$Dose[match(d$RANDGRP, grp$RANDGRP)]
d$Hal  <- as.integer(toupper(d$XTREAT) == "HALOPERIDOL")
d$Arm  <- ifelse(d$Hal == 1, paste0("HAL", d$Dose), paste0("RIS", d$Dose))
must(all(d$Arm %in% ARM_ORDER), paste("arms are", paste(ARM_ORDER, collapse = ", ")))
must(all(d$Dose[d$Hal == 1] == 10), "haloperidol arm is 10 mg")
must(all(tapply(d$Arm, d$PatientKey, function(a) length(unique(a))) == 1), "one arm per patient")

## ---- scheduled visit grid -----------------------------------------------------
npat <- length(unique(d$PatientKey))
att <- tapply(d$PatientKey, d$XTIME, function(x) length(unique(x)))
grid <- sort(as.numeric(names(att)[att >= 0.5 * npat]))
say("weeks attended by at least half the patients: ", paste(grid, collapse = ", "))
must(identical(grid, VISITS), "scheduled visit grid is 0, 1, 2, 4, 6, 8")
d$OnSchedule <- d$XTIME %in% VISITS
say("off-schedule visit rows (dropped from the analysis): ", sum(!d$OnSchedule),
    if (any(!d$OnSchedule)) paste0(" at weeks ", paste(sort(unique(d$XTIME[!d$OnSchedule])), collapse = ", ")) else "")
dd <- d[d$OnSchedule, ]
dup <- duplicated(dd[, c("PatientKey", "XTIME")])
must(!any(dup), "at most one record per patient and scheduled week")

## ---- patient level: history to the first gap, interval (L, R] ---------------------
dd <- dd[order(dd$PatientKey, dd$XTIME), ]
sp <- split(dd, dd$PatientKey)
pat <- vector("list", length(sp)); hist <- vector("list", length(sp))
for (k in seq_along(sp)) {
  g <- sp[[k]]
  idx <- match(g$XTIME, VISITS)
  pattern <- paste(as.integer(seq_along(VISITS) %in% idx), collapse = "")
  first_missing <- which(!(seq_along(VISITS) %in% idx))[1]          # NA if none missed
  returner <- !is.na(first_missing) && any(idx > first_missing)      # attended after a missed visit
  starts_at_0 <- idx[1] == 1
  cut <- if (is.na(first_missing)) length(VISITS) else first_missing - 1   # visits kept: 1..cut
  used <- g[idx <= cut, ]
  Li <- if (cut >= 1) VISITS[cut] else NA_real_
  done <- cut == length(VISITS)
  pat[[k]] <- data.frame(
    PatientKey = g$PatientKey[1], TrialCode = g$TRIAL[1], CRFID = g$CRFID[1], Trial = TRIAL_NAME,
    Arm = g$Arm[1], Hal = g$Hal[1], Dose = g$Dose[1], RandGroup = g$RANDGRP[1],
    BaselinePANSS = g$BASPANSS[1], StartsAtWeek0 = starts_at_0,
    AttendancePattern = pattern, Returner = as.integer(returner),
    ReturnerToWeek8 = as.integer(returner && 6 %in% idx),   # came back and reached week 8
    nVisitsAll = nrow(g), nVisitsUsed = nrow(used),
    Event = as.integer(!done),
    L = if (done) NA_real_ else Li,
    R = if (done) NA_real_ else VISITS[cut + 1],
    LastVisitUsed = if (nrow(used)) max(used$XTIME) else NA_real_)
  hist[[k]] <- data.frame(PatientKey = g$PatientKey[1], week = used$XTIME, PANSS = used$PANSS)
}
pat <- do.call(rbind, pat); long <- do.call(rbind, hist)
pat <- pat[order(pat$TrialCode, pat$CRFID), ]; rownames(pat) <- NULL
long <- long[order(match(long$PatientKey, pat$PatientKey), long$week), ]; rownames(long) <- NULL

must(all(pat$StartsAtWeek0), "every patient has a week-0 (baseline) visit")
pat$Outcome <- ifelse(pat$Event == 0, "Completed", sprintf("D(%g,%g]", pat$L, pat$R))
must(all(pat$Outcome %in% OUTCOME_ORDER), "every dropout interval is one of the five visit intervals")
must(all(pat$LastVisitUsed[pat$Event == 1] == pat$L[pat$Event == 1]), "for dropouts, last visit used = L")
must(all(pat$LastVisitUsed[pat$Event == 0] == 8), "completers attended week 8")

## ---- counts against the paper ---------------------------------------------------
cnt <- data.frame(
  Check = c("Patients", "Dropouts", "Dropout percentage", "Dropouts in the first week (L = 0)",
            "Returners who reached week 8 (dropouts only under the first-gap rule)",
            "Returners, all (attended any visit after a missed one)", "Endpoint records removed (all trials in the file)",
            "Endpoint records removed (Peuskens only)"),
  Rebuilt = c(nrow(pat), sum(pat$Event), round(100 * mean(pat$Event), 1),
              sum(pat$Event == 1 & pat$L == 0), sum(pat$ReturnerToWeek8), sum(pat$Returner), n_ep_all, n_ep_peu),
  Expected = c(EXPECTED$patients, EXPECTED$dropouts, EXPECTED$dropout_pct, EXPECTED$dropouts_week1,
               EXPECTED$returners, NA, EXPECTED$endpoint_rows_removed, NA))
cnt$Match <- ifelse(is.na(cnt$Expected), "", ifelse(abs(cnt$Rebuilt - cnt$Expected) < 0.05, "yes", "NO"))
## the paper's 2,128 is matched by whichever count it refers to (all trials or Peuskens only)
iep <- grep("^Endpoint records removed", cnt$Check)
if (any(cnt$Rebuilt[iep] == EXPECTED$endpoint_rows_removed)) {
  cnt$Expected[iep] <- ifelse(cnt$Rebuilt[iep] == EXPECTED$endpoint_rows_removed, EXPECTED$endpoint_rows_removed, NA)
  cnt$Match[iep] <- ifelse(is.na(cnt$Expected[iep]), "", "yes")
}
print(cnt, row.names = FALSE)
write_table(cnt, "T0a_data_checks_counts", caption = "Rebuilt data against the counts in the paper")

ob <- as.data.frame(table(Outcome = factor(pat$Outcome, OUTCOME_ORDER), Arm = factor(pat$Arm, ARM_ORDER)))
ob <- reshape(ob, idvar = "Outcome", timevar = "Arm", direction = "wide"); names(ob) <- sub("Freq.", "", names(ob))
ob$Total <- rowSums(ob[, ARM_ORDER])
write_table(ob, "T0b_outcome_by_arm", caption = "Outcome by arm, whole Peuskens trial")
say("rows in the analysis history: ", nrow(long), "; rows cut after a first gap: ",
    sum(pat$nVisitsAll) - nrow(long))

## ---- against the earlier cleaned files ------------------------------------------
cmp <- list()
if (file.exists(OLD_LONG) && file.exists(OLD_PAT)) {
  ol <- utils::read.csv(OLD_LONG); op <- utils::read.csv(OLD_PAT)
  ol <- ol[ol$Trial == TRIAL_NAME & ol$OnSchedule %in% c(TRUE, "True", "TRUE"), ]
  op <- op[op$Trial == TRIAL_NAME, ]
  ## all on-schedule rows (before cutting at the first gap) against the old long file
  allrows <- dd[, c("PatientKey", "XTIME", "PANSS", "Dose")]
  m <- merge(allrows, ol[, c("PatientID", "WeeksFromBaseline", "PANSS", "DoseRandomised_mg")],
             by.x = c("PatientKey", "XTIME"), by.y = c("PatientID", "WeeksFromBaseline"), all = TRUE)
  cmp$rows_new <- nrow(allrows); cmp$rows_old <- nrow(ol)
  cmp$rows_only_new <- sum(is.na(m$PANSS.y)); cmp$rows_only_old <- sum(is.na(m$PANSS.x))
  both <- !is.na(m$PANSS.x) & !is.na(m$PANSS.y)
  cmp$panss_mismatch <- sum(abs(m$PANSS.x[both] - m$PANSS.y[both]) > 1e-8)
  cmp$dose_mismatch  <- sum(abs(m$Dose[both] - m$DoseRandomised_mg[both]) > 1e-8, na.rm = TRUE)
  cmp$patients_old <- nrow(op); cmp$patients_new <- nrow(pat)
  cmp$patients_only_new <- length(setdiff(pat$PatientKey, op$PatientID))
  cmp$patients_only_old <- length(setdiff(op$PatientID, pat$PatientKey))
  mp <- merge(pat, op[, c("PatientID", "AttendancePattern", "BaselinePANSS", "Dropout")],
              by.x = "PatientKey", by.y = "PatientID")
  cmp$pattern_mismatch  <- sum(as.character(mp$AttendancePattern.x) != as.character(mp$AttendancePattern.y))
  cmp$baseline_mismatch <- sum(abs(mp$BaselinePANSS.x - mp$BaselinePANSS.y) > 1e-8)
  ## the old patient file called a patient a dropout only if the LAST visit was before
  ## week 8; the first-gap rule also makes a returner who reached week 8 a dropout.
  cmp$old_dropouts_lastvisit_rule <- sum(op$Dropout)
  cmp$dropout_differs <- sum(mp$Event != mp$Dropout)
  cmp$dropout_differs_all_returners <- all(mp$Returner[mp$Event != mp$Dropout] == 1)
  cmpdf <- data.frame(Comparison = names(cmp), Value = vapply(cmp, function(z) as.character(z), ""))
  print(cmpdf, row.names = FALSE)
  write_table(cmpdf, "T0c_compare_old_clean_files", caption = "Rebuilt data against panss_long.csv and panss_patient.csv")
  report(cmp$rows_only_new == 0 && cmp$rows_only_old == 0, "same visit rows as panss_long.csv")
  report(cmp$panss_mismatch == 0, "same PANSS values as panss_long.csv")
  report(cmp$dose_mismatch == 0, "same randomised dose as panss_long.csv")
  report(cmp$patients_only_new == 0 && cmp$patients_only_old == 0, "same patients as panss_patient.csv")
  report(cmp$dropout_differs_all_returners, "every difference in dropout status is a returner")
} else say("earlier cleaned files not found; comparison skipped")

## ---- save (the full data are read only by 02 and 03) ------------------------------
dir.create(file.path(DIR_DATA, "build"), showWarnings = FALSE)
utils::write.csv(pat,  file.path(DIR_DATA, "build", "peuskens_patients_all.csv"), row.names = FALSE)
utils::write.csv(long, file.path(DIR_DATA, "build", "peuskens_long_all.csv"), row.names = FALSE)
## every attended scheduled visit, before the cut at the first gap (for the independent check in 02)
utils::write.csv(data.frame(PatientKey = dd$PatientKey, week = dd$XTIME),
                 file.path(DIR_DATA, "build", "peuskens_attended_all.csv"), row.names = FALSE)
writeLines(c(paste("patients", nrow(pat)), paste("rows", nrow(long))), file.path(DIR_DATA, "build", "build_summary.txt"))

bad <- cnt$Match == "NO"
if (any(bad)) {
  cat(format(Sys.time()), " 01_build_data: counts differ from the paper: ",
      paste(cnt$Check[bad], collapse = "; "), "\n", sep = "", file = file.path(DIR_LOG, "STOP.txt"), append = TRUE)
  save_session()
  stop("rebuilt counts do not match the paper (see T0a_data_checks_counts.csv); stopping as the brief requires")
}
save_session()
say("==== ", SCRIPT, " finished")
