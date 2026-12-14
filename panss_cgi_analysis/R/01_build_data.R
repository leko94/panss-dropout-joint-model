## ===========================================================================
## 01_build_data.R  -  rebuild PANSS and CGI-Severity for all five trials from
## the SPSS file, check the data, and write:
##   01_data/agree_stage2_long.csv      visits of Peuskens, Huttunen, Tatossian (agreement study, stage 2)
##   01_data/dev_long.csv, dev_patients_base.csv   Peuskens history to the first gap, dropout interval
##   01_data/external_LOCKED/...        the same for Marder and Remvig (read only in stage 4)
## Rules (plan section 2): key TRIAL+CRFID; XTIME = 99 rows removed; PANSS = BASPANSS
## (week 0) or BASPANSS + PANSS_CH; randomised dose from RANDGRP; a visit is attended when
## a PANSS is present; CGI = CGI_SEV (missing CGI at an attended visit = missing CGI only).
## ===========================================================================
SCRIPT <- "01_build_data"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started; R ", R.version.string)
must(file.exists(SAV_FILE), paste("SPSS file found:", SAV_FILE))
raw <- as.data.frame(haven::zap_labels(haven::read_sav(SAV_FILE)))
for (v in names(raw)) if (is.character(raw[[v]]) || is.factor(raw[[v]])) raw[[v]] <- trimws(as.character(raw[[v]]))
say("source rows ", nrow(raw), ", columns ", ncol(raw), ": ", paste(names(raw), collapse = ", "))
need <- c("TRIAL", "CRFID", "XTIME", "BASPANSS", "PANSS_CH", "RANDGRP", "XTREAT", "MAININVS", "INVEST", "CGI_SEV", "BASBPRS")
must(all(need %in% names(raw)), paste("variables present:", paste(need, collapse = ", ")))

raw$CRFID <- as.integer(round(as.numeric(raw$CRFID)))
raw$PatientKey <- paste0(raw$TRIAL, "-", raw$CRFID)
raw$Trial <- toupper(raw$MAININVS)
is_ep <- !is.na(raw$XTIME) & raw$XTIME == 99
say("endpoint (XTIME = 99) rows removed: ", sum(is_ep))
d <- raw[!is_ep, ]
d$PANSS <- ifelse(d$XTIME == 0, d$BASPANSS, d$BASPANSS + d$PANSS_CH)
n0 <- nrow(d); d <- d[!is.na(d$PANSS), ]
say("rows without a usable PANSS removed (visit not attended): ", n0 - nrow(d))
d$CGI <- as.numeric(d$CGI_SEV)
d$BPRS0 <- as.numeric(d$BASBPRS)

## ---- data checks (plan section 3) ----------------------------------------------
must(all(d$PANSS >= 30 & d$PANSS <= 210), "every PANSS lies within 30-210")
cg <- d$CGI[!is.na(d$CGI)]
must(all(cg >= 1 & cg <= 7 & abs(cg - round(cg)) < 1e-9), "every CGI-Severity is an integer 1-7")
must(all(tapply(d$BASPANSS, d$PatientKey, function(x) length(unique(x))) == 1), "baseline PANSS constant within patient")
must(!any(duplicated(d[, c("PatientKey", "XTIME")])), "no duplicate patient-visit rows")
dose_of <- function(g) { m <- regmatches(toupper(g), regexpr("[0-9]+(\\.[0-9]+)?\\s*MG", toupper(g)))
  if (length(m) && nchar(m) > 0) as.numeric(gsub("[^0-9.]", "", m)) else NA_real_ }
d$Dose <- vapply(d$RANDGRP, dose_of, 0)
d$Treatment <- toupper(d$XTREAT)
d$Placebo <- as.integer(d$Treatment == "PLACEBO")
d$Hal <- as.integer(d$Treatment == "HALOPERIDOL")
d$Dose[d$Placebo == 1] <- 0
must(all(tapply(paste(d$Treatment, d$RANDGRP), d$PatientKey, function(a) length(unique(a))) == 1), "one arm per patient")

## per-trial visit grid (weeks attended by at least half the patients)
grid <- lapply(split(d, d$Trial), function(s) { n <- length(unique(s$PatientKey))
  a <- tapply(s$PatientKey, s$XTIME, function(x) length(unique(x))); sort(as.numeric(names(a)[a >= 0.5 * n])) })
for (t in names(grid)) say(sprintf("%-10s scheduled weeks %s", t, paste(grid[[t]], collapse = ", ")))
for (t in c(DEV_TRIAL, EXT_TRIALS)) must(identical(grid[[t]], VISITS), paste(t, "grid is 0, 1, 2, 4, 6, 8"))
d$OnSchedule <- mapply(function(w, t) w %in% grid[[t]], d$XTIME, d$Trial)

cnt <- do.call(rbind, lapply(split(d, d$Trial), function(s) data.frame(
  Trial = s$Trial[1], Patients = length(unique(s$PatientKey)), VisitRows = nrow(s),
  OffSchedule = sum(!s$OnSchedule), CGImissing = sum(is.na(s$CGI)),
  CGImissing_pct = round(100 * mean(is.na(s$CGI)), 2),
  Sites = length(unique(s$INVEST)),
  BPRS_PANSS_r_baseline = round(cor(s$BPRS0[s$XTIME == 0], s$PANSS[s$XTIME == 0], use = "complete.obs"), 3))))
cnt$ExpectedPatients <- vapply(cnt$Trial, function(t) unname(EXPECTED[[t]]["patients"]), 0)
print(cnt, row.names = FALSE)
for (i in seq_len(nrow(cnt))) must(cnt$Patients[i] == cnt$ExpectedPatients[i], paste(cnt$Trial[i], "patients =", cnt$ExpectedPatients[i]))
write_table(cnt, "T1a_data_checks_by_trial", caption = "Data checks by trial (attended visit rows after removing endpoint records)")
cm <- as.data.frame.matrix(table(d$Trial[is.na(d$CGI)], d$XTIME[is.na(d$CGI)]))
if (nrow(cm)) { cm <- cbind(Trial = rownames(cm), cm); write_table(cm, "T1b_CGI_missing_by_week", caption = "Attended visits with a PANSS but no CGI, by trial and week") }

## sites: anonymous codes (the mapping stays in logs/internal)
dir.create(file.path(DIR_LOG, "internal"), showWarnings = FALSE)
sites <- unique(d[, c("Trial", "INVEST")]); sites <- sites[order(sites$Trial, sites$INVEST), ]
sites$Site <- ave(seq_len(nrow(sites)), sites$Trial, FUN = function(i) sprintf("S%02d", seq_along(i)))
utils::write.csv(sites, file.path(DIR_LOG, "internal", "site_codes_INTERNAL.csv"), row.names = FALSE)
d$Site <- sites$Site[match(paste(d$Trial, d$INVEST), paste(sites$Trial, sites$INVEST))]

## ---- agreement data, stage 2 trials (all on-schedule attended visits) ----------------------
ag <- d[d$OnSchedule & d$Trial %in% AGR_TRIALS_STAGE2,
        c("PatientKey", "Trial", "Site", "Treatment", "XTIME", "PANSS", "CGI", "BASPANSS", "BPRS0")]
names(ag)[names(ag) == "XTIME"] <- "week"
utils::write.csv(ag[order(ag$Trial, ag$PatientKey, ag$week), ], file.path(DIR_DATA, "agree_stage2_long.csv"), row.names = FALSE)
say("agreement data (stage 2): ", nrow(ag), " visits, ", length(unique(ag$PatientKey)), " patients")

## ---- patient level: history to the first gap, interval (L, R] --------------------------
build_trial <- function(t, show_outcomes = FALSE) {
  s <- d[d$Trial == t & d$OnSchedule, ]; s <- s[order(s$PatientKey, s$XTIME), ]
  out <- lapply(split(s, s$PatientKey), function(g) {
    idx <- match(g$XTIME, VISITS)
    fm <- which(!(seq_along(VISITS) %in% idx))[1]
    cut <- if (is.na(fm)) length(VISITS) else fm - 1
    used <- g[idx <= cut, ]; done <- cut == length(VISITS)
    list(p = data.frame(PatientKey = g$PatientKey[1], Trial = t, Site = g$Site[1], Treatment = g$Treatment[1],
                        RandGroup = g$RANDGRP[1], Hal = g$Hal[1], Dose = g$Dose[1], Placebo = g$Placebo[1],
                        Flexible = as.integer(is.na(g$Dose[1])), BaselinePANSS = g$BASPANSS[1],
                        BaselineCGI = g$CGI[g$XTIME == 0][1], StartsAtWeek0 = idx[1] == 1,
                        nVisitsUsed = nrow(used), Event = as.integer(!done),
                        L = if (done) NA_real_ else VISITS[cut], R = if (done) NA_real_ else VISITS[cut + 1]),
         h = data.frame(PatientKey = g$PatientKey[1], week = used$XTIME, PANSS = used$PANSS, CGI = used$CGI))
  })
  p <- do.call(rbind, lapply(out, `[[`, "p")); h <- do.call(rbind, lapply(out, `[[`, "h"))
  must(all(p$StartsAtWeek0), paste(t, ": every patient has a week-0 visit"))
  p$Outcome <- ifelse(p$Event == 0, "Completed", sprintf("D(%g,%g]", p$L, p$R))
  must(all(p$Outcome %in% OUTCOME_ORDER), paste(t, ": every dropout interval is a visit interval"))
  rownames(p) <- NULL; rownames(h) <- NULL
  if (show_outcomes) say(sprintf("%-9s patients %d, dropouts %d (%.1f%%), history rows %d, CGI missing in history %d",
              t, nrow(p), sum(p$Event), 100 * mean(p$Event), nrow(h), sum(is.na(h$CGI)))) else
    say(sprintf("%-9s patients %d written to the locked folder (outcomes not summarised)", t, nrow(p)))
  list(p = p, h = h)
}
dev <- build_trial(DEV_TRIAL, show_outcomes = TRUE)
must(nrow(dev$p) == EXPECTED$PEUSKENS["patients"] && sum(dev$p$Event) == EXPECTED$PEUSKENS["dropouts"],
     "Peuskens: 1,362 patients and 379 dropouts (as in the split-sample re-analysis)")
utils::write.csv(dev$h, file.path(DIR_DATA, "dev_long.csv"), row.names = FALSE)
utils::write.csv(dev$p, file.path(DIR_DATA, "dev_patients_base.csv"), row.names = FALSE)
ob <- as.data.frame.matrix(table(factor(dev$p$Outcome, OUTCOME_ORDER), dev$p$RandGroup))
write_table(cbind(Outcome = rownames(ob), ob, Total = rowSums(ob)), "T1c_peuskens_outcome_by_arm",
            caption = "Peuskens: outcome by randomised group")

## external trials -> locked folder; only counts are printed here (no outcome summaries)
dir.create(DIR_LOCK, showWarnings = FALSE, recursive = TRUE)
for (t in EXT_TRIALS) {
  x <- build_trial(t)
  utils::write.csv(x$h, file.path(DIR_LOCK, paste0("ext_long_", t, ".csv")), row.names = FALSE)
  utils::write.csv(x$p, file.path(DIR_LOCK, paste0("ext_patients_", t, ".csv")), row.names = FALSE)
  xa <- d[d$OnSchedule & d$Trial == t, c("PatientKey", "Trial", "Site", "Treatment", "XTIME", "PANSS", "CGI", "BASPANSS", "BPRS0")]
  names(xa)[names(xa) == "XTIME"] <- "week"
  utils::write.csv(xa, file.path(DIR_LOCK, paste0("ext_agree_long_", t, ".csv")), row.names = FALSE)
}
f <- list.files(DIR_LOCK, full.names = TRUE, pattern = "csv$")
md5 <- data.frame(file = basename(f), md5 = unname(tools::md5sum(f)))
utils::write.csv(md5, file.path(DIR_DATA, "external_LOCKED_md5.csv"), row.names = FALSE)
say("external files locked: ", paste(md5$file, collapse = ", "))
if (file.exists(OLD_LONG)) {
  ol <- utils::read.csv(OLD_LONG)
  m <- merge(d[, c("PatientKey", "XTIME", "PANSS", "CGI")], ol[, c("PatientID", "WeeksFromBaseline", "PANSS", "CGI_Severity")],
             by.x = c("PatientKey", "XTIME"), by.y = c("PatientID", "WeeksFromBaseline"))
  report(nrow(m) == nrow(d), "every visit row is in the earlier cleaned file")
  report(all(abs(m$PANSS.x - m$PANSS.y) < 1e-8), "PANSS equals the earlier cleaned file")
  report(isTRUE(all.equal(m$CGI, m$CGI_Severity)), "CGI equals the earlier cleaned file")
}
save_session(); say("==== ", SCRIPT, " finished")
