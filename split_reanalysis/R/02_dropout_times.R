## ===========================================================================
## 02_dropout_times.R  -  one seeded uniform draw of each dropout time,
## for the whole trial, BEFORE the split.  Every package fit reads the file
## written here; nothing redraws the times.
##   Patients sorted by trial code, then CRF identifier (numeric).
##   set.seed(SEED_DROPOUT_TIMES); one U_i ~ Uniform(0, 1) per patient in that order
##   (completers get a draw too, unused, so each patient's number never moves).
##   Dropouts: T_i = L_i + U_i (R_i - L_i).  Completers: T_i = 8, event 0.
## The same function makes the sensitivity draws (seeds 2101-2120).
## ===========================================================================
SCRIPT <- "02_dropout_times"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started")

pat  <- utils::read.csv(file.path(DIR_DATA, "build", "peuskens_patients_all.csv"))
long <- utils::read.csv(file.path(DIR_DATA, "build", "peuskens_long_all.csv"))

draw_times <- function(pat, seed) {
  o <- order(pat$TrialCode, pat$CRFID, method = "radix")
  p <- pat[o, c("PatientKey", "TrialCode", "CRFID", "Event", "L", "R")]
  set.seed(seed)
  p$U <- stats::runif(nrow(p))
  p$T <- ifelse(p$Event == 1, p$L + p$U * (p$R - p$L), HORIZON)
  p$Seed <- seed
  rownames(p) <- NULL
  p
}

dt <- draw_times(pat, SEED_DROPOUT_TIMES)
## the draw is reproducible: a second call gives identical numbers
dt2 <- draw_times(pat, SEED_DROPOUT_TIMES)
must(identical(dt$U, dt2$U), "the seeded draw is reproducible")
must(nrow(dt) == EXPECTED$patients, "one draw per patient")
must(!any(duplicated(dt$PatientKey)), "patient keys are unique")
ev <- dt$Event == 1
must(all(dt$T[ev] > dt$L[ev] & dt$T[ev] <= dt$R[ev]), "every dropout time lies in (L, R]")
must(all(dt$T[!ev] == HORIZON), "completers keep time 8")

## every visit used for a dropout is at or before L, hence before T
lastw <- tapply(long$week, long$PatientKey, max)
must(all(lastw[dt$PatientKey[ev]] <= dt$L[ev]), "every visit used for a dropout is at or before L")
must(all(lastw[dt$PatientKey[ev]] < dt$T[ev]), "every visit used for a dropout is before T")
## independent check against all attended visits (before the cut at the first gap):
## R is the first scheduled visit not attended, and every visit up to L was attended
att <- utils::read.csv(file.path(DIR_DATA, "build", "peuskens_attended_all.csv"))
aw <- split(att$week, att$PatientKey)
okR <- vapply(which(ev), function(i) { w <- aw[[dt$PatientKey[i]]]
  miss <- VISITS[!VISITS %in% w]; length(miss) > 0 && miss[1] == dt$R[i] &&
    all(VISITS[VISITS <= dt$L[i]] %in% w) }, TRUE)
must(all(okR), "for every dropout, R is the first missed scheduled visit and all visits up to L were attended")
okC <- vapply(which(!ev), function(i) all(VISITS %in% aw[[dt$PatientKey[i]]]), TRUE)
must(all(okC), "every completer attended all six scheduled visits")

out <- dt[, c("PatientKey", "TrialCode", "CRFID", "L", "R", "U", "T", "Event")]
f_dt <- file.path(DIR_DATA, "dropout_times_seed2026.csv")
if (file.exists(f_dt)) {      # a re-run must reproduce the stored draws exactly
  old <- utils::read.csv(f_dt)
  ## (files written before the switch to 17-digit output hold 15 digits, hence the 1e-12)
  must(identical(old$PatientKey, out$PatientKey) && max(abs(old$U - out$U)) < 1e-12 &&
       max(abs(old$T - out$T), na.rm = TRUE) < 1e-12, "re-run reproduces the stored dropout_times_seed2026.csv")
}
wout <- out; wout$U <- exact(wout$U); wout$T <- exact(wout$T)
utils::write.csv(wout, f_dt, row.names = FALSE)
must(identical(utils::read.csv(f_dt)$U, out$U), "the stored draws read back bit-identical")
say("wrote 01_data/dropout_times_seed2026.csv (", nrow(out), " rows; ", sum(ev), " dropouts)")
## first rows, for the checkpoint report
utils::write.csv(utils::head(out, 12), file.path(DIR_LOG, "checkpoint1_dropout_times_head.csv"), row.names = FALSE)
utils::write.csv(utils::head(out[ev, ], 12), file.path(DIR_LOG, "checkpoint1_dropout_times_head_dropouts.csv"), row.names = FALSE)

## summary of the imputed times by interval
s <- do.call(rbind, lapply(split(out[ev, ], paste0("(", out$L[ev], ",", out$R[ev], "]")), function(g)
  data.frame(Interval = paste0("(", g$L[1], ", ", g$R[1], "]"), n = nrow(g),
             mean_T = round(mean(g$T), 3), min_T = round(min(g$T), 3), max_T = round(max(g$T), 3),
             midpoint = (g$L[1] + g$R[1]) / 2)))
s <- s[order(s$midpoint), ]
print(s, row.names = FALSE)
write_table(s, "T0d_imputed_dropout_times", caption = "Uniform dropout-time draws (seed 2026) by interval")

## the 20 sensitivity draws, made now with the same procedure and stored alongside
sens <- do.call(rbind, lapply(SEEDS_SENSITIVITY, function(sd) {
  x <- draw_times(pat, sd); x[, c("PatientKey", "U", "T", "Event", "Seed")] }))
sens$U <- exact(sens$U); sens$T <- exact(sens$T)
utils::write.csv(sens, file.path(DIR_DATA, "dropout_times_sensitivity_seeds2101_2120.csv"), row.names = FALSE)
say("wrote the 20 sensitivity draws (seeds ", min(SEEDS_SENSITIVITY), "-", max(SEEDS_SENSITIVITY), ")")
save_session()
say("==== ", SCRIPT, " finished")
