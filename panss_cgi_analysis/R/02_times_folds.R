## ===========================================================================
## 02_times_folds.R  -  Peuskens: one draw of each dropout time from Uniform(L, R]
## (seed 3026; used where a package needs an exact time) and the 5 cross-validation
## folds, stratified by randomised group x outcome (seed 3027). Writes dev_patients.csv.
## ===========================================================================
SCRIPT <- "02_times_folds"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
p <- utils::read.csv(file.path(DIR_DATA, "dev_patients_base.csv"))
set.seed(SEED_DROPOUT_TIMES)
u <- stats::runif(nrow(p))
p$T <- ifelse(p$Event == 1, p$L + u * (p$R - p$L), HORIZON)
must(all(p$T[p$Event == 1] > p$L[p$Event == 1] & p$T[p$Event == 1] <= p$R[p$Event == 1]), "drawn times lie in (L, R]")
set.seed(SEED_FOLDS)
strat <- paste(p$RandGroup, p$Outcome)
p$Fold <- NA_integer_
start <- sample.int(N_FOLDS, 1)
for (s in sort(unique(strat))) {          # within each stratum, a random order dealt round the folds
  i <- which(strat == s); i <- i[sample.int(length(i))]
  p$Fold[i] <- ((start - 1 + seq_along(i) - 1) %% N_FOLDS) + 1
  start <- ((start - 1 + length(i)) %% N_FOLDS) + 1
}
tab <- as.data.frame.matrix(table(p$Outcome, p$Fold))
print(tab); write_table(cbind(Outcome = rownames(tab), tab), "T1d_folds_by_outcome", caption = "Peuskens cross-validation folds by outcome")
must(all(abs(table(p$Fold) - nrow(p) / N_FOLDS) <= 3), "folds have equal size (within 3 patients)")
utils::write.csv(p, file.path(DIR_DATA, "dev_patients.csv"), row.names = FALSE)
save_session(); say("==== ", SCRIPT, " finished")
