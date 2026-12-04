## Sensitivity analyses added after review (Supplementary Table S2, Results 4.5 and 4.6).
##  1. Marder validation split by the two pooled trials (US / Canada, from the site investigator)
##     and by arm (active / placebo), with paired AUC of JMbayes2 against the landmark Cox model.
##  2. Early response at week 2 with the raw 20% definition and with 30 subtracted (Leucht et al.).
## usage: Rscript sensitivity_marder.R <refit_v3 folder> "<path to Schizophrenia Data Set.sav>" [output folder]
args <- commandArgs(TRUE)
REFIT <- args[1]; SAV <- args[2]; OUTD <- if (length(args) > 2) args[3] else "."
src <- readLines(file.path(REFIT, "scripts", "common.R"))
a <- grep("^\\.place <- function", src); b <- grep("^set.seed\\(SEED\\)", src)
eval(parse(text = src[a:(b - 1)]))                       # auc_ci, auc_paired, citl, cal_fit, ipa

raw <- as.data.frame(haven::read_sav(SAV))
mr <- raw[trimws(raw$TRIAL) == "INT-3", ]
inv <- unique(data.frame(PatientID = paste0("INT-3-", as.integer(mr$CRFID)), INVEST = trimws(as.character(mr$INVEST))))
CAN <- c("CHOUINARD", "JONES", "REMINGTON", "ADDINGTON", "ANCILL", "NAIR")  # sites of the Canadian trial
inv$sub <- ifelse(inv$INVEST %in% CAN, "Canada", "US")

pdir <- list.dirs(file.path(REFIT, "preds"), recursive = FALSE)
pdir <- pdir[grepl("standard_p2$", pdir)][1]
PD <- do.call(rbind, lapply(list.files(pdir, "\\.rds$", full.names = TRUE), readRDS))
PD$pred <- pmin(pmax(PD$pred, 1e-6), 1 - 1e-6)
M <- merge(PD[PD$Trial == "MARDER", ], inv[, c("PatientID", "sub")], all.x = TRUE)
stopifnot(!anyNA(M$sub))

met <- function(q) { a <- auc_ci(q$pred, q$y); ci <- citl(q$pred, q$y); cf <- cal_fit(q$pred, q$y)
  data.frame(n = nrow(q), events = sum(q$y), obs = mean(q$y), mean_pred = mean(q$pred), AUC = a[1], AUC_low = a[2],
             AUC_high = a[3], CITL = ci[1], CITL_low = ci[2], CITL_high = ci[3], slope = cf[4], IPA = ipa(q$pred, q$y)) }
rows <- list()
for (mn in unique(M$Model)) for (s in sort(unique(M$Landmark))) {
  q <- M[M$Model == mn & M$Landmark == s, ]
  for (g in c("all", "US", "Canada", "active", "placebo")) {
    qq <- switch(g, all = q, US = q[q$sub == "US", ], Canada = q[q$sub == "Canada", ],
                 active = q[q$Treatment != "PLACEBO", ], placebo = q[q$Treatment == "PLACEBO", ])
    if (nrow(qq) < 20 || length(unique(qq$y)) < 2) next
    rows[[length(rows) + 1]] <- cbind(Model = mn, Landmark = s, group = g, met(qq)) } }
write.csv(do.call(rbind, rows), file.path(OUTD, "S1_marder_split_validation.csv"), row.names = FALSE)

pr <- list()
for (s in sort(unique(M$Landmark))) for (g in c("active", "US", "Canada")) {
  q <- M[M$Landmark == s & (if (g == "active") M$Treatment != "PLACEBO" else M$sub == g), ]
  A <- q[q$Model == "JMbayes2 (MCMC)", ]; B <- q[q$Model == "Landmark Cox", ]; B <- B[match(A$PatientID, B$PatientID), ]
  pr[[length(pr) + 1]] <- data.frame(Landmark = s, group = g, t(auc_paired(A$pred, B$pred, A$y))) }
write.csv(do.call(rbind, pr), file.path(OUTD, "S2_marder_paired_auc_JMB2_vs_landmarkCox.csv"), row.names = FALSE)

## early response: patients at risk at week 2 (attended weeks 0-2), outcome = later dropout
w2 <- mr[mr$XTIME == 2, ]
w2 <- data.frame(PatientID = paste0("INT-3-", as.integer(w2$CRFID)), BASPANSS = w2$BASPANSS, PANSS_CH = w2$PANSS_CH)
x <- merge(PD[PD$Trial == "MARDER" & PD$Landmark == 2 & PD$Model == "JMbayes2 (MCMC)", ], w2)
out <- list()
for (g in c("PLACEBO", "ACTIVE")) {
  q <- if (g == "PLACEBO") x[x$Treatment == "PLACEBO", ] else x[x$Treatment != "PLACEBO", ]
  for (def in c("raw", "minus30")) {
    r <- if (def == "raw") q$PANSS_CH <= -0.2 * q$BASPANSS else q$PANSS_CH <= -0.2 * (q$BASPANSS - 30)
    out[[length(out) + 1]] <- data.frame(group = g, definition = def, n = nrow(q), nonresponders = sum(!r),
      pct_nonresponders = 100 * mean(!r), pct_later_dropout_nonresp = 100 * mean(q$y[!r]),
      pct_later_dropout_resp = 100 * mean(q$y[r]), fisher_p = fisher.test(table(r, q$y))$p.value) } }
write.csv(do.call(rbind, out), file.path(OUTD, "S3_early_response_definitions.csv"), row.names = FALSE)
print(do.call(rbind, out))
