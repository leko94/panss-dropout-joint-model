REFIT V3  -  joint models of PANSS and dropout on the cleaned data
====================================================================

WHAT TO DO
  1. Leave this folder (refit_v3) inside figures_final, next to
     panss_long.csv and panss_patient.csv. Nothing else is needed.
  2. Open CONFIG.R and choose PROFILE. Start with "trial" (about 20 minutes)
     to check that everything works on your machine, then run "standard".
  3. Run it, either way:
       - RStudio (recommended; uses the R where your packages are installed):
           source("C:/path/to/figures_final/refit_v3/RUN_ALL.R")
       - or double-click RUN_REFIT_V3.bat
  4. When it finishes, the summary is at the end of logs/RUN_ALL.log.
     Send that file (and the .log of any module marked FAILED).

HOW IT WORKS
  RUN_ALL.R runs separate R processes, one per model, so one failure or a slow
  fit never stops the others:
    m00_smoke      1-3 min. Tries every package call on 150 patients. A model
                   whose call fails is skipped (tables/T00b_smoke_test.csv says why).
    m01_data_lme   descriptive tables and figures, mixed models (reuses the
                   refit_v2 mixed-model fits if they match the data).
    m02_JM         JM, maximum likelihood, piecewise baseline on the visit grid
    m03_JMbayes2   JMbayes2, MCMC
    m04_INLAjoint  INLAjoint (no safe-mode retries; capped by INLA_TIMEOUT)
    m05_lcmm       joint latent class models, grid search over starts
    m06_cox        landmark Cox and baseline Cox comparators
    m07_exactML    exact interval-censored maximum likelihood (base R only)
    m09_report     validation (AUC with DeLong CIs, IPA with bootstrap CIs,
                   calibration-in-the-large and slope per landmark, recalibration,
                   paired AUC tests), placebo analysis, worked examples, figures
  m02-m07 run in parallel as far as the cores allow. A watchdog stops any model
  still running after MODULE_TIMEOUT_HOURS. It never drops into the debugger.

RESUMING
  Every finished fit is saved in fits/ and every block of predictions in
  preds/<settings>/. Running again only redoes what is missing. To refit one
  model, delete its file in fits/ (and its folder of predictions under preds/).
  Predictions are kept separately for each combination of PROFILE, EVTIME_MODE
  and FLEX_DOSE, so changing a setting never mixes old and new results.

  To run only some modules:   Rscript RUN_ALL.R m04 m09

OUTPUT
  tables/   T00-T16 csv tables (T03 parameters, T04 hazard ratios, T05 fit
            statistics, T08 validation by landmark, T11 recalibration,
            T12 paired AUC, T13-T15 placebo, T97 module status, T99 manifest)
  figures/  D* descriptive, M* model diagnostics, V* validation, P* placebo,
            C1 association forest plot, E1 worked examples
  logs/     one .log per module; RUN_ALL.log is the overview
