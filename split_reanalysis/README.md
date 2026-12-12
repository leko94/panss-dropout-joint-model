# Split-sample re-analysis (version 2.0.0)

Code for the paper *Dynamic prediction of dropout from non-linear PANSS trajectories: one joint model
estimated four ways, with split-sample validation in a schizophrenia trial*, by Nkululeko Ngcobo, Janet
van Niekerk and Tarylee Reddy.

This version re-analyses the Peuskens trial alone (1,362 patients randomised to risperidone 1, 4, 8, 12
or 16 mg or haloperidol 10 mg). Patients are split at random into a development half and a validation
half (681 each, stratified by arm and dropout interval). The joint model is fitted to the development
half four ways: exact interval-censored maximum likelihood (own code), JM, JMbayes2 and INLAjoint.
Its dynamic predictions are then validated once on the held-out half.

**No data are included.** The trial data were provided by the South African Medical Research Council
(SAMRC) under a data-access agreement and cannot be shared. The application's model file
(`app_bundle.rds`) contains trial data and is not included either. `results/` holds aggregate tables
only.

## How to run

1. Put the SPSS source file `Schizophrenia Data Set.sav` in the folder that contains this folder.
2. Run the stages in order, each from this folder: `RUN_STAGE1.bat` … `RUN_STAGE4.bat` (Windows) or
   `Rscript RUN_ALL.R stage1` … `stage4`. Each script runs in its own R process with a log in
   `logs/`; `logs/STATUS.txt` shows progress. A failed check stops the run and is written to
   `logs/STOP.txt`.
3. All settings and seeds are in `CONFIG.R`: 2026 (dropout times), 2027 (split), 2028 (MCMC and
   JMbayes2 predictions), 2029 (bootstrap).

| Stage | Scripts | What it does |
|---|---|---|
| 1 | `01`–`04` | Builds the data, draws the dropout times within their intervals, makes the split, locks the validation half (MD5, read-only), records package versions. |
| 2 | `20`–`26` | Model selection; the four fits in parallel; comparison of the fits; sensitivity of JM to 20 further dropout-time draws. Fitting scripts are checked before they run: they may not refer to the validation files. |
| 3 | `30`, `31` | Package predictions against direct integration on the development half, then the one use of the validation half: AUC (DeLong), calibration-in-the-large and slope, Brier, IPA, bootstrap intervals, paired DeLong with Holm, apparent performance, Riley precision. |
| 4 | `32`, `40`, `41` | Presentation tables and figures; example patients chosen by fixed rules; the app bundle; the test that the app reproduces the validated predictions; app screenshots. |

`R/10_exact_core.R` holds the exact interval-censored likelihood (pseudo-adaptive Gauss–Hermite over the
four random effects, Gauss–Legendre within the baseline pieces) and the dynamic-prediction integral.
`R/11_validation_core.R` holds the prediction wrappers and the performance measures.

## The application

`04_app/` holds the Shiny application (`app.R`, `app_functions.R`). It needs `app_bundle.rds`, written
by `R/40_examples_app.R` from the fitted development-half JMbayes2 model. Start it with
`04_app/RUN_APP.bat` (Windows) or, in R from `04_app`, `shiny::runApp(".", launch.browser = TRUE)`.
It reports only predictions made at a single time point (JMbayes2's `predict()` gives slightly
different values at a time when other times are requested in the same call). It gives no prediction
for placebo and warns about doses and visit patterns outside the trial. It is a research tool, not a
clinical decision aid.

## Requirements

R 4.6.0 with haven, nlme, survival, splines, JM 1.5-2, JMbayes2 0.6-0, INLA and INLAjoint 26.6.2, and
shiny (plus processx and chromote for the screenshots).
