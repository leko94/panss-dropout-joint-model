# PANSS and CGI-S: agreement, dynamic prediction of dropout, and why a robust association is not a good predictor (v3.0.0)

Code for the paper *A robust association is not a good predictor: symptom trajectories, clinician ratings
and dropout from schizophrenia trials* (Ngcobo, van Niekerk and Reddy).

**No data are included.** The trial data were provided by the South African Medical Research Council
(SAMRC) under a data-access agreement and cannot be shared; requests for access go to the SAMRC. Fitted
model objects and the application bundle contain trial data and are not included. `results/` holds
aggregate tables only (`sim_mechanisms_raw.csv` is synthetic).

## How the analysis runs

The code expects the SPSS source file (`Schizophrenia Data Set.sav`) one folder above this one. Every stage
is started with `RUN_ALL.R <stage>` (or the matching `RUN_STAGE*.bat` on Windows), which runs each script
in its own R process, logs to `logs/` and stops at the first failure. Model-fitting scripts (`R/3*.R`) are
checked automatically and may not refer to the validation trials, which are written to a locked folder
with an MD5 record and opened once by `R/40_external.R`.

| Stage | Scripts | What it does |
|---|---|---|
| stage1 | `01_build_data.R`, `02_times_folds.R`, `04_versions.R` | data build and checks, dropout intervals, one draw of each dropout time (seed 3026), stratified 5-fold split (seed 3027), package versions |
| stage2 | `05_agreement.R` (`agreement_core.R`) | PANSS-CGI-S agreement: Spearman, equipercentile linking, change and response agreement (kappa), discordant visits and sites, dropout signal of each marker |
| stage3a | `30_cgi_structure.R`, `31_smoke_test.R` | time structure of the CGI-S (AIC), package test on 300 patients |
| stage3b | `34_landmark.R`; `32a/32b_fit_*.R` (`32_fit_jmb_core.R`), `33_fit_inla.R`; then `35`, `36` | landmark models L1-L3; JMbayes2 J1-J4 (iterations doubled to R-hat 1.01) and INLAjoint I1, I3, on all patients and each fold; predictions; internal validation. `32d/32e_folds_*.R` (`RUN_FOLD_HELPERS.bat`) are optional extra workers for the fold fits |
| stage3c | `35_predict_internal.R`, `36_internal_performance.R` | direct-integration predictions (`pred_core.R`), check against JMbayes2 `predict()`, baseline level from JMbayes2's centring (Addendum 4), WAIC choice of the two-marker model within each fold, CV performance, recalibration, net benefit |
| stage4 | `40_external.R`, `41_examples.R` | the validation trials, opened once: agreement, predictions of every fixed model, performance, pre-specified comparisons, example patients |
| stage5 | `42_app_bundle.R` | bundle for the Shiny application (`app/`), checked to reproduce the stage-4 predictions exactly |
| stage6 | `50_mechanisms.R` | post hoc (Addendum 5): mixture of background and symptom-driven dropout, the tail of deteriorations, shrinkage of extremes |
| (any) | `51_sim_mechanisms.R` | simulation from the fitted J1 parameters: `Rscript R/51_sim_mechanisms.R 03_models/th_J1_full.rds <out> 50` |

Diagnostics of JMbayes2's `predict()` for the two-marker model with slopes: `35x_diag_J3.R`,
`35y_jmb_internals.R`, `35z_sim_check.R`. The results report is built from the tables with
`python report/build_report.py 06_report <out> report/keyfindings.tex` (pdflatex).

## Key implementation points

* `pred_core.R`: the risk of dropout before week 8 given the history up to a landmark, integrated over the
  exact Gaussian posterior of the random effects (20,000 draws), weighted by survival to the landmark;
  cumulative hazard by 7-point Gauss-Legendre per baseline piece.
* `joint_core.R`: `analytic_shift()` gives the JMbayes2 log-baseline level on the scale of the integration,
  `sum(alpha * Wlong_bar) - alpha_value(CGI) * sum(Xbar_CGI * beta_CGI)` (JMbayes2 0.6.0).
* Seeds: 3026 dropout times, 3027 folds, 3028 MCMC and predictions, 3029 bootstrap.

## Requirements

R 4.6.0 with haven, nlme, survival, splines, JMbayes2 0.6.0, INLA 26.8.7, INLAjoint 26.6.2 and shiny 1.13.0;
Python 3 and pdflatex for the report.
