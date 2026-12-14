# Dynamic prediction of dropout from non-linear PANSS trajectories

Code for the paper *Dynamic prediction of dropout from non-linear PANSS trajectories in schizophrenia
trials: one joint model estimated four ways, external validation and an application*, by Nkululeko
Ngcobo, Janet van Niekerk and Tarylee Reddy.

**No data are included.** The trial data were provided by the South African Medical Research Council
(SAMRC) under a data-access agreement and cannot be shared. Requests for access should be directed to
the SAMRC. The fitted model object used by the application contains trial data and is not included.

## Version 3.0.0: PANSS and CGI-S, agreement and why a robust association is not a good predictor

The folder `panss_cgi_analysis/` holds the code for the analysis of the PANSS and the Clinical Global
Impression of Severity in five trials: agreement between the two scales, joint and landmark models
developed on all Peuskens patients and validated in two other trials, and post hoc analyses and a
simulation of why a robust association gives weak prediction. See `panss_cgi_analysis/README.md`.

## Version 2.0.0: split-sample re-analysis

The folder `split_reanalysis/` holds the code for the re-analysis of the Peuskens trial alone, with
development and validation halves. See `split_reanalysis/README.md`. The folders below are the
earlier analysis (versions 1.0.0 and 1.1.0) and are unchanged.

## Contents

| Folder | What it does |
|---|---|
| `data_preparation/build_clean.py` | Builds the analysis files `panss_long.csv` and `panss_patient.csv` from the SPSS source: patient key = trial + CRF number; endpoint (last-observation-carried-forward) records removed; PANSS reconstructed as baseline + change; randomised dose parsed from the randomisation group. |
| `analysis/` | The full analysis pipeline. Put `panss_long.csv` and `panss_patient.csv` in the folder that contains `analysis/`, edit `CONFIG.R`, then run `RUN_REFIT_V3.bat` (Windows) or `Rscript RUN_ALL.R`. Modules in `scripts/` run as separate R processes: `m01` mixed models, `m02` JM, `m03` JMbayes2, `m04` INLAjoint, `m05` lcmm, `m06` Cox comparators, `m07` exact interval-censored maximum likelihood, `m09` validation, tables and figures, `m10` placebo analysis, `m11` example patients and the application bundle. |
| `analysis/scripts/exactml_core.R` | Exact interval-censored likelihood (adaptive Gauss–Hermite over four random effects, Gauss–Legendre within baseline pieces) and the dynamic-prediction integral. |
| `analysis/scripts/m02_JM.R` | Includes the comparison of `JM::survfitJM` with direct integration (Supplementary Table S1). |
| `paper_sensitivity/review_round3.R` | Analyses added at the pre-submission review (v1.1.0): flexible calibration curves, Holm-adjusted comparisons with the landmark Cox model, arm-specific trajectory shapes (likelihood ratio tests), JMbayes2 performance by validation set (Marder active arms as the primary set), Brier scores and full recalibration. Usage: `Rscript review_round3.R <refit_v3 folder> <SPSS file> <output folder>`. |
| `paper_sensitivity/sensitivity_marder.R` | Analyses added after review: Marder validation by pooled trial and by arm (Supplementary Table S2), and the early-response definitions. |
| `app/` | The Shiny dynamic-prediction application (`app.R`, `app_functions.R`; from v1.1.0 it gives no prediction for placebo patients) and `SNAP_APP.R`, which starts it and saves screenshots. It needs `app_bundle.rds`, created by module `m11` from the fitted JMbayes2 model. |

## Requirements

R 4.6.0 with nlme, survival, JM 1.5.2, JMbayes2 0.6.0, INLAjoint 26.6.2, lcmm 2.2.2 and shiny; Python 3
with pandas and pyreadstat for the data preparation. The seed is fixed (2026).

## Citation

See `CITATION.cff`. A DOI is issued for each release through Zenodo.

## Licence

MIT (see `LICENSE`).
