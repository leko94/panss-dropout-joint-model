## ===========================================================================
##  CONFIG.R  -  every setting and seed of the split-sample re-analysis.
##  PANSS dropout joint model, Peuskens trial only, split-sample validation.
##  Every script sources this file first. Change nothing else for settings.
## ===========================================================================
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
SEED_DROPOUT_TIMES <- 2026   # uniform draws for the dropout times
SEED_SPLIT         <- 2027   # development/validation split
SEED_MCMC          <- 2028   # JMbayes2 chains and JMbayes2 predictions
SEED_BOOT          <- 2029   # bootstrap intervals
SEEDS_SENSITIVITY  <- 2101:2120   # 20 further dropout-time draws (imputation sensitivity)

## ---- paths (relative to this folder: ...\figures_final\PANSS_SPLIT_REANALYSIS)
ROOT     <- normalizePath(getwd(), winslash = "/")
DATA_SRC <- normalizePath(file.path(ROOT, ".."), winslash = "/")       # figures_final
SAV_FILE <- file.path(DATA_SRC, "Schizophrenia Data Set.sav")
OLD_LONG <- file.path(DATA_SRC, "panss_long.csv")       # earlier cleaned files, for checks only
OLD_PAT  <- file.path(DATA_SRC, "panss_patient.csv")
DIR_PLAN <- file.path(ROOT, "00_plan")
DIR_DATA <- file.path(ROOT, "01_data")
DIR_MOD  <- file.path(ROOT, "02_models")
DIR_VAL  <- file.path(ROOT, "03_validation")
DIR_APP  <- file.path(ROOT, "04_app")
DIR_REP  <- file.path(ROOT, "05_report")
DIR_LOG  <- file.path(ROOT, "logs")
DIR_LOCK <- file.path(DIR_DATA, "validation_LOCKED")   # read ONLY by the 3x validation scripts
## Text that may not appear in any model-fitting script (R/2*.R). RUN_ALL checks
## every 2x script for these before launching it; fitting scripts read data only
## through read_dev() and read_dev_sensitivity() in R/00_utils.R.
BANNED_IN_FITTING <- c("LOCK", "build", "val_", "split_seed", "dropout_times_seed",
                       "sensitivity_seeds", "DIR_DATA", "01_data", "DIR_VAL", "validation")

## ---- trial and design
TRIAL_NAME <- "PEUSKENS"
VISITS     <- c(0, 1, 2, 4, 6, 8)        # scheduled visit grid (weeks)
HORIZON    <- 8
LANDMARKS  <- c(0, 1, 2, 4, 6)
ARM_ORDER  <- c("RIS1", "RIS4", "RIS8", "RIS12", "RIS16", "HAL10")
OUTCOME_ORDER <- c("D(0,1]", "D(1,2]", "D(2,4]", "D(4,6]", "D(6,8]", "Completed")
## A stratum (arm x outcome) is "too small to balance" if it is non-empty and
## holds fewer than MIN_STRATUM patients; then the five dropout intervals are
## collapsed to dropout yes/no for the split (pre-specified in the plan).
## Addendum 1 (11 Dec 2026, before any fitting; Leko's decision at Checkpoint 1):
## the 36 arm x interval strata are always used. A one-patient stratum (RIS4 x
## dropout in week 1) simply goes to a half at random via the spare-label draw.
## The original rule (MIN_STRATUM = 2) collapsed every stratum to dropout yes/no
## because of that one patient and left the dropout timing unbalanced.
MIN_STRATUM <- 1

## ---- counts the rebuilt data must reproduce (section 4.1 of the brief)
## 'returners' = 31: the paper's count of patients who had a gap, came back and
## reached week 8, i.e. who become dropouts only under the first-gap rule
## (project note clean-data-rebuild: "adds 31 PEUSKENS ... who had a gap and later
## returned"). All returners, including those who left again before week 8, are
## reported separately.
EXPECTED <- list(patients = 1362, dropouts = 379, dropout_pct = 27.8, dropouts_week1 = 22,
                 returners = 31, endpoint_rows_removed = 2128)

## ---- longitudinal submodel (starting model)
KNOTS <- c(1, 4); BOUND <- c(0, 8)
PANSS_CENTRE <- 90; PANSS_SCALE <- 10   # INLAjoint rescaling (y - 90)/10

## ---- prediction and validation
N_BOOT      <- 2000
GH_PRED_PER_DIM <- 5          # 5^4 = 625 adaptive Gauss-Hermite nodes for predictions

## ---- stage 2: fitting settings
EXACT_WORKERS    <- 8         # PSOCK workers for exact ML's numerical gradient/Hessian
EXACT_START_SEED <- 101       # the random third starting value and the parameter draws for D, sigma, h0
CENS_EPS <- 1e-3              # package fits: completers censored at 8 + 0.001, just after their
                              # week-8 visit (JM rejects a visit at the censoring time)
JM_GHK   <- c(3, 5)           # JM fitted with 3 and 5 Gauss-Hermite nodes per dimension
JM_KNOTS <- c(1, 2, 4, 6)     # JM piecewise-PH-GH baseline knots (visit grid)
JMB_ITER   <- c(20000, 40000, 80000, 160000)  # JMbayes2 n_iter tried in turn until every R-hat <= 1.01
JMB_BURNIN_FRAC <- 0.25; JMB_THIN <- 10; JMB_CHAINS <- 3
RHAT_MAX <- 1.01
INLA_THREADS <- 4
SENS_INLA <- FALSE            # INLAjoint on the 20 sensitivity draws only if run time allows
SENS_WORKERS <- 4

## ---- stage 3: prediction and validation
## Addendum 4: INLAjoint's own predict() took over 7 hours on part of the development half, so it
## is used only for the 40-patient agreement check; INLAjoint's validation uses direct integration.
INLA_OWN_PREDICT <- FALSE
JMB_PRED_SAMPLES <- 500L      # starting number of JMbayes2 predict() draws; doubled until the AUC is stable
