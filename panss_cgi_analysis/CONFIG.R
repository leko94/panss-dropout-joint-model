## ===========================================================================
##  CONFIG.R  -  every setting and seed of the PANSS + CGI analysis.
##  Development: all of Peuskens. External validation: Marder (active arms;
##  placebo separately) and Remvig. Agreement study: all five trials.
##  Every script sources this file first. Change nothing else for settings.
## ===========================================================================
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
SEED_DROPOUT_TIMES <- 3026   # uniform draws for the dropout times
SEED_FOLDS         <- 3027   # 5-fold cross-validation in Peuskens
SEED_MCMC          <- 3028   # JMbayes2 chains and predictions
SEED_BOOT          <- 3029   # bootstrap intervals

## ---- paths (relative to this folder: ...\figures_final\PANSS_CGI_ANALYSIS)
ROOT     <- normalizePath(getwd(), winslash = "/")
DATA_SRC <- normalizePath(file.path(ROOT, ".."), winslash = "/")       # figures_final
SAV_FILE <- file.path(DATA_SRC, "Schizophrenia Data Set.sav")
OLD_LONG <- file.path(DATA_SRC, "panss_long.csv")       # earlier cleaned file, for checks only
DIR_PLAN <- file.path(ROOT, "00_plan")
DIR_DATA <- file.path(ROOT, "01_data")
DIR_AGR  <- file.path(ROOT, "02_agreement")
DIR_MOD  <- file.path(ROOT, "03_models")
DIR_VAL  <- file.path(ROOT, "04_validation")
DIR_APP  <- file.path(ROOT, "05_app")
DIR_REP  <- file.path(ROOT, "06_report")
DIR_LOG  <- file.path(ROOT, "logs")
DIR_LOCK <- file.path(DIR_DATA, "external_LOCKED")     # Marder and Remvig; read ONLY by stage-4 scripts
## Text that may not appear in any model-fitting script (R/3*.R).
BANNED_IN_FITTING <- c("LOCK", "external", "MARDER", "REMVIG", "DIR_VAL", "ext_")

## ---- trials and design
DEV_TRIAL  <- "PEUSKENS"
EXT_TRIALS <- c("MARDER", "REMVIG")
AGR_TRIALS_STAGE2 <- c("PEUSKENS", "HUTTUNEN", "TATOSSIAN")
VISITS     <- c(0, 1, 2, 4, 6, 8)        # scheduled grid of Peuskens, Marder and Remvig (weeks)
HORIZON    <- 8
LANDMARKS  <- c(0, 1, 2, 4, 6)
OUTCOME_ORDER <- c("D(0,1]", "D(1,2]", "D(2,4]", "D(4,6]", "D(6,8]", "Completed")
EXPECTED <- list(PEUSKENS = c(patients = 1362, dropouts = 379), MARDER = c(patients = 520),
                 REMVIG = c(patients = 107), HUTTUNEN = c(patients = 98), TATOSSIAN = c(patients = 62))

## ---- longitudinal parts
KNOTS <- c(1, 4); BOUND <- c(0, 8)
NSB <- function(t) splines::ns(t, knots = KNOTS, Boundary.knots = BOUND)

## ---- agreement study
N_BOOT <- 2000
DISCORDANT_CGI <- 2          # |CGI - CGI expected from PANSS| >= 2 points
SITE_FLAG_RATIO <- 3         # sites with a discordance rate > 3 x the trial rate are listed
MIN_SITE_VISITS <- 30        # sites with fewer attended visits are not flagged (too few to judge)

## ---- fitting (stage 3)
N_FOLDS <- 5
JMB_ITER   <- c(20000, 40000, 80000)   # doubled until every R-hat <= 1.01
JMB_BURNIN_FRAC <- 0.25; JMB_THIN <- 10; JMB_CHAINS <- 3
RHAT_MAX <- 1.01
JMB_PRED_SAMPLES <- 4000L
INLA_THREADS <- 4
