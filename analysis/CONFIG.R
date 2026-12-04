## ===========================================================================
##  CONFIG.R  -  the ONLY file you need to edit.
##  Everything else lives in refit_v3/scripts and reads its settings from here.
## ===========================================================================

## How long it runs ----------------------------------------------------------
##   "trial"     ~20 min   checks the whole pipeline end to end; not publishable
##   "fast"      ~2-3 h    every model with enough precision for a first read
##   "standard"  ~4-6 h    the one to report (JM at GHk 3 and 5, longer MCMC)
##   "full"      ~10 h+    adds JM at GHk 7 and more latent class restarts
## The fits run IN PARALLEL in separate R processes, so these are wall-clock
## times on a machine with 4 or more cores. On 2 cores roughly double them.
PROFILE <- "standard"

## Which models to fit -------------------------------------------------------
RUN <- c(JM        = TRUE,   # maximum likelihood, package JM
         JMbayes2  = TRUE,   # MCMC, package JMbayes2
         INLAjoint = TRUE,   # INLA, package INLAjoint
         lcmm      = TRUE,   # joint latent class model, package lcmm
         Cox       = TRUE,   # landmark and baseline Cox comparators
         ExactML   = TRUE)   # exact interval-censored maximum likelihood, base R only

## How many model fits may run at the same time. NA = decide from the number of
## cores. JMbayes2 uses 3 cores by itself; INLA is capped at 2 threads.
MAX_PARALLEL <- NA

## Dropout time --------------------------------------------------------------
## Dropout is only known to lie between the last attended visit and the first
## missed one. Packages that cannot take an interval get a single time:
##   "mid"   the interval midpoint (events at 0.5, 1.5, 3, 5, 7)   <- default
##   "right" the missed visit itself (events at 1, 2, 4, 6, 8)     <- sensitivity
## The ExactML module always uses the interval itself, with no imputation.
EVTIME_MODE <- "mid"

## Dose given to the flexible-dose arms of REMVIG, which have no randomised dose.
##   "train_mean"  the mean randomised dose in the training trial   <- default
##   "zero"        treat as dose 0
FLEX_DOSE <- "train_mean"

## Optional extras -----------------------------------------------------------
## INLAjoint fitted with the interval-censored likelihood. INLA only allows that
## with a parametric baseline, and the Weibull version crashed the inla program
## after 13 hours. Off by default; when on it uses an exponential baseline and
## every inla call is capped at INLA_TIMEOUT seconds.
INLA_PARAMETRIC <- FALSE
INLA_TIMEOUT    <- 1800

## (JM_SIMULATE is no longer used: JM's survfitJM mis-weights the piecewise
## baseline in JM 1.5.2, so JM's predictions are computed from its estimates by
## exact integration. See tables/JM_survfitJM_check.csv.)
JM_SIMULATE <- FALSE

## Do not launch a model whose API failed the smoke test. Set FALSE to force.
SKIP_ON_SMOKE_FAIL <- TRUE

## Watchdog: a model module still running after this many hours is stopped,
## so one stuck fit can never hold up the rest. NA = by profile
## (trial 3 h, fast 8 h, standard 16 h, full 30 h).
MODULE_TIMEOUT_HOURS <- NA
