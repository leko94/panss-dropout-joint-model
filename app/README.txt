PANSS dynamic-prediction app (JMbayes2)
=======================================

WARNING: do not publish this folder or app_bundle.rds publicly (no shinyapps.io,
GitHub, e-mail to third parties). The bundle contains the fitted JMbayes2
object, which holds the trial data provided under a data-access agreement.
The app is a research tool; not for clinical decisions.

Files
  app.R              the Shiny app (ui + server)
  app_functions.R    prediction and plotting functions (also used by
                     refit_v3/scripts/m11_examples_app.R, so figures and app agree)
  app_bundle.rds     created by m11: fit, meta, examples, performance, template
  examples/          the five example patients as CSV (week, PANSS, Hal, Dose)

Create the bundle (after the pipeline has run m03 and m09)
  Rscript RUN_ALL.R m11          (from refit_v3)
  The fitted model must be cached: refit_v3/fits/JMbayes2_<version>_pwc_<EVTIME_MODE>_<PROFILE>.rds

Run the app
  install.packages(c("shiny", "JMbayes2"))     # once
  shiny::runApp("C:/path/to/figures_final/PANSS_Dynamic_App")
  The bundle is preloaded if app_bundle.rds is in the folder; otherwise load it
  with the first file box ("Load the R Workspace with the fitted joint model").

Your own patient: a CSV with the columns week, PANSS, Hal, Dose (one row per
attended visit; week 0-8 increasing; PANSS 30-210; Hal 1 if haloperidol else 0;
Dose in mg, 0 for placebo; Hal and Dose constant). Template: Data tab.

Prediction rule (identical to the validation): newdata = visits up to the last
time; evtime = last time (1e-3 if 0); Dropout = 0; PatientID a factor;
predict(process = "event", n_samples = M, cores = 1, seed = 2026).
Event-free probability = 1 - cumulative incidence. Predictions stop at week 8.
Design reproduced from the dynamic-prediction Shiny app of the R package JMbayes
(Rizopoulos), re-implemented for a JMbayes2 model.
