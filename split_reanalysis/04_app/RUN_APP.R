## Starts the PANSS dynamic-prediction app (split-sample re-analysis) and opens it in the browser.
## In RStudio: set the working directory to this folder (04_app) and run
##   shiny::runApp(".", launch.browser = TRUE)
## Stop the app with the red Stop button in RStudio (or close the RUN_APP.bat window).
app_dir <- getwd()
for (p in c("shiny", "JMbayes2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
stopifnot(file.exists(file.path(app_dir, "app_bundle.rds")))
shiny::runApp(app_dir, port = 7790, launch.browser = TRUE)
