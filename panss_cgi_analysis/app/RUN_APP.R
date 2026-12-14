## Starts the dropout-risk app in your browser. In RStudio: open this file and click Source.
for (p in "shiny") if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
shiny::runApp(d, port = 7795, launch.browser = TRUE)
