# Starts the PANSS dynamic-prediction app on this computer, walks through its tabs with a
# headless Chrome and saves screenshots to screenshots/. Leaves the app running at
# http://127.0.0.1:7788 until this window is closed.
app_dir <- normalizePath(getwd(), winslash = "/")
out <- file.path(app_dir, "screenshots"); dir.create(out, showWarnings = FALSE)
logf <- file.path(out, "snap_log.txt"); cat("", file = logf)
say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
repos <- "https://cloud.r-project.org"
for (p in c("shiny", "processx", "chromote", "jsonlite"))
  if (!requireNamespace(p, quietly = TRUE)) { say("installing ", p); install.packages(p, repos = repos) }
port <- 7788; url <- sprintf("http://127.0.0.1:%d", port)
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
expr <- sprintf("shiny::runApp('%s', port = %d, launch.browser = FALSE)", app_dir, port)
app <- processx::process$new(rs, c("-e", expr), stdout = file.path(out, "app_stdout.txt"),
                             stderr = file.path(out, "app_stderr.txt"), cleanup_tree = TRUE)
say("app process started, pid ", app$get_pid())
up <- FALSE
for (i in 1:180) {
  Sys.sleep(1)
  if (!app$is_alive()) break
  up <- tryCatch({ suppressWarnings(readLines(url, n = 1)); TRUE }, error = function(e) FALSE)
  if (up) break
}
if (!up) { say("ERROR: app did not start; see app_stderr.txt"); quit(status = 1) }
say("app is up at ", url)

ok <- tryCatch({
  b <- chromote::ChromoteSession$new(width = 1500, height = 1050)
  js <- function(code) b$Runtime$evaluate(code, awaitPromise = FALSE)$result$value
  settle <- function(extra = 3) {
    Sys.sleep(1.5)
    for (i in 1:240) { busy <- js("document.documentElement.classList.contains('shiny-busy')"); if (isFALSE(busy)) break; Sys.sleep(1) }
    Sys.sleep(extra)
  }
  shot <- function(name) {
    f <- file.path(out, paste0(name, ".png"))
    b$screenshot(f, selector = "html", scale = 1.5, show = FALSE)
    say("saved ", basename(f))
  }
  tab <- function(v) js(sprintf("$('a[data-value=\"%s\"]').tab('show').trigger('click'); true", v))
  pick <- function(prefix) js(sprintf(
    "var s=$('#example')[0].selectize; var k=Object.keys(s.options).filter(function(x){return x.indexOf('%s')===0;}); if(k.length){s.setValue(k[0]);} k.join('|')", prefix))
  plot_type <- function(v) js(sprintf("$('input[name=\"TypePlot\"][value=\"%s\"]').prop('checked',true).trigger('change').click(); true", v))
  obs <- function(n) js(sprintf(
    "var sl=$('#obs').data('ionRangeSlider'); sl.update({from:%d}); Shiny.setInputValue('obs', %d); true", n, n))
  obs_max <- function() js("$('#obs').data('ionRangeSlider').result.max")

  b$Page$navigate(url); b$Page$loadEventFired(wait_ = TRUE); settle(5)
  say("examples: ", js("Object.keys($('#example')[0].selectize.options).join(' | ')"))

  # E2 (MARDER, risperidone dropout): survival plot with all visits, then with fewer
  say("E2 -> ", pick("E2")); settle(); tab("Plot"); plot_type("surv"); settle(6)
  n2 <- obs_max(); say("E2 visits: ", n2)
  shot("A1_E2_plot_survival_all_visits")
  obs(max(2, n2 - 2)); settle(6); shot("A2_E2_plot_survival_fewer_visits")
  obs(n2); settle(4)
  plot_type("cumInc"); settle(6); shot("A3_E2_plot_cumulative_incidence")
  plot_type("longitudinal"); settle(6); shot("A4_E2_plot_longitudinal")
  plot_type("smFace"); settle(6); shot("A5_E2_plot_smiley_faces")
  plot_type("surv"); settle(3)
  tab("Event-free Probabilities"); settle(5); shot("A6_E2_event_free_probabilities")
  tab("Data"); settle(4); shot("A7_E2_data")

  # E1 (MARDER placebo dropout): survival plot, shows the placebo extrapolation warning
  say("E1 -> ", pick("E1")); settle(); tab("Plot"); settle(6); shot("B1_E1_placebo_plot_survival")
  # E3 (Remvig dropout)
  say("E3 -> ", pick("E3")); settle(); settle(4); shot("B2_E3_plot_survival")
  # E5 completer
  say("E5 -> ", pick("E5")); settle(); settle(4); shot("B3_E5_completer_plot_survival")

  tab("Model performance"); settle(5); shot("C1_model_performance")
  tab("Help"); settle(3); shot("C2_help")
  b$close(); TRUE
}, error = function(e) { say("ERROR during screenshots: ", conditionMessage(e)); FALSE })

say(if (ok) "DONE: screenshots saved" else "FINISHED WITH ERRORS")
say("The app stays open at ", url, " - close this window to stop it.")
while (app$is_alive()) Sys.sleep(5)
