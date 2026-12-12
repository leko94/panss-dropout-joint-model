## ===========================================================================
## 41_app_screens.R  -  runs the rebuilt app (04_app) on this computer, walks
## through it with a headless Chrome, saves screenshots to 04_app/screenshots,
## and checks that the risk the app DISPLAYS for each example patient equals the
## prediction computed by 40_examples_app.R for that patient and landmark
## (same functions, same seed and draws, so they must agree to display rounding).
## Also checks the safeguards on made-up patients (placebo, haloperidol 20 mg,
## risperidone 20 mg, a week-3 visit, PANSS 25, week 9). The app is stopped at the end.
## ===========================================================================
SCRIPT <- "41_app_screens"
source("CONFIG.R"); source(file.path("R", "00_utils.R"))
say("==== ", SCRIPT, " started")
source(file.path(DIR_APP, "app_functions.R"))
must(file.exists(file.path(DIR_APP, "app_bundle.rds")), "the app bundle exists (40 ran)")
must(file.exists(file.path(DIR_VAL, "T_app_test_examples.csv")), "the app test of 40 exists")

## ---- safeguards on made-up patients (no trial data) ----------------------------------------
SYN <- file.path(DIR_APP, "examples_madeup"); dir.create(SYN, showWarnings = FALSE)
mk <- function(week, PANSS, Hal, Dose) data.frame(week = week, PANSS = PANSS, Hal = Hal, Dose = Dose)
cases <- list(placebo = mk(c(0, 1, 2), c(95, 92, 96), 0, 0), haloperidol_20mg = mk(c(0, 1, 2), c(95, 92, 96), 1, 20),
              risperidone_20mg = mk(c(0, 1, 2), c(95, 92, 96), 0, 20), risperidone_6mg = mk(c(0, 1, 2), c(95, 92, 96), 0, 6),
              visit_week3 = mk(c(0, 1, 3), c(95, 92, 96), 0, 8), panss_25 = mk(c(0, 1, 2), c(95, 25, 96), 0, 8),
              week_9 = mk(c(0, 1, 9), c(95, 92, 96), 0, 8))
SG <- do.call(rbind, lapply(names(cases), function(n) { d <- cases[[n]]; utils::write.csv(d, file.path(SYN, paste0(n, ".csv")), row.names = FALSE)
  v <- dp_validate_patient(d)
  msg <- if (!is.null(v$error)) paste("REFUSED:", v$error) else {
    nt <- dp_extrapolation_note(d$Hal, d$Dose, max(d$week)); pl <- dp_is_placebo(d$Hal, d$Dose)
    paste0(if (pl) "NO PREDICTION (placebo). " else "", if (is.null(nt)) "no warning" else paste("WARNING:", paste(nt, collapse = " | "))) }
  data.frame(case = n, result = msg) }))
utils::write.csv(SG, file.path(DIR_APP, "safeguard_checks.csv"), row.names = FALSE)
for (k in seq_len(nrow(SG))) say("  safeguard ", SG$case[k], ": ", substr(SG$result[k], 1, 110))
must(grepl("NO PREDICTION", SG$result[SG$case == "placebo"]), "placebo: no prediction")
must(grepl("10 mg only", SG$result[SG$case == "haloperidol_20mg"]), "haloperidol 20 mg: warning")
must(grepl("outside the trial range", SG$result[SG$case == "risperidone_20mg"]), "risperidone 20 mg: warning")
must(grepl("interpolated", SG$result[SG$case == "risperidone_6mg"]), "risperidone 6 mg: interpolation note")
must(grepl("not a scheduled visit week", SG$result[SG$case == "visit_week3"]), "a week-3 last visit: not-validated note")
must(grepl("REFUSED", SG$result[SG$case == "panss_25"]) && grepl("REFUSED", SG$result[SG$case == "week_9"]), "PANSS 25 and week 9: refused with the reason")

## ---- the app in a headless Chrome ----------------------------------------------------------------
out <- file.path(DIR_APP, "screenshots"); dir.create(out, showWarnings = FALSE)
repos <- "https://cloud.r-project.org"
for (p in c("shiny", "processx", "chromote", "jsonlite"))
  if (!requireNamespace(p, quietly = TRUE)) { say("installing ", p); utils::install.packages(p, repos = repos) }
port <- 7791; url <- sprintf("http://127.0.0.1:%d", port)
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
app <- processx::process$new(rs, c("-e", sprintf("setwd('%s'); shiny::runApp('.', port = %d, launch.browser = FALSE)", DIR_APP, port)),
                             stdout = file.path(out, "app_stdout.txt"), stderr = file.path(out, "app_stderr.txt"), cleanup_tree = TRUE)
on.exit(try(app$kill_tree(), silent = TRUE), add = TRUE)
up <- FALSE
for (i in 1:240) { Sys.sleep(1); if (!app$is_alive()) break
  up <- tryCatch({ suppressWarnings(readLines(url, n = 1)); TRUE }, error = function(e) FALSE); if (up) break }
must(up, "the app started (see 04_app/screenshots/app_stderr.txt if not)")
say("app is up at ", url)

R40 <- utils::read.csv(file.path(DIR_VAL, "T_app_test_examples.csv"))
b <- chromote::ChromoteSession$new(width = 1500, height = 1100)
js <- function(code) b$Runtime$evaluate(code, awaitPromise = FALSE)$result$value
settle <- function(extra = 2) { Sys.sleep(1.5)
  for (i in 1:600) { busy <- js("document.documentElement.classList.contains('shiny-busy')"); if (isFALSE(busy)) break; Sys.sleep(1) }
  Sys.sleep(extra) }
shot <- function(name) { f <- file.path(out, paste0(name, ".png")); b$screenshot(f, selector = "html", scale = 1.25, show = FALSE); say("  saved ", basename(f)) }
tab <- function(v) js(sprintf("$('a[data-value=\"%s\"]').tab('show').trigger('click'); true", v))
pick <- function(prefix) js(sprintf(
  "var s=$('#example')[0].selectize; var k=Object.keys(s.options).filter(function(x){return x.indexOf('%s')===0;}); if(k.length){s.setValue(k[0]);} k.join('|')", prefix))
plot_type <- function(v) js(sprintf("$('input[name=\"TypePlot\"][value=\"%s\"]').prop('checked',true).trigger('change').click(); true", v))
obs <- function(n) js(sprintf("var sl=$('#obs').data('ionRangeSlider'); sl.update({from:%d}); Shiny.setInputValue('obs', %d); true", n, n))
riskline <- function() js("var e=document.getElementById('riskline'); e ? e.innerText : ''")

b$Page$navigate(url); b$Page$loadEventFired(wait_ = TRUE); settle(5)
say("examples in the app: ", js("Object.keys($('#example')[0].selectize.options).join(' | ')"))
chk <- list()
for (e in c("E1", "E2", "E3", "E4")) {
  say(e, " -> ", pick(e)); settle(); tab("Event-free Probabilities"); settle(3)
  txt <- riskline(); say("  app shows: ", txt)
  m <- regmatches(txt, regexec("given attendance up to week ([0-9.]+): ([0-9.]+)%", txt))[[1]]
  s <- as.numeric(m[2]); shown <- as.numeric(m[3]) / 100
  ref <- R40$week8_call[R40$Example == e & R40$Landmark == s]
  chk[[e]] <- data.frame(Example = e, Landmark = s, shown = shown, computed_by_40 = ref, diff = shown - ref)
  shot(paste0(e, "_A_event_free_probabilities"))
  tab("Plot"); plot_type("cumInc"); settle(4); shot(paste0(e, "_B_plot_cumulative_incidence"))
}
CK <- do.call(rbind, chk); utils::write.csv(CK, file.path(out, "app_display_check.csv"), row.names = FALSE)
must(nrow(CK) == 4 && all(is.finite(CK$diff)) && all(abs(CK$diff) <= 0.0006),
     "the risk the app displays equals the prediction of 40 (to the displayed 0.1%) for E1-E4")

## the walk-through for the paper's application figure, on E1
pick("E1"); settle(); tab("Plot"); plot_type("surv"); settle(4)
nmax <- js("$('#obs').data('ionRangeSlider').result.max"); say("E1 visits: ", nmax)
for (n in seq_len(nmax)) { obs(n); settle(3); shot(sprintf("W%d_E1_survival_%d_visits", n, n)) }
plot_type("longitudinal"); settle(4); shot("W8_E1_longitudinal")
js("$('#windowTime').val(2).trigger('change'); true"); plot_type("smFace"); settle(4); shot("W9_E1_smiley_window2")
js("$('#windowTime').val('').trigger('change'); true"); plot_type("surv"); settle(2)

## safeguards in the app: upload made-up patients
up_file <- function(f) { doc <- b$DOM$getDocument(); nid <- b$DOM$querySelector(doc$root$nodeId, "#patientFile")$nodeId
  b$DOM$setFileInputFiles(files = list(normalizePath(f, winslash = "/")), nodeId = nid); TRUE }
for (n in c("placebo", "haloperidol_20mg", "visit_week3")) {
  ok <- tryCatch(up_file(file.path(SYN, paste0(n, ".csv"))), error = function(e) { say("  upload failed: ", conditionMessage(e)); FALSE })
  if (ok) { settle(4); tab("Plot"); settle(4); shot(paste0("S_", n)) }
}
tab("Model performance"); settle(4); shot("C1_model_performance")
tab("Help"); settle(2); shot("C2_help")
b$close(); app$kill_tree()
say("app stopped")
save_session(); say("==== ", SCRIPT, " finished")
