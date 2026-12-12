## ===========================================================================
##  PANSS dynamic predictions using a joint model (JMbayes2)
##
##  Design reproduced from the dynamic-prediction Shiny app of the R package
##  JMbayes (Rizopoulos), re-implemented for a JMbayes2 model.
##
##  Split-sample re-analysis, Peuskens trial only: the model is the JMbayes2 fit
##  to the development half, and the prediction rule is the one validated in the
##  held-out half (R/31_validation.R): Tfit = last time, seed 2028, 4000 draws.
##  Run:  shiny::runApp("<this folder>")      (needs shiny and JMbayes2)
##  Needs app_bundle.rds in this folder (created by R/40_examples_app.R).
##  The bundle holds trial data under the SAMRC data-access agreement: never
##  upload it or this app anywhere public. Research tool; not for clinical decisions.
## ===========================================================================
library(shiny)
if (!requireNamespace("JMbayes2", quietly = TRUE))
  stop("The package JMbayes2 is required to make predictions: install.packages(\"JMbayes2\")")
suppressPackageStartupMessages(library(JMbayes2))   # attached: the fit needs value() and slope()

APP_DIR <- tryCatch(normalizePath(getwd()), error = function(e) ".")
source(file.path(APP_DIR, "app_functions.R"), local = FALSE)
options(shiny.maxRequestSize = 200 * 1024^2)         # a bundle can be tens of MB

## the bundle, preloaded when it is there
BUNDLE_FILE <- file.path(APP_DIR, "app_bundle.rds")
load_bundle <- function(path) dp_check_bundle(readRDS(path))
BUNDLE0 <- if (file.exists(BUNDLE_FILE)) tryCatch(load_bundle(BUNDLE_FILE), error = function(e) {
  message("Could not read app_bundle.rds: ", conditionMessage(e)); NULL }) else NULL

## ------------------------------------------------------------------ ui ----
ui <- fluidPage(
  tags$head(tags$style(HTML("
    .subtitle { color:#555; margin:-10px 0 15px 15px; }
    .dp-alert { background:#fdf2f2; border:1px solid #e0b4b4; color:#8a1f1f; padding:8px 12px; border-radius:4px; margin:6px 0; }
    .dp-note  { background:#f6f8fa; border:1px solid #d8dee4; color:#333; padding:6px 12px; border-radius:4px; margin:6px 0; }
    .dp-warn  { background:#fff8e5; border:1px solid #ecd9a0; color:#6b5200; padding:6px 12px; border-radius:4px; margin:6px 0; }
    .dp-extrap { background:#fff3cd; border:1px solid #ffe69c; color:#664d03; padding:8px 12px; border-radius:4px; margin:6px 0; }
    .shiny-output-error-validation { color:#8a1f1f; }
  "))),
  headerPanel("Dynamic Predictions using Joint Models"),
  p(class = "subtitle", "PANSS and dropout from clinical trial visits"),
  div(class = "dp-warn", style = "margin:0 15px 12px 15px;", DP_RESEARCH_NOTE),
  sidebarPanel(
    wellPanel(
      fileInput("RDfile", "Load the R Workspace with the fitted joint model", accept = c(".rds", ".RDS")),
      fileInput("patientFile", "Load subject data", accept = c(".csv", ".txt", "text/csv")),
      radioButtons("sep", "Separator", c(Comma = ",", Semicolon = ";", Tab = "\t"), ","),
      radioButtons("dec", "Decimal", c(Dot = ".", Comma = ","), "."),
      radioButtons("quote", "Quote", c(None = "", "Double Quote" = "\"", "Single Quote" = "'"), "\""),
      selectInput("example", "Or choose an example patient",
                  choices = if (!is.null(BUNDLE0)) names(BUNDLE0$examples) else character(0))
    ),
    wellPanel(
      selectInput("model", "Choose joint model:",
                  choices = if (!is.null(BUNDLE0)) BUNDLE0$meta$model_label else character(0)),
      sliderInput("obs", "Number of observations to use in prediction:", min = 1, max = 6, value = 6,
                  step = 1, ticks = FALSE, animate = TRUE),
      radioButtons("TypePlot", "Type of Plot",
                   c(Survival = "surv", "Cumulative Incidence" = "cumInc", "Smiley Faces" = "smFace",
                     Longitudinal = "longitudinal"), selected = "surv"),
      numericInput("windowTime", "Target window time:", NA),
      numericInput("time", "Target horizon time:", 8),
      numericInput("lasttime", "Last time point without event:", NA),
      checkboxInput("force_after", "User time after last data time", FALSE),
      numericInput("M", "Monte Carlo samples:", if (!is.null(BUNDLE0)) BUNDLE0$meta$n_samples else 4000),
      downloadButton("downloadData", "Download Event-free Probabilities"),
      downloadButton("downloadPlot", "Download Plot")
    )
  ),
  mainPanel(
    tabsetPanel(
      tabPanel("Data",
        br(), uiOutput("dataMessage"), tableOutput("patientTable"), br(),
        div(class = "dp-note",
            "The subject's data need the columns ", tags$b("week"), " (0 to 8), ", tags$b("PANSS"),
            " (total score, 30 to 210), ", tags$b("Hal"), " (1 if haloperidol, 0 if risperidone) and ", tags$b("Dose"),
            " (mg), one row per attended visit, weeks increasing. ",
            downloadLink("downloadTemplate", "Download the template"), ".")),
      tabPanel("Event-free Probabilities",
        br(), uiOutput("extrapNote"), uiOutput("riskText"), uiOutput("noteEvent"), tableOutput("survTable"), uiOutput("gridNote")),
      tabPanel("Plot",
        br(), uiOutput("extrapNote2"), uiOutput("plotMessages"), plotOutput("plot", height = "520px")),
      tabPanel("Model performance",
        br(), uiOutput("perfNote"), tableOutput("perfTable"), plotOutput("perfPlot", height = "380px")),
      tabPanel("Help", br(), uiOutput("help"))
    )
  )
)

## --------------------------------------------------------------- server ---
server <- function(input, output, session) {

  ## ---- the bundle (preloaded; an uploaded .rds replaces it) --------------
  bundle <- reactiveVal(BUNDLE0)
  bundle_err <- reactiveVal(NULL)
  model_swapped <- reactiveVal(FALSE)
  observeEvent(input$RDfile, {
    b <- tryCatch(load_bundle(input$RDfile$datapath), error = function(e) { bundle_err(conditionMessage(e)); NULL })
    if (!is.null(b)) {
      bundle_err(NULL); bundle(b); model_swapped(TRUE)
      updateSelectInput(session, "example", choices = names(b$examples))
      updateSelectInput(session, "model", choices = b$meta$model_label)
    }
  })

  ## ---- the subject: an uploaded file, or an example (whichever came last) -
  src <- reactiveValues(kind = "example")
  observeEvent(input$patientFile, src$kind <- "file")
  observeEvent(input$example, src$kind <- "example", ignoreInit = TRUE)
  observeEvent(bundle(), src$kind <- if (is.null(input$patientFile)) "example" else src$kind, ignoreInit = TRUE)

  patient <- reactive({
    if (src$kind == "file" && !is.null(input$patientFile)) {
      d <- tryCatch(dp_read_csv(input$patientFile$datapath, input$sep, input$dec, input$quote),
                    error = function(e) NULL)
      if (is.null(d)) return(list(data = NULL, error = "The file could not be read as a table. Check the Separator, Decimal and Quote settings."))
      dp_validate_patient(d)
    } else {
      b <- bundle()
      if (is.null(b)) return(list(data = NULL, error = "No fitted model is loaded. Put app_bundle.rds in the app folder, or load it with the first file box."))
      ex <- b$examples[[input$example]]
      if (is.null(ex)) return(list(data = NULL, error = "Choose an example patient or load subject data."))
      dp_validate_patient(ex)
    }
  })
  observeEvent(patient(), {
    p <- patient()$data; n <- if (is.null(p)) 1L else nrow(p)
    v <- if (is.null(p)) 1L else max(1L, sum(p$week < DP_HORIZON))   # a visit at week 8 leaves nothing to predict
    updateSliderInput(session, "obs", min = 1, max = n, value = v)
  })

  ## debounced numeric inputs: no recompute on every key stroke
  M_d      <- debounce(reactive(input$M), 700)
  time_d   <- debounce(reactive(input$time), 700)
  window_d <- debounce(reactive(input$windowTime), 700)
  last_d   <- debounce(reactive(input$lasttime), 700)

  ## ---- the settings: rows used, last time, grid ---------------------------
  setup <- reactive({
    p <- patient(); validate(need(is.null(p$error), p$error))
    validate(need(!dp_is_placebo(p$data$Hal, p$data$Dose), FALSE))   # the reason is shown once, in the warning box
    b <- bundle(); validate(need(!is.null(b), "No fitted model is loaded."))
    obs <- input$obs; validate(need(!is.null(obs), "Choose the number of observations."))
    M <- M_d(); validate(need(is.numeric(M) && !is.na(M) && M >= 20 && M <= 4500, "Monte Carlo samples must be a number between 20 and 4500 (the number of stored posterior draws)."))
    lt <- last_d(); validate(need(is.na(lt) || lt >= 0, "'Last time point without event' must be 0 or larger."))
    st <- tryCatch({
      pr <- dp_prepare(p$data, obs, lt, input$force_after)
      gr <- dp_grid(pr$last, time_d(), window_d())
      c(pr, list(grid = gr, M = as.integer(M)))
    }, error = function(e) conditionMessage(e))
    validate(need(is.list(st), st))
    st
  })

  ## ---- cached predictions (one per reactive; switching tabs or plot type does not recompute)
  pred_event <- reactive({
    s <- setup(); b <- bundle()
    r <- tryCatch(dp_predict_event(b$fit, s$nd, s$last, s$grid$times, M = s$M, meta = b$meta), error = function(e) e)
    validate(need(!inherits(r, "error"), paste("Prediction failed:", if (inherits(r, "error")) conditionMessage(r) else "")))
    r
  })
  ## the reported numbers: single-time calls (times = horizon; times = window end), the validated rule
  pred_point <- reactive({
    s <- setup(); b <- bundle()
    tt <- unique(c(s$grid$H, if (!is.na(s$grid$target)) s$grid$target))
    r <- tryCatch(lapply(tt, function(t) dp_risk_at(b$fit, s$nd, s$last, t, M = s$M, meta = b$meta)), error = function(e) e)
    validate(need(!inherits(r, "error"), paste("Prediction failed:", if (inherits(r, "error")) conditionMessage(r) else "")))
    setNames(r, sprintf("%.6f", tt))
  })
  point_at <- function(t) pred_point()[[sprintf("%.6f", t)]]
  pred_long <- reactive({
    s <- setup(); b <- bundle()
    dp_predict_long(b$fit, s$nd, s$last, M = min(s$M, 1000L), meta = b$meta)
  })

  ## ---- risk helper ---------------------------------------------------------
  risk_at <- function(ev, t) {
    i <- which.min(abs(ev$time - t)); c(mean = ev$cif[i], low = ev$cif_low[i], upp = ev$cif_upp[i])
  }
  pct <- function(x) sprintf("%.1f%%", 100 * x)

  ## ---- messages ----------------------------------------------------------
  output$dataMessage <- renderUI({
    e <- bundle_err(); p <- patient()
    tagList(if (!is.null(e)) div(class = "dp-alert", "Could not load the model file: ", e),
            div(class = "dp-note", if (src$kind == "file" && !is.null(input$patientFile))
              paste0("Showing the uploaded file ", input$patientFile$name, " (the example selector is not used).")
              else paste0("Showing the example patient: ", input$example, ".")),
            if (!is.null(p$error)) div(class = "dp-alert", p$error))
  })
  output$patientTable <- renderTable({
    p <- patient(); validate(need(is.null(p$error), "")); p$data
  }, digits = 2, na = "")

  output$riskText <- renderUI({
    s <- setup(); pt <- point_at(s$grid$H); r <- c(mean = pt$cif, low = pt$cif_low, upp = pt$cif_upp)
    tagList(
      if (!is.null(s$grid$warn)) div(class = "dp-warn", s$grid$warn),
      p(id = "riskline", sprintf("Risk of dropping out by week %s, given attendance up to week %s: %s (95%% interval %s to %s)",
                signif(s$grid$H, 4), signif(s$last, 4), pct(r["mean"]), pct(r["low"]), pct(r["upp"]))),
      if (s$M != b_n()) div(class = "dp-note", sprintf("Monte Carlo samples = %d; the validated rule uses %d (seed %d).", s$M, b_n(), bundle()$meta$seed)))
  })
  b_n <- function() { b <- bundle(); if (is.null(b)) 4000L else as.integer(b$meta$n_samples) }
  extrap_ui <- function() {
    p <- patient(); validate(need(is.null(p$error), ""))
    lt <- tryCatch(setup()$last, error = function(e) NA)
    wk <- tryCatch(setup()$nd$week, error = function(e) NULL)
    n <- c(if (isTRUE(model_swapped())) "A different model file was loaded with the first file box. Its predictions were not validated.",
           dp_extrapolation_note(p$data$Hal[1], p$data$Dose[1], lt, wk))
    if (!is.null(n)) tags$div(class = "alert alert-warning dp-extrap", role = "alert", lapply(n, tags$p, style = "margin:0 0 4px 0;"))
  }
  output$extrapNote  <- renderUI(extrap_ui())
  output$extrapNote2 <- renderUI(extrap_ui())
  output$noteEvent <- renderUI({ s <- setup(); if (!is.null(s$note)) div(class = "dp-note", s$note) })

  ## the table: first row at the last time, at most 10 evenly spaced rows
  ## the grid rows, with every time that has a single-time prediction (horizon, window end)
  ## taken from that prediction instead; the source column says which is which
  with_points <- function(ev) {
    ev$source <- "grid (curve)"
    for (pt in pred_point()) {
      i <- which(abs(ev$time - pt$time) < 1e-6)
      row <- data.frame(time = pt$time, cif = pt$cif, cif_low = pt$cif_low, cif_upp = pt$cif_upp,
                        surv = 1 - pt$cif, surv_low = 1 - pt$cif_upp, surv_upp = 1 - pt$cif_low, source = "single-time (validated rule)")
      if (length(i)) ev[i, ] <- row else ev <- rbind(ev, row)
    }
    ev[order(ev$time), ]
  }
  surv_table <- reactive({
    ev <- with_points(pred_event()); keep <- ev$source != "grid (curve)"
    idx <- sort(unique(c(round(seq(1, nrow(ev), length.out = min(10, nrow(ev)))), which(keep))))
    e <- ev[idx, ]
    data.frame(time = e$time, Surv = e$surv, `95% low` = e$surv_low, `95% upp` = e$surv_upp, source = e$source, check.names = FALSE)
  })
  output$survTable <- renderTable(surv_table(), digits = 4)
  output$gridNote <- renderUI(div(class = "dp-note",
    "Rows marked 'grid (curve)' and the curve come from one prediction on a time grid. The risk reported above, the rows marked ",
    "'single-time (validated rule)' and the red point in the plot come from a prediction at that time alone, which is the rule ",
    "that was validated; the two can differ slightly (JMbayes2's value at a time depends a little on the other times requested in the same call)."))

  output$plotMessages <- renderUI({
    s <- setup()
    tagList(if (!is.null(s$grid$warn)) div(class = "dp-warn", s$grid$warn),
            if (!is.null(s$note)) div(class = "dp-note", s$note))
  })

  ## ---- the plot: one function, used for the screen and the download -------
  draw_plot <- function() {
    s <- setup(); type <- input$TypePlot
    obs <- s$nd[, c("week", "PANSS")]
    if (type == "smFace") {
      w <- window_d(); validate(need(!is.na(w) && w > 0, "Smiley faces need a 'Target window time' (weeks after the last time)."))
      pt <- point_at(s$grid$target)
      dp_plot_smiley(pt$cif, sprintf("risk of dropping out in (week %s, week %s]", signif(s$last, 4), signif(s$grid$target, 4)))
    } else if (type == "longitudinal") {
      pl <- pred_long()
      par(mar = c(5, 4.5, 3, 1))
      dp_plot_longitudinal(obs, pl$traj, s$last, long_note = pl$note)
    } else {
      ev <- pred_event(); pl <- pred_long()
      tg <- if (is.na(s$grid$target)) s$grid$H else s$grid$target
      par(mar = c(5, 4.5, 3, 4.5))
      dp_plot_dynamic(obs, pl$traj, ev, s$last, type = type, target = tg,
                      main = sprintf("Prediction from week %s", signif(s$last, 4)), long_note = pl$note,
                      point = point_at(s$grid$H))
    }
  }
  output$plot <- renderPlot(draw_plot(), res = 96)

  ## ---- downloads ------------------------------------------------------------
  output$downloadData <- downloadHandler(
    filename = function() "event_free_probabilities.csv",
    content = function(file) utils::write.csv(with_points(pred_event()), file, row.names = FALSE))
  output$downloadPlot <- downloadHandler(
    filename = function() "dynamic_prediction_plot.png",
    content = function(file) { grDevices::png(file, width = 1800, height = 1200, res = 200)
                               on.exit(grDevices::dev.off()); draw_plot() })
  output$downloadTemplate <- downloadHandler(
    filename = function() "subject_template.csv",
    content = function(file) {
      b <- bundle(); tp <- if (!is.null(b)) b$template else data.frame(week = c(0, 1, 2), PANSS = c(90, 86, 84), Hal = 0, Dose = 8)
      utils::write.csv(tp, file, row.names = FALSE) })

  ## ---- model performance ------------------------------------------------------
  output$perfNote <- renderUI({
    tagList(div(class = "dp-note", tags$ul(
      tags$li("The model was fitted to a random half of the Peuskens trial (development half, 681 patients)."),
      tags$li("Validation: the other half (681 patients), not used for fitting. Apparent: the development half itself, which is optimistic."),
      tags$li("Discrimination in the validation half is weak: about chance at baseline and below 0.60 at later visits, with wide intervals. Calibration-in-the-large is close to 0, but the calibration slopes are below 1 (predictions too spread out)."),
      tags$li("There was no placebo arm, so the application gives no prediction for placebo.")),
      "AUC: discrimination between patients who drop out by week 8 and those who do not (0.5 = chance). ",
      "CITL: calibration-in-the-large (0 = right on average). Cal_slope: calibration slope (1 = right spread). IPA: index of prediction accuracy (higher is better)."))
  })
  output$perfTable <- renderTable({
    b <- bundle(); validate(need(!is.null(b), "No model loaded."))
    x <- b$performance
    for (v in intersect(c("Landmark", "n", "events"), names(x))) x[[v]] <- sprintf("%d", as.integer(round(x[[v]])))
    for (v in intersect(c("observed", "mean_predicted"), names(x))) x[[v]] <- sprintf("%.3f", x[[v]])
    for (v in intersect(c("AUC", "AUC_low", "AUC_high", "CITL", "Cal_slope", "IPA"), names(x))) x[[v]] <- ifelse(is.na(x[[v]]), "", sprintf("%.3f", x[[v]]))
    x
  }, na = "", digits = 2)
  output$perfPlot <- renderPlot({
    b <- bundle(); validate(need(!is.null(b), "")); dp_plot_auc(b$performance)
  }, res = 96)

  ## ---- help -----------------------------------------------------------------
  output$help <- renderUI({
    b <- bundle(); m <- if (is.null(b)) NULL else b$meta
    HTML(paste0('
<h4>Dynamic Predictions in a Nutshell</h4>
<p>A joint model describes two things together: how a patient\'s PANSS total score changes over the weeks, and how likely the patient is to miss a scheduled visit (dropout). The two are linked: the current PANSS level and its current rate of change both affect the dropout hazard. Because the model uses the patient\'s own PANSS history, the prediction of dropout is <em>dynamic</em>: it is updated each time a new visit is observed.</p>
<h4>How this App Works</h4>
<p><b>Step I.</b> Provide the model and the patient. The fitted model is loaded automatically from <code>app_bundle.rds</code> (or load another bundle with the first box). Choose one of the example patients (validation-half patients chosen by fixed rules), or load your own CSV with the columns week, PANSS, Hal and Dose (see the template in the Data tab).</p>
<p><b>Step II.</b> Choose how many of the patient\'s observations to use (the slider; press the play button to watch the prediction update visit by visit), the type of plot and the target time. The prediction answers: <i>given that the patient attended every visit up to the last time, what is the probability of still attending later?</i></p>
<ul>
<li><b>Number of observations:</b> the first <i>k</i> rows (in week order) are used. The last data time is the largest week among them.</li>
<li><b>Last time point without event:</b> by default the last data time. A smaller value uses only the visits up to it; a larger value is allowed only when "User time after last data time" is ticked.</li>
<li><b>Target horizon time:</b> the week up to which the risk is reported (default 8, the end of follow-up; later times are not available). <b>Target window time:</b> a window after the last time; the red dashed line marks the end of the window (or the horizon). The Smiley Faces plot needs a window.</li>
<li><b>Monte Carlo samples:</b> posterior draws for each prediction. The validated rule uses 4000 with seed 2028; fewer samples are faster but noisier.</li>
<li><b>Validated use:</b> the risk of dropout by week 8 from weeks 0, 1, 2, 4 or 6, with every scheduled visit (weeks 0, 1, 2, 4, 6) up to then attended. Other settings are allowed, but they were not validated.</li>
<li><b>Plot types:</b> Survival = probability of still attending; Cumulative Incidence = 1 minus that; Smiley Faces = 100 faces, with the red ones the expected number of 100 similar patients who would miss a visit in the window; Longitudinal = the fitted PANSS trajectory.</li>
</ul>
<h4>The model</h4>
<p>',
if (is.null(m)) "" else paste0(
'JMbayes2 joint model fitted to the development half of the Peuskens trial (', m$n_dev, ' patients, ', m$events_dev, ' dropouts): PANSS follows a natural cubic spline in week (interior knots at ', paste(m$knots, collapse = " and "),
', boundary knots at ', paste(m$boundary_knots, collapse = " and "), ') with correlated random effects on the intercept and the three spline terms, and the covariates haloperidol (Hal) and Dose. The dropout hazard depends on Hal, Dose and the current value and current slope of PANSS, with a piecewise-constant baseline hazard (weeks 0-1, 1-2, 2-4, 4-6, 6-8). Dropout is known only to lie between the last attended and the first missed visit; ', m$evtime_rule, '. Predictions: ', m$n_samples, ' Monte Carlo draws, seed ', m$seed, '. JMbayes2 version ', m$jmbayes2_version, '. Bundle created ', format(m$created), '.'),
'</p>
<p><b>Credit.</b> Design reproduced from the dynamic-prediction Shiny app of the R package JMbayes (Rizopoulos), re-implemented for a JMbayes2 model.</p>
<h4>References</h4>
<ul>
<li>Rizopoulos D (2011). Dynamic predictions and prospective accuracy in joint models for longitudinal and time-to-event data. <i>Biometrics</i> 67: 819-829.</li>
<li>Rizopoulos D (2016). The R package JMbayes for fitting joint models for longitudinal and time-to-event data using MCMC. <i>Journal of Statistical Software</i> 72(7): 1-46.</li>
<li>Rizopoulos D, Papageorgiou G, Miranda Afonso P. JMbayes2: Extended Joint Models for Longitudinal and Time-to-Event Data. R package.</li>
</ul>
<p><b>Disclaimer.</b> ', DP_RESEARCH_NOTE, '</p>'))
  })
}

shinyApp(ui, server)
