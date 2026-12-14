## Dropout risk from PANSS and CGI-Severity (research tool). Run: shiny::runApp("05_app")
library(shiny)
source("app_functions.R")   # into the global environment: the bundled models refer to these functions there
B <- readRDS("app_bundle.rds")
NOTE <- paste("Research tool, not a clinical decision aid. Fitted to one trial (Peuskens: risperidone or haloperidol, 8 weeks)",
              "and validated in two others (Marder active arms, Remvig). Discrimination is modest: see the 'Model performance' tab.")
to_text <- function(h) paste(c("week,PANSS,CGI", sprintf("%g,%g,%s", h$week, h$PANSS, ifelse(is.na(h$CGI), "", h$CGI))), collapse = "\n")
ui <- fluidPage(
  titlePanel("Risk of leaving a schizophrenia trial before week 8, from PANSS and CGI"),
  div(style = "background:#fff4d6;border:1px solid #e0c36a;padding:8px;margin-bottom:10px;", NOTE),
  sidebarLayout(
    sidebarPanel(
      selectInput("ex", "Example patient (validation trial)", c("(my own patient)", names(B$examples)), selected = names(B$examples)[1]),
      textAreaInput("tab", "Visits so far (one line per visit: week, PANSS total, CGI-Severity)", rows = 8,
                    value = to_text(B$examples[[1]])),
      uiOutput("lmUI"),
      helpText("Scheduled visits: weeks 0, 1, 2, 4, 6. The risk is the probability of leaving before week 8, given attendance at the chosen visit.")
    ),
    mainPanel(tabsetPanel(
      tabPanel("Risk", br(), uiOutput("msg"), tableOutput("risk"), plotOutput("plot", height = "430px")),
      tabPanel("Model performance", br(), p("Validation in Marder (active arms) and Remvig, pooled: AUC, calibration-in-the-large (CITL), calibration slope and index of prediction accuracy (IPA)."),
               tableOutput("perf")),
      tabPanel("About", br(), p(B$note), p(paste("Models: L3 = landmark logistic model (last PANSS, its change since the previous visit,",
        "last CGI and its change); JS = joint model of PANSS and CGI (", B$js_model, "); E = their average.",
        "Recalibrated risks use the recalibration estimated in Peuskens by cross-validation.")), p(paste("Bundle created", B$created)))
    ))))
server <- function(input, output, session) {
  observeEvent(input$ex, if (input$ex != "(my own patient)") updateTextAreaInput(session, "tab", value = to_text(B$examples[[input$ex]])))
  hist <- reactive({ x <- try(utils::read.csv(text = input$tab), silent = TRUE)
    if (inherits(x, "try-error") || !nrow(x)) return(list(err = "The visit table could not be read.")); names(x) <- c("week", "PANSS", "CGI")[seq_len(ncol(x))]
    e <- check_history(x); if (!is.null(e)) list(err = e) else list(h = x[order(x$week), ]) })
  output$lmUI <- renderUI({ h <- hist()$h; if (is.null(h)) return(NULL); w <- h$week[h$week %in% LANDMARKS]
    selectInput("lm", "Predict at visit (week)", w, selected = max(w)) })
  res <- reactive({ h <- hist()$h; req(h, input$lm); s <- as.numeric(input$lm)
    list(r = app_predict(B, h, s), path = app_path(B, h, s), h = h, s = s) })
  output$msg <- renderUI({ e <- hist()$err; if (!is.null(e)) div(style = "color:#b00020;", e) })
  output$risk <- renderTable({ r <- res()$r
    data.frame(Model = c("Landmark model (L3)", paste0("Joint model, PANSS + CGI (", B$js_model, ")"), "Average of the two (E)"),
               `Risk of leaving by week 8` = sprintf("%.1f%%", 100 * r$risk), `Recalibrated` = sprintf("%.1f%%", 100 * r$risk_recalibrated), check.names = FALSE) })
  output$plot <- renderPlot({ x <- res(); h <- x$h; par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))
    plot(h$week, h$PANSS, type = "b", pch = 19, xlim = c(0, 8), ylim = c(30, 170), xlab = "Week", ylab = "PANSS (filled) and CGI x 20 (open)", main = "Scores so far")
    points(h$week, 20 * h$CGI, type = "b", pch = 1, lty = 2); abline(v = x$s, lty = 3)
    plot(x$path$t, x$path$risk, type = "l", lwd = 2, col = "#2ca02c", xlim = c(x$s, 8), ylim = c(0, max(0.6, x$path$risk)),
         xlab = "Week", ylab = "Probability of having left", main = paste("From week", x$s, "(joint model)")) })
  output$perf <- renderTable({ p <- B$perf; p <- p[p$Model %in% c("L3", "JS", "E"), ]
    data.frame(Model = p$Model, Predictions = p$Predictions, Week = p$Landmark, Patients = p$n, `Left by week 8` = p$events,
               AUC = sprintf("%.2f (%.2f to %.2f)", p$AUC, p$AUC_low, p$AUC_high), CITL = sprintf("%.2f", p$CITL),
               `Calibration slope` = sprintf("%.2f", p$slope), IPA = sprintf("%.3f", p$IPA), check.names = FALSE) })
}
shinyApp(ui, server)
