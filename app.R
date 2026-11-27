library(shiny)
source("functions.R", local = TRUE)

title <- "Residue Explorer - ThinTin Toy Traders"
ink <- "#194C49"
cream <- "#FFF8EE"

read_residue <- function(path) {
  data <- read.csv(path, colClasses = "character", check.names = FALSE,
                   na.strings = "", strip.white = TRUE, fill = FALSE,
                   fileEncoding = "UTF-8-BOM", row.names = NULL)
  if (ncol(data) < 2 || !nrow(data) ||
      any(!nzchar(trimws(names(data)))) || anyDuplicated(names(data))) {
    stop("Use a dated CSV with at least one product and unique column names.")
  }
  date <- trimws(data[[1]])
  parsed <- as.Date(date, format = "%Y-%m-%d")
  if (anyNA(parsed) || any(!grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", date))) {
    stop("Enter a valid YYYY-MM-DD date in the first column of every record.")
  }
  products <- lapply(data[-1], function(column) {
    column <- trimws(column)
    column[!nzchar(column)] <- NA_character_
    values <- suppressWarnings(as.numeric(column))
    invalid <- !is.na(column) & (!is.finite(values) | values < 0 | values != floor(values))
    if (any(invalid)) stop("Use non-negative whole numbers or blank product cells.")
    values
  })
  list(date = parsed, products = products)
}

panel <- function(heading, ..., id = NULL) {
  tags$section(class = "panel-card", id = id, tags$h2(heading), ...)
}


ui <- fluidPage(
  title = title, lang = "en",
  tags$head(tags$link(rel = "stylesheet", href = "style.css")),
  tags$a(class = "skip-link", href = "#results", "Skip to results"),
  tags$header(class = "brand", tags$p("ThinTin Toy Traders"), tags$h1("Residue Explorer")),
  tags$main(class = "workspace",
            tags$aside(class = "settings", tags$h2("Analysis settings"),
                       fileInput("file", "Upload residue CSV", accept = ".csv", buttonLabel = "Browse",
                                 placeholder = "Choose a CSV file"),
                       tags$p("First column: date (YYYY-MM-DD). Each remaining column: one product."),
                       uiOutput("file_status"),
                       uiOutput("scope"),
                       tags$fieldset(tags$legend("Investigation limits"),
                                     numericInput("single", "Single result above (µg/part)", 140, min = 0),
                                     numericInput("run", "Consecutive results above (µg/part)", 70, min = 0),
                                     numericInput("length", "Minimum consecutive results", 3, min = 1, step = 1)
                       )
            ),
            tags$div(id = "results", tabindex = "-1",
                     panel("Results over time",
                           tags$p("Select a point or choose a CSV record below. Row numbers count the header as row 1."),
                           tags$p("The dashed line is the single-result limit. The dotted line is the consecutive-results limit."),
                           plotOutput("timeline", height = "360px", click = clickOpts("point")),
                           downloadButton("save_timeline", "Download time plot (PNG)"),
                           selectInput("record", "Select a CSV record", choices = c("Choose a record" = ""),
                                       selectize = FALSE),
                           tags$div(role = "region", `aria-label` = "Selected CSV record",
                                    `aria-live` = "polite", tableOutput("selected")),
                           uiOutput("review"),
                           tags$div(role = "status", textOutput("review_status")),
                           tags$details(tags$summary("View all results as a table"), tableOutput("all_results"))
                     ),
                     panel("Positive residue and zero counts",
                           tags$div(role = "status", textOutput("counts")),
                           tags$p(textOutput("ad", inline = TRUE)),
                           tags$p("The Anderson–Darling test checks normality for retained positive values."),
                           plotOutput("density", height = "340px"),
                           downloadButton("save_density", "Download density plot (PNG)")
                     )
            )
  )
)

server <- function(input, output, session) {
  upload <- reactive({
    req(input$file)
    tryCatch(list(data = read_residue(input$file$datapath)),
             error = function(e) list(error = conditionMessage(e)))
  })
  output$file_status <- renderUI({
    if (is.null(input$file)) return(NULL)
    result <- upload()
    if (!is.null(result$error)) return(tags$p(role = "alert", result$error))
    tags$p(role = "status", sprintf("%d records uploaded.", length(result$data$date)))
  })
  output$scope <- renderUI({
    data <- upload()$data
    req(data)
    bounds <- range(data$date)
    dates <- dateRangeInput("dates", "Reporting date range", start = bounds[1], end = bounds[2],
                            min = bounds[1], max = bounds[2], format = "yyyy-mm-dd",
                            separator = "to", startview = "month")
    date_fields <- dates$children[[2]]
    for (field in c("start", "end")) {
      index <- if (field == "start") 1 else 3
      date_fields$children[[index]]$attribs[["aria-labelledby"]] <- NULL
      date_fields$children[[index]]$attribs[["aria-label"]] <-
        paste("Reporting", field, "date (YYYY-MM-DD)")
    }
    dates$children[[2]] <- date_fields
    tagList(selectInput("product", "Product", names(data$products), selectize = FALSE), dates)
  })
  
  excluded <- reactiveVal(list())
  review_message <- reactiveVal("")
  observeEvent(input$file, {
    excluded(list())
    review_message("")
  }, priority = 100)
  output$review_status <- renderText(review_message())
  
  checks <- reactive({
    settings <- c(input$single, input$run, input$length)
    validate(need(length(settings) == 3 && all(is.finite(settings)) &&
                    all(settings >= 0) && settings[3] >= 1 &&
                    settings[3] == floor(settings[3]),
                  "Enter non-negative limits and a positive whole-number run length."))
    settings
  })
  
  records <- reactive({
    validate(need(input$file, "Upload a residue CSV to start."))
    data <- upload()$data
    validate(need(data, "Upload a valid residue CSV to continue."))
    validate(need(length(input$product) == 1 && input$product %in% names(data$products), "Choose a product."),
             need(length(input$dates) == 2 && !anyNA(input$dates) &&
                    input$dates[1] <= input$dates[2], "Choose a valid reporting date range."))
    values <- data$products[[input$product]]
    measured <- which(!is.na(values) & data$date >= input$dates[1] & data$date <= input$dates[2])
    measured <- measured[order(data$date[measured], measured)]
    result <- data.frame(Date = data$date[measured], Row = measured + 1L,
                         Residue = values[measured])
    settings <- checks()
    result$Flagged <- flag_points(result$Residue, settings[2], settings[3], settings[1])
    result$Excluded <- result$Row %in% excluded()[[input$product]]
    result
  })
  
  describe <- function(data) {
    data.frame(Date = format(data$Date, "%Y-%m-%d"), "CSV row" = data$Row, "Residue (µg/part)" = data$Residue,
               Investigation = ifelse(data$Flagged, "Flagged", "Within rules"),
               Decision = ifelse(data$Excluded, "Excluded", "Kept"), check.names = FALSE)
  }
  
  observe({
    data <- records()
    current <- isolate(input$record)
    if (!length(current) || !current %in% data$Row) current <- ""
    labels <- sprintf("%s | row %d | %g µg/part%s%s", data$Date, data$Row, data$Residue,
                      ifelse(data$Flagged, " | flagged", ""),
                      ifelse(data$Excluded, " | excluded", ""))
    updateSelectInput(session, "record",
                      choices = c("Choose a record" = "", setNames(data$Row, labels)),
                      selected = current)
  })
  observeEvent(input$point, {
    data <- records()
    data$Day <- as.numeric(data$Date)
    hit <- nearPoints(data, input$point, xvar = "Day", yvar = "Residue",
                      threshold = 12, maxpoints = 1)
    if (nrow(hit)) updateSelectInput(session, "record", selected = as.character(hit$Row[1]))
  })
  selected <- reactive({
    data <- records()
    data[data$Row %in% input$record, , drop = FALSE]
  })
  output$selected <- renderTable({
    data <- selected()
    req(nrow(data))
    describe(data)
  }, digits = 0)
  output$all_results <- renderTable(describe(records()), digits = 0)
  output$review <- renderUI({
    data <- selected()
    if (nrow(data) && (data$Flagged || data$Excluded)) {
      actionButton("change_decision", if (data$Excluded) "Restore result" else "Exclude result")
    }
  })
  observeEvent(input$change_decision, {
    data <- selected()
    req(nrow(data) == 1, data$Flagged || data$Excluded)
    decisions <- excluded()
    rows <- decisions[[input$product]]
    decisions[[input$product]] <- if (data$Excluded) setdiff(rows, data$Row) else union(rows, data$Row)
    excluded(decisions)
    review_message(sprintf("CSV row %d %s.", data$Row,
                           if (data$Excluded) "restored" else "excluded from the summary"))
  }, ignoreInit = TRUE)
  
  draw_time <- function(data, product, limits, dates) {
    par(bg = cream, fg = ink, col.axis = ink, col.lab = ink, col.main = ink,
        mar = c(5, 5, 4, 1), family = "sans")
    x <- as.numeric(data$Date)
    span <- as.numeric(dates)
    if (diff(span) == 0) span <- span + c(-1, 1)
    upper <- max(c(1, data$Residue, limits[1:2]))
    plot(x, data$Residue, type = "n", xaxt = "n", xlim = span, ylim = c(0, upper),
         xlab = "Production date", ylab = "Residue (µg/part)", main = product)
    ticks <- unique(round(seq(span[1], span[2], length.out = 4)))
    axis(1, at = ticks, labels = format(as.Date(ticks, origin = "1970-01-01"), "%d %b"))
    abline(h = limits[2], col = ink, lty = 3)
    abline(h = limits[1], col = ink, lty = 2)
    lines(x, data$Residue, col = ink)
    shape <- ifelse(data$Excluded, 4, ifelse(data$Flagged, 17, 16))
    colour <- ifelse(data$Excluded, ink, ifelse(data$Flagged, "#A31D38", "#237348"))
    points(x, data$Residue, pch = shape, col = colour, cex = 1.25, lwd = 2)
    legend("top", legend = c("Within rules", "Flagged", "Excluded"),
           pch = c(16, 17, 4), col = c("#237348", "#A31D38", ink),
           text.col = ink, bg = cream, box.col = ink, cex = .84, horiz = TRUE)
  }
  ready_time <- reactive({
    data <- records()
    validate(need(nrow(data) > 0, "No production results in this date range."))
    data
  })
  output$timeline <- renderPlot(
    draw_time(ready_time(), input$product, checks(), input$dates),
    alt = "Residue over time. Circles are within limits, triangles are flagged and crosses are excluded. Exact values are in the results table."
  )
  
  positive <- reactive({
    data <- records()
    data$Residue[!data$Excluded & data$Residue > 0]
  })
  output$counts <- renderText({
    data <- records()
    sprintf("Zero residue: %d | Positive: %d | Excluded: %d",
            sum(!data$Excluded & data$Residue == 0), length(positive()), sum(data$Excluded))
  })
  output$ad <- renderText({
    values <- positive()
    if (length(values) < 8) return("Anderson–Darling p-value unavailable. At least eight positive results are required.")
    if (length(unique(values)) < 2) return("Anderson–Darling p-value unavailable. Positive results have zero variation.")
    p <- ad_pvalue(values)
    paste("Anderson–Darling p-value", format.pval(p, digits = 4, eps = 1e-16))
  })
  density_estimate <- reactive({
    values <- positive()
    validate(need(length(values) >= 2, "At least two positive results are needed for a density plot."))
    density(values)
  })
  draw_density <- function(estimate, product) {
    par(bg = cream, fg = ink, col.axis = ink, col.lab = ink, col.main = ink,
        mar = c(5, 5, 4, 1), family = "sans")
    plot(estimate, main = paste(product, "positive residue"), col = ink, lwd = 2,
         xlab = "Residue (µg/part)", ylab = "Density", xlim = c(0, max(estimate$x)))
  }
  output$density <- renderPlot(draw_density(density_estimate(), input$product),
                               alt = "Kernel density estimate of retained positive residue values.")
  png_report <- function(file, draw) {
    grDevices::png(file, width = 1800, height = 1050, res = 180)
    on.exit(grDevices::dev.off())
    draw()
  }
  output$save_timeline <- downloadHandler(
    filename = function() "residue-over-time.png",
    content = function(file) {
      data <- ready_time()
      png_report(file, function() draw_time(data, input$product, checks(), input$dates))
    }
  )
  output$save_density <- downloadHandler(
    filename = function() "positive-residue-density.png",
    content = function(file) {
      estimate <- density_estimate()
      png_report(file, function() draw_density(estimate, input$product))
    }
  )
}

shinyApp(ui, server)
















