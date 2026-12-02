# A local, synthetic-ready embedding browser. Run from repository root with:
# shiny::runApp(source('R/shiny_app.R')$value)
# Input CSV columns: x, y, group. Optional values can be precomputed upstream.
library(shiny)
library(ggplot2)
ui <- fluidPage(titlePanel('Single-cell embedding explorer'),
  sidebarLayout(sidebarPanel(fileInput('file', 'Embedding CSV', accept = '.csv'),
                             uiOutput('groups'), downloadButton('download', 'Export selection')),
                mainPanel(plotOutput('embedding', height = 550), tableOutput('summary'))))
server <- function(input, output, session) {
  dat <- reactive({
    if (is.null(input$file)) {
      set.seed(42)
      return(data.frame(x = rnorm(300), y = rnorm(300), group = rep(c('A','B','C'), each = 100)))
    }
    x <- read.csv(input$file$datapath, stringsAsFactors = FALSE)
    validate(need(all(c('x','y','group') %in% names(x)), 'Requires x, y, group columns'))
    validate(need(is.numeric(x$x) && is.numeric(x$y) && all(is.finite(x$x)) && all(is.finite(x$y)), 'Coordinates must be numeric and finite'))
    x[complete.cases(x[, c('x','y','group')]), c('x','y','group'), drop = FALSE]
  })
  output$groups <- renderUI({ choices <- sort(unique(dat()$group)); checkboxGroupInput('selected','Groups', choices, selected = choices) })
  selected <- reactive({ req(input$selected); dat()[dat()$group %in% input$selected, , drop = FALSE] })
  output$embedding <- renderPlot({ ggplot(selected(), aes(x, y, colour = group)) + geom_point(alpha = .7) + coord_equal() + theme_minimal() })
  output$summary <- renderTable(as.data.frame(table(selected()$group)))
  output$download <- downloadHandler(filename = function() 'selected_embedding.csv', content = function(file) write.csv(selected(), file, row.names = FALSE))
}
shinyApp(ui, server)
