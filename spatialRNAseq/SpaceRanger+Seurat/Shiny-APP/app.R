# load library
library(shiny)
options(shiny.fullstacktrace = TRUE)
## app.R ##
source('ui.R')
source('server.R')
shinyApp(ui, server)

