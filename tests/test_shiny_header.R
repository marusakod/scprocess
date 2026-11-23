suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
})
source_text = paste(readLines('resources/shiny/app.R'), collapse = '\n')
header_code = strsplit(strsplit(source_text, 'header <- dashboardHeader(', fixed = TRUE)[[1]][2],
  'sidebar <- dashboardSidebar(', fixed = TRUE)[[1]][1]
app_title = 'Lymphoid cells, spleen and tonsil'
logo_f = NULL
eval(parse(text = paste0('header <- dashboardHeader(', header_code)))
html = htmltools::renderTags(header)$html
position = function(text) as.integer(regexpr(text, html, fixed = TRUE))
stopifnot(position('sidebar-toggle') > 0,
  position('sidebar-toggle') < position('app-header-title'),
  position('app-header-title') < position('navbar-custom-menu'),
  position(app_title) > position('app-header-title'))
message('PASS: sidebar toggle precedes full title and header controls')
