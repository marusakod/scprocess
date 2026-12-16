# The prevalence tab's "Update plot" button is the first control in its sidebar, and
# shinyWidgets buttons use the app's purple instead of the package's default blue.
for (f in c("resources/shiny/modules/explore_prevalence.R", "resources/shiny/app.R")) parse(f)

module_src = paste(readLines("resources/shiny/modules/explore_prevalence.R"), collapse = "\n")
ui_src     = sub("prevalenceServer <- function.*", "", module_src)
stopifnot(length(gregexpr('actionBttn\\(ns\\("meta_update_plot"\\)', ui_src)[[1]]) == 1,
  regexpr('"meta_update_plot"', ui_src) < regexpr('inputId  = ns\\("meta_which_plot"\\)', ui_src))

app_src = paste(readLines("resources/shiny/app.R"), collapse = "\n")
stopifnot(grepl("\\.bttn-material-flat\\.bttn-primary\\s*\\{ background-color: #724DB8", app_src),
  grepl("\\.bttn-material-flat\\.bttn-primary:hover", app_src))
message("SUCCESS: update button placement and colour")
