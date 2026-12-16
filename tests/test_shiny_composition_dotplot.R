# Composition dotplot: the y-axis can show log %, natural % or CLR, and the panels
# can share one y-axis or each have their own.
suppressPackageStartupMessages({
  library(data.table); library(magrittr); library(ggplot2); library(ggbeeswarm)
  library(scales); library(forcats); library(tibble)
})
source("resources/shiny/constants.R")
source("resources/shiny/utils/plots_metadata.R")

# three samples in two groups, with cluster 'c3' absent from sample s3
meta_dt = data.table(
  cell_id = paste0("cell", 1:6), sample_id = rep(c("s1", "s2", "s3"), each = 2),
  group = factor(rep(c("A", "A", "B"), each = 2), levels = c("A", "B")),
  cluster = factor(c("c1", "c2", "c1", "c3", "c1", "c2")), n_cells = c(30, 20, 40, 10, 5, 50))
props_dt = make_composition_dt(meta_dt)

draw <- function(...) plot_metadata_dotplot(props_dt, "group", x_var = "group", facet_by = "cluster",
  col_var = "group", col_pal = c(A = "#1965B0", B = "#DC050C"), ...)

# the default is the log % axis with fixed percentage breaks and free panels
g_log = draw()
stopifnot(identical(g_log$labels$y, "pct. of sample"), g_log$facet$params$free$y,
  !g_log$facet$params$free$x)
y_log = layer_data(g_log, 1)$y
stopifnot(all(y_log >= min(PCT_BRKS) - 1e-8), all(y_log <= 0))

# natural %: percent of the sample, from the same pseudocount-adjusted proportions
g_nat = draw(y_scale = "natural")
y_nat = layer_data(g_nat, 1)$y
stopifnot(identical(g_nat$labels$y, "pct. of sample"), all(y_nat > 0), all(y_nat <= 100),
  isTRUE(all.equal(sort(y_nat), sort(props_dt$prop0 * 100))))

# CLR: the sample's centred log-ratio abundance, which is not floored
g_clr = draw(y_scale = "clr")
stopifnot(grepl("CLR", g_clr$labels$y),
  isTRUE(all.equal(sort(layer_data(g_clr, 1)$y), sort(props_dt$clr))))

# one shared y-axis across panels
stopifnot(!draw(free_y = FALSE)$facet$params$free$y)

# ordering follows the plotted scale: the x order uses the median of that scale
swap_dt = copy(props_dt)[, prop0 := ifelse(group == "A", 0.1, 0.9)][, clr := ifelse(group == "A", 2, -2)]
ord_levels <- function(scale) {
  g = plot_metadata_dotplot(swap_dt, "group", x_var = "group", facet_by = "cluster",
    col_var = "group", col_pal = c(A = "#1965B0", B = "#DC050C"), order = TRUE, y_scale = scale)
  levels(ggplot_build(g)$layout$panel_scales_x[[1]]$get_limits() %>% factor(., levels = .))
}
stopifnot(identical(ord_levels("natural"), c("B", "A")), identical(ord_levels("clr"), c("A", "B")))

# an unknown scale is an error
stopifnot(inherits(tryCatch(draw(y_scale = "linear"), error = identity), "error"))
message("SUCCESS: composition dotplot y-axis scales")
