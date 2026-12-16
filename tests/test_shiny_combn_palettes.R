# Colours for combined (metadata_combns) variables: an explicit entry is matched to
# the levels by name, and no entry keeps the nice_cols colours in order.
suppressPackageStartupMessages({library(magrittr);library(assertthat);library(scales)})
source("resources/shiny/utils/colors.R")
source("resources/shiny/utils/metadata.R")

lvls = c("spleen NT", "spleen Tal", "tonsil NT", "tonsil Tal")

# no entry: nice_cols in order
default_pal = get_combn_palette(list(), "tissue.treatment", lvls, nice_cols)
stopifnot(identical(names(default_pal), lvls), identical(unname(default_pal), nice_cols[1:4]))

# explicit entry with values in a different order: colours follow the values
yaml_pals = list(tissue.treatment = list(
  values  = c("tonsil Tal", "tonsil NT", "spleen Tal", "spleen NT"),
  colours = c("#FFBF80", "#CCCCCC", "#B25900", "#6B6B6B")))
pal = get_combn_palette(yaml_pals, "tissue.treatment", lvls, nice_cols)
stopifnot(identical(names(pal), lvls),
  identical(unname(pal), c("#6B6B6B", "#B25900", "#CCCCCC", "#FFBF80")))

# colours without values follow the plotting order of the levels
pal_no_values = get_combn_palette(
  list(tissue.treatment = list(colours = c("#111111", "#222222", "#333333", "#444444"))),
  "tissue.treatment", lvls, nice_cols)
stopifnot(identical(unname(pal_no_values), c("#111111", "#222222", "#333333", "#444444")))

# a palette that misses a level, or has the wrong number of colours, is an error
stopifnot(
  inherits(tryCatch(get_combn_palette(list(tissue.treatment = list(
    values = lvls[1:3], colours = c("#111111", "#222222", "#333333"))),
    "tissue.treatment", lvls, nice_cols), error = identity), "error"),
  inherits(tryCatch(get_combn_palette(list(tissue.treatment = list(
    colours = c("#111111", "#222222"))), "tissue.treatment", lvls, nice_cols), error = identity), "error"))

message("SUCCESS: combined-variable palettes")
