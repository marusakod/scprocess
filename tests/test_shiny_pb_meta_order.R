# Pseudobulk metadata rows must follow the pseudobulk matrix columns: the Shiny app
# attaches matrix values to metadata rows by position.
suppressPackageStartupMessages({library(data.table);library(assertthat)})
expressions <- parse("scripts/shiny.R")
find_def <- function(name) Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
  identical(x[[2L]], as.name(name)), as.list(expressions))
definition <- find_def(".order_meta_like_matrix")
stopifnot(length(definition) == 1L)
eval(definition[[1L]])

# BPCells orders columns by sorted ID (s1, s10, s2); metadata is built in cell order
meta <- data.table(pb_sample_id = c("s2", "s1", "s10"), sex = c("F", "M", "F"), n_cells = c(5L, 3L, 9L))
ordered <- .order_meta_like_matrix(meta, c("s1", "s10", "s2"))
stopifnot(identical(ordered$pb_sample_id, c("s1", "s10", "s2")),
  identical(ordered$sex, c("M", "F", "F")), identical(ordered$n_cells, c(3L, 9L, 5L)),
  identical(names(ordered), names(meta)))
# already in order: unchanged
stopifnot(identical(.order_meta_like_matrix(ordered, c("s1", "s10", "s2")), ordered))
# a different id column
by_sample <- copy(meta)[, sample_id := pb_sample_id]
stopifnot(identical(.order_meta_like_matrix(by_sample, c("s1", "s10", "s2"), id_col = "sample_id")$sample_id, c("s1", "s10", "s2")))

# missing, extra or duplicated IDs are errors
for (bad in list(c("s1", "s10"), c("s1", "s10", "s2", "s3"), c("s1", "s1", "s2"), c("s1", "s10", "other"))) {
  stopifnot(inherits(tryCatch(.order_meta_like_matrix(meta, bad), error = identity), "error"))
}
stopifnot(inherits(tryCatch(.order_meta_like_matrix(rbind(meta, meta[1]), c("s1", "s10", "s2")), error = identity), "error"))

# the build applies the helper to both the sample and the cluster pseudobulk metadata
build <- paste(deparse(find_def("make_shiny_app_scprocess")[[1L]]), collapse = "\n")
stopifnot(lengths(regmatches(build, gregexpr("\\.order_meta_like_matrix\\(", build))) == 2L)
message("SUCCESS: pseudobulk metadata is ordered like the pseudobulk matrix columns")
