library(data.table)
source('scripts/utils.R')
source('scripts/train_xgboost.R')

# Output of a render function, one string per line.
output_of <- function(code) {
  return(capture.output(code))
}

# Annotated cells of a cell group, and the message for a group without them.
fulldata_dt = data.table(cell_id = paste0('c', 1:5),
  split = c('train', 'train', 'validation', 'validation', 'validation'),
  label = c('a', 'b', 'a', NA, 'b'))
report_data = list(fulldata_dt = fulldata_dt, label_order = c('a', 'b'))
stopifnot(identical(get_annotated_cells(report_data, 'validation', FALSE)$cell_id, c('c3', 'c5')),
  nrow(get_annotated_cells(report_data, 'test', FALSE)) == 0)
confusion_calls = list()
plot_xgboost_confusion <- function(cells_dt, plot_order, coarse) {
  confusion_calls[[length(confusion_calls) + 1]] <<- nrow(cells_dt)
  return(NULL)
}
invisible(output_of(print_xgboost_confusion_matrix(report_data, 'train', FALSE)))
message_lines = output_of(print_xgboost_confusion_matrix(report_data, 'test', FALSE))
stopifnot(identical(confusion_calls, list(2L)),
  identical(message_lines[1], 'No annotated cells in this group.'))

# Cell groups to show tabs for: only those with at least one annotated cell for this view.
stopifnot(identical(get_populated_xgboost_groups(report_data, FALSE), c('train', 'validation')))

# Cell groups of the full-data UMAPs: evaluated groups always, other groups only with cells.
umap_data = list(fulldata_dt = data.table(split = c('train', 'train', 'excluded', 'validation')))
stopifnot(identical(get_xgboost_umap_groups(umap_data), c('train', 'validation', 'test', 'development_holdout', 'excluded')),
  identical(unname(get_xgboost_group_title(umap_data, 'train')), 'Train (2 cells)'),
  identical(unname(get_xgboost_group_title(umap_data, 'test')), 'Test (0 cells)'))

# Columns and orders of the fine and coarse labels.
report_data = list(label_order = c('a', 'b'),
  label_style = list(coarse_order = c('X'), colours = c(a = 'red', b = 'blue'), coarse_colours = c(X = 'green')))
stopifnot(identical(get_reference_col(FALSE), 'label'), identical(get_reference_col(TRUE), 'coarse_true'),
  identical(get_label_plot_order(report_data, FALSE), c('a', 'b')),
  identical(get_label_plot_order(report_data, TRUE), 'X'),
  identical(get_label_colours(report_data, FALSE), c(a = 'red', b = 'blue')),
  identical(get_label_colours(report_data, TRUE), c(X = 'green')))

# Evaluation summaries come from the prefix of the predictions files.
stopifnot(
  identical(get_xgboost_evaluation_f('/o/xgb_predictions.csv.gz', '/o/xgb_fulldata_predictions.csv.gz', FALSE),
    '/o/xgb_evaluation.csv'),
  identical(get_xgboost_evaluation_f('/o/xgb_predictions.csv.gz', '/o/xgb_fulldata_predictions.csv.gz', TRUE),
    '/o/xgb_coarse_evaluation.csv'))

# Top genes come in pages of the requested size, ordered by gain, limited to genes with expression data.
plot_calls = list()
plot_top_xgboost_genes <- function(selected_genes_dt, cpms_dt, ...) {
  plot_calls[[length(plot_calls) + 1]] <<- selected_genes_dt$gene_id
  return(invisible(NULL))
}
report_data$gain_dt = data.table(gene_id = paste0('g', 1:7), gain = c(7, 6, 5, 4, 3, 2, 1))
report_data$label_gain_dt = data.table(label = c('a', 'a', 'a', 'b'), gene_id = c('g3', 'g1', 'g9', 'g2'),
  gain = c(1, 3, 9, 2), cumulative_gain_frac = c(.2, .5, .9, 1))
report_data$label_style = list(colours = c(a = 'red', b = 'blue'))
cpms_dt = data.table(gene_id = paste0('g', c(1:6, 9)))
top_genes_dt = get_xgboost_top_genes(report_data, cpms_dt, n_genes = 5)
for (page in 1:3) {
  plot_xgboost_top_genes_page(report_data, cpms_dt, top_genes_dt, page, per_page = 2)
}
stopifnot(identical(unname(plot_calls), list(c('g1', 'g2'), c('g3', 'g4'), 'g5')),
  XGBOOST_TOP_GENES_PER_PAGE == 10, XGBOOST_TOP_GENES == 100)

# By label: labels follow the label order, with the genes of the label that have expression data.
plot_calls = list()
stopifnot(identical(get_xgboost_gain_labels(report_data), c('a', 'b')))
for (lbl in get_xgboost_gain_labels(report_data)) {
  plot_xgboost_top_genes_of_label(report_data, cpms_dt, lbl, n_genes = 2)
}
stopifnot(identical(unname(plot_calls), list(c('g9', 'g1'), 'g2')))

cat('PASS: report helpers\n')
