library(data.table)
source('scripts/utils.R')
source('scripts/train_xgboost.R')

# Output of a render function, one string per line.
output_of <- function(code) {
  return(capture.output(code))
}

# Fine and coarse views get one heading each; coarse labels only when they are defined.
headings = output_of(render_label_views(FALSE, function(coarse) cat('view', coarse, '\n')))
stopifnot(identical(trimws(headings[nzchar(headings)]), c('### Labels', 'view FALSE')))
headings = output_of(render_label_views(TRUE, function(coarse) cat('view', coarse, '\n'), nested_tabs = TRUE))
stopifnot(identical(trimws(headings[nzchar(headings)]),
  c('### Labels {.tabset}', 'view FALSE', '### Coarse {.tabset}', 'view TRUE')))
headings = output_of(render_label_views(TRUE, function(coarse) NULL, heading_level = 4))
stopifnot(identical(trimws(headings[nzchar(headings)]), c('#### Labels', '#### Coarse')))

# One tab per cell group, with a message for the groups without annotated cells.
fulldata_dt = data.table(cell_id = paste0('c', 1:5),
  split = c('train', 'train', 'validation', 'validation', 'validation'),
  label = c('a', 'b', 'a', NA, 'b'))
seen = list()
tabs = output_of(render_cell_group_tabs(fulldata_dt, 'label', function(cells_dt) {
  cat('cells', nrow(cells_dt), '\n')
}))
tabs = trimws(tabs[nzchar(trimws(tabs))])
stopifnot(identical(tabs, c('#### Train', 'cells 2', '#### Validation', 'cells 2',
  '#### Test', 'No annotated cells in this group.',
  '#### Remaining cells', 'No annotated cells in this group.')))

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
cpms_dt = data.table(gene_id = paste0('g', c(1:6, 9)))
pages = output_of(render_xgboost_top_genes(report_data, cpms_dt, n_genes = 5, per_page = 2))
stopifnot(identical(unname(plot_calls), list(c('g1', 'g2'), c('g3', 'g4'), 'g5')),
  sum(grepl('### Page', pages)) == 3, XGBOOST_TOP_GENES_PER_PAGE == 10, XGBOOST_TOP_GENES == 100)

# By label: tabs follow the label order, with the genes of the label that have expression data.
plot_calls = list()
by_label = output_of(render_xgboost_top_genes_by_label(report_data, cpms_dt, n_genes = 2))
stopifnot(identical(unname(plot_calls), list(c('g9', 'g1'), 'g2')),
  identical(trimws(by_label[grepl('^###', trimws(by_label))]), c('### a', '### b')))

cat('PASS: report helpers\n')
