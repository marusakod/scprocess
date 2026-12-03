suppressPackageStartupMessages({
  library('anndataR')
})


read_xgboost_feature_selection <- function(model_card_f) {

  # Read the settings and final gene count from the fitted model, not current config.
  model_card = jsonlite::fromJSON(model_card_f)
  feature_selection = list(
    gain_threshold   = model_card$configuration$gain_threshold,
    n_selected_genes = model_card$n_genes)
  stopifnot(length(feature_selection$gain_threshold) == 1,
    length(feature_selection$n_selected_genes) == 1)
  return(feature_selection)
}


# Keep stored split codes unchanged; use these names only in reports.
XGBOOST_CELL_GROUPS = c(train = 'Train', validation = 'Validation',
  test = 'Test', development_holdout = 'Remaining cells')
XGBOOST_SPLIT_LABELS = c(XGBOOST_CELL_GROUPS, excluded = 'Excluded labels',
  unsupported = 'Insufficient training support', unlabeled = 'Unlabelled cells')


# Everything the report reads, as one list. The cell tables have one row per cell:
# - xgboost_dt: the sampled fitting data, with split, reference and predicted labels and UMAP coordinates;
# - val_dt: the validation cells of xgboost_dt;
# - fulldata_dt: every integrated cell, including the annotated cells omitted by the sampling caps.
# gain_dt and label_gain_dt have one row per gene, over all labels and within each label.
# label_order is the order of the labels in plots and tables, and label_style their colours and, when
# the label specifications define them, the coarse labels.
load_xgboost_report_data <- function(predictions_f, gain_f, label_gain_f, model_card_f, label_counts_f,
  fulldata_predictions_f, depth_evaluation_f, integration_f) {

  # Read saved predictions and coordinates; no model fitting or inference is run.
  preds_dt            = fread(predictions_f)
  gain_dt             = fread(gain_f)
  label_gain_dt       = fread(label_gain_f)
  feature_selection   = read_xgboost_feature_selection(model_card_f)
  model_configuration = jsonlite::fromJSON(model_card_f)$configuration
  depth_dt            = read_xgboost_depth_evaluation(depth_evaluation_f)
  int_dt              = fread(integration_f, select = c('cell_id', 'UMAP1', 'UMAP2'))

  # Labels from most to least abundant, then in the order of the label specifications.
  label_order = fread(label_counts_f)[order(-len)]$label
  label_style = resolve_label_style(predictions_f, label_order)
  label_order = label_style$order

  # The sampled fitting data, with the UMAP coordinates of its cells.
  xgboost_dt = merge(preds_dt, int_dt, by = 'cell_id', all.x = TRUE)[!is.na(UMAP1)]
  xgboost_dt = apply_xgboost_style(xgboost_dt, label_style)
  val_dt     = xgboost_dt[split == 'validation']

  # Each row is one integrated cell, including cells omitted by the sampling caps.
  fulldata_dt = fread(fulldata_predictions_f)
  fulldata_dt[!selected & split %in% c('train', 'validation'), split := 'development_holdout']
  fulldata_dt = merge(fulldata_dt, int_dt, by = 'cell_id', all.x = TRUE)[!is.na(UMAP1)]
  fulldata_dt = apply_xgboost_style(fulldata_dt, label_style)

  report_data = list(xgboost_dt = xgboost_dt, val_dt = val_dt, fulldata_dt = fulldata_dt,
    gain_dt = gain_dt, label_gain_dt = label_gain_dt, depth_dt = depth_dt,
    feature_selection = feature_selection, model_configuration = model_configuration,
    label_order = label_order, label_style = label_style,
    has_coarse = length(label_style$mapping) > 0,
    predictions_f = predictions_f, fulldata_predictions_f = fulldata_predictions_f)
  return(report_data)
}


plot_train_test_split <- function(xgboost_dt) {

  # Both panels use the same cells and hex grid. Each cell contributes one vote.
  split_dt = xgboost_dt[split %in% c('train', 'validation')]
  density_plot = ggplot(split_dt, aes(x = UMAP1, y = UMAP2)) +
    geom_hex(aes(fill = after_stat(density)), bins = 50) +
    scale_fill_distiller(palette = 'RdBu', direction = -1, trans = 'log10') +
    theme_classic() +
    theme(aspect.ratio = 1, axis.text = element_blank(), axis.ticks = element_blank()) +
    labs(title = 'Train and validation cells', fill = 'Density')

  # The mean of the validation indicator is validation / (train + validation).
  validation_plot = ggplot(split_dt, aes(x = UMAP1, y = UMAP2)) +
    stat_summary_hex(aes(z = as.numeric(split == 'validation'), fill = after_stat(value)),
      fun = mean, bins = 50) +
    scale_fill_viridis_c(option = 'magma', limits = c(0, 1), labels = scales::percent) +
    theme_classic() +
    theme(aspect.ratio = 1, axis.text = element_blank(), axis.ticks = element_blank()) +
    labs(title = 'Validation fraction', fill = 'Validation')

  plot = patchwork::wrap_plots(density_plot, validation_plot, nrow = 1)
  return(plot)
}


plot_pred_true_umap <- function(predictions_dt, coarse = FALSE, label_colours = NULL) {

  # The caller supplies the desired cells; each input row contains both label calls.
  if (coarse) {
    reference_label_col = 'coarse_true'
    predicted_label_col = 'coarse_predicted'
  } else {
    reference_label_col = 'label'
    predicted_label_col = 'predicted_label'
  }
  label_levels = levels(predictions_dt[[reference_label_col]])

  # Reshape to two rows per cell: one reference label and one prediction.
  label_columns = c('cell_id', reference_label_col, predicted_label_col, 'UMAP1', 'UMAP2')
  plot_dt = predictions_dt[, label_columns, with = FALSE]
  plot_dt = melt(plot_dt,
    id.vars       = c('cell_id', 'UMAP1', 'UMAP2'),
    variable.name = 'label_type',
    value.name    = 'label')
  plot_dt[, label_type := fcase(label_type == reference_label_col,
    'True labels', default = 'Predicted labels')]
  plot_dt[, label_type := factor(label_type, levels = c('True labels', 'Predicted labels'))]
  if (!is.null(label_levels)) {
    plot_dt[, label := factor(label, levels = label_levels)]
  }

  # Preserve the supplied label ordering and named colour mapping in both panels.
  labels = levels(plot_dt$label)
  if (is.null(labels)) {
    labels = sort(unique(plot_dt$label))
  }
  label_cols = resolve_label_colours(labels, label_colours)
  plot = ggplot(plot_dt) +
    aes(x = UMAP1, y = UMAP2, colour = label) +
    geom_point(size = 0.3) +
    facet_wrap(~label_type) +
    scale_colour_manual(values = label_cols) +
    theme_classic() +
    theme(aspect.ratio = 1, axis.text = element_blank(), axis.ticks = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
  return(plot)
}


plot_xgboost_prediction_umap <- function(predictions_dt, label_colours, coarse = FALSE) {

  # The caller supplies one cell group; use the corresponding fine/coarse calls.
  label_col = if (coarse) 'coarse_predicted' else 'predicted_label'
  labels = levels(predictions_dt[[label_col]])
  if (is.null(labels)) labels = sort(unique(predictions_dt[[label_col]]))
  plot = ggplot(predictions_dt) +
    aes(x = UMAP1, y = UMAP2, colour = .data[[label_col]]) +
    geom_point(size = 0.3) +
    scale_colour_manual(values = resolve_label_colours(labels, label_colours)) +
    theme_classic() +
    theme(aspect.ratio = 1, axis.text = element_blank(), axis.ticks = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    labs(colour = 'Predicted label')
  return(plot)
}


get_metrics_dt <- function(predictions_dt, coarse = FALSE) {

  # Input is one row per cell; output is one row per reference label.
  if (coarse) {
    reference_label_col = 'coarse_true'
    predicted_label_col = 'coarse_predicted'
  } else {
    reference_label_col = 'label'
    predicted_label_col = 'predicted_label'
  }
  reference_labels = as.character(predictions_dt[[reference_label_col]])
  predicted_labels = as.character(predictions_dt[[predicted_label_col]])
  labels           = unique(reference_labels)

  # Calculate metrics for labels with reference cells in this subset.
  metrics_dt = rbindlist(lapply(labels, function(label) {
    tp        = sum(predicted_labels == label & reference_labels == label)
    fp        = sum(predicted_labels == label & reference_labels != label)
    fn        = sum(predicted_labels != label & reference_labels == label)
    precision = tp / max(tp + fp, 1)
    recall    = tp / max(tp + fn, 1)
    f1        = 2 * precision * recall / max(precision + recall, 1e-10)
    data.table(Class = label, N = sum(reference_labels == label),
      Precision = precision, Recall = recall, F1 = f1)
  }))
  return(metrics_dt)
}


plot_precision_recall <- function(metrics_dt, label_colours = NULL, zoom = FALSE) {

  # Use a shared lower limit so precision and recall remain directly comparable.
  lower = if (zoom) min(metrics_dt$Precision, metrics_dt$Recall, na.rm = TRUE) else 0
  if (lower == 1) lower = 0.99
  label_cols = resolve_label_colours(as.character(metrics_dt$Class), label_colours)
  plot = ggplot(metrics_dt) +
    aes(x = Recall, y = Precision, colour = Class, size = N) +
    geom_hline(yintercept = 1, colour = 'grey70', linetype = 'dashed') +
    geom_vline(xintercept = 1, colour = 'grey70', linetype = 'dashed') +
    geom_point() +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(breaks = scales::pretty_breaks()) +
    scale_colour_manual(values = label_cols) +
    scale_size(range = c(2, 7)) +
    coord_cartesian(xlim = c(lower, 1), ylim = c(lower, 1)) +
    theme_classic() +
    theme(aspect.ratio = 1) +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 3), order = 1),
      size = guide_legend(order = 2)) +
    labs(colour = 'Label', size = 'N cells')
  return(plot)
}


plot_xgboost_confusion <- function(predictions_dt, label_order, coarse = FALSE) {

  # One reference/prediction pair per annotated cell; the heatmap normalises rows.
  reference_col = if (coarse) 'coarse_true' else 'label'
  predicted_col = if (coarse) 'coarse_predicted' else 'predicted_label'
  cells_dt = predictions_dt[!is.na(get(reference_col)) & !is.na(get(predicted_col))]
  reference_dt = cells_dt[, .(cell_id, reference = factor(get(reference_col), levels = label_order))]
  predicted_dt = cells_dt[, .(cell_id, prediction = factor(get(predicted_col), levels = label_order))]
  confusion_dt = calc_confuse_dt(reference_dt, predicted_dt, 'reference', 'prediction')
  plot = plot_cluster_comparison_heatmap(confusion_dt, 'reference', 'prediction',
    plot_var = 'log_p_cl1', do_sort = 'no', order_cl1 = label_order, order_cl2 = label_order)
  return(plot)
}


format_xgboost_metrics_table <- function(metrics_dt) {

  # Return actual HTML, including in results='asis' loops and nested tabsets.
  table = knitr::kable(metrics_dt, format = 'html', digits = 3) %>%
    kableExtra::kable_styling(bootstrap_options = 'striped', full_width = FALSE) %>%
    kableExtra::scroll_box(width = '100%', height = '400px')
  return(table)
}


plot_gain_curve <- function(gain_dt, gain_threshold, n_selected_genes) {

  # One row per gene, already ordered by descending gain in the training output.
  # The final count includes the training minimum/maximum bounds on gene selection.
  stopifnot(gain_threshold > 0, gain_threshold <= 1,
    n_selected_genes >= 1, n_selected_genes <= nrow(gain_dt))
  plot_dt = copy(gain_dt)
  plot_dt[, gene_rank := .I]
  selection_colour = '#7A5195'

  plot = ggplot(plot_dt) +
    aes(x = gene_rank, y = cumulative_gain_frac) +
    geom_line(colour = 'grey30') +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(breaks = scales::pretty_breaks()) +
    geom_hline(yintercept = gain_threshold, linetype = 'dashed', colour = 'grey60') +
    geom_vline(xintercept = n_selected_genes, linetype = 'dashed', colour = selection_colour) +
    annotate('text', x = n_selected_genes, y = 0.5,
      label = paste(n_selected_genes, 'genes'), hjust = -0.1, colour = selection_colour) +
    theme_classic() +
    labs(x = 'Gene rank', y = 'Cumulative gain fraction')
  return(plot)
}


# Pseudocount added to CPM before the natural log in the top-gene plots; the
# logCPM values and the CPM axis breaks must use the same value.
XGBOOST_PB_PSEUDO_COUNT = 10

# Genes shown in the top-gene plots: the genes with the highest gain overall, a page of them at a
# time, and the genes with the highest gain within each label.
XGBOOST_TOP_GENES           = 100
XGBOOST_TOP_GENES_PER_PAGE  = 10
XGBOOST_TOP_GENES_PER_LABEL = 10

# Expression of the plotted genes for the top-gene plots. The pseudobulk h5ad has
# one row per label and batch (obs: label, the batch variable, n_cells, lib_size) and only the
# genes the report plots. lib_size is the total count over all genes, so logCPMs
# do not depend on which genes were kept. As for marker genes, batches with fewer
# than min_cells cells of a label, or a low-outlier library size within that
# label, are dropped. Returns one row per gene, label and batch.
calc_xgboost_pseudobulk_logcpms <- function(pb_f, min_cells, batch_var, pseudo_count = XGBOOST_PB_PSEUDO_COUNT) {
  pb        = read_h5ad(pb_f, as = 'SingleCellExperiment')
  obs_dt    = as.data.table(as.data.frame(colData(pb)))[, pb_id := colnames(pb)]
  obs_dt    = obs_dt[n_cells >= min_cells]
  obs_dt    = obs_dt[, .SD[!scater::isOutlier(lib_size, log = TRUE, type = 'lower', nmads = 3)],
    by = label]

  counts    = as.matrix(assay(pb, 'X')[, obs_dt$pb_id, drop = FALSE])
  cpms_dt   = as.data.table(counts, keep.rownames = 'gene_id') %>%
    melt.data.table(id = 'gene_id', variable.name = 'pb_id', value.name = 'count',
      variable.factor = FALSE) %>%
    merge(obs_dt, by = 'pb_id') %>%
    .[, logcpm := log(count / lib_size * 1e6 + pseudo_count)] %>%
    .[, symbol := str_extract(gene_id, '^[^_]+')] %>%
    setnames('label', 'cluster')
  keep_cols = c('gene_id', 'symbol', 'cluster', batch_var, 'n_cells', 'count', 'lib_size', 'logcpm')
  return(cpms_dt[, ..keep_cols])
}

plot_top_xgboost_genes <- function(selected_genes_dt, cpms_dt, label_order = NULL,
  pseudo_count = XGBOOST_PB_PSEUDO_COUNT, ncol = 2, nrow = NULL, label_colours = NULL) {

  # selected_genes_dt has one row per gene; use the requested number of columns.
  if (is.null(nrow)) {
    nrow = max(5, ceiling(nrow(selected_genes_dt) / ncol))
  }

  # plot_dt has one row per gene, batch and label, with expression and cell counts.
  # Strips show each gene's gain and, when supplied, the running cumulative gain
  # fraction in ranked order, e.g. 'GFAP (gain 3,348; cumulative 12.3%)'.
  plot_dt = merge(cpms_dt, selected_genes_dt, by = 'gene_id')
  gain_text = format(signif(plot_dt$gain, 3), big.mark = ',', trim = TRUE, scientific = FALSE)
  if ('cumulative_gain_frac' %in% names(plot_dt)) {
    plot_dt[, symbol_lab := sprintf('%s (gain %s; cumulative %s)', symbol, gain_text,
      scales::percent(cumulative_gain_frac, accuracy = 0.1))]
  } else {
    plot_dt[, symbol_lab := sprintf('%s (gain %s)', symbol, gain_text)]
  }

  # Collapse repeated batch/label rows to rank each gene facet by its gain.
  gene_gains_dt = plot_dt[, .(gain = gain[1]), by = symbol_lab][order(-gain)]
  plot_dt[, symbol_lab := factor(symbol_lab, levels = gene_gains_dt$symbol_lab)]

  # Keep the requested label order, or use alphabetical order when none is supplied.
  if (!is.null(label_order)) {
    labels = intersect(label_order, unique(plot_dt$cluster))
  } else {
    labels = sort(unique(plot_dt$cluster))
  }
  plot_dt[, cluster := factor(cluster, levels = labels)]
  label_cols = resolve_label_colours(labels, label_colours)

  # logcpm uses natural logs; show CPM labels using the same supplied pseudocount.
  cpm_breaks = c(0, 10, 20, 50, 1e2, 2e2, 5e2, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4)
  log_breaks = log(cpm_breaks + pseudo_count)
  cpm_labels = c('0', '10', '20', '50', '100', '200', '500',
    '1k', '2k', '5k', '10k', '20k', '50k')
  y_limits = log(c(0, 100) + pseudo_count)

  plot = ggplot(plot_dt) +
    aes(x = cluster, y = logcpm, fill = cluster, size = n_cells) +
    geom_quasirandom(colour = 'black', shape = 21) +
    scale_y_continuous(breaks = log_breaks, labels = cpm_labels) +
    expand_limits(y = y_limits) +
    scale_fill_manual(values = label_cols, guide = 'none') +
    scale_size(range = c(0, 6)) +
    expand_limits(size = 0) +
    facet_wrap(~symbol_lab, scales = 'free_y', ncol = ncol, nrow = nrow) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    labs(x = 'label', y = 'counts per million', size = '# cells')
  return(plot)
}


# Accuracy at lower sequencing depth

# Cell groups in the depth evaluation. Test and remaining cells were never used in
# fitting; validation and train cells only top up labels with too few of those.
XGBOOST_DEPTH_GROUPS = c(test = 'Test', remaining = 'Remaining cells',
  validation = 'Validation (fitted)', train = 'Train (fitted)')
XGBOOST_DEPTH_GROUP_COLOURS = c(Test = '#7A5195', `Remaining cells` = '#EF5675', All = 'grey20')

# Labels whose accuracy falls below this at any depth are highlighted in the by-label plot.
XGBOOST_DEPTH_HIGHLIGHT_ACCURACY = 0.9

# Depth (UMIs) of the confusion matrix; one of DEPTH_EVALUATION_UMIS in train_xgboost.py.
XGBOOST_DEPTH_CONFUSION_UMIS = 500

# Cells per label evaluated, and the UMIs a cell needs to be thinned; DEPTH_EVALUATION_CELLS_PER_LABEL
# and DEPTH_EVALUATION_MIN_UMIS in train_xgboost.py. They are used to describe the evaluation.
XGBOOST_DEPTH_EVALUATION_CELLS_PER_LABEL = 200
XGBOOST_DEPTH_EVALUATION_MIN_UMIS        = 2000


describe_depth_augmentation <- function(model_configuration) {

  # One sentence for the report, e.g. 'This model was trained with depth
  # augmentation (1 thinned copy per cell, 300 to 3,000 UMIs).'
  n_copies = model_configuration$downsample_copies
  if (!isTRUE(n_copies > 0)) {
    return('If accuracy falls at the depths you need, retrain with depth augmentation (`downsample_copies: 1`).')
  }
  sprintf('This model was trained with depth augmentation (%d thinned %s per cell, %s to %s UMIs).',
    n_copies, if (n_copies == 1) 'copy' else 'copies',
    format(model_configuration$downsample_min_umis, big.mark = ','),
    format(model_configuration$downsample_max_umis, big.mark = ','))
}


read_xgboost_depth_evaluation <- function(depth_evaluation_f) {

  # One row per cell and depth; depth is a target UMI count or 'full'.
  depth_dt = fread(depth_evaluation_f, colClasses = list(character = c('depth', 'label', 'predicted_label')))
  if (!nrow(depth_dt)) return(depth_dt)

  # Thinned depths in increasing order, then the original counts, e.g. 250, 500, ..., Full.
  thinned = sort(as.integer(setdiff(unique(depth_dt$depth), 'full')))
  depth_dt[, depth := factor(depth, levels = c(thinned, 'full'),
    labels = c(format(thinned, big.mark = ',', trim = TRUE), 'Full'))]
  depth_dt[, fitted := cell_group %in% c('validation', 'train')]
  depth_dt[, cell_group := XGBOOST_DEPTH_GROUPS[cell_group]]
  depth_dt[, correct := label == predicted_label]
  return(depth_dt)
}


xgboost_depth_y_scale <- function(accuracy) {

  # Fit the data but always show 100%, e.g. accuracies of 0.81-0.99 give 80%-100%.
  # Labels drop trailing zeros, e.g. 94%, 100%, but 99.5% where breaks need it
  # (scales::percent's automatic precision would give 94.0%, 100.0%).
  percent_labels = function(x) paste0(format(x * 100, trim = TRUE, drop0trailing = TRUE), '%')
  list(scale_y_continuous(breaks = scales::pretty_breaks(), labels = percent_labels),
    expand_limits(y = c(min(accuracy), 1)))
}


plot_depth_accuracy <- function(depth_dt) {

  # Cells never used in fitting only; by cell group when both are present.
  unused_dt = depth_dt[fitted == FALSE]
  all_dt    = unused_dt[, .(accuracy = mean(correct), n_cells = .N), by = depth][, cell_group := 'All']
  group_dt  = unused_dt[, .(accuracy = mean(correct), n_cells = .N), by = .(depth, cell_group)]
  plot_dt   = if (uniqueN(unused_dt$cell_group) > 1) rbind(all_dt, group_dt) else all_dt
  plot = ggplot(plot_dt, aes(x = depth, y = accuracy, colour = cell_group, group = cell_group)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    scale_colour_manual(values = XGBOOST_DEPTH_GROUP_COLOURS, name = NULL) +
    xgboost_depth_y_scale(plot_dt$accuracy) +
    theme_classic() +
    theme(panel.grid.major.y = element_line(colour = 'grey92', linewidth = 0.4)) +
    labs(x = 'UMIs per cell', y = 'Accuracy')
  return(plot)
}


plot_depth_accuracy_by_label <- function(depth_dt, label_colours,
  highlight_below = XGBOOST_DEPTH_HIGHLIGHT_ACCURACY) {

  # One line per label. Labels dropping below highlight_below at any depth are drawn
  # in their colour and named; the rest are faint. Dashed lines include fitted cells.
  label_dt = depth_dt[, .(accuracy = mean(correct), n_cells = .N, any_fitted = any(fitted)),
    by = .(label, depth)]
  label_dt[, highlight := min(accuracy) < highlight_below, by = label]
  label_dt[, any_fitted := any(any_fitted), by = label]
  name_dt = label_dt[highlight == TRUE & as.integer(depth) == 1]
  line_colours = resolve_label_colours(sort(unique(label_dt[highlight == TRUE]$label)), label_colours)

  plot = ggplot(label_dt, aes(x = depth, y = accuracy, group = label,
      linetype = ifelse(any_fitted, 'Includes fitted cells', 'Unused cells only'))) +
    geom_line(data = label_dt[highlight == FALSE], colour = 'grey70', alpha = 0.5, linewidth = 0.4) +
    geom_line(data = label_dt[highlight == TRUE], aes(colour = label), linewidth = 0.9) +
    geom_point(data = label_dt[highlight == TRUE], aes(colour = label), size = 1.6) +
    ggrepel::geom_text_repel(data = name_dt, aes(label = label, colour = label),
      nudge_x = -0.35, direction = 'y', hjust = 1, size = 3, segment.alpha = 0.4,
      show.legend = FALSE) +
    scale_colour_manual(values = line_colours, guide = 'none') +
    scale_linetype_manual(values = c(`Unused cells only` = 'solid', `Includes fitted cells` = 'dashed'),
      name = NULL) +
    scale_x_discrete(expand = expansion(add = c(2.2, 0.3))) +
    geom_hline(yintercept = highlight_below, colour = 'grey60', linetype = 'dotted') +
    xgboost_depth_y_scale(label_dt$accuracy) +
    theme_classic() +
    theme(panel.grid.major.y = element_line(colour = 'grey92', linewidth = 0.4),
      legend.position = 'bottom') +
    labs(x = 'UMIs per cell', y = 'Accuracy')
  return(plot)
}


# Tab loops of the report

# Column of the reference labels, and their plotting order and colours, for the labels or the coarse labels.
get_reference_col <- function(coarse) {
  return(if (coarse) 'coarse_true' else 'label')
}

get_label_plot_order <- function(report_data, coarse) {
  return(if (coarse) report_data$label_style$coarse_order else report_data$label_order)
}

get_label_colours <- function(report_data, coarse) {
  return(if (coarse) report_data$label_style$coarse_colours else report_data$label_style$colours)
}


# Calls render_view(coarse) for the labels and, when the label specifications define coarse labels, for
# the coarse labels, each under its own heading, e.g. heading_level 3 gives '### Labels' and '### Coarse'.
# With nested_tabs the heading starts a tabset for the views inside it.
render_label_views <- function(has_coarse, render_view, heading_level = 3, nested_tabs = FALSE) {

  for (coarse in c(FALSE, if (has_coarse) TRUE)) {
    cat('\n\n', strrep('#', heading_level), ' ', if (coarse) 'Coarse' else 'Labels',
      if (nested_tabs) ' {.tabset}', '\n\n', sep = '')
    render_view(coarse)
  }
}


# Calls render_cells(cells_dt) for the annotated cells of each cell group (train, validation, ...),
# each under its own heading. The annotated cells are those with a value in the reference label column.
render_cell_group_tabs <- function(fulldata_dt, reference_col, render_cells, heading_level = 4) {

  for (split_code in names(XGBOOST_CELL_GROUPS)) {
    cat('\n\n', strrep('#', heading_level), ' ', XGBOOST_CELL_GROUPS[split_code], '\n\n', sep = '')
    cells_dt = fulldata_dt[split == split_code & !is.na(get(reference_col))]
    if (nrow(cells_dt)) {
      render_cells(cells_dt)
    } else {
      cat('No annotated cells in this group.\n\n')
    }
  }
}


render_xgboost_pred_true_umaps <- function(report_data) {

  render_label_views(report_data$has_coarse, function(coarse) {
    print(plot_pred_true_umap(report_data$val_dt, coarse = coarse,
      label_colours = get_label_colours(report_data, coarse)))
  })
}


render_xgboost_confusion_matrices <- function(report_data) {

  render_label_views(report_data$has_coarse, nested_tabs = TRUE, render_view = function(coarse) {
    plot_order = get_label_plot_order(report_data, coarse)
    render_cell_group_tabs(report_data$fulldata_dt, get_reference_col(coarse), function(cells_dt) {
      print(plot_xgboost_confusion(cells_dt, plot_order, coarse = coarse))
    })
  })
}


render_xgboost_metrics_tables <- function(report_data) {

  render_label_views(report_data$has_coarse, nested_tabs = TRUE, render_view = function(coarse) {
    plot_order = get_label_plot_order(report_data, coarse)
    render_cell_group_tabs(report_data$fulldata_dt, get_reference_col(coarse), function(cells_dt) {
      metrics_dt = get_metrics_dt(cells_dt, coarse = coarse)
      metrics_dt[, Class := factor(Class, levels = plot_order)]
      cat(format_xgboost_metrics_table(metrics_dt[order(Class)]), '\n\n')
    })
  })
}


# Precision and recall of the validation cells, with full and zoomed axes.
render_xgboost_precision_recall <- function(report_data) {

  render_label_views(report_data$has_coarse, nested_tabs = TRUE, render_view = function(coarse) {
    metrics_dt = get_metrics_dt(report_data$val_dt, coarse = coarse)
    metrics_dt[, Class := factor(Class, levels = get_label_plot_order(report_data, coarse))]
    for (zoom in c(FALSE, TRUE)) {
      cat('\n\n####', if (zoom) 'Zoomed axes' else 'Full axes', '\n\n')
      print(plot_precision_recall(metrics_dt, get_label_colours(report_data, coarse), zoom = zoom))
    }
  })
}


# File with the evaluation summary saved by the training: for the labels it is made from the
# full-data predictions, for the coarse labels from the predictions, e.g.
# 'xgb_fulldata_predictions.csv.gz' -> 'xgb_evaluation.csv' and 'xgb_predictions.csv.gz' ->
# 'xgb_coarse_evaluation.csv'.
get_xgboost_evaluation_f <- function(predictions_f, fulldata_predictions_f, coarse) {

  if (coarse) {
    return(sub('_predictions.csv.gz$', '_coarse_evaluation.csv', predictions_f))
  }
  return(sub('_fulldata_predictions.csv.gz$', '_evaluation.csv', fulldata_predictions_f))
}


render_xgboost_evaluation_summary <- function(report_data) {

  render_label_views(report_data$has_coarse, heading_level = 4, render_view = function(coarse) {
    evaluation_f = get_xgboost_evaluation_f(report_data$predictions_f, report_data$fulldata_predictions_f, coarse)
    if (file.exists(evaluation_f)) {
      evaluation_dt = fread(evaluation_f)
      evaluation_dt[, split := XGBOOST_SPLIT_LABELS[split]]
      cat(knitr::kable(evaluation_dt, format = 'html', digits = 3), '\n\n')
    }
  })
}


# Predicted labels of every cell group, including the groups that are not evaluated; the groups
# without cells are left out unless they are evaluated groups.
render_xgboost_fulldata_umaps <- function(report_data) {

  render_label_views(report_data$has_coarse, nested_tabs = TRUE, render_view = function(coarse) {
    plot_colours = get_label_colours(report_data, coarse)
    for (split_code in names(XGBOOST_SPLIT_LABELS)) {
      cells_dt = report_data$fulldata_dt[split == split_code]
      if (!nrow(cells_dt) && !split_code %in% names(XGBOOST_CELL_GROUPS)) next
      cat('\n\n####', XGBOOST_SPLIT_LABELS[split_code],
        sprintf('(%s cells)', format(nrow(cells_dt), big.mark = ',')), '\n\n')
      if (nrow(cells_dt)) {
        print(plot_xgboost_prediction_umap(cells_dt, plot_colours, coarse = coarse))
      } else {
        cat('No cells in this group.\n\n')
      }
    }
  })
}


# The genes with the highest gain overall that have expression data, a page of them at a time.
render_xgboost_top_genes <- function(report_data, cpms_dt, n_genes = XGBOOST_TOP_GENES,
  per_page = XGBOOST_TOP_GENES_PER_PAGE) {

  top_genes_dt = report_data$gain_dt[gene_id %in% cpms_dt$gene_id][order(-gain)][1:min(n_genes, .N)]
  for (i in seq(1, nrow(top_genes_dt), by = per_page)) {
    cat('\n\n### Page', ceiling(i / per_page), '\n\n')
    selected_genes_dt = top_genes_dt[i:min(i + per_page - 1, .N)]
    print(plot_top_xgboost_genes(selected_genes_dt, cpms_dt,
      label_order = report_data$label_order, label_colours = report_data$label_style$colours))
  }
}


# The genes with the highest gain within each label, one tab per label.
render_xgboost_top_genes_by_label <- function(report_data, cpms_dt, n_genes = XGBOOST_TOP_GENES_PER_LABEL) {

  label_gain_dt = report_data$label_gain_dt
  for (lbl in intersect(report_data$label_order, unique(label_gain_dt$label))) {
    cat('\n\n###', lbl, '\n\n')
    selected_genes_dt = label_gain_dt[label == lbl & gene_id %in% cpms_dt$gene_id][order(-gain)][1:min(n_genes, .N)]
    print(plot_top_xgboost_genes(selected_genes_dt[, .(gene_id, gain, cumulative_gain_frac)], cpms_dt,
      label_order = report_data$label_order, label_colours = report_data$label_style$colours))
  }
}
