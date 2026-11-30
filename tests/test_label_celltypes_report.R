# Labelling report helpers: label styles from specification tables, Labels /
# Grouped labels tables and colours for many categories.
suppressPackageStartupMessages(library(data.table))
source('scripts/utils.R')
source('scripts/label_celltypes.R')

# A label_celltypes entry's specification tables give order, colours and grouping;
# an entry without them (empty paths) has no explicit style.
specs_dir = tempfile(); dir.create(specs_dir)
specs_f   = file.path(specs_dir, 'm2_label_specs.csv')
coarse_f  = file.path(specs_dir, 'm2_coarse_label_specs.csv')
fwrite(data.table(label = c('Neuron A', 'Astrocyte', 'Oligodendrocyte'),
  colour = c('#111111', '#222222', '#333333'), coarse_label = c('Neuron', 'Glia', 'Glia')), specs_f)
fwrite(data.table(coarse_label = c('Neuron', 'Glia'), coarse_colour = c('#444444', '#555555')), coarse_f)

style       = resolve_label_style(NULL, character(), specs_f, coarse_f)
empty_style = resolve_label_style(NULL, character(), '', '')
stopifnot(identical(style$order, c('Neuron A', 'Astrocyte', 'Oligodendrocyte')),
  identical(unname(style$colours[c('Astrocyte', 'Neuron A')]), c('#222222', '#111111')),
  identical(style$coarse_order, c('Neuron', 'Glia')),
  identical(unname(style$mapping[['Oligodendrocyte']]), 'Glia'),
  length(empty_style$order) == 0, length(empty_style$mapping) == 0)

# The grouped table holds only the grouped columns, under the standard names
guesses_dt = data.table(cell_id = c('c1', 'c2', 'c3'),
  predicted_label_naive = c('Neuron A', 'Astrocyte', 'Oligodendrocyte'),
  predicted_label_agg = c('Neuron A', 'Astrocyte', 'Astrocyte'),
  coarse_predicted_label_naive = c('Neuron', 'Glia', 'Glia'),
  coarse_predicted_label_agg = c('Neuron', 'Glia', 'Glia'))
views = get_label_views(guesses_dt, style)
stopifnot(identical(names(views), c('Labels', 'Grouped labels')),
  identical(names(views[['Grouped labels']]$labels_dt), c('cell_id', 'predicted_label_naive', 'predicted_label_agg')),
  setequal(views[['Grouped labels']]$labels_dt$predicted_label_naive, c('Neuron', 'Glia')))
grouped_table = calc_labels_table(views[['Grouped labels']]$labels_dt, label_order = style$coarse_order)
stopifnot(identical(as.character(grouped_table[[1]]), c('Neuron', 'Glia')),
  identical(names(get_label_views(guesses_dt[, 1:3], style)), 'Labels'))

# Colours repeat nice_cols once it runs out, and supplied colours win
many = paste0('cl', 1:(length(nice_cols) + 2))
cols = resolve_label_colours(many, c(cl2 = '#000000'))
stopifnot(identical(unname(cols[length(nice_cols) + 1]), nice_cols[[1]]), cols[['cl2']] == '#000000')
# Headings: a tabset with one tab per view only when there are grouped labels
two = capture.output({ cat_label_views_heading('scprocess, m2', views, level = 3); cat_label_view_tab('Labels', views, level = 3) })
one = capture.output({ cat_label_views_heading('scprocess, m2', views['Labels'], level = 3); cat_label_view_tab('Labels', views['Labels'], level = 3) })
stopifnot(identical(two[nzchar(two)], c('### scprocess, m2 {.tabset}', '#### Labels')),
  identical(one[nzchar(one)], '### scprocess, m2'))
# Report preparation fills grouped labels from the style's mapping without
# changing the loaded predictions, and leaves unrecognised labels available.
raw_guesses = guesses_dt[, 1:3]
raw_guesses[3, predicted_label_naive := 'unmapped']
original_guesses = copy(raw_guesses)
prepared = prepare_label_report_views(raw_guesses, style)
stopifnot(identical(raw_guesses, original_guesses),
  identical(prepared[['Grouped labels']]$labels_dt$predicted_label_naive,
    c('Neuron', 'Glia', 'unmapped')),
  identical(prepared[['Labels']]$colours, style$colours),
  identical(names(prepare_label_report_views(raw_guesses, empty_style)), 'Labels'))

# The cluster UMAP identifies groups at their centres and suppresses its legend.
umap_dt = data.table(cell_id = c('c1', 'c2', 'c3'), UMAP1 = c(0, 1, 2), UMAP2 = c(0, 2, 1))
clusters_dt = data.table(cell_id = umap_dt$cell_id, cluster = c('cl1', 'cl1', 'cl2'))
g = plot_umap_labels(umap_dt, clusters_dt, 'clusters',
  label_clusters = TRUE, show_legend = FALSE)
stopifnot(identical(g$theme$legend.position, 'none'),
  any(vapply(g$layers, function(layer) inherits(layer$geom, 'GeomText'), logical(1))))
message('SUCCESS: label styles, grouped label tables, view headings and cluster UMAP')
