#!/usr/bin/env Rscript
# PAGA graph in the integration reports: weak edges are not drawn, node colours follow the
# cluster colours of plot_umap_cluster, and node size is sqrt(cells) on a scale from zero.
# Usage: Rscript --vanilla tests/test_paga_report.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source('scripts/utils.R')
source('scripts/integration.R')

nodes_dt = data.table(cluster_res = 'RNA_snn_res.0.5', cluster = c('cl03', 'cl01', 'cl02'),
  n_cells = c(30L, 100L, 50L), paga_x = c(1, 0, 0.5), paga_y = c(0, 0, 1))
edges_dt = data.table(cluster_res = 'RNA_snn_res.0.5', cluster_1 = c('cl01', 'cl01', 'cl02'),
  cluster_2 = c('cl02', 'cl03', 'cl03'), connectivity = c(0.8, 0.3, 0.01), in_tree = c(TRUE, FALSE, FALSE))
other_res = copy(nodes_dt)[, cluster_res := 'RNA_snn_res.1']

g     = plot_paga_graph(rbind(nodes_dt, other_res), edges_dt, 'RNA_snn_res.0.5')
built = ggplot_build(g)

# one resolution only; the edge below PAGA_MIN_CONNECTIVITY is dropped
segments = g$layers[[1]]$data
stopifnot(nrow(g$layers[[2]]$data) == 3,
  nrow(segments) == 2,
  all(segments$connectivity >= PAGA_MIN_CONNECTIVITY))

# size: sqrt(cells) from zero, legend on a geometric scale up to the largest cluster (100 cells)
size_scale = g$scales$get_scales('size')
stopifnot(identical(size_scale$limits, c(0, NA)),
  identical(rlang::quo_text(g$layers[[2]]$mapping$size), 'sqrt(n_cells)'),
  isTRUE(all.equal(size_scale$breaks, sqrt(c(1, 3, 10, 30, 100)))),
  identical(size_scale$labels, c('1', '3', '10', '30', '100')),
  identical(.geometric_breaks(14000), c(100, 300, 1000, 3000, 10000)),
  identical(.short_count_labels(c(300, 3000, 2e6)), c('300', '3k', '2M')))

# node colours: nice_cols in sorted cluster order, as for the cluster UMAP
fills = setNames(built$data[[2]]$fill, as.character(g$layers[[2]]$data$cluster))
stopifnot(identical(unname(fills[c('cl01', 'cl02', 'cl03')]), nice_cols[1:3]))
message('SUCCESS: PAGA graph edges, sizes and cluster colours')
