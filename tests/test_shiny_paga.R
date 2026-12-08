suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

source("scripts/shiny.R")
source("resources/shiny/constants.R")
source("resources/shiny/utils/plots_clusters.R")

# PAGA tables for two resolutions; only RNA_snn_res.0.5 is used by the app here.
# Nodes are deliberately unsorted, and cl01 and cl03 are not connected.
tmp_dir = tempfile("shiny_paga_")
dir.create(tmp_dir)
nodes_f = file.path(tmp_dir, "paga_nodes.csv")
edges_f = file.path(tmp_dir, "paga_edges.csv")
fwrite(data.table(
  cluster_res = c(rep("RNA_snn_res.0.5", 3), "RNA_snn_res.1"),
  cluster     = c("cl02", "cl03", "cl01", "cl01"),
  n_cells     = c(200L, 50L, 1000L, 1250L),
  paga_x      = c(1.5, 2.5, 0.5, 0.5),
  paga_y      = c(0.5, 1.5, 0.5, 0.5)
), nodes_f)
fwrite(data.table(
  cluster_res  = c("RNA_snn_res.0.5", "RNA_snn_res.0.5", "RNA_snn_res.1"),
  cluster_1    = c("cl01", "cl02", "cl01"),
  cluster_2    = c("cl02", "cl03", "cl02"),
  connectivity = c(0.4, 0.1, 0.9)
), edges_f)

clusters = c("cl01", "cl02", "cl03")
paga_ls  = .make_shiny_paga(nodes_f, edges_f, "RNA_snn_res.0.5", c("cl03", "cl01", "cl02"))
mat_dt   = paga_ls$mat
pos_dt   = paga_ls$pos
conn_mat = as.matrix(mat_dt[, clusters, with = FALSE])

# rows and columns in sorted cluster order, as the app requires
stopifnot(
  identical(mat_dt$cluster, clusters),
  identical(colnames(mat_dt), c("cluster", "n_cells", clusters)),
  identical(pos_dt$cluster, clusters),
  identical(mat_dt$n_cells, c(1000L, 200L, 50L)),
  identical(pos_dt$paga1, c(0.5, 1.5, 2.5)),
  identical(pos_dt$paga2, c(0.5, 0.5, 1.5))
)

# each stored pair fills both halves; unconnected pairs and the diagonal are zero
stopifnot(
  isSymmetric(unname(conn_mat)),
  conn_mat[1, 2] == 0.4,
  conn_mat[2, 3] == 0.1,
  conn_mat[1, 3] == 0,
  all(diag(conn_mat) == 0)
)

# PAGA clusters must be the clusters the app shows
mismatch = tryCatch(
  .make_shiny_paga(nodes_f, edges_f, "RNA_snn_res.0.5", c("cl01", "cl02")),
  error = function(e) conditionMessage(e)
)
stopifnot(is.character(mismatch), grepl("differ from the clusters", mismatch))

# the app converts clusters to factors before plotting; the plot must build
mat_dt$cluster = factor(mat_dt$cluster, levels = clusters)
pos_dt$cluster = factor(pos_dt$cluster, levels = clusters)
col_pal = setNames(c("#1b9e77", "#d95f02", "#7570b3"), clusters)
g = plot_cluster_paga(pos_dt, mat_dt, weight_cut = SHINY_PAGA_WEIGHT_CUT, col_pal = col_pal)
built = ggplot_build(g)
stopifnot(
  nrow(built$data[[1]]) == 4,
  nrow(built$data[[2]]) == 3
)

cat("shiny PAGA tables: OK\n")
