"""PAGA tables saved by integration: one row per cluster and one per connected pair of clusters.

Needs scanpy, so it runs in the integration environment and is skipped elsewhere."""
import numpy as np
import pandas as pd
import polars as pl
import pytest
import scipy.sparse as sp

scanpy = pytest.importorskip('scanpy')
anndata = pytest.importorskip('anndata')

from scripts import integration


def _three_groups_adata():
  # three neighbouring groups of 40 cells in 5 dimensions; RNA_snn_res.1 has a single cluster
  rng    = np.random.default_rng(1)
  centres = np.array([[0] * 5, [2] * 5, [4] * 5], dtype = float)
  X      = np.vstack([rng.normal(centre, 1, size = (40, 5)) for centre in centres])
  groups = np.repeat(['0', '1', '2'], 40)
  cells  = [f'c{i}' for i in range(120)]
  obs    = pd.DataFrame({'cell_id': cells, 'RNA_snn_res.0.5': pd.Categorical(groups),
    'RNA_snn_res.1': pd.Categorical(['0'] * 120)}, index = cells)
  adata  = anndata.AnnData(X = X, obs = obs)
  scanpy.pp.neighbors(adata, n_neighbors = 10, use_rep = 'X')

  # the integration table names clusters differently from Leiden, e.g. '1' -> 'cl01'
  names  = {'0': 'cl03', '1': 'cl01', '2': 'cl02'}
  int_df = pl.DataFrame({'cell_id': cells, 'RNA_snn_res.0.5': [names[g] for g in groups],
    'RNA_snn_res.1': ['cl01'] * 120})
  return adata, int_df


def test_paga_tables_for_each_resolution(tmp_path):
  adata, int_df = _three_groups_adata()
  nodes_df, edges_df = integration._calc_paga_tables(adata, ['0.5', '1'], int_df)

  # nodes: every cluster of every resolution, named as in the integration table, with its size
  assert nodes_df.columns == ['cluster_res', 'cluster', 'n_cells', 'paga_x', 'paga_y']
  res_05 = nodes_df.filter(nodes_df['cluster_res'] == 'RNA_snn_res.0.5')
  assert res_05['cluster'].to_list() == ['cl01', 'cl02', 'cl03']
  assert res_05['n_cells'].to_list() == [40, 40, 40]
  assert nodes_df.filter(nodes_df['cluster_res'] == 'RNA_snn_res.1')['cluster'].to_list() == ['cl01']

  # neighbouring groups are connected: Leiden '1' (cl01) lies between '0' (cl03) and '2' (cl02)
  tree_pairs = edges_df.filter(edges_df['in_tree']).select('cluster_1', 'cluster_2').rows()
  assert sorted(tree_pairs) == [('cl01', 'cl02'), ('cl01', 'cl03')]

  # edges: pairs listed once, connectivity between 0 and 1, a spanning tree of n - 1 pairs
  assert edges_df.columns == ['cluster_res', 'cluster_1', 'cluster_2', 'connectivity', 'in_tree']
  assert set(edges_df['cluster_res'].to_list()) == {'RNA_snn_res.0.5'}
  assert all(a < b for a, b in zip(edges_df['cluster_1'].to_list(), edges_df['cluster_2'].to_list()))
  assert edges_df['connectivity'].is_between(0, 1).all()
  assert edges_df['in_tree'].sum() == 2

  # written only when both paths are given
  integration._write_paga_tables(adata, ['0.5'], int_df, tmp_path / 'nodes.csv', tmp_path / 'edges.csv')
  assert (tmp_path / 'nodes.csv').read_text().startswith('cluster_res,cluster,n_cells')
  with pytest.raises(ValueError, match = 'must be given together'):
    integration._write_paga_tables(adata, ['0.5'], int_df, tmp_path / 'nodes.csv', None)


def test_paga_tables_handle_zero_connectivity_between_clusters(monkeypatch):
  """>=2 clusters with zero PAGA connectivity between any pair (e.g. small, sparsely connected
  clusters) must not crash. scanpy.pl.paga's layout step hits an upstream AttributeError
  ('csr_matrix' object has no attribute 'ravel') when the connectivity graph is all-zero, since
  fancy-indexing an empty selection out of a csr_matrix returns another csr_matrix rather than
  the np.matrix its dematrix() compat shim knows how to unwrap."""
  adata, int_df = _three_groups_adata()

  real_tl_paga = scanpy.tl.paga

  def force_zero_connectivity(ad, groups):
    real_tl_paga(ad, groups = groups)
    n = ad.uns['paga']['connectivities'].shape[0]
    ad.uns['paga']['connectivities'] = sp.csr_matrix((n, n))

  monkeypatch.setattr(scanpy.tl, 'paga', force_zero_connectivity)

  nodes_df, edges_df = integration._calc_paga_tables(adata, ['0.5'], int_df)

  # same shape of result as the single-cluster case: nodes only, placed at the origin
  assert nodes_df['cluster'].to_list() == ['cl01', 'cl02', 'cl03']
  assert nodes_df['n_cells'].to_list() == [40, 40, 40]
  assert (nodes_df['paga_x'] == 0.0).all()
  assert (nodes_df['paga_y'] == 0.0).all()
  assert edges_df.height == 0


def test_paga_tables_handle_connectivities_below_scanpys_plot_threshold(monkeypatch):
  """Raw connectivities can be nonzero everywhere yet still all fall below the 0.01 threshold
  scanpy.pl.paga applies to its own copy before laying out the graph (scanpy/plotting/_tools/
  paga.py: `adjacency_solid.data[adjacency_solid.data < threshold] = 0; eliminate_zeros()`,
  default threshold 0.01). That leaves scanpy.pl.paga with the same all-zero adjacency crash as
  the zero-connectivity case above, even though a naive check of the raw connectivities' nnz
  would say edges are present."""
  adata, int_df = _three_groups_adata()

  real_tl_paga = scanpy.tl.paga

  def force_weak_connectivity(ad, groups):
    real_tl_paga(ad, groups = groups)
    conn = sp.csr_matrix(ad.uns['paga']['connectivities']).tocoo()
    weak = sp.csr_matrix(
      (np.full(conn.nnz, 0.005), (conn.row, conn.col)), shape = conn.shape)
    ad.uns['paga']['connectivities'] = weak

  monkeypatch.setattr(scanpy.tl, 'paga', force_weak_connectivity)

  nodes_df, edges_df = integration._calc_paga_tables(adata, ['0.5'], int_df)

  assert nodes_df['cluster'].to_list() == ['cl01', 'cl02', 'cl03']
  assert nodes_df['n_cells'].to_list() == [40, 40, 40]
  assert (nodes_df['paga_x'] == 0.0).all()
  assert (nodes_df['paga_y'] == 0.0).all()
  assert edges_df.height == 0
