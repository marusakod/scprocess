"""PAGA tables saved by integration: one row per cluster and one per connected pair of clusters.

Needs scanpy, so it runs in the integration environment and is skipped elsewhere."""
import numpy as np
import pandas as pd
import polars as pl
import pytest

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
