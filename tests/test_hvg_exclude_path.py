from pathlib import Path

import polars as pl
import pytest

from scripts.scprocess_utils import _check_hvg_parameters


def _make_config(proj_dir, exclude_f = None, keep_f = None):
  # no ambient-gene detection and the 'all' method, so only the exclusion/keep files are checked
  gene_info_f = proj_dir / 'gene_info.tsv'
  pl.DataFrame({'gene_id': ['G1', 'G2'], 'symbol': ['A', 'B']}).write_csv(gene_info_f, separator = '\t')

  hvg = {'hvg_method': 'all', 'hvg_exclude_ambient_genes': False, 'hvg_chunk_size': 10}
  if exclude_f is not None:
    hvg['hvg_exclude_from_file'] = exclude_f
  if keep_f is not None:
    hvg['hvg_keep_ambient_from_file'] = keep_f

  return {
    'project'       : {'proj_dir': proj_dir},
    'multiplexing'  : {'demux_type': 'none'},
    'mapping_af'    : {'gene_info_f': gene_info_f},
    'hvg'           : hvg,
  }


def test_relative_exclude_file_is_resolved_from_project_dir(tmp_path):
  pl.DataFrame({'symbol': ['A']}).write_csv(tmp_path / 'exclude.csv')

  config = _check_hvg_parameters(_make_config(tmp_path, exclude_f = 'exclude.csv'))

  assert Path(config['hvg']['hvg_exclude_from_file']) == tmp_path / 'exclude.csv'


def test_relative_keep_ambient_file_is_resolved_from_project_dir(tmp_path):
  pl.DataFrame({'symbol': ['B']}).write_csv(tmp_path / 'keep.csv')

  config = _check_hvg_parameters(_make_config(tmp_path, keep_f = 'keep.csv'))

  assert Path(config['hvg']['hvg_keep_ambient_from_file']) == tmp_path / 'keep.csv'


def test_overlap_in_same_column_type_is_rejected(tmp_path):
  pl.DataFrame({'gene_id': ['G1']}).write_csv(tmp_path / 'exclude.csv')
  pl.DataFrame({'gene_id': ['G1']}).write_csv(tmp_path / 'keep.csv')

  with pytest.raises(ValueError, match = 'must not overlap'):
    _check_hvg_parameters(_make_config(tmp_path, exclude_f = 'exclude.csv', keep_f = 'keep.csv'))


def test_overlap_across_differing_column_types_is_rejected(tmp_path):
  # exclude file uses gene_id, keep file uses symbol -- same gene (G1 <-> A) via gene_info_f
  pl.DataFrame({'gene_id': ['G1']}).write_csv(tmp_path / 'exclude.csv')
  pl.DataFrame({'symbol': ['A']}).write_csv(tmp_path / 'keep.csv')

  with pytest.raises(ValueError, match = 'must not overlap'):
    _check_hvg_parameters(_make_config(tmp_path, exclude_f = 'exclude.csv', keep_f = 'keep.csv'))


def test_no_overlap_across_differing_column_types_is_accepted(tmp_path):
  pl.DataFrame({'gene_id': ['G1']}).write_csv(tmp_path / 'exclude.csv')
  pl.DataFrame({'symbol': ['B']}).write_csv(tmp_path / 'keep.csv')

  config = _check_hvg_parameters(_make_config(tmp_path, exclude_f = 'exclude.csv', keep_f = 'keep.csv'))

  assert Path(config['hvg']['hvg_exclude_from_file']) == tmp_path / 'exclude.csv'
  assert Path(config['hvg']['hvg_keep_ambient_from_file']) == tmp_path / 'keep.csv'
