import ast
import gzip
from pathlib import Path

import polars as pl
import pytest


ROOT = Path(__file__).parents[1]


def _load_calculate_hvgs():
  # hvgs.py imports scanpy/h5py at module level, which aren't available in this test env;
  # calculate_hvgs and its helpers only need polars/gzip, so extract just those functions.
  source = (ROOT / "scripts/hvgs.py").read_text()
  tree = ast.parse(source)
  wanted = {"_process_single_group", "_process_multiple_groups", "calculate_hvgs"}
  functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in wanted]
  namespace = {"pl": pl, "gzip": gzip}
  exec(compile(ast.Module(body=functions, type_ignores=[]), "hvgs.py", "exec"), namespace)
  return namespace["calculate_hvgs"]


GENES      = ["G1", "G2", "G3", "G4", "G5", "G6"]
SYMBOLS    = ["A", "B", "C", "D", "E", "F"]
VARIANCES  = [100, 90, 80, 70, 60, 50]


def _write_stats(path):
  pl.DataFrame({
    "group"          : ["all"] * len(GENES),
    "gene_id"        : GENES,
    "variances_norm" : VARIANCES,
  }).write_csv(path)


def _write_empty_gs(path, ambient_ids):
  pl.DataFrame({
    "gene_id"    : GENES,
    "is_ambient" : [g in ambient_ids for g in GENES],
  }).write_csv(path)


def _write_gene_info(path):
  pl.DataFrame({"gene_id": GENES, "symbol": SYMBOLS}).write_csv(path, separator = "\t")


def test_ambient_gene_is_excluded_without_keep_list(tmp_path):
  calculate_hvgs = _load_calculate_hvgs()
  std_var_stats_f = tmp_path / "stats.csv"
  _write_stats(std_var_stats_f)
  empty_gs_f = tmp_path / "empty.csv"
  _write_empty_gs(empty_gs_f, ambient_ids = {"G1", "G2"})
  gene_info_f = tmp_path / "gene_info.tsv"
  _write_gene_info(gene_info_f)

  hvg_df = calculate_hvgs(
    std_var_stats_f, tmp_path / "hvg.csv.gz", "all", None, 3, gene_info_f, empty_gs_f = empty_gs_f)

  selected = set(hvg_df.filter(pl.col("highly_variable"))["gene_id"])
  assert selected == {"G3", "G4", "G5"}


def test_keep_ambient_from_file_protects_gene_id(tmp_path):
  calculate_hvgs = _load_calculate_hvgs()
  std_var_stats_f = tmp_path / "stats.csv"
  _write_stats(std_var_stats_f)
  empty_gs_f = tmp_path / "empty.csv"
  _write_empty_gs(empty_gs_f, ambient_ids = {"G1", "G2"})
  keep_f = tmp_path / "keep.csv"
  pl.DataFrame({"gene_id": ["G1"]}).write_csv(keep_f)
  gene_info_f = tmp_path / "gene_info.tsv"
  _write_gene_info(gene_info_f)

  hvg_df = calculate_hvgs(
    std_var_stats_f, tmp_path / "hvg.csv.gz", "all", None, 3, gene_info_f,
    empty_gs_f = empty_gs_f, keep_ambient_gs_f = keep_f)

  selected = set(hvg_df.filter(pl.col("highly_variable"))["gene_id"])
  assert selected == {"G1", "G3", "G4"}


def test_keep_ambient_from_file_protects_symbol_via_gene_info(tmp_path):
  calculate_hvgs = _load_calculate_hvgs()
  std_var_stats_f = tmp_path / "stats.csv"
  _write_stats(std_var_stats_f)
  empty_gs_f = tmp_path / "empty.csv"
  _write_empty_gs(empty_gs_f, ambient_ids = {"G1", "G2"})
  keep_f = tmp_path / "keep.csv"
  pl.DataFrame({"symbol": ["A"]}).write_csv(keep_f)  # A == G1
  gene_info_f = tmp_path / "gene_info.tsv"
  _write_gene_info(gene_info_f)

  hvg_df = calculate_hvgs(
    std_var_stats_f, tmp_path / "hvg.csv.gz", "all", None, 3, gene_info_f,
    empty_gs_f = empty_gs_f, keep_ambient_gs_f = keep_f)

  selected = set(hvg_df.filter(pl.col("highly_variable"))["gene_id"])
  assert selected == {"G1", "G3", "G4"}


def test_exclude_from_file_symbol_column_is_translated_to_gene_id(tmp_path):
  # regression test: a symbol-column exclude file used to silently no-op, since stats are
  # keyed by gene_id and the symbol values were never translated before matching
  calculate_hvgs = _load_calculate_hvgs()
  std_var_stats_f = tmp_path / "stats.csv"
  _write_stats(std_var_stats_f)
  exc_gs_f = tmp_path / "exclude.csv"
  pl.DataFrame({"symbol": ["D"]}).write_csv(exc_gs_f)  # D == G4
  gene_info_f = tmp_path / "gene_info.tsv"
  _write_gene_info(gene_info_f)

  hvg_df = calculate_hvgs(
    std_var_stats_f, tmp_path / "hvg.csv.gz", "all", None, 3, gene_info_f, exc_gs_f = exc_gs_f)

  selected = set(hvg_df.filter(pl.col("highly_variable"))["gene_id"])
  assert "G4" not in selected
  assert selected == {"G1", "G2", "G3"}
