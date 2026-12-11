"""Extract one multiplexed sample from an alevin-fry pool count matrix.

For flex and OCM runs simpleaf quantifies a whole pool in one go, so the count
matrix covers every barcode of every sample in that pool. These matrices get very
large: a 24-sample flex pool can reach ~1.6e7 barcodes and >2e9 nonzeros, which is
more than the 2^31 - 1 that R's Matrix package can index. fishpond::loadFry
therefore cannot read the pool at all, no matter how much memory it is given.

This module streams the MatrixMarket file instead, keeps only the entries whose
barcode belongs to the requested sample, and writes those counts out in CellRanger
v3 h5 format, which is the layout DropletUtils::write10xCounts(version = "3")
produces and the rest of the pipeline already expects.
"""

import argparse
import io
import os

import h5py
import numpy as np
import polars as pl
from scipy.sparse import coo_matrix

# bytes of the matrix read and parsed at a time. Feeding polars explicit chunks
# rather than a path keeps the resident set flat: read_csv on a 21 GB file maps the
# whole thing, and a scheduler that counts those pages will kill the job.
CHUNK_BYTES = 256 * 1024 * 1024


def _read_mtx_header(mtx_f):
  """dimensions declared by the MatrixMarket banner, and where the entries start"""
  with open(mtx_f, 'rb') as fh:
    banner = fh.readline()
    if not banner.startswith(b'%%MatrixMarket matrix coordinate'):
      raise ValueError(f'{mtx_f} is not a coordinate MatrixMarket file: {banner.strip()!r}')
    line = fh.readline()
    while line.startswith(b'%'):
      line = fh.readline()
    n_rows, n_cols, n_nnz = (int(x) for x in line.split())
    data_offset = fh.tell()

  return (n_rows, n_cols, n_nnz), data_offset


def get_ocm_overhang(ocm_id, ocm_overhang_f):
  """first overhang sequence registered for an OCM barcode id"""
  overhangs = pl.read_csv(ocm_overhang_f, has_header=False,
    new_columns=['oh1', 'oh2', 'ob_id'])
  row = overhangs.filter(pl.col('ob_id') == ocm_id)
  if row.height != 1:
    raise ValueError(f"OCM ID '{ocm_id}' not found in overhang map: {ocm_overhang_f}")

  return row['oh1'].item()


def _select_sample_rows(bcs, mode, sample_key):
  """mask over the pool barcodes for this sample, plus the barcodes to write out"""
  if mode == 'flex':
    # rows are named '<probe_id>_<barcode>'
    prefix = f'{sample_key}_'
    mask   = bcs.str.starts_with(prefix)
    names  = bcs.filter(mask).str.slice(len(prefix))
  else:
    # OCM: 2bp overhang at positions 8-9 of the barcode, 1-based as in mapping.R
    mask   = bcs.str.slice(7, 2) == sample_key
    names  = bcs.filter(mask)

  return mask.to_numpy(), names.to_list()


def _make_unique(names, sep='_dup'):
  """R's make.unique(): second and later copies get sep plus a running index"""
  counts, out = {}, []
  for n in names:
    seen = counts.get(n)
    if seen is None:
      counts[n] = 0
      out.append(n)
    else:
      counts[n] = seen + 1
      out.append(f'{n}{sep}{seen + 1}')

  return out


def _read_pool_features(cols_f):
  """map alevin-fry's USA columns onto <gene>_S / <gene>_U / <gene>_A feature rows

  alevin-fry suffixes the unspliced and ambiguous columns with '-U' and '-A' and
  leaves the spliced ones bare. fishpond::loadFry splits them into three assays
  that mapping.R rbinds in S, U, A order, so reproduce that layout here.
  """
  cols   = pl.read_csv(cols_f, has_header=False, new_columns=['col'])['col'].to_list()
  blocks = {'S': [], 'U': [], 'A': []}
  for i, col in enumerate(cols):
    if col.endswith('-U'):
      blocks['U'].append((i, col[:-2]))
    elif col.endswith('-A'):
      blocks['A'].append((i, col[:-2]))
    else:
      blocks['S'].append((i, col))

  genes = [g for _, g in blocks['S']]
  for suffix in ('U', 'A'):
    if [g for _, g in blocks[suffix]] != genes:
      raise ValueError(f"'-{suffix}' columns in {cols_f} don't match the spliced columns")

  # column j of the pool matrix becomes row col_to_feature[j] of the h5
  n_genes        = len(genes)
  col_to_feature = np.full(len(cols), -1, dtype=np.int32)
  features       = []
  for offset, suffix in enumerate(('S', 'U', 'A')):
    for k, (j, _) in enumerate(blocks[suffix]):
      col_to_feature[j] = offset * n_genes + k
    features.extend(f'{g}_{suffix}' for g in genes)

  if (col_to_feature < 0).any():
    raise ValueError(f'could not assign every column of {cols_f} to an S / U / A block')

  return features, col_to_feature


def _iter_mtx_chunks(mtx_f, data_offset):
  """parse the matrix entries a chunk at a time, never holding the whole file"""
  schema = {'row': pl.Int32, 'col': pl.Int32, 'val': pl.Float64}
  with open(mtx_f, 'rb') as fh:
    fh.seek(data_offset)
    tail = b''
    while True:
      block = fh.read(CHUNK_BYTES)
      if not block:
        break
      # entries must not be split across chunks: keep the partial last line back
      block    = tail + block
      cut      = block.rfind(b'\n') + 1
      block, tail = block[:cut], block[cut:]
      if block:
        yield pl.read_csv(io.BytesIO(block), separator=' ', has_header=False,
          new_columns=list(schema), schema_overrides=schema)

    if tail.strip():
      yield pl.read_csv(io.BytesIO(tail), separator=' ', has_header=False,
        new_columns=list(schema), schema_overrides=schema)


def _stream_sample_entries(mtx_f, data_offset, row_to_local, col_to_feature, n_nnz):
  """collect the (feature, barcode, count) entries of one sample from the pool"""
  local_ls, feat_ls, val_ls, n_seen = [], [], [], 0
  for chunk in _iter_mtx_chunks(mtx_f, data_offset):
    local = row_to_local[chunk['row'].to_numpy() - 1]
    keep  = local >= 0
    if keep.any():
      local_ls.append(local[keep])
      feat_ls.append(col_to_feature[chunk['col'].to_numpy()[keep] - 1])
      val_ls.append(chunk['val'].to_numpy()[keep])
    n_seen += chunk.height

  if n_seen != n_nnz:
    raise ValueError(f'read {n_seen:,} entries from {mtx_f}, banner declares {n_nnz:,}')

  # concatenate one array at a time, dropping the parts as they are consumed
  out = []
  for parts, dtype in ((local_ls, np.int32), (feat_ls, np.int32), (val_ls, np.float64)):
    out.append(np.concatenate(parts) if parts else np.empty(0, dtype))
    parts.clear()

  return out


def _write_10x_h5(h5_f, mat, barcodes, features):
  """write a CSC matrix as CellRanger v3 h5, as write10xCounts(version = '3') does"""
  os.makedirs(os.path.dirname(h5_f), exist_ok=True)
  n_feats, n_bcs = mat.shape
  # per-sample matrices sit well inside int32, but never silently truncate
  idx_dtype = np.int64 if mat.nnz > np.iinfo(np.int32).max else np.int32
  gzip_kw   = {'compression': 'gzip', 'compression_opts': 6}

  with h5py.File(h5_f, 'w') as h5:
    h5.attrs['filetype']              = 'matrix'
    h5.attrs['version']               = np.array([2], dtype=np.int32)
    h5.attrs['chemistry_description'] = "Single Cell 3' v3"
    h5.attrs['library_ids']           = 'custom'
    h5.attrs['original_gem_groups']   = np.array([1], dtype=np.int32)

    grp = h5.create_group('matrix')
    grp.create_dataset('barcodes', data=np.array(barcodes, dtype='S'), **gzip_kw)
    grp.create_dataset('data',     data=mat.data.astype(np.float64), **gzip_kw)
    grp.create_dataset('indices',  data=mat.indices.astype(idx_dtype), **gzip_kw)
    grp.create_dataset('indptr',   data=mat.indptr.astype(idx_dtype), **gzip_kw)
    grp.create_dataset('shape',    data=np.array([n_feats, n_bcs], dtype=np.int32), **gzip_kw)

    feats   = grp.create_group('features')
    feat_ids = np.array(features, dtype='S')
    feats.create_dataset('_all_tag_keys', data=np.array(['genome'], dtype='S'), **gzip_kw)
    feats.create_dataset('id',            data=feat_ids, **gzip_kw)
    feats.create_dataset('name',          data=feat_ids, **gzip_kw)
    feats.create_dataset('feature_type',
      data=np.array(['Gene Expression'] * n_feats, dtype='S'), **gzip_kw)
    feats.create_dataset('genome', data=np.array(['unknown'] * n_feats, dtype='S'), **gzip_kw)


def extract_pool_sample_to_h5(fry_dir, h5_f, sample_key, mode='flex'):
  """write the counts of one multiplexed sample from a pool quant to a 10x h5"""
  alevin_dir = os.path.join(fry_dir, 'alevin')
  mtx_f      = os.path.join(alevin_dir, 'quants_mat.mtx')
  rows_f     = os.path.join(alevin_dir, 'quants_mat_rows.txt')
  cols_f     = os.path.join(alevin_dir, 'quants_mat_cols.txt')

  (n_rows, n_cols, n_nnz), data_offset = _read_mtx_header(mtx_f)
  print(f'pool matrix: {n_rows:,} barcodes x {n_cols:,} columns, {n_nnz:,} nonzeros')

  # find the rows belonging to this sample
  bcs = pl.read_csv(rows_f, has_header=False, new_columns=['bc'])['bc']
  if bcs.len() != n_rows:
    raise ValueError(f'{rows_f} has {bcs.len():,} barcodes, {mtx_f} declares {n_rows:,}')
  mask, barcodes = _select_sample_rows(bcs, mode, sample_key)
  del bcs

  n_sel = len(barcodes)
  if n_sel == 0:
    raise ValueError(f"no barcodes in {rows_f} belong to sample '{sample_key}' ({mode})")
  print(f"sample '{sample_key}': {n_sel:,} of {n_rows:,} pool barcodes")

  # unassigned reads can leave the same barcode in the pool more than once
  n_dups = n_sel - len(set(barcodes))
  if n_dups > 0:
    print(f'making {n_dups:,} duplicate barcodes unique')
    barcodes = _make_unique(barcodes)

  row_to_local = np.full(n_rows, -1, dtype=np.int32)
  row_to_local[np.flatnonzero(mask)] = np.arange(n_sel, dtype=np.int32)
  del mask

  features, col_to_feature = _read_pool_features(cols_f)
  if len(col_to_feature) != n_cols:
    raise ValueError(f'{cols_f} has {len(col_to_feature):,} columns, {mtx_f} declares {n_cols:,}')

  local, feats, vals = _stream_sample_entries(mtx_f, data_offset, row_to_local,
    col_to_feature, n_nnz)
  print(f'{len(vals):,} of {n_nnz:,} pool entries belong to this sample')
  del row_to_local

  mat = coo_matrix((vals, (feats, local)), shape=(len(features), n_sel)).tocsc()
  mat.sum_duplicates()
  del local, feats, vals

  # drop empty droplets, as make_alevin_h5 does for the unmultiplexed assays
  keep = np.asarray(mat.sum(axis=0)).ravel() > 0
  if not keep.all():
    mat      = mat[:, keep]
    barcodes = [b for b, k in zip(barcodes, keep) if k]
  print(f'number of barcodes kept: {mat.shape[1]:,}')

  _write_10x_h5(h5_f, mat, barcodes, features)
  print(f'wrote {h5_f}')


if __name__ == "__main__":
  parser = argparse.ArgumentParser()
  subparsers = parser.add_subparsers(dest='command', required=True)

  p_split = subparsers.add_parser('extract_pool_sample_to_h5')
  p_split.add_argument("fry_dir", type=str)
  p_split.add_argument("h5_f", type=str)
  p_split.add_argument("--probe_id", type=str, default=None)
  p_split.add_argument("--ocm_id", type=str, default=None)
  p_split.add_argument("--ocm_overhang_f", type=str, default=None)

  args = parser.parse_args()

  if args.command == 'extract_pool_sample_to_h5':
    if args.probe_id:
      mode, sample_key = 'flex', args.probe_id
    elif args.ocm_id:
      mode, sample_key = 'ocm', get_ocm_overhang(args.ocm_id, args.ocm_overhang_f)
    else:
      raise ValueError('one of --probe_id or --ocm_id is required')

    extract_pool_sample_to_h5(args.fry_dir, args.h5_f, sample_key, mode=mode)
