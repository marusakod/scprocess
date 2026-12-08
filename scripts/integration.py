import h5py
import numpy as np
import argparse
import re
import gzip
import gc
import warnings
import scipy.sparse as sp
from scipy.sparse import csc_matrix, csr_matrix, hstack
import anndata as ad
import polars as pl

import math
import statistics


def _get_h5_barcodes(h5_f):
  """Read only the ordered barcode vector from a 10x HDF5 matrix."""
  with h5py.File(h5_f, 'r') as f:
    return [b.decode('utf-8') for b in f['matrix/barcodes'][:]]


def _adata_from_precomputed_pca(precomputed_pca_f, cells_df):
  """Create a minimal AnnData while enforcing the declared PCA cell order."""
  pca_df = pl.read_csv(precomputed_pca_f)
  if 'cell_id' not in pca_df.columns:
    raise KeyError("precomputed PCA file has no cell_id column")
  pca_cols = [c for c in pca_df.columns if c.startswith('pca_')]
  if not pca_cols:
    raise ValueError("precomputed PCA file has no pca_* columns")
  if pca_df['cell_id'].n_unique() != pca_df.height:
    raise ValueError("precomputed PCA file contains duplicate cell IDs")

  pca_cells = pca_df['cell_id'].to_list()
  metadata_cells = cells_df['cell_id'].to_list()
  if pca_cells != metadata_cells:
    raise ValueError("precomputed PCA and cell metadata orders do not match")

  adata = ad.AnnData(
    X=np.zeros((len(pca_cells), 1), dtype=np.float32),
    obs=cells_df.to_pandas()
  )
  adata.obsm['X_pca'] = pca_df.select(pca_cols).to_numpy().astype(np.float32)
  return adata


def _ordered_coldata(coldata_f, cell_ids, batch_var):
  """Select metadata for an ordered cell vector without silently dropping IDs."""
  coldata_df = pl.read_csv(coldata_f, ignore_errors=True)
  if coldata_df['cell_id'].n_unique() != coldata_df.height:
    raise ValueError("coldata contains duplicate cell IDs")
  batch_vars = batch_var if isinstance(batch_var, list) else [batch_var]
  required = ['cell_id', 'sample_id', *batch_vars]
  missing = [c for c in required if c not in coldata_df.columns]
  if missing:
    raise KeyError(f"columns missing from coldata file: {', '.join(missing)}")
  keep_cols = list(dict.fromkeys(['cell_id', 'sample_id', 'project_id', *batch_vars]))
  keep_cols = [c for c in keep_cols if c in coldata_df.columns]
  missing_ids = set(cell_ids) - set(coldata_df['cell_id'].to_list())
  if missing_ids:
    raise ValueError("some precomputed PCA cells are absent from coldata")
  order_df = pl.DataFrame({'cell_id': cell_ids, '_order': range(len(cell_ids))})
  cells_df = order_df.join(coldata_df.select(keep_cols), on='cell_id', how='left').sort('_order')
  return cells_df.drop('_order')


def run_integration(hvg_mat_f, dbl_hvg_mat_f, sample_qc_f, coldata_f, demux_type, 
  exclude_mito, embedding, n_dims, cl_method, dbl_res, dbl_cl_prop, theta, res_ls_concat,
  integration_f, batch_var, use_gpu = False, use_paga = False, paga_cl_res = None,
  tricycle_f = None, umap_n_iter = 2000,
  dbl_threshold_method='adaptive', paga_nodes_f = None, paga_edges_f = None):
  print('setting up parameters')
  exclude_mito  = str(exclude_mito).strip().lower() == 'true'
  res_ls        = res_ls_concat.split()
  if demux_type in ("none", "flex", "ocm"):
    dbl_batch_var = 'sample_id'
  else:
    dbl_batch_var = 'pool_id'
  dbl_theta     = 0

  print('loading hvg matrix')
  all_hvg_mat, bcs_passed, bcs_dbl = _get_hvg_mat(hvg_mat_f, dbl_hvg_mat_f)

  print('loading relevant cell ids')
  cells_df      = _get_cells_df(sample_qc_f, coldata_f, bcs_passed, demux_type, batch_var, bcs_dbl = bcs_dbl)

  print('normalizing hvg matrix')
  all_hvg_mat   = _normalize_hvg_mat(all_hvg_mat, cells_df, exclude_mito)

  print('making anndata object')
  adata_dbl     = ad.AnnData(X = all_hvg_mat.T , obs = cells_df.to_pandas())
  print(adata_dbl)
  print(f"  anndata object including doublets has {adata_dbl.shape[0]} cells and {adata_dbl.shape[1]} dims")

  print('running integration to find more doublets')
  int_dbl       = _do_one_integration(adata_dbl, dbl_batch_var, cl_method, n_dims,
    dbl_res, embedding, use_gpu, theta = dbl_theta, use_paga = use_paga, paga_cl = f"RNA_snn_res.{dbl_res}",
    umap_n_iter = umap_n_iter)
  
  del adata_dbl
  gc.collect()

  print('filter to non-doublet cells')
  dbl_data      = _calc_dbl_data(int_dbl, cells_df, dbl_res, dbl_cl_prop, demux_type, batch_var,
    dbl_threshold_method)
  adata         = _adata_filter_out_doublets(all_hvg_mat, cells_df, dbl_data)
  print(adata)
  print(f"  anndata object has {adata.shape[0]} cells and {adata.shape[1]} dims")

  del all_hvg_mat
  gc.collect()

  print('running integration on clean data')
  int_ok        = _do_one_integration(adata, batch_var, cl_method, n_dims,
    res_ls, embedding, use_gpu, theta = theta, use_paga = use_paga, paga_cl = f"RNA_snn_res.{paga_cl_res}",
    umap_n_iter = umap_n_iter)

  print('join results')
  int_df        = int_ok.join(dbl_data, on="cell_id", coalesce=True, how = 'full')
  int_df        = _add_tricycle_scores(int_df, tricycle_f)

  print('save results')
  with gzip.open(integration_f, 'wb') as f:
    int_df.write_csv(f)

  print('save PAGA for each resolution')
  _write_paga_tables(adata, res_ls, int_df, paga_nodes_f, paga_edges_f)

  print('done!')

  return int_df


def run_preliminary_integration(
  hvg_mat_f, dbl_hvg_mat_f, precomputed_pca_f, sample_qc_f, coldata_f,
  demux_type, embedding, n_dims, cl_method, dbl_res, dbl_cl_prop,
  doublet_f, clean_cells_f, batch_var, use_gpu=False, use_paga=False,
  umap_n_iter=2000, dbl_threshold_method='adaptive'
):
  """Run the bonus doublet pass and persist its clean-cell boundary."""
  bcs_passed = _get_h5_barcodes(hvg_mat_f)
  bcs_dbl = _get_h5_barcodes(dbl_hvg_mat_f)
  cells_df = _get_cells_df(
    sample_qc_f, coldata_f, bcs_passed, demux_type, batch_var,
    bcs_dbl=bcs_dbl
  )

  print(f'loading precomputed preliminary PCA from {precomputed_pca_f}')
  adata = _adata_from_precomputed_pca(precomputed_pca_f, cells_df)
  dbl_batch_var = 'sample_id' if demux_type in ('none', 'flex', 'ocm') else 'pool_id'
  int_dbl = _do_one_integration(
    adata, dbl_batch_var, cl_method, n_dims, dbl_res, embedding, use_gpu,
    theta=0, use_paga=use_paga, paga_cl=f"RNA_snn_res.{dbl_res}",
    skip_pca=True, umap_n_iter=umap_n_iter
  )
  dbl_data = _calc_dbl_data(
    int_dbl, cells_df, dbl_res, dbl_cl_prop, demux_type, batch_var,
    dbl_threshold_method
  )
  clean_cells = dbl_data.filter(
    (~pl.col('is_dbl')) & (~pl.col('in_dbl_cl'))
  ).select('cell_id')
  if clean_cells.height == 0:
    raise ValueError("preliminary integration removed every cell")

  with gzip.open(doublet_f, 'wb') as f:
    dbl_data.write_csv(f)
  clean_cells.write_csv(clean_cells_f)
  return dbl_data, clean_cells


def run_final_integration(
  precomputed_pca_f, doublet_f, coldata_f, embedding, n_dims, cl_method,
  theta, res_ls_concat, integration_f, batch_var, use_gpu=False,
  use_paga=False, paga_cl_res=None, tricycle_f=None, umap_n_iter=2000,
  paga_nodes_f=None, paga_edges_f=None
):
  """Run final integration from PCA trained only on the persisted clean cells."""
  pca_df = pl.read_csv(precomputed_pca_f)
  pca_cells = pca_df['cell_id'].to_list()
  cells_df = _ordered_coldata(coldata_f, pca_cells, batch_var)
  adata = _adata_from_precomputed_pca(precomputed_pca_f, cells_df)
  res_ls = res_ls_concat.split()

  int_ok = _do_one_integration(
    adata, batch_var, cl_method, n_dims, res_ls, embedding, use_gpu,
    theta=theta, use_paga=use_paga, paga_cl=f"RNA_snn_res.{paga_cl_res}",
    skip_pca=True, umap_n_iter=umap_n_iter
  )
  dbl_data = pl.read_csv(doublet_f)
  int_df = int_ok.join(dbl_data, on='cell_id', coalesce=True, how='full')
  int_df = _add_tricycle_scores(int_df, tricycle_f)
  with gzip.open(integration_f, 'wb') as f:
    int_df.write_csv(f)
  _write_paga_tables(adata, res_ls, int_df, paga_nodes_f, paga_edges_f)
  return int_df


def _add_tricycle_scores(integration_df, tricycle_f):
  if tricycle_f is None:
    return integration_df
  scores = pl.read_csv(tricycle_f).select(
    'cell_id', 'tricycle_pc1', 'tricycle_pc2', 'tricycle_theta'
  )
  if scores['cell_id'].n_unique() != scores.height:
    raise ValueError('tricycle score table contains duplicate cell IDs')
  missing = set(integration_df['cell_id'].to_list()) - set(scores['cell_id'].to_list())
  if missing:
    raise ValueError('some integrated cells lack tricycle scores')
  return integration_df.join(scores, on='cell_id', how='left')


def run_zoom_integration(hvg_mat_f, sample_qc_f, coldata_f, demux_type,
  exclude_mito, embedding, n_dims, cl_method, theta, res_ls_concat,
  integration_f, batch_var, use_gpu = False, use_paga = False, paga_cl_res = None,
  precomputed_pca_f = None, umap_n_iter = 2000, retain_metadata = False,
  paga_nodes_f = None, paga_edges_f = None):
  print('setting up parameters')
  exclude_mito  = str(exclude_mito).strip().lower() == 'true'
  res_ls        = res_ls_concat.split()

  skip_pca = precomputed_pca_f is not None
  if skip_pca:
    print(f'loading precomputed PCA from {precomputed_pca_f}')
    pca_df      = pl.read_csv(precomputed_pca_f)
    pca_cols    = [c for c in pca_df.columns if c.startswith('pca_')]
    pca_mat     = pca_df.select(pca_cols).to_numpy()
    pca_cells   = pca_df['cell_id'].to_list()
    print(f'  loaded {len(pca_cells)} cells x {len(pca_cols)} PCs')

    print('loading cell metadata')
    coldata_df  = pl.read_csv(coldata_f, ignore_errors = True)
    batch_vars  = batch_var if isinstance(batch_var, list) else [batch_var]
    keep_cols   = ['cell_id', 'sample_id', 'project_id', *batch_vars]
    keep_cols   = list(dict.fromkeys(keep_cols))
    cells_df    = coldata_df.filter(pl.col('cell_id').is_in(pca_cells)).select(
      [c for c in keep_cols if c in coldata_df.columns]
    )
    order_df    = pl.DataFrame({'cell_id': pca_cells, '_order': range(len(pca_cells))})
    cells_df    = cells_df.join(order_df, on='cell_id').sort('_order').drop('_order')

    print('making anndata object with precomputed PCA')
    adata       = ad.AnnData(
      X   = np.zeros((len(pca_cells), 1), dtype=np.float32),
      obs = cells_df.to_pandas()
    )
    adata.obsm['X_pca'] = pca_mat.astype(np.float32)
    print(f"  anndata object has {adata.shape[0]} cells with {pca_mat.shape[1]} precomputed PCs")
  else:
    print('loading hvg matrix')
    hvg_mat, bcs_passed, _ = _get_hvg_mat(hvg_mat_f)

    print('loading relevant cell ids')
    cells_df    = _get_cells_df(sample_qc_f, coldata_f, bcs_passed, demux_type, batch_var, zoom = True)

    print('normalizing hvg matrix')
    hvg_mat     = _normalize_hvg_mat(hvg_mat, cells_df, exclude_mito)

    print('making anndata object')
    adata       = ad.AnnData(X = hvg_mat.T , obs = cells_df.to_pandas())
    print(adata)
    print(f"  anndata object has {adata.shape[0]} cells and {adata.shape[1]} dims")

  print('running integration')
  int_df        = _do_one_integration(adata, batch_var, cl_method, n_dims, res_ls,
    embedding, use_gpu, theta, use_paga = use_paga, paga_cl = f"RNA_snn_res.{paga_cl_res}",
    skip_pca = skip_pca, umap_n_iter = umap_n_iter)

  if retain_metadata:
    metadata = pl.read_csv(coldata_f)
    extra_cols = [c for c in metadata.columns if c not in int_df.columns]
    int_df = (int_df.with_row_index('_output_order')
      .join(metadata.select(['cell_id', *extra_cols]), on='cell_id', how='left', validate='1:1')
      .sort('_output_order').drop('_output_order'))
  print('save results')
  with gzip.open(integration_f, 'wb') as f:
    int_df.write_csv(f)

  print('save PAGA for each resolution')
  _write_paga_tables(adata, res_ls, int_df, paga_nodes_f, paga_edges_f)

  print('done!')

  return int_df


def _get_hvg_mat(hvg_mat_f, dbl_hvg_mat_f = None):
  # get a matrix with hvgs (cells and doublets)
  all_hvg_mat = None
  bcs_passed  = []
  bcs_dbl     = []
  features    = []

  # open both
  for mat_f in [f for f in [hvg_mat_f, dbl_hvg_mat_f] if f is not None]:
    # load
    with h5py.File(mat_f, 'r') as f:
      # get components
      indptr      = f['matrix/indptr'][:]
      indices     = f['matrix/indices'][:]
      data        = f['matrix/data'][:]
      tmp_feats   = f['matrix/features/name'][:]
      barcodes    = f['matrix/barcodes'][:]
      num_rows    = f['matrix/shape'][0]
      num_cols    = f['matrix/shape'][1]
      
      # make sparse matrix
      csc_mat     = csc_matrix((data, indices, indptr), shape=(num_rows, num_cols))
      all_hvg_mat = csc_mat if all_hvg_mat is None else hstack([all_hvg_mat, csc_mat])
      
      # sort out features and barcodes
      if len(features) == 0:
        features = tmp_feats

      # store barcodes
      barcodes    = [b.decode('utf-8') for b in barcodes]
      if mat_f == hvg_mat_f:
        bcs_passed  = barcodes
      elif mat_f == dbl_hvg_mat_f:
        bcs_dbl     = barcodes

  return all_hvg_mat, bcs_passed, bcs_dbl


def _get_cells_df(sample_qc_f, coldata_f, bcs_passed, demux_type, batch_var, zoom = False, bcs_dbl = []):
  # load files
  all_coldata = pl.read_csv(coldata_f, ignore_errors = True)

  # batch_var may be a list (join workflow) or a single string (standard workflow)
  batch_vars  = batch_var if isinstance(batch_var, list) else [batch_var]
  primary_bv  = batch_vars[0]

  # cell metadata always needs the integration batch variables
  for bv in batch_vars:
    if bv not in all_coldata.columns:
      raise KeyError(f"column {bv} is missing from coldata file")

  # subset to doublets
  if zoom:
    if not set(bcs_passed).issubset(set(all_coldata['cell_id'])):
      raise ValueError("Not all column names in hvg_mat are present in cell metadata.")
    cells_df    = all_coldata.filter( pl.col("cell_id").is_in(bcs_passed) )
  else:
    if sample_qc_f is None:
      raise ValueError("sample_qc_f is required for non-zoom integration")
    sample_qc = pl.read_csv(sample_qc_f)
    for bv in batch_vars:
      if bv not in sample_qc.columns:
        raise KeyError(f"column {bv} is missing from sample QC file")

    # get ok cells
    passed_idx  = all_coldata['keep']
    if not set(bcs_passed).issubset(set(all_coldata.filter(passed_idx)['cell_id'])):
      raise ValueError("qc-passed barcodes from hvg mats and cell_ids don't match")

    # get dbl cells
    if demux_type in ("none", "flex", "ocm"):
      dbl_idx     = all_coldata["scdbl_class"] == "doublet"
    else:
      if primary_bv == "sample_id":
        dbl_idx     = (all_coldata["scdbl_class"] == "doublet") | (all_coldata["demux_class"] == "doublet")
      elif primary_bv == "pool_id":
        dbl_idx     = all_coldata["scdbl_class"] == "doublet"
    if not set(bcs_dbl).issubset(set(all_coldata.filter(dbl_idx)['cell_id'])):
      raise ValueError("doublet barcodes from hvg mats and cell_ids don't match")
    
    # add doublet label, filter to doublet or ok
    cells_df    = all_coldata.with_columns(
      pl.when(dbl_idx).then(True).otherwise(False).alias("is_dbl_int")
    ).filter(
      passed_idx | dbl_idx
    )

  # put cell in coldata in the order matching mat cols
  all_bcs     = [*bcs_passed, *bcs_dbl]
  order_df    = pl.DataFrame({
    "cell_id":  all_bcs,
    "order":    range(1, len(all_bcs) + 1)
  })
  cells_df    = cells_df.join(order_df, on = 'cell_id').sort('order').drop('order')

  # check ok
  if not set(all_bcs) == set(cells_df['cell_id'].to_list()):
    raise ValueError("barcodes from hvg mats and cell_ids don't match")

  return cells_df


def _normalize_hvg_mat(hvg_mat, cells_df, exclude_mito, scale_f = 10000):
  if exclude_mito:
    cells_df    = cells_df.with_columns((pl.col("total") - pl.col("subsets_mito_sum")).alias("total_no_mito"))
    lib_sizes   = cells_df["total_no_mito"].to_numpy()
  else:
    lib_sizes   = cells_df["total"].to_numpy()

  hvg_mat     = hvg_mat.tocsr() 
  hvg_mat.data /= lib_sizes[ hvg_mat.indices ]
  hvg_mat.data *= scale_f

  np.log1p(hvg_mat.data, out=hvg_mat.data)

  return hvg_mat


def _run_harmony(adata, batch_var, theta, use_gpu):
  """Run Harmony on the selected backend, leaving its embedding in host memory."""
  if use_gpu:
    # RAPIDS single-cell 0.16.1 supports independent covariates and per-key theta.
    # Explicitly preserve the original Harmony algorithm, not the new default.
    sc.pp.harmony_integrate(adata, key=batch_var, max_iter_harmony=5,
      dtype=cp.float32, theta=theta, flavor='harmony1')
  else:
    sce.pp.harmony_integrate(adata, key=batch_var, theta=theta)


def _do_one_integration(adata, batch_var, cl_method, n_dims, res_ls, embedding,
  use_gpu, theta, use_paga=False, paga_cl=None, skip_pca=False,
  umap_n_iter=2000):
  # batch_var and theta may each be a list (join workflow) or single value
  # check whether we have variation in the batch variable(s)
  if isinstance(batch_var, list):
    n_batches = max(adata.obs[bv].nunique() for bv in batch_var)
  else:
    n_batches = len(adata.obs[batch_var].unique())
  if n_batches == 1:
    this_embedding = 'pca'
  else:
    this_embedding = embedding

  # move anndata to gpu if necessary
  if use_gpu:
    sc.get.anndata_to_GPU(adata)

  if skip_pca:
    print(' using precomputed PCA (skipping scale + PCA)')
  else:
    print(' scaling')
    sc.pp.scale(adata, max_value = 10)
    print(' PCA')
    sc.tl.pca(adata, n_comps = n_dims)
  
  sel_embed = 'X_pca'
  if this_embedding == 'harmony':
    print(' integrating with Harmony')
    _run_harmony(adata, batch_var, theta, use_gpu)
    
    # harmony embedding instead of pca has to be used for umap and clustering
    sel_embed = 'X_pca_harmony'
  
  print(' finding neighbors')
  if np.isnan(adata.obsm[sel_embed]).any():
    raise ValueError("some NaN values in harmony output")
  sc.pp.neighbors(adata, n_pcs = n_dims, use_rep = sel_embed)

  print(' finding clusters')
  if not isinstance(res_ls, list):
    res_ls = [res_ls]
  for res in res_ls:
    if cl_method == 'leiden':
      sc.tl.leiden(
        adata, key_added=f"RNA_snn_res.{res}", resolution=float(res)
      )
    elif cl_method == 'louvain': # louvain not working in non-gpu mode
      sc.tl.louvain(
        adata, key_added=f"RNA_snn_res.{res}", resolution=float(res)
      )

  # optionally run PAGA and use as init_pos for UMAP
  init_pos  = 'paga' if use_paga else 'spectral'
  if use_paga:
    import scanpy
    print(' running PAGA')
    scanpy.tl.paga(adata, groups = paga_cl)
    scanpy.pl.paga(adata, plot = False)

  # run UMAP
  print(f' running UMAP ({umap_n_iter} iterations)')
  sc.tl.umap(adata, maxiter = umap_n_iter, init_pos = init_pos)

  if use_gpu:
    sc.get.anndata_to_CPU(adata)

  print(' recording clusters')
  clusts_df = _get_clusts_from_adata(adata, this_embedding, batch_var)
  
  print(' extracting other outputs')
  embeds_df = _get_embeddings_from_adata(adata, this_embedding, sel_embed)

  int_df = clusts_df.join(embeds_df, on = 'cell_id', how = 'inner')

  return int_df


def _write_paga_tables(adata, res_ls, int_df, paga_nodes_f, paga_edges_f):
  """Save PAGA for every clustering in res_ls; nothing is saved when neither path is given."""
  if (paga_nodes_f is None) != (paga_edges_f is None):
    raise ValueError("paga_nodes_f and paga_edges_f must be given together")
  if paga_nodes_f is None:
    return

  paga_nodes_df, paga_edges_df = _calc_paga_tables(adata, res_ls, int_df)
  paga_nodes_df.write_csv(paga_nodes_f)
  paga_edges_df.write_csv(paga_edges_f)


# column types, so that a clustering with a single cluster (no edges) still combines with the others
PAGA_NODES_SCHEMA = {'cluster_res': pl.String, 'cluster': pl.String, 'n_cells': pl.Int64,
  'paga_x': pl.Float64, 'paga_y': pl.Float64}
PAGA_EDGES_SCHEMA = {'cluster_res': pl.String, 'cluster_1': pl.String, 'cluster_2': pl.String,
  'connectivity': pl.Float64, 'in_tree': pl.Boolean}


def _calc_paga_tables(adata, res_ls, int_df):
  """Return PAGA for each clustering in res_ls as a nodes table (one row per cluster) and an
  edges table (one row per pair of connected clusters), e.g. res_ls ['0.5', '1'] -> rows for
  RNA_snn_res.0.5 and RNA_snn_res.1.

  Clusters are named as in the integration table int_df (cl01, cl02, ... by decreasing size).
  This runs after the UMAP, which keeps its own PAGA initialisation. Each pair of clusters is
  listed once, cluster_1 before cluster_2; pairs with zero connectivity are left out. paga_x and
  paga_y are the PAGA layout positions, or (0, 0) for every node when there is only one cluster
  or when PAGA finds zero connectivity between any pair of clusters.
  """
  import scanpy

  nodes_dfs = []
  edges_dfs = []
  for res in res_ls:
    cluster_res = f"RNA_snn_res.{res}"
    adata.obs[cluster_res] = adata.obs[cluster_res].astype('category')
    cluster_names = _get_cluster_names(adata, int_df, cluster_res)
    clusters    = [cluster_names[cl] for cl in adata.obs[cluster_res].cat.categories.astype(str)]
    n_cells     = adata.obs[cluster_res].astype(str).map(cluster_names).value_counts()

    # a single cluster has no connections to estimate: one node at the origin
    if len(clusters) < 2:
      nodes_dfs.append(pl.DataFrame({'cluster_res': [cluster_res], 'cluster': clusters,
        'n_cells': [int(n_cells[clusters[0]])], 'paga_x': [0.0], 'paga_y': [0.0]},
        schema = PAGA_NODES_SCHEMA))
      continue

    scanpy.tl.paga(adata, groups = cluster_res)
    paga        = adata.uns['paga']

    PAGA_PLOT_DEFAULT_THRESHOLD = 0.01
    connectivities = sp.csr_matrix(paga['connectivities'])
    has_edges   = (connectivities.data >= PAGA_PLOT_DEFAULT_THRESHOLD).any()
    if has_edges:
      scanpy.pl.paga(adata, plot = False)
      positions = np.asarray(paga['pos'])
    else:
      positions = np.zeros((len(clusters), 2))

    # one row per cluster: its size and layout position
    nodes_dfs.append(pl.DataFrame({
      'cluster_res': [cluster_res] * len(clusters),
      'cluster':     clusters,
      'n_cells':     [int(n_cells[cl]) for cl in clusters],
      'paga_x':      positions[:, 0],
      'paga_y':      positions[:, 1]}, schema = PAGA_NODES_SCHEMA))

    if not has_edges:
      continue

    # one row per connected pair, cluster_1 the earlier name; the spanning tree may be stored
    # in one direction only
    connected   = sp.triu(sp.csr_matrix(paga['connectivities']), k = 1).tocoo()
    tree        = sp.csr_matrix(paga['connectivities_tree'])
    tree        = (tree + tree.T) > 0
    pairs       = [sorted([clusters[i], clusters[j]]) for i, j in zip(connected.row, connected.col)]
    edges_dfs.append(pl.DataFrame({
      'cluster_res':  [cluster_res] * connected.nnz,
      'cluster_1':    [pair[0] for pair in pairs],
      'cluster_2':    [pair[1] for pair in pairs],
      'connectivity': connected.data,
      'in_tree':      [bool(tree[i, j]) for i, j in zip(connected.row, connected.col)]},
      schema = PAGA_EDGES_SCHEMA))

  paga_nodes_df = pl.concat(nodes_dfs).sort(['cluster_res', 'cluster'])
  paga_edges_df = pl.concat(edges_dfs) if edges_dfs else pl.DataFrame(schema = PAGA_EDGES_SCHEMA)
  paga_edges_df = paga_edges_df.sort(['cluster_res', 'cluster_1', 'cluster_2'])
  return paga_nodes_df, paga_edges_df


def _get_cluster_names(adata, int_df, cluster_res):
  """Map Leiden's cluster labels to the names in the integration table, e.g. {'16': 'cl01'}.

  The names come from the written table, matched cell by cell, so ties in cluster size cannot
  be ordered differently here.
  """
  raw_df = pl.DataFrame({
    'cell_id': adata.obs['cell_id'].astype(str).to_list(),
    'raw':     adata.obs[cluster_res].astype(str).to_list()})
  names_df = (raw_df.join(int_df.select('cell_id', pl.col(cluster_res).alias('name')), on = 'cell_id')
    .unique(['raw', 'name']))
  if names_df['raw'].n_unique() != names_df.height or names_df['name'].n_unique() != names_df.height:
    raise ValueError(f"{cluster_res}: Leiden labels and integration cluster names do not match one to one")
  return dict(zip(names_df['raw'].to_list(), names_df['name'].to_list()))


def _get_clusts_from_adata(adata, embedding, batch_var):
  # get results
  clusts_df = adata.obs.copy()
  clusts_df = pl.from_pandas(clusts_df)
  clusts_df = clusts_df.with_columns(pl.lit(embedding).alias('embedding'))
  
  # get clustering and id vars and subset
  cl_vs     = [col for col in clusts_df.columns if re.match(r'RNA_snn_res.*', col)]
  bv_list   = batch_var if isinstance(batch_var, list) else [batch_var]
  sample_vs = list(dict.fromkeys([*bv_list, "sample_id"]))
  id_cols   = [c for c in ['project_id'] if c in clusts_df.columns]
  all_cols  = list(dict.fromkeys(
    cl_vs + ['embedding', 'cell_id', *sample_vs, *id_cols]
  ))
  clusts_df = clusts_df.select(all_cols)

  # get nice labels for clusters
  for cl_v in cl_vs:
    # count each cluster, put in order, make nice new cluster cluster names
    cl_lu = clusts_df[ cl_v ].value_counts().sort(
      "count", descending = True
    ).with_row_index(
      "rank", offset = 1
    ).with_columns(
      pl.format("cl{}", pl.col("rank").cast(pl.String).str.zfill(2)).alias( cl_v + ".tmp" )
    ).select([cl_v, cl_v + ".tmp"])

    # replace old values
    clusts_df   = clusts_df.join(
      cl_lu, on = cl_v, how = "left"
    ).drop(cl_v).rename({ cl_v + ".tmp": cl_v })

  return clusts_df


def _get_embeddings_from_adata(adata, embedding,  sel_embed): 
  pca_array = adata.obsm[sel_embed]
  n_dims = pca_array.shape[1]

  # get pca dim names
  prefix = 'pca'
  if embedding == 'harmony': 
    prefix = 'hmny_pca'
  
  pca_col_names = [
    re.sub(r'_(\d)$', r'_0\1', f'{prefix}_{i}')
    for i in range(1, n_dims + 1)
  ]
   
  # make dt with reduced dims
  pca_df = pl.DataFrame({
    'cell_id': adata.obs['cell_id'].to_numpy(), 
     **dict(zip(pca_col_names, pca_array.T))
  })
  
  umap_array = adata.obsm['X_umap']
  umap_col_names = ['UMAP1', 'UMAP2']
  umap_df = pl.DataFrame({
    'cell_id': adata.obs['cell_id'].to_numpy(),
    **dict(zip(umap_col_names, umap_array.T))
  })

  # merge
  embeds_df = pca_df.join(umap_df, on = 'cell_id', how = 'inner')

  return embeds_df


def calculate_doublet_cluster_threshold(counts, method = 'adaptive', ceiling = None):
  """Estimate a split median/MAD mixture boundary or return a manual cutoff.

  Each input pair contains the doublet count and total cell count of one cluster.
  Half-count correction is used only for fitting; exclusion uses raw proportions.
  """
  # Settings are schema-validated; counts come from integration cluster totals.
  # The adaptive method always splits its reference groups at 50%.
  if method == 'adaptive':
    ceiling = 0.5
  counts = list(counts)

  # Preserve the diagnostic fields shared with integration/report outputs.
  result = dict(
    method = method, threshold = ceiling, reference_ceiling = ceiling,
    mad_multiplier = None, n_reference = 0, mean_logit = None,
    scaled_mad_logit = None, uncapped_threshold = None)
  if method == 'manual':
    return result
  return _split_mad_mixture(counts, result)


def _split_mad_mixture(counts, result):
  """Fit low/high-doublet components and record their separating threshold."""

  # Each cluster contributes one logit, regardless of its number of cells.
  # Clusters at exactly 50% doublets are excluded from both reference groups.
  low_logits  = []
  high_logits = []
  for n_doublets, n_cells in counts:
    doublet_prop = n_doublets / n_cells
    logit = math.log((n_doublets + 0.5) / (n_cells - n_doublets + 0.5))
    if doublet_prop < 0.5:
      low_logits.append(logit)
    elif doublet_prop > 0.5:
      high_logits.append(logit)

  n_low  = len(low_logits)
  n_high = len(high_logits)
  if n_low < 2 or n_high < 2:
    # Not enough clusters on one side to fit a mixture component. Fall back
    # to a manual 50% cutoff (result['threshold'] is already the ceiling).
    print('Doublet cluster threshold: not enough clusters below/above 50% '
          f'(n_low={n_low}, n_high={n_high}) to fit the adaptive Split-MAD '
          "mixture; falling back to a manual 50% cutoff.")
    result['method'] = 'manual'
    return result

  # Use each component's median as its centre. Multiplying MAD by 1.4826
  # puts its spread on the standard-deviation scale of a normal distribution.
  low_median  = statistics.median(low_logits)
  high_median = statistics.median(high_logits)
  low_deviations  = [abs(value - low_median) for value in low_logits]
  high_deviations = [abs(value - high_median) for value in high_logits]
  low_scale  = 1.4826 * statistics.median(low_deviations)
  high_scale = 1.4826 * statistics.median(high_deviations)
  if low_scale == 0 or high_scale == 0:
    raise ValueError(
      'Split-MAD mixture group has zero MAD; inspect the data or '
      'explicitly select manual.')

  # Mixing weights are the fractions of fitted clusters in the two groups.
  n_fitted        = n_low + n_high
  low_weight      = n_low / n_fitted
  high_weight     = n_high / n_fitted
  boundary_logit  = _find_doublet_logit_boundary(
    low_median  = low_median, high_median = high_median,
    low_scale   = low_scale,  high_scale  = high_scale,
    low_weight  = low_weight, high_weight = high_weight)

  # Convert the boundary back to a proportion, avoiding exponential overflow.
  if boundary_logit >= 0:
    threshold = 1 / (1 + math.exp(-boundary_logit))
  else:
    threshold = math.exp(boundary_logit) / (1 + math.exp(boundary_logit))

  # Keep the component parameters alongside the cutoff for report diagnostics.
  result.update(
    threshold             = threshold,
    uncapped_threshold    = threshold,
    reference_ceiling     = 0.5,
    mad_multiplier        = None,
    n_reference           = n_low,
    n_low                 = n_low,
    n_high                = n_high,
    n_equal_50            = len(counts) - n_fitted,
    median_logit_low      = low_median,
    median_logit_high     = high_median,
    scaled_mad_logit_low  = low_scale,
    scaled_mad_logit_high = high_scale,
    weight_low            = low_weight,
    weight_high           = high_weight)
  return result


def _find_doublet_logit_boundary(*, low_median, high_median, low_scale,
  high_scale, low_weight, high_weight):
  """Find the weighted-density crossing between the two component centres."""

  # Equating the weighted normal densities, then taking logs, gives
  # a*z^2 + b*z + c = 0, where z is the doublet proportion on the logit scale.
  low_variance  = low_scale**2
  high_variance = high_scale**2
  a = 0.5 / low_variance - 0.5 / high_variance
  b = high_median / high_variance - low_median / low_variance
  c = (math.log(high_weight / low_weight)
       + math.log(low_scale / high_scale)
       + low_median**2 / (2 * low_variance)
       - high_median**2 / (2 * high_variance))

  # Similar component spreads make the quadratic term negligible. Solve
  # the resulting linear equation instead of dividing by a near-zero value.
  roots = []
  if abs(a) < 1e-10:
    if abs(b) > 1e-10:
      roots = [-c / b]
  else:
    discriminant = b*b - 4*a*c
    if discriminant >= 0:
      root_offset = math.sqrt(discriminant)
      roots = [(-b - root_offset) / (2*a), (-b + root_offset) / (2*a)]

  # Unequal spreads can produce a second crossing in a tail. Only a unique
  # crossing between the component centres defines the separation we need.
  interior_roots = [root for root in roots if low_median < root < high_median]
  if len(interior_roots) != 1:
    raise ValueError(
      'Split-MAD mixture has no unique between-centres crossing; '
      'inspect the data or explicitly select manual.')
  return interior_roots[0]


def _calc_dbl_data(int_dbl, cells_df, dbl_res, dbl_cl_prop, demux_type, batch_var,
  dbl_threshold_method='adaptive'):
  # get doublet cells
  dbl_ids       = cells_df.filter( pl.col("is_dbl_int") == True )["cell_id"]

  # get doublet cluster column
  dbl_res_str   = str(dbl_res)
  dbl_clust_col = f"RNA_snn_res.{dbl_res_str}"
  
  # make nice dataframe
  dbl_data      = int_dbl.select(
    'cell_id',
    pl.col('UMAP1').alias('dbl_UMAP1'),  pl.col('UMAP2').alias('dbl_UMAP2'),
    pl.col(dbl_clust_col).alias('dbl_cluster')
  ).with_columns( 
    pl.col('cell_id').is_in(dbl_ids).alias('is_dbl'),
  ).with_columns(
    (pl.col('is_dbl').sum().over('dbl_cluster') /  
     pl.len().over('dbl_cluster')              
    ).alias('dbl_prop')
  )
  cluster_counts = dbl_data.group_by('dbl_cluster').agg(
    pl.col('is_dbl').sum().alias('n_doublets'), pl.len().alias('n_cells')
  )
  fit = calculate_doublet_cluster_threshold(
    cluster_counts.select('n_doublets', 'n_cells').iter_rows(),
    method=dbl_threshold_method, ceiling=dbl_cl_prop
  )
  print('Doublet cluster threshold:', fit)
  dbl_data = dbl_data.with_columns(
    (pl.col('dbl_prop') > fit['threshold']).alias('in_dbl_cl'),
    *[pl.lit(value).alias('dbl_threshold' if key == 'threshold' else f'dbl_threshold_{key}')
      for key, value in fit.items()]
  )
  return dbl_data


def _adata_filter_out_doublets(all_hvg_mat, cells_df, dbl_data):
  # get ok ids
  ok_ids    = dbl_data.filter(
    (pl.col("is_dbl") == False) & (pl.col("in_dbl_cl") == False)
  )["cell_id"].to_list()
  
  # make adata, subset to ok ids
  adata     = ad.AnnData(X = all_hvg_mat.T, obs = cells_df.to_pandas())
  keep_idx  = adata.obs.cell_id.isin(ok_ids).to_numpy()
  adata     = adata[keep_idx, :].copy()
  adata.obs_names_make_unique()
  
  return adata


def _optional_value(value):
  """Read an optional command-line value; empty means not provided, e.g. --tricycle_f= -> None."""
  return value or None


def _positive_int(value):
  value = int(value)
  if value < 1:
    raise argparse.ArgumentTypeError('must be a positive integer')
  return value


if __name__ == "__main__":
  # get inputs
  parser = argparse.ArgumentParser()
  subparsers = parser.add_subparsers(dest = "function_name", help = "Name of the function to run")

  # parser for run_integration
  parser_run_integration = subparsers.add_parser('run_integration')
  parser_run_integration.add_argument('--hvg_mat_f',      type = str)
  parser_run_integration.add_argument('--dbl_hvg_mat_f',  type = str)
  parser_run_integration.add_argument('--sample_qc_f',    type = str)
  parser_run_integration.add_argument('--coldata_f',      type = str)
  parser_run_integration.add_argument('--demux_type',     type = str)
  parser_run_integration.add_argument('--exclude_mito',   type = str)
  parser_run_integration.add_argument('--embedding',      type = str)
  parser_run_integration.add_argument('--n_dims',         type = int)
  parser_run_integration.add_argument('--umap_n_iter', type = _positive_int, default = 2000,
    help='Number of UMAP optimization iterations (default: 2000).')
  parser_run_integration.add_argument('--cl_method',      type = str)
  parser_run_integration.add_argument('--dbl_res',        type = float)
  parser_run_integration.add_argument('--dbl_cl_prop',    type = float)
  parser_run_integration.add_argument('--dbl_threshold_method', choices=('adaptive', 'manual'), default='adaptive')
  parser_run_integration.add_argument('--theta',          type = float)
  parser_run_integration.add_argument('--res_ls_concat',  type = str)
  parser_run_integration.add_argument('--integration_f',  type = str)
  parser_run_integration.add_argument('--batch_var',      type = str)
  parser_run_integration.add_argument('--tricycle_f',     type = _optional_value)
  parser_run_integration.add_argument('--paga_nodes_f',   type = str, required = True)
  parser_run_integration.add_argument('--paga_edges_f',   type = str, required = True)
  parser_run_integration.add_argument("-g", "--use-gpu",  action='store_true',
    help='Use GPU-accelerated libraries if available.'  
  )
  parser_run_integration.add_argument("-p", "--use-paga",  action='store_true',
    help='Use PAGA as initialization for UMAP.'
  )
  parser_run_integration.add_argument("--paga-cl-res",  type = _optional_value,
    help='The resolution of the PAGA cluster to use for initialization of UMAP.'
  )

  parser_preliminary = subparsers.add_parser('run_preliminary_integration')
  parser_preliminary.add_argument('--hvg_mat_f', type=str, required=True)
  parser_preliminary.add_argument('--dbl_hvg_mat_f', type=str, required=True)
  parser_preliminary.add_argument('--precomputed_pca_f', type=str, required=True)
  parser_preliminary.add_argument('--sample_qc_f', type=str, required=True)
  parser_preliminary.add_argument('--coldata_f', type=str, required=True)
  parser_preliminary.add_argument('--demux_type', type=str, required=True)
  parser_preliminary.add_argument('--embedding', type=str, required=True)
  parser_preliminary.add_argument('--n_dims', type=int, required=True)
  parser_preliminary.add_argument('--umap_n_iter', type=_positive_int, default=2000,
    help='Number of UMAP optimization iterations (default: 2000).')
  parser_preliminary.add_argument('--cl_method', type=str, required=True)
  parser_preliminary.add_argument('--dbl_res', type=float, required=True)
  parser_preliminary.add_argument('--dbl_cl_prop', type=float, required=True)
  parser_preliminary.add_argument('--dbl_threshold_method', choices=('adaptive', 'manual'), default='adaptive')
  parser_preliminary.add_argument('--doublet_f', type=str, required=True)
  parser_preliminary.add_argument('--clean_cells_f', type=str, required=True)
  parser_preliminary.add_argument('--batch_var', type=str, required=True)
  parser_preliminary.add_argument('-g', '--use-gpu', action='store_true')
  parser_preliminary.add_argument('-p', '--use-paga', action='store_true')

  parser_final = subparsers.add_parser('run_final_integration')
  parser_final.add_argument('--precomputed_pca_f', type=str, required=True)
  parser_final.add_argument('--doublet_f', type=str, required=True)
  parser_final.add_argument('--coldata_f', type=str, required=True)
  parser_final.add_argument('--embedding', type=str, required=True)
  parser_final.add_argument('--n_dims', type=int, required=True)
  parser_final.add_argument('--umap_n_iter', type=_positive_int, default=2000,
    help='Number of UMAP optimization iterations (default: 2000).')
  parser_final.add_argument('--cl_method', type=str, required=True)
  parser_final.add_argument('--theta', type=float, required=True)
  parser_final.add_argument('--res_ls_concat', type=str, required=True)
  parser_final.add_argument('--integration_f', type=str, required=True)
  parser_final.add_argument('--batch_var', type=str, required=True)
  parser_final.add_argument('--tricycle_f', type=_optional_value)
  parser_final.add_argument('--paga_nodes_f', type=str, required=True)
  parser_final.add_argument('--paga_edges_f', type=str, required=True)
  parser_final.add_argument('-g', '--use-gpu', action='store_true')
  parser_final.add_argument('-p', '--use-paga', action='store_true')
  parser_final.add_argument('--paga-cl-res', type=_optional_value)

  # parser for run_zoom_integration
  parser_run_zoom_integration = subparsers.add_parser('run_zoom_integration')
  parser_run_zoom_integration.add_argument('--hvg_mat_f',      type = str)
  parser_run_zoom_integration.add_argument('--sample_qc_f',    type = str)
  parser_run_zoom_integration.add_argument('--coldata_f',      type = str)
  parser_run_zoom_integration.add_argument('--demux_type',     type = str)
  parser_run_zoom_integration.add_argument('--exclude_mito',   type = str)
  parser_run_zoom_integration.add_argument('--embedding',      type = str)
  parser_run_zoom_integration.add_argument('--n_dims',         type = int)
  parser_run_zoom_integration.add_argument('--umap_n_iter', type = _positive_int, default = 2000,
    help='Number of UMAP optimization iterations (default: 2000).')
  parser_run_zoom_integration.add_argument('--cl_method',      type = str)
  parser_run_zoom_integration.add_argument('--theta',          type = float,
    help='Harmony theta (single value). Use --theta_concat for multiple batch vars.')
  parser_run_zoom_integration.add_argument('--theta_concat',   type = str, default = None,
    help='Space-separated Harmony theta values for multiple batch vars (join workflow).')
  parser_run_zoom_integration.add_argument('--res_ls_concat',  type = str)
  parser_run_zoom_integration.add_argument('--integration_f',  type = str)
  parser_run_zoom_integration.add_argument('--batch_var',      type = str,
    help='Batch variable (single value). Use --batch_var_concat for multiple.')
  parser_run_zoom_integration.add_argument('--batch_var_concat', type = str, default = None,
    help='Space-separated batch variable names for joint integration (join workflow).')
  parser_run_zoom_integration.add_argument("-g", "--use-gpu",  action='store_true',
    help='Use GPU-accelerated libraries if available.'
  )
  parser_run_zoom_integration.add_argument("-p", "--use-paga",  action='store_true',
    help='Use PAGA as initialization for UMAP.'
  )
  parser_run_zoom_integration.add_argument("--paga-cl-res",  type = _optional_value,
    help='The resolution of the PAGA cluster to use for initialization of UMAP.'
  )
  parser_run_zoom_integration.add_argument('--paga_nodes_f',   type = str, required = True)
  parser_run_zoom_integration.add_argument('--paga_edges_f',   type = str, required = True)
  parser_run_zoom_integration.add_argument('--precomputed_pca_f', type = _optional_value, default = None,
    help='Path to pre-computed PCA embeddings CSV.gz (from BPCells). Skips normalization and PCA.')
  parser_run_zoom_integration.add_argument('--retain-metadata', action='store_true',
    help='Retain additional coldata fields, including parent labels, in joined zoom output.')
  args = parser.parse_args()

  # gpu vs cpu setup
  use_gpu = args.use_gpu
  if use_gpu:
    try:
      import cupy as cp
      if cp.cuda.runtime.getDeviceCount() < 1:
        raise RuntimeError('No CUDA-capable GPU is visible')
    except Exception as e:
      raise RuntimeError(
        'GPU integration was requested but no usable GPU is available. '
        'Check the Slurm GPU allocation and CUDA environment; CPU fallback is disabled.'
      ) from e

  if use_gpu:
    print(f"Running on GPU")
    import rapids_singlecell as sc
    from packaging.version import Version
    if Version(sc.__version__) < Version('0.16.1'):
      raise RuntimeError('GPU integration requires rapids-singlecell >= 0.16.1; '
        'rebuild the workflow integration environment from envs/integration/integration.yaml')
    import scanpy.external as sce
    import rmm
    from rmm.allocators.cupy import rmm_cupy_allocator

    rmm.reinitialize(
      managed_memory=False, 
      pool_allocator=True, # Recommended True for performance in iterative tasks like Harmony
      devices=0,
    )
    
    cp.cuda.set_allocator(rmm_cupy_allocator)
  else:
    print("Running on CPU")
    import scanpy as sc
    import scanpy.external as sce


  if args.function_name == 'run_integration':
    run_integration(
      args.hvg_mat_f, args.dbl_hvg_mat_f, args.sample_qc_f, args.coldata_f,
      args.demux_type, args.exclude_mito, args.embedding, args.n_dims, args.cl_method,
      args.dbl_res, args.dbl_cl_prop, args.theta, args.res_ls_concat, args.integration_f,
      args.batch_var, use_gpu, args.use_paga, args.paga_cl_res, args.tricycle_f,
      umap_n_iter = args.umap_n_iter, dbl_threshold_method=args.dbl_threshold_method,
      paga_nodes_f = args.paga_nodes_f, paga_edges_f = args.paga_edges_f,
    )
  elif args.function_name == 'run_preliminary_integration':
    run_preliminary_integration(
      args.hvg_mat_f, args.dbl_hvg_mat_f, args.precomputed_pca_f,
      args.sample_qc_f, args.coldata_f, args.demux_type, args.embedding,
      args.n_dims, args.cl_method, args.dbl_res, args.dbl_cl_prop,
      args.doublet_f, args.clean_cells_f, args.batch_var, use_gpu,
      args.use_paga, umap_n_iter=args.umap_n_iter,
      dbl_threshold_method=args.dbl_threshold_method
    )
  elif args.function_name == 'run_final_integration':
    run_final_integration(
      args.precomputed_pca_f, args.doublet_f, args.coldata_f,
      args.embedding, args.n_dims, args.cl_method, args.theta,
      args.res_ls_concat, args.integration_f, args.batch_var, use_gpu,
      args.use_paga, args.paga_cl_res, args.tricycle_f, umap_n_iter=args.umap_n_iter,
      paga_nodes_f=args.paga_nodes_f, paga_edges_f=args.paga_edges_f
    )
  elif args.function_name == 'run_zoom_integration':
    # support list batch_var / theta for join workflow via _concat args
    zoom_batch_var = (
      args.batch_var_concat.split() if args.batch_var_concat else args.batch_var
    )
    zoom_theta = (
      [float(t) for t in args.theta_concat.split()] if args.theta_concat else args.theta
    )
    # unwrap single-element list so rapids_singlecell treats it as a scalar
    if isinstance(zoom_theta, list) and len(zoom_theta) == 1:
      zoom_theta = zoom_theta[0]
    run_zoom_integration(
      args.hvg_mat_f, args.sample_qc_f, args.coldata_f,
      args.demux_type, args.exclude_mito, args.embedding, args.n_dims, args.cl_method,
      zoom_theta, args.res_ls_concat, args.integration_f,
      zoom_batch_var, use_gpu, args.use_paga, args.paga_cl_res,
      precomputed_pca_f = args.precomputed_pca_f,
      umap_n_iter = args.umap_n_iter,
      retain_metadata = args.retain_metadata,
      paga_nodes_f = args.paga_nodes_f, paga_edges_f = args.paga_edges_f
    )
  else:
    parser.print_help()
