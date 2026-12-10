# load modules
import os
import sys
import re
import glob
import pandas as pd
import warnings
import yaml
import json
import pathlib

scprocess_dir = pathlib.Path(config.pop('scprocess_dir'))
sys.path.append(str(scprocess_dir / 'scripts'))
from scprocess_utils import *

# define some things
scdata_dir    = pathlib.Path(os.getenv('SCPROCESS_DATA_DIR'))
schema_f      = scprocess_dir / "resources/schemas/config.schema.json"
# check config
config        = check_config(config, schema_f, scdata_dir, scprocess_dir)

# get lists of parameters
LIB_PARAMS, LIB_VAR = get_lib_parameters(config, scdata_dir)
LIBS                = list(LIB_PARAMS.keys())
RUN_PARAMS, RUN_VAR = get_run_parameters(config, scdata_dir, LIB_VAR, LIBS)
RUNS                = list(RUN_PARAMS.keys())
BATCH_PARAMS, BATCH_VAR, SAMPLES = get_batch_parameters(config, RUNS, scdata_dir)
BATCHES             = list(BATCH_PARAMS.keys())
RUNS_TO_BATCHES, RUNS_TO_SAMPLES, RUNS_TO_LIBS = get_runs_to_batches(config, RUNS, BATCHES, BATCH_VAR, LIBS)
LABELLER_PARAMS     = get_labeller_parameters(config, schema_f, scdata_dir)
TRAIN_XGB_PARAMS    = get_train_xgboost_parameters(config, schema_f)
IS_FLEX             = config['project']['is_flex']
IS_FLEX_MUXED       = config['multiplexing']['demux_type'] == "flex"
IS_OCM              = config['multiplexing']['demux_type'] == "ocm"
# False when demux_type is hto/custom with only 1 pool: edgeR ambient gene detection
# requires >=2 pseudobulks (one per pool), so it cannot run with a single pool
CAN_CALC_AMBIENT_GENES = not (
  config['multiplexing']['demux_type'] in ['hto', 'custom'] and len(RUNS) < 2
)

# subdirectory prefix: 'flex/' for flex, 'rna/' for HTO (coexists with hto/), '' otherwise
IS_HTO              = config['multiplexing']['demux_type'] == "hto"
af_rna_dir          = 'flex/' if IS_FLEX else ('rna/' if IS_HTO else '')
# subdirectory prefix for pool/library-level outputs (when multiplexed via flex or OCM)
lib_pool_dir        = 'pools/' if (IS_FLEX_MUXED or IS_OCM) else ''
# Arvados host of the setup config ('' without an arvados section). A global instead of a rule param,
# so that changing the host does not rerun mapping
ARV_HOST            = config.get('arvados', {}).get('arv_host', '')
# unified reference label: probe_set for flex, ref_txome for polyA
GENOME_REF          = config['project'].get('probe_set', config['project'].get('ref_txome', ''))

# unpack some variables that we use a lot
PROJ_DIR        = config['project']['proj_dir']
FULL_TAG        = config['project']['full_tag']
SHORT_TAG       = config['project']['short_tag']
DATE_STAMP      = config['project']['date_stamp']

# specify locations
benchmark_dir  = f"{PROJ_DIR}/.resources"
logs_dir       = f"{PROJ_DIR}/.log"
code_dir       = f"{PROJ_DIR}/code"
af_dir         = f"{PROJ_DIR}/output/{SHORT_TAG}_mapping"
amb_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_ambient"
demux_dir      = f"{PROJ_DIR}/output/{SHORT_TAG}_demultiplexing"
dbl_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_doublet_id"
qc_dir         = f"{PROJ_DIR}/output/{SHORT_TAG}_qc"
hvg_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_hvg"
cell_cycle_dir = f"{PROJ_DIR}/output/{SHORT_TAG}_cell_cycle"
int_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_integration"
mkr_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_marker_genes"
lbl_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_label_celltypes"
xgb_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_train_xgboost"
meta_dir       = f"{PROJ_DIR}/output/{SHORT_TAG}_metacells"
pb_dir         = f"{PROJ_DIR}/output/{SHORT_TAG}_pseudobulk"
empty_dir      = f"{PROJ_DIR}/output/{SHORT_TAG}_empties"
rmd_dir        = f"{PROJ_DIR}/analysis"
docs_dir       = f"{PROJ_DIR}/public"

# resource model (chemistry-specific models read chemistry_statistics.yaml for auto-detect runs)
chem_stats_paths = {
  lib: f'{af_dir}/{lib_pool_dir}af_{lib}/{af_rna_dir}chemistry_statistics.yaml'
  for lib in LIBS
}
RESOURCE_PARAMS = prep_resource_params(config, scprocess_dir, LIB_PARAMS, BATCHES,
                                       RUNS_TO_LIBS, chem_stats_paths)

# scripts
r_scripts = [
  code_dir  + '/utils.R',
  code_dir  + '/mapping.R',
  code_dir  + '/ambient.R',
  #code_dir  + '/qc_doublet_id.R',
  code_dir  + '/hvgs.R',
  code_dir  + '/integration.R',
  code_dir  + '/marker_genes.R'
  ]
if config['multiplexing']['demux_type'] == "hto":
  r_scripts.append(code_dir + '/multiplexing.R')

# HTO / ADT features of each pool: the HTOs it uses and all ADTs (empty unless demux_type is hto)
HTO_POOL_REFS = get_hto_pool_references(config, RUNS)

# alevin hto index outputs, one index per pool (optional)
hto_index_outs = expand(
  [
    f'{af_dir}/hto_ref/{{run}}/features.csv',
    f'{af_dir}/hto_ref/{{run}}/hto.fa',
    f'{af_dir}/hto_ref/{{run}}/t2g_hto.tsv',
    f'{af_dir}/hto_ref/{{run}}/hto_index'
  ], run = RUNS) if config['multiplexing']['demux_type'] == "hto" else []

# alevin hto quantification outputs (optional)
hto_af_outs = expand(
  [
    f'{af_dir}/af_{{run}}/hto/af_quant/',
    f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat.mtx',
    f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat_cols.txt',
    f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat_rows.txt',
    f'{af_dir}/af_{{run}}/hto/af_hto_counts_mat.h5',
    f'{af_dir}/af_{{run}}/hto/knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz'
  ], run = RUNS) if config['multiplexing']['demux_type'] == "hto" else []

# ADT counts, if the feature reference has ADTs (hto_id_regex does not match every row)
has_adts = any(len(refs['adt_ids']) > 0 for refs in HTO_POOL_REFS.values())
adt_af_outs = expand(
  f'{af_dir}/af_{{run}}/hto/af_adt_counts_mat.h5',
  run = RUNS) if has_adts else []

# seurat demultiplexing outputs (optional)
hto_sce_fs = expand(
  f'{demux_dir}/sce_cells_htos_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds',
  run = RUNS
  ) if config['multiplexing']['demux_type'] == "hto" else []

# multiplexing report (optional)
hto_rmd_f  = (f'{rmd_dir}/{SHORT_TAG}_demultiplexing.Rmd') if config['multiplexing']['demux_type'] == "hto" else []
hto_html_f = (f'{docs_dir}/{SHORT_TAG}_demultiplexing.html') if config['multiplexing']['demux_type'] == "hto" else []

# sce outputs (optional)
clean_sce_fs = expand(
  f'{int_dir}/sce_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.rds',
  batch = BATCHES
) if config['integration']['int_sce_outs'] else []

# fgsea outputs (optional)
fgsea_outs = [
  f'{mkr_dir}/fgsea_{FULL_TAG}_{config["marker_genes"]["mkr_sel_res"]}_go_bp_{DATE_STAMP}.csv.gz',
  f'{mkr_dir}/fgsea_{FULL_TAG}_{config["marker_genes"]["mkr_sel_res"]}_go_cc_{DATE_STAMP}.csv.gz',
  f'{mkr_dir}/fgsea_{FULL_TAG}_{config["marker_genes"]["mkr_sel_res"]}_go_mf_{DATE_STAMP}.csv.gz'
] if (
  (IS_FLEX and config['project'].get('probe_set', '') in ['human_v1', 'mouse_v1', 'human_v2', 'mouse_v2']) or
  (not IS_FLEX and config['project'].get('ref_txome', '') in ['human_2024', 'human_2020', 'mouse_2024', 'mouse_2020'])
) and config['marker_genes']['mkr_do_gsea'] else []

# mapping outputs (af_rna_dir is 'flex/' for flex, 'rna/' for HTO, '' otherwise)
af_mapping_outs = (
  expand([
    f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/',
    f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat.mtx',
    f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat_cols.txt',
    f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat_rows.txt',
  ], lib=LIBS) +
  expand([
    f'{af_dir}/af_{{run}}/{af_rna_dir}af_counts_mat.h5',
    f'{af_dir}/af_{{run}}/{af_rna_dir}knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz',
    f'{af_dir}/af_{{run}}/{af_rna_dir}ambient_params_{{run}}_{DATE_STAMP}.yaml',
  ], run=RUNS)
)
chem_stats_outs = [] if IS_FLEX else [f'{af_dir}/chemistry_statistics_all_runs_{DATE_STAMP}.csv']

# pseudobulk empty outputs — skipped when ambient gene calculation is not possible
pb_empty_outs = [
  f'{pb_dir}/af_paths_{FULL_TAG}_{DATE_STAMP}.csv',
  f'{pb_dir}/pb_empties_{FULL_TAG}_{DATE_STAMP}.rds',
] if CAN_CALC_AMBIENT_GENES else []

# hvgs html report — skipped when ambient gene calculation is not possible
hvgs_html_outs = [
  f'{rmd_dir}/{SHORT_TAG}_hvgs.Rmd',
  f'{docs_dir}/{SHORT_TAG}_hvgs.html',
] if CAN_CALC_AMBIENT_GENES else []

# label_celltypes outputs — included when label_celltypes block is present
_names_entries = [e for e in LABELLER_PARAMS if e.get('save_cluster_names_file', False)]
_names_mkr_sel_res = config['marker_genes']['mkr_sel_res'] if _names_entries else None
label_celltypes_outs = [
  *expand(f'{lbl_dir}/labels_{{labeller}}_model_{{model}}_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    zip,
    labeller = [e['labeller'] for e in LABELLER_PARAMS],
    model    = [e['model']    for e in LABELLER_PARAMS]),
  *expand(f'{lbl_dir}/cluster_names_for_shiny_{{labeller}}_{{model}}_{FULL_TAG}_{_names_mkr_sel_res}_{DATE_STAMP}.csv',
    zip,
    labeller = [e['labeller'] for e in _names_entries],
    model    = [e['model']    for e in _names_entries]),
  code_dir + '/label_celltypes.R',
  f'{rmd_dir}/{SHORT_TAG}_label_celltypes.Rmd',
  f'{docs_dir}/{SHORT_TAG}_label_celltypes.html'
] if LABELLER_PARAMS else []

cell_cycle_outs = [
  f'{cell_cycle_dir}/tricycle_scores_{FULL_TAG}_{DATE_STAMP}.csv.gz',
  f'{cell_cycle_dir}/tricycle_marker_expression_{FULL_TAG}_{DATE_STAMP}.csv.gz',
  f'{cell_cycle_dir}/tricycle_origin_{FULL_TAG}_{DATE_STAMP}.csv',
  f'{cell_cycle_dir}/tricycle_origin_sensitivity_{FULL_TAG}_{DATE_STAMP}.csv',
  f'{cell_cycle_dir}/tricycle_origin_diagnostics_{FULL_TAG}_{DATE_STAMP}.csv.gz',
  f'{cell_cycle_dir}/tricycle_blob_{FULL_TAG}_{DATE_STAMP}.csv',
  code_dir + '/cell_cycle.R',
  f'{rmd_dir}/{SHORT_TAG}_cell_cycle.Rmd',
  f'{docs_dir}/{SHORT_TAG}_cell_cycle.html'
] if 'cell_cycle' in config else []

doublet_id_data_outs = [
  f'{dbl_dir}/scDblFinder_real_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz',
  f'{dbl_dir}/scDblFinder_artificial_doublets_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz',
  f'{dbl_dir}/scDblFinder_summary_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz'
]

# one rule to rule them all
rule all:
  input:
    hto_index_outs,
    hto_af_outs,
    adt_af_outs,
    af_mapping_outs,
    expand(
      [
        f'{amb_dir}/ambient_{{run}}/ambient_{{run}}_{DATE_STAMP}_output_paths.yaml',
        f'{amb_dir}/ambient_{{run}}/barcodes_qc_metrics_{{run}}_{DATE_STAMP}.csv.gz'
      ],
      run = RUNS),
    chem_stats_outs,
    f'{amb_dir}/ambient_run_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
    # doublet id
    expand(
      f'{dbl_dir}/dbl_{{run}}/scDblFinder_{{run}}_outputs_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      run = RUNS),
    # demultiplexing
    hto_sce_fs,
    # qc
    f'{qc_dir}/qc_thresholds_by_{BATCH_VAR}_{FULL_TAG}_{DATE_STAMP}.csv',
    f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/qc_{BATCH_VAR}_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
    doublet_id_data_outs,
    # pseudobulks and empties
    pb_empty_outs,
    f'{pb_dir}/pb_cells_all_{FULL_TAG}_{DATE_STAMP}.rds',
    f'{empty_dir}/edger_empty_genes_all_{FULL_TAG}_{DATE_STAMP}.csv.gz' if CAN_CALC_AMBIENT_GENES else [],
    # hvgs
    f'{hvg_dir}/hvg_paths_{FULL_TAG}_{DATE_STAMP}.csv',
    f'{hvg_dir}/standardized_variance_stats_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    f'{hvg_dir}/hvg_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5', 
    f'{hvg_dir}/top_hvgs_doublet_counts_{FULL_TAG}_{DATE_STAMP}.h5',
    # integration
    f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    cell_cycle_outs,
    expand(f'{int_dir}/anndata_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5ad', batch = BATCHES),
    clean_sce_fs,
    f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml', 
    # marker genes
    f'{mkr_dir}/pb_{FULL_TAG}_{config['marker_genes']['mkr_sel_res']}_{DATE_STAMP}.bpcells',
    f'{mkr_dir}/pb_marker_genes_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_{DATE_STAMP}.csv.gz',
    f'{mkr_dir}/pb_hvgs_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_{DATE_STAMP}.csv.gz',
    # fgsea outputs
    fgsea_outs, 
    # code
    r_scripts,
    # markdowns
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{rmd_dir}/{SHORT_TAG}_ambient.Rmd',
    f'{rmd_dir}/{SHORT_TAG}_qc.Rmd', 
    f'{rmd_dir}/{SHORT_TAG}_integration.Rmd',
    f'{rmd_dir}/{SHORT_TAG}_marker_genes_{config['marker_genes']['mkr_sel_res']}.Rmd', 
    hto_rmd_f,
    # reports
    f'{docs_dir}/{SHORT_TAG}_mapping.html', 
    f'{docs_dir}/{SHORT_TAG}_ambient.html',
    f'{docs_dir}/{SHORT_TAG}_qc.html',
    hvgs_html_outs,
    f'{docs_dir}/{SHORT_TAG}_integration.html',
    f'{docs_dir}/{SHORT_TAG}_marker_genes_{config['marker_genes']['mkr_sel_res']}.html',
    hto_html_f,
    # label_celltypes
    label_celltypes_outs


rule mapping:
  input:
    hto_index_outs,
    hto_af_outs,
    adt_af_outs,
    af_mapping_outs,
    chem_stats_outs,
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{docs_dir}/{SHORT_TAG}_mapping.html'


rule demux:
  input: 
    hto_sce_fs,
    hto_rmd_f, 
    hto_html_f


rule ambient:
  input: 
    expand(f'{amb_dir}/ambient_{{run}}/ambient_{{run}}_{DATE_STAMP}_output_paths.yaml', run = RUNS),
    expand(f'{amb_dir}/ambient_{{run}}/barcodes_qc_metrics_{{run}}_{DATE_STAMP}.csv.gz', run = RUNS),
    f'{amb_dir}/ambient_run_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{docs_dir}/{SHORT_TAG}_mapping.html',
    f'{rmd_dir}/{SHORT_TAG}_ambient.Rmd',
    f'{docs_dir}/{SHORT_TAG}_ambient.html'


rule qc:
  params:
    mito_str        = config['mapping_af']['af_mito_str'],
    exclude_mito    = config['qc']['exclude_mito'],
    hard_min_counts = config['qc']['qc_hard_min_counts'],
    hard_min_feats  = config['qc']['qc_hard_min_feats'],
    hard_max_mito   = config['qc']['qc_hard_max_mito'],
    min_counts      = config['qc']['qc_min_counts'],
    max_counts      = config['qc']['qc_max_counts'],
    min_feats       = config['qc']['qc_min_feats'],
    max_feats       = config['qc']['qc_max_feats'],
    min_mito        = config['qc']['qc_min_mito'],
    max_mito        = config['qc']['qc_max_mito'],
    min_splice      = config['qc']['qc_min_splice'],
    max_splice      = config['qc']['qc_max_splice'],
    run_var         = RUN_VAR,
    demux_type      = config['multiplexing']['demux_type'],
    dbl_min_feats   = config['qc']['dbl_min_feats']
  input:     
    expand([
      f'{dbl_dir}/dbl_{{run}}/scDblFinder_{{run}}_outputs_{FULL_TAG}_{DATE_STAMP}.csv.gz'
      ], run = RUNS),
    f'{qc_dir}/qc_thresholds_by_{BATCH_VAR}_{FULL_TAG}_{DATE_STAMP}.csv',
    f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{qc_dir}/qc_{BATCH_VAR}_statistics_{FULL_TAG}_{DATE_STAMP}.csv', 
    doublet_id_data_outs,
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{docs_dir}/{SHORT_TAG}_mapping.html',
    f'{rmd_dir}/{SHORT_TAG}_ambient.Rmd',
    f'{docs_dir}/{SHORT_TAG}_ambient.html',
    f'{rmd_dir}/{SHORT_TAG}_qc.Rmd',
    f'{docs_dir}/{SHORT_TAG}_qc.html'


rule hvg:
  params:
    hvg_method  = config['hvg']['hvg_method'],
    n_hvgs      = config['hvg']['hvg_n_hvgs'],
    exclude_ambient_genes = config['hvg']['hvg_exclude_ambient_genes']
  input:
    f'{hvg_dir}/hvg_paths_{FULL_TAG}_{DATE_STAMP}.csv',
    f'{hvg_dir}/standardized_variance_stats_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    f'{hvg_dir}/hvg_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5', 
    f'{hvg_dir}/top_hvgs_doublet_counts_{FULL_TAG}_{DATE_STAMP}.h5',
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{docs_dir}/{SHORT_TAG}_mapping.html',
    f'{rmd_dir}/{SHORT_TAG}_ambient.Rmd',
    f'{docs_dir}/{SHORT_TAG}_ambient.html',
    doublet_id_data_outs,
    f'{rmd_dir}/{SHORT_TAG}_qc.Rmd',
    f'{docs_dir}/{SHORT_TAG}_qc.html',
    hvgs_html_outs


if 'cell_cycle' in config:
  rule cell_cycle:
    input:
      cell_cycle_outs


rule integration:
  input:
    expand(f'{int_dir}/anndata_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5ad', batch = BATCHES),
    clean_sce_fs, 
    f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml', 
    f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    f'{rmd_dir}/{SHORT_TAG}_mapping.Rmd',
    f'{docs_dir}/{SHORT_TAG}_mapping.html',
    f'{rmd_dir}/{SHORT_TAG}_ambient.Rmd',
    f'{docs_dir}/{SHORT_TAG}_ambient.html',
    doublet_id_data_outs,
    f'{rmd_dir}/{SHORT_TAG}_qc.Rmd',
    f'{docs_dir}/{SHORT_TAG}_qc.html',
    hvgs_html_outs,
    f'{rmd_dir}/{SHORT_TAG}_integration.Rmd',
    f'{docs_dir}/{SHORT_TAG}_integration.html'


rule marker_genes:
  input:     
    f'{mkr_dir}/pb_{FULL_TAG}_{config['marker_genes']['mkr_sel_res']}_{DATE_STAMP}.bpcells',
    f'{mkr_dir}/pb_marker_genes_{FULL_TAG}_{config['marker_genes']['mkr_sel_res']}_{DATE_STAMP}.csv.gz',
    f'{mkr_dir}/pb_hvgs_{FULL_TAG}_{config['marker_genes']['mkr_sel_res']}_{DATE_STAMP}.csv.gz',
    # fgsea outputs
    fgsea_outs, 
    f'{rmd_dir}/{SHORT_TAG}_marker_genes_{config['marker_genes']['mkr_sel_res']}.Rmd',
    f'{docs_dir}/{SHORT_TAG}_marker_genes_{config['marker_genes']['mkr_sel_res']}.html'


rule label_celltypes:
  input:
    label_celltypes_outs


if TRAIN_XGB_PARAMS is not None:
  rule train_xgboost:
    input:
      f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_xgboost_model.json',
      f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_fulldata_predictions.csv.gz',
      f'{rmd_dir}/{SHORT_TAG}_train_{TRAIN_XGB_PARAMS["xgboost_tag"]}.Rmd',
      f'{docs_dir}/{SHORT_TAG}_train_{TRAIN_XGB_PARAMS["xgboost_tag"]}.html'

# define rules that are needed
include: "mapping.smk"
if config['multiplexing']['demux_type'] == "hto":
  include: "hto.smk"
include: "ambient.smk"
include: "qc.smk"
include: "pb_empties.smk"
include: "hvgs.smk"
# Tricycle defines CELL_CYCLE_ENABLED and score paths used by integration.smk.
include: "tricycle.smk"
include: "integration.smk"
include: "marker_genes.smk"
include: "render_htmls.smk"
include: "label_celltypes.smk"
include: "train_xgboost.smk"
