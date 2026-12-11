import json
# load modules
import os
import sys
import re
import glob
import pathlib
import pandas as pd
import polars as pl
import yaml
import warnings
from snakemake.utils import validate, min_version

# import utils
scprocess_dir = pathlib.Path(config.pop('scprocess_dir'))
sys.path.append(str(scprocess_dir / 'scripts'))
from scprocess_utils import *
from zoom import *

# optional zoom selected by `scprocess run -r zoom --zoom NAME`; absent runs all
# zooms. Remove it before the project config is validated.
ZOOM_NAME       = config.pop('zoom_name', None)

# define some things
proj_schema_f   = scprocess_dir / "resources/schemas/config.schema.json"
zoom_schema_f   = scprocess_dir / "resources/schemas/zoom.schema.json"
scdata_dir      = pathlib.Path(os.getenv('SCPROCESS_DATA_DIR'))
# check config
config          = check_config(config, proj_schema_f, scdata_dir, scprocess_dir)

# get lists of parameters
LIB_PARAMS, LIB_VAR = get_lib_parameters(config, scdata_dir)
LIBS                = list(LIB_PARAMS.keys())
RUN_PARAMS, RUN_VAR = get_run_parameters(config, scdata_dir, LIB_VAR, LIBS)
RUNS                = list(RUN_PARAMS.keys())
BATCH_PARAMS, BATCH_VAR, SAMPLES = get_batch_parameters(config, RUNS, scdata_dir)
BATCHES             = list(BATCH_PARAMS.keys())
RUNS_TO_BATCHES, RUNS_TO_SAMPLES, _ = get_runs_to_batches(config, RUNS, BATCHES, BATCH_VAR, LIBS)
RESOURCE_PARAMS     = prep_resource_params(config, scprocess_dir, LIB_PARAMS, BATCHES)
LABELLER_PARAMS     = get_labeller_parameters(config, proj_schema_f, scdata_dir)

# get zoom parameters
ZOOM_PARAMS         = get_zoom_parameters(config, zoom_schema_f, scdata_dir)
ZOOMS               = get_zooms_to_run(ZOOM_PARAMS, ZOOM_NAME)

# check the label_celltypes entries of every zoom now, rather than when its report is built
for _zoom_name in ZOOM_PARAMS:
  get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, _zoom_name)

# Keep report and training file patterns distinct, e.g. so that
# X_fulldata_predictions.csv.gz cannot match {ref_tag}_predictions.csv.gz and
# zoom_neurons_train_xgboost_x.html cannot match zoom_{zoom_name}_{mkr_sel_res}.html.
# '(?!)' never matches, for projects whose zooms train no classifier.
ZOOM_XGB_TAGS       = [ZOOM_PARAMS[zoom_name]['train_xgboost']['xgboost_tag']
  for zoom_name in ZOOM_PARAMS if 'train_xgboost' in ZOOM_PARAMS[zoom_name]]

wildcard_constraints:
  mkr_sel_res = r'[0-9]+(\.[0-9]+)?',
  ref_tag     = '|'.join(re.escape(tag) for tag in ZOOM_XGB_TAGS) or '(?!)'

# unpack some variables that we use a lot
PROJ_DIR        = config['project']['proj_dir']
FULL_TAG        = config['project']['full_tag']
SHORT_TAG       = config['project']['short_tag']
DATE_STAMP      = config['project']['date_stamp']
GENOME_REF      = config['project'].get('probe_set', config['project'].get('ref_txome', ''))
# 'human' / 'mouse' if GSEA gene sets are available for this reference, otherwise ''
GSEA_ORGANISM   = get_gsea_organism(GENOME_REF, scdata_dir)

# specify locations
benchmark_dir = f"{PROJ_DIR}/.resources"
logs_dir      = f"{PROJ_DIR}/.log"
code_dir      = f"{PROJ_DIR}/code"
amb_dir       = f"{PROJ_DIR}/output/{SHORT_TAG}_ambient"
qc_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_qc"
int_dir       = f"{PROJ_DIR}/output/{SHORT_TAG}_integration"
pb_dir        = f"{PROJ_DIR}/output/{SHORT_TAG}_pseudobulk"
hvg_dir       = f"{PROJ_DIR}/output/{SHORT_TAG}_hvg"
cell_cycle_dir = f"{PROJ_DIR}/output/{SHORT_TAG}_cell_cycle"
rmd_dir       = f"{PROJ_DIR}/analysis"
docs_dir      = f"{PROJ_DIR}/public"
zoom_dir      = f"{PROJ_DIR}/output/{SHORT_TAG}_zoom"
TRICYCLE_SCORES_F = f'{cell_cycle_dir}/tricycle_scores_{FULL_TAG}_{DATE_STAMP}.csv.gz'


# define zoom marker outputs
zoom_mkr_report_outs = [
  file
  for zoom_name, mkr_sel_res, do_gsea in zip(
    ZOOMS,
    [ZOOM_PARAMS[zoom]['marker_genes']['mkr_sel_res'] for zoom in ZOOMS],
    [ZOOM_PARAMS[zoom]['marker_genes']['mkr_do_gsea'] for zoom in ZOOMS]
  )
  for file in (
    [
      '%s/%s/pb_%s_%s_%s_%s.bpcells' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP),
      '%s/%s/pb_marker_genes_%s_%s_%s_%s.csv.gz' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP),
      '%s/%s/pb_hvgs_%s_%s_%s_%s.csv.gz' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP),
      '%s/%s_zoom_%s_%s.Rmd' % (rmd_dir, SHORT_TAG, zoom_name, mkr_sel_res),
      '%s/%s_zoom_%s_%s.html' % (docs_dir, SHORT_TAG, zoom_name, mkr_sel_res)
    ] + (
      [
      '%s/%s/fgsea_%s_%s_%s_go_bp_%s.csv.gz' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP),
      '%s/%s/fgsea_%s_%s_%s_go_cc_%s.csv.gz' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP),
      '%s/%s/fgsea_%s_%s_%s_go_mf_%s.csv.gz' % (zoom_dir, zoom_name, FULL_TAG, zoom_name, mkr_sel_res, DATE_STAMP)
      ] if do_gsea and GSEA_ORGANISM
        else []
      )
  )
]

zooms_to_save_sce     = [ zoom_name for zoom_name in ZOOMS if ZOOM_PARAMS[zoom_name]['zoom']['save_subset_sces']]
zooms_to_save_anndata = [ zoom_name for zoom_name in ZOOMS if ZOOM_PARAMS[zoom_name]['zoom']['save_subset_anndata']]

ZOOM_OUT_MAP = {}
for zoom_name in ZOOMS:
  ZOOM_OUT_MAP[zoom_name] = {}
  for b in BATCHES:
    ZOOM_OUT_MAP[zoom_name][b] = {}
    if zoom_name in zooms_to_save_sce:
      ZOOM_OUT_MAP[zoom_name][b]["sce"]   = f"{zoom_dir}/{zoom_name}/sce_objects/sce_cells_clean_{b}_{FULL_TAG}_{zoom_name}_{DATE_STAMP}.rds"
    if zoom_name in zooms_to_save_anndata:
      ZOOM_OUT_MAP[zoom_name][b]["adata"] = f"{zoom_dir}/{zoom_name}/anndata_objects/anndata_cells_clean_{b}_{FULL_TAG}_{zoom_name}_{DATE_STAMP}.h5ad"

zoom_all_subset_fs = [
  path
  for name_dict in ZOOM_OUT_MAP.values()
  for b_dict in name_dict.values()
  for path in b_dict.values()
]

zoom_cluster_names_fs = [
  f'{zoom_dir}/{zoom_name}/cluster_names_for_shiny_{FULL_TAG}_{zoom_name}_{ZOOM_PARAMS[zoom_name]["marker_genes"]["mkr_sel_res"]}_{DATE_STAMP}.csv'
  for zoom_name in ZOOMS
  if ZOOM_PARAMS[zoom_name]['zoom']['save_cluster_names_file']
]

rule zoom:
  input:
    # zoom sample qc
    expand(f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
      zoom_name = ZOOMS),
    # zoom pseudobulks and empties
    expand(f'{zoom_dir}/{{zoom_name}}/pb_cells_{BATCH_VAR}_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.rds',
      zoom_name = ZOOMS),
    expand(f'{zoom_dir}/{{zoom_name}}/edger_empty_genes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz', 
      zoom_name = ZOOMS), 
    # zoom hvgs
    expand(f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv', 
      zoom_name = ZOOMS),  
    expand(f'{zoom_dir}/{{zoom_name}}/standardized_variance_stats_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz', 
      zoom_name = ZOOMS), 
    expand(f'{zoom_dir}/{{zoom_name}}/hvg_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz', 
      zoom_name = ZOOMS), 
    expand(f'{zoom_dir}/{{zoom_name}}/top_hvgs_counts_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.h5', 
      zoom_name = ZOOMS), 
    # zoom integration
    expand(f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz', 
      zoom_name = ZOOMS),
    # zoom marker genes, fgsea and html report
    zoom_mkr_report_outs, 
    # zoom sce and anndata subsets (optional)
    zoom_all_subset_fs,
    # suggested cluster names for Shiny (optional)
    zoom_cluster_names_fs,



localrules: zoom_assign_prediction_chunks, zoom_make_tmp_pb_cells_df, zoom_make_hvg_df, zoom_merge_group_mean_var, zoom_merge_stats_for_std_variance, zoom_copy_train_xgboost_r


rule zoom_check_clusters:
  input:
    labels_f    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['_original_labels_f']
  output:
    check_f     = f'{zoom_dir}/{{zoom_name}}/zoom_clusters_check_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.ok'
  params:
    labels_col  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    sel_labels  = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels'])
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_check_clusters', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_check_clusters', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_check_clusters_{{zoom_name}}_{DATE_STAMP}.log'
  conda:
    '../envs/py_env/py_env.yaml'
  shell: """
    exec &>> {log}

    PYTHONPATH='{scprocess_dir}/scripts' python3 -c "from zoom import zoom_check_clusters; \
      zoom_check_clusters('{input.labels_f}', '{params.labels_col}', '{params.sel_labels}', '{output.check_f}')"
    """


rule zoom_save_cluster_names:
  """Generate zoom cluster names from the retained parent cell-type predictions."""
  input:
    labels_f      = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    integration_f = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    names_f       = f'{zoom_dir}/{{zoom_name}}/cluster_names_for_shiny_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv'
  retries: config['resources']['retries']
  log:
    f'{logs_dir}/zoom/zoom_save_cluster_names_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/label_celltypes.py save_cluster_names \
      --labels_f      {input.labels_f} \
      --integration_f {input.integration_f} \
      --mkr_sel_res   {wildcards.mkr_sel_res} \
      --output_f      {output.names_f}
    """


rule zoom_filter_cells_qc:
  input:
    labels_f    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['_original_labels_f'],
    check_f     = f'{zoom_dir}/{{zoom_name}}/zoom_clusters_check_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.ok',
    qc_all_f    = f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz'
  output:
    filtered_f  = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  params:
    labels_col    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    sel_labels    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels'],
    qc_min_counts = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_counts'),
    qc_max_counts = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_counts'),
    qc_min_feats  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_feats'),
    qc_max_feats  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_feats'),
    qc_min_mito   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_mito'),
    qc_max_mito   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_mito'),
    qc_min_splice = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_splice'),
    qc_max_splice = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_splice'),
    exclude_sample_ids = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom'].get('exclude', {}).get('sample_id', []),
    exclude_pool_ids   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom'].get('exclude', {}).get('pool_id', [])
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_filter_cells_qc', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_filter_cells_qc', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_filter_cells_qc_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      sys.stdout = f
      sys.stderr = f

      filter_zoom_labels_by_qc(
        labels_f      = str(input.labels_f),
        qc_all_f      = input.qc_all_f,
        output_f      = output.filtered_f,
        labels_col    = params.labels_col,
        sel_labels    = params.sel_labels,
        qc_min_counts = params.qc_min_counts,
        qc_max_counts = params.qc_max_counts,
        qc_min_feats  = params.qc_min_feats,
        qc_max_feats  = params.qc_max_feats,
        qc_min_mito   = params.qc_min_mito,
        qc_max_mito   = params.qc_max_mito,
        qc_min_splice = params.qc_min_splice,
        qc_max_splice = params.qc_max_splice,
        exclude_sample_ids = params.exclude_sample_ids,
        exclude_pool_ids   = params.exclude_pool_ids
      )


rule zoom_aggregate_labels:
  """Re-aggregate the project's predictions for one label_celltypes entry using the zoom's high-resolution clusters."""
  input:
    # all cells of the project; joining to the zoom integration keeps just the cells in the zoom
    labels_f      = lambda wildcards: get_zoom_parent_labels_f(
      PROJ_DIR, SHORT_TAG, FULL_TAG, DATE_STAMP, wildcards.labeller, wildcards.model),
    integration_f = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    label_specs_f = lambda wildcards: get_zoom_label_entry(
      ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name, wildcards.labeller, wildcards.model)['label_specs_f'] or []
  output:
    labels_f      = f'{zoom_dir}/{{zoom_name}}/aggregated_labels_{FULL_TAG}_{{zoom_name}}_{{labeller}}_{{model}}_{DATE_STAMP}.csv.gz'
  wildcard_constraints:
    labeller      = 'celltypist|scprocess'
  params:
    hi_res_cl     = lambda wildcards: get_zoom_label_entry(
      ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name, wildcards.labeller, wildcards.model)['hi_res_cl'],
    min_cl_prop   = lambda wildcards: get_zoom_label_entry(
      ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name, wildcards.labeller, wildcards.model)['min_cl_prop'],
    label_specs_f = lambda wildcards, input: str(input.label_specs_f),
    batch_var     = BATCH_VAR
  threads: 4
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_aggregate_labels', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_aggregate_labels', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_aggregate_labels_{{zoom_name}}_{{labeller}}_{{model}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/zoom_aggregate_labels_{{zoom_name}}_{{labeller}}_{{model}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/label_celltypes.py aggregate_predictions \
      {input.labels_f} \
      --int_f           {input.integration_f} \
      --hi_res_cl       {params.hi_res_cl} \
      --min_cl_prop     {params.min_cl_prop} \
      --batch_var       {params.batch_var} \
      --label_specs_f={params.label_specs_f:q} \
      --agg_f           {output.labels_f}
    """


rule zoom_copy_train_xgboost_r:
  input:
    src = scprocess_dir / "scripts" / "train_xgboost.R"
  output:
    dst = f"{code_dir}/train_xgboost.R"
  shell: "cp {input.src} {output.dst}"


rule zoom_get_sample_statistics:
  input:
    qc_stats_f      = f'{qc_dir}/qc_{BATCH_VAR}_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
    zoom_lbls_f     = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    zoom_stats_f    = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  params:
    zoom_lbls_col   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    zoom_lbls       = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels'],
    batch_var       = BATCH_VAR,
    batches         = BATCHES,
    zoom_min_n_smpl = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc']['qc_min_cells'],
    ambient_method  = config['ambient']['ambient_method']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_get_sample_statistics', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_get_sample_statistics', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_get_sample_statistics_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f

      zoom_stats_df   = extract_zoom_sample_statistics(input.qc_stats_f, input.zoom_lbls_f,
        params.zoom_lbls_col, params.zoom_lbls, params.batches, params.batch_var,
        params.zoom_min_n_smpl, params.ambient_method)
      zoom_stats_df.write_csv(output.zoom_stats_f)


# pseudobulks and empties
rule zoom_make_one_pb_cells:
  input:
    batch_lu_f    = f'{pb_dir}/runs_to_batches_{FULL_TAG}_{DATE_STAMP}.csv',
    filt_counts_f = lambda wildcards: get_filtered_counts_file(wildcards.run, config['ambient']['ambient_method'], amb_dir, DATE_STAMP),
    h5_paths_f    = f'{hvg_dir}/hvg_paths_{FULL_TAG}_{DATE_STAMP}.csv',
    coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    qc_stats_f    = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    zoom_lbls_f   = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    pb_cells_f    = temp(f'{zoom_dir}/{{zoom_name}}/tmp_pb_cells_{{zoom_name}}_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds')
  params:
    run_var       = RUN_VAR,
    batch_var     = BATCH_VAR,
    zoom_lbls_col = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    zoom_lbls     = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels'])
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_make_one_pb_cells', 'memory', attempt, wildcards.run),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_make_one_pb_cells', 'time', attempt, wildcards.run)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_make_one_pb_cells_{{zoom_name}}_{{run}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_make_one_pb_cells_{{zoom_name}}_{{run}}_{DATE_STAMP}.log'
  conda: 
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/utils.R'); source('{scprocess_dir}/scripts/pseudobulk_and_empties.R'); \
    make_pb_cells(
      sel_run     = '{wildcards.run}',
      batch_lu_f  = '{input.batch_lu_f}',
      qc_stats_f  = '{input.qc_stats_f}',
      h5_paths_f  = '{input.h5_paths_f}', 
      coldata_f   = '{input.coldata_f}',
      run_var     = '{params.run_var}',
      batch_var   = '{params.batch_var}',
      subset_f    = '{input.zoom_lbls_f}',
      subset_col  = '{params.zoom_lbls_col}',
      subset_str  = '{params.zoom_lbls}',
      pb_cells_f  = '{output.pb_cells_f}'
    )"
    """


rule zoom_make_tmp_pb_cells_df:
  input:
    pb_cells_fs = lambda wildcards: expand(
        f'{zoom_dir}/{{zoom_name}}/tmp_pb_cells_{{zoom_name}}_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds',
        run=RUNS,
        zoom_name=[wildcards.zoom_name]  
    )
  output:
    cells_paths_f = temp(f'{zoom_dir}/{{zoom_name}}/tmp_pb_cells_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv')
  params:
    run_var = RUN_VAR,
    runs    = RUNS
  log:
    f'{logs_dir}/zoom/zoom_make_tmp_pb_cells_df_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f
    
      import os
      import polars as pl

      paths_df = pl.DataFrame({
        params.run_var: params.runs,
        "pb_path": input.pb_cells_fs
      })
      paths_df = paths_df.filter(
        pl.col("pb_path").map_elements(os.path.getsize, return_dtype=pl.Int64) > 0
      )
      paths_df.write_csv(output.cells_paths_f)


rule zoom_merge_pb_cells:
  input:
    rowdata_f     = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    cells_paths_f = f'{zoom_dir}/{{zoom_name}}/tmp_pb_cells_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    pb_cells_fs   = lambda wildcards: expand(
        f'{zoom_dir}/{{zoom_name}}/tmp_pb_cells_{{zoom_name}}_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds',
        run=RUNS, zoom_name=[wildcards.zoom_name])
  output:
    pb_cells_f    = f'{zoom_dir}/{{zoom_name}}/pb_cells_{BATCH_VAR}_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.rds'
  params:
    batch_var     = BATCH_VAR
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_merge_pb_cells', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_merge_pb_cells', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_merge_pb_cells_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_merge_pb_cells_{{zoom_name}}_{DATE_STAMP}.log'
  conda: 
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/utils.R'); source('{scprocess_dir}/scripts/pseudobulk_and_empties.R'); \
    merge_pbs_cells( \
      cells_paths_f = '{input.cells_paths_f}', 
      rowdata_f     = '{input.rowdata_f}',
      batch_var     = '{params.batch_var}',
      pb_cells_f    = '{output.pb_cells_f}'
    )"
    """


rule zoom_calculate_ambient_genes:
  input:
    pb_empty_f      = f'{pb_dir}/pb_empties_{FULL_TAG}_{DATE_STAMP}.rds', 
    zoom_pb_f       = f'{zoom_dir}/{{zoom_name}}/pb_cells_{BATCH_VAR}_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.rds'
  output:
    zoom_empty_gs_f = f'{zoom_dir}/{{zoom_name}}/edger_empty_genes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  params:
    zoom_fdr_thr    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['pb_empties']['ambient_genes_fdr_thr'],
    zoom_logfc_thr  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['pb_empties']['ambient_genes_logfc_thr']
  threads: 4
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_calculate_ambient_genes', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_calculate_ambient_genes', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_calculate_ambient_genes_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_calculate_ambient_genes_{{zoom_name}}_{DATE_STAMP}.log'
  conda: 
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/utils.R'); source('{scprocess_dir}/scripts/pseudobulk_and_empties.R'); \
    calc_empty_genes(
      pb_cells_f = '{input.zoom_pb_f}',
      pb_empty_f = '{input.pb_empty_f}',
      fdr_thr    = {params.zoom_fdr_thr}, 
      logfc_thr  = {params.zoom_logfc_thr},
      empty_gs_f = '{output.zoom_empty_gs_f}'
    )"
    """

# highly variable genes
rule zoom_make_hvg_df:
  input:
    amb_yaml_fs = expand([f'{amb_dir}/ambient_{{run}}/ambient_{{run}}_{DATE_STAMP}_output_paths.yaml'], run=RUNS)
  output:
    hvg_paths_f = f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  params:
    demux_type  = config['multiplexing']['demux_type'],
    run_var     = RUN_VAR,
    runs        = RUNS,
    mapping     = RUNS_TO_BATCHES,
    batch_var   = BATCH_VAR
  log: 
    f'{logs_dir}/zoom/zoom_make_hvg_df_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f
    
      hvg_df = make_hvgs_input_df( 
        params.runs, input.amb_yaml_fs, params.run_var, params.batch_var, params.mapping,
        params.demux_type, FULL_TAG, DATE_STAMP, f"{zoom_dir}/{wildcards.zoom_name}"
      )
      hvg_df.write_csv(output.hvg_paths_f)


rule zoom_make_tmp_csr_matrix:
  input:
    rowdata_f       = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    hvg_paths_f     = f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    smpl_stats_f    = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    zoom_lbls_f     = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    clean_h5_f      = temp(expand([
      f'{zoom_dir}/{{zoom_name}}/chunked_counts_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5'
      ], batch = BATCHES, allow_missing = True))
  params:
    zoom_lbls_col   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    zoom_lbls       = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels']),
    run_var         = RUN_VAR,
    batch_var       = BATCH_VAR,
    demux_type      = config['multiplexing']['demux_type'],
    zoom_chunk_size = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_chunk_size'],
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_make_tmp_csr_matrix', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_make_tmp_csr_matrix', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_make_tmp_csr_matrix_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_make_tmp_csr_matrix_{{zoom_name}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/hvgs.py get_csr_counts \
      {input.hvg_paths_f} \
      {input.zoom_lbls_f} \
      "{params.zoom_lbls_col}" \
      "{input.smpl_stats_f}" \
      {input.rowdata_f} \
      {params.run_var} \
      {params.batch_var} \
      {params.demux_type} \
      --keep_vals_str "{params.zoom_lbls}" \
      --chunksize {params.zoom_chunk_size} \
      --ncores {threads}
    """


rule zoom_get_stats_for_std_variance_for_sample:
  input: 
    rowdata_f     = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    clean_h5_f    = f'{zoom_dir}/{{zoom_name}}/chunked_counts_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5',
    smpl_stats_f  = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  output:
    std_var_stats_f = temp(f'{zoom_dir}/{{zoom_name}}/tmp_std_var_stats_{{batch}}_sample_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz')
  params:
    batch_var = BATCH_VAR
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_stats_for_std_variance_for_sample', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_get_stats_for_std_variance_for_sample', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_get_stats_for_std_variance_for_sample_{{zoom_name}}_{{batch}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_get_stats_for_std_variance_for_sample_{{zoom_name}}_{{batch}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/hvgs.py calculate_std_var_stats_for_sample \
      {wildcards.batch} \
      {params.batch_var} \
      {input.smpl_stats_f} \
      {input.clean_h5_f} \
      {input.rowdata_f} \
      {output.std_var_stats_f}
    """


rule zoom_get_mean_var_for_group:
  input:
    rowdata_f     = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    clean_h5_f    = expand(
      f'{zoom_dir}/{{zoom_name}}/chunked_counts_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5',
      batch = BATCHES, allow_missing = True),
    hvg_paths_f   = f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    smpl_stats_f  = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  output: 
    mean_var_f    = temp(f'{zoom_dir}/{{zoom_name}}/tmp_mean_var_{{group}}_group_chunk_{{chunk}}_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz')
  params:
    metadata_f          = config['project']['sample_metadata'],
    batch_var           = BATCH_VAR,
    zoom_hvg_method     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_method'], 
    zoom_hvg_chunk_size = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_chunk_size'], 
    zoom_group_var      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_metadata_split_var']
  threads: 8
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_mean_var_for_group', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_mean_var_for_group', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_get_mean_var_for_group_{{zoom_name}}_{{group}}_chunk_{{chunk}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_get_mean_var_for_group_{{zoom_name}}_{{group}}_chunk_{{chunk}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    GROUPVAR_FLAG=""
    if [ "{params.zoom_hvg_method}" = "groups" ]; then
      GROUPVAR_FLAG="--groupvar {params.zoom_group_var}"
    fi

    python3 {scprocess_dir}/scripts/hvgs.py calculate_mean_var_for_chunk \
      {input.hvg_paths_f} \
      {input.rowdata_f} \
      {params.metadata_f} \
      {input.smpl_stats_f} \
      {output.mean_var_f} \
      {wildcards.chunk} \
      {params.zoom_hvg_method} \
      {params.batch_var} \
      --chunksize {params.zoom_hvg_chunk_size} \
      --group {wildcards.group} \
      --ncores {threads} \
      $GROUPVAR_FLAG
    """


rule zoom_merge_group_mean_var:
  input:         
    mean_var_f    = lambda wildcards: get_zoom_raw_mean_var_files(wildcards.zoom_name, zoom_dir, ZOOM_PARAMS, FULL_TAG, DATE_STAMP)
  output:
    mean_var_merged_f = temp(f'{zoom_dir}/{{zoom_name}}/means_variances_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz')
  threads: 1
  log:
    f'{logs_dir}/zoom/zoom_get_mean_var_for_group_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f
      
      merge_tmp_files(input.mean_var_f, output.mean_var_merged_f)


rule zoom_get_estimated_variances:
  input:
    mean_var_merged_f = f'{zoom_dir}/{{zoom_name}}/means_variances_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    estim_vars_f      = temp(f'{zoom_dir}/{{zoom_name}}/estimated_variances_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz')
  params: 
    zoom_hvg_method   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_method'],
    batch_var         = BATCH_VAR
  threads: 1
  retries: config['resources']['retries']
  conda:
    '../envs/hvgs/hvgs.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_estimated_variances', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_estimated_variances', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_get_estimated_variances_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_get_estimated_variances_{{zoom_name}}_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/hvgs.py calculate_estimated_vars \
      {output.estim_vars_f} \
      {params.zoom_hvg_method} \
      {params.batch_var} \
      {input.mean_var_merged_f}
    """


rule zoom_get_stats_for_std_variance_for_group:
  input: 
    rowdata_f     = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz', 
    clean_h5_fs   = expand(
      f'{zoom_dir}/{{zoom_name}}/chunked_counts_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5',
      batch = BATCHES, allow_missing = True
    ),
    estim_vars_f  = f'{zoom_dir}/{{zoom_name}}/estimated_variances_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz', 
    hvg_paths_f   = f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    smpl_stats_f  = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  output:
    std_var_stats_f = temp(f'{zoom_dir}/{{zoom_name}}/tmp_std_var_stats_{{group}}_group_chunk_{{chunk}}_{FULL_TAG}_{DATE_STAMP}.csv.gz')
  params:
    metadata_f          = config['project']['sample_metadata'],
    batch_var       = BATCH_VAR,
    zoom_hvg_method     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_method'], 
    zoom_hvg_chunk_size = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_chunk_size'], 
    zoom_hvg_group_var  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_metadata_split_var']
  threads: 8
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_stats_for_std_variance_for_group', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_stats_for_std_variance_for_group', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_get_stats_for_std_variance_for_group_{{zoom_name}}_{{group}}_chunk_{{chunk}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_get_stats_for_std_variance_for_group_{{zoom_name}}_{{group}}_chunk_{{chunk}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/hvgs.py calculate_std_var_stats_for_chunk \
      {input.hvg_paths_f} \
      {input.rowdata_f} \
      {params.metadata_f} \
      {input.smpl_stats_f} \
      {output.std_var_stats_f} \
      {input.estim_vars_f} \
      {wildcards.chunk} \
      {params.zoom_hvg_method} \
      {params.batch_var} \
      --chunksize {params.zoom_hvg_chunk_size} \
      --group {wildcards.group} \
      --groupvar {params.zoom_hvg_group_var} \
      --ncores {threads} 
    """


rule zoom_merge_stats_for_std_variance:
  input:
    tmp_std_var_stats_fs = lambda wildcards: get_zoom_std_var_stats_files(wildcards.zoom_name, \
      zoom_dir, ZOOM_PARAMS, FULL_TAG, DATE_STAMP, BATCHES)
  output:
    std_var_stats_merged_f= f'{zoom_dir}/{{zoom_name}}/standardized_variance_stats_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  log:
    f'{logs_dir}/zoom/zoom_merge_stats_for_std_variance_{{zoom_name}}_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f
    
      merge_tmp_files(input.tmp_std_var_stats_fs, output.std_var_stats_merged_f)

        
rule zoom_get_highly_variable_genes:
  input:
    std_var_stats_f = f'{zoom_dir}/{{zoom_name}}/standardized_variance_stats_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    empty_gs_fs     = f'{zoom_dir}/{{zoom_name}}/edger_empty_genes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    gene_info_f     = config['mapping_af']['gene_info_f']
  output:
    hvg_f           = f'{zoom_dir}/{{zoom_name}}/hvg_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  threads: 1
  retries: config['resources']['retries']
  params:
    zoom_hvg_method      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_method'],
    zoom_n_hvgs          = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_n_hvgs'],
    batch_var            = BATCH_VAR,
    zoom_exc_gs_f        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_exclude_from_file'] if 'hvg_exclude_from_file' in ZOOM_PARAMS[wildcards.zoom_name]['hvg'] else [],
    zoom_keep_ambient_gs_f = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_keep_ambient_from_file'] if 'hvg_keep_ambient_from_file' in ZOOM_PARAMS[wildcards.zoom_name]['hvg'] else [],
    zoom_exc_ambient     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['hvg']['hvg_exclude_ambient_genes']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_get_highly_variable_genes', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_get_highly_variable_genes', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_get_highly_variable_genes_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_get_highly_variable_genes_{{zoom_name}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    NOAMBIENT_FLAG=""
    if [ "{params.zoom_exc_ambient}" = "True" ]; then
      NOAMBIENT_FLAG="--noambient"
    fi
    # an omitted hvg_exclude_from_file/hvg_keep_ambient_from_file is an empty list, which renders as ""
    EXC_GS_F_FLAG=""
    if [ "{params.zoom_exc_gs_f}" != "" ]; then
      EXC_GS_F_FLAG="--exc_gs_f {params.zoom_exc_gs_f}"
    fi

    KEEP_AMBIENT_GS_F_FLAG=""
    if [ "{params.zoom_keep_ambient_gs_f}" != "" ]; then
      KEEP_AMBIENT_GS_F_FLAG="--keep_ambient_gs_f {params.zoom_keep_ambient_gs_f}"
    fi

    python3 {scprocess_dir}/scripts/hvgs.py calculate_hvgs \
      {input.std_var_stats_f} \
      {output.hvg_f} \
      {params.zoom_hvg_method} \
      {params.batch_var} \
      {params.zoom_n_hvgs} \
      --gene_info_f {input.gene_info_f} \
      --empty_gs_f {input.empty_gs_fs} \
      $NOAMBIENT_FLAG \
      $EXC_GS_F_FLAG \
      $KEEP_AMBIENT_GS_F_FLAG
    """


rule zoom_create_hvg_matrix:
  input: 
    # this zoom's chunked counts for every batch; allow_missing keeps {zoom_name} as a wildcard
    clean_h5_f    = expand(
      f'{zoom_dir}/{{zoom_name}}/chunked_counts_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5',
      batch = BATCHES, allow_missing = True
    ),
    smpl_stats_f  = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv', 
    hvg_paths_f   = f'{zoom_dir}/{{zoom_name}}/hvg_paths_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv', 
    hvg_f         = f'{zoom_dir}/{{zoom_name}}/hvg_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    hvg_mat_f     = f'{zoom_dir}/{{zoom_name}}/top_hvgs_counts_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.h5'
  params:
    demux_type    = config['multiplexing']['demux_type'], 
    batch_var     = BATCH_VAR
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_create_hvg_matrix', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_create_hvg_matrix', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_create_hvg_matrix_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_create_hvg_matrix_{{zoom_name}}_{DATE_STAMP}.log'
  conda:
    '../envs/hvgs/hvgs.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/hvgs.py create_hvg_matrix \
      {input.smpl_stats_f} \
      {input.hvg_paths_f} \
      {input.hvg_f} \
      {output.hvg_mat_f} \
      {params.demux_type} \
      {params.batch_var} \
      --ncores {threads}
    """


def zoom_cell_cycle_regression_enabled(wildcards):
  return (
    'cell_cycle' in config and
    'int_cell_cycle_correction' in ZOOM_PARAMS[wildcards.zoom_name]['integration']
  )


def zoom_tricycle_input(wildcards):
  return TRICYCLE_SCORES_F if zoom_cell_cycle_regression_enabled(wildcards) else []


def zoom_cell_cycle_regression_args(wildcards):
  if not zoom_cell_cycle_regression_enabled(wildcards):
    return ''
  integration = ZOOM_PARAMS[wildcards.zoom_name]['integration']
  return (
    f", tricycle_f = '{TRICYCLE_SCORES_F}', "
    f"harmonics = {integration['int_cell_cycle_harmonics']}, "
    f"ridge_lambda = {integration['int_cell_cycle_ridge_lambda']}, "
    f"correction_centering = '{integration['int_cell_cycle_correction']}'"
  )


rule zoom_pca:
  input:
    hvg_mat_f = f'{zoom_dir}/{{zoom_name}}/top_hvgs_counts_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.h5',
    coldata_f = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    tricycle_f = zoom_tricycle_input
  output:
    pca_f = f'{zoom_dir}/{{zoom_name}}/pca_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  params:
    n_dims = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_n_dims'],
    exclude_mito = config['qc']['exclude_mito'],
    regression_args = zoom_cell_cycle_regression_args
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_run_integration', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_run_integration', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_pca_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_pca_{{zoom_name}}_{DATE_STAMP}.log'
  conda:
    '../envs/bpcells_pca/bpcells_pca.yaml'
  shell: """
    exec &>> {log}
    export OPENBLAS_NUM_THREADS={threads}
    export MKL_NUM_THREADS={threads}
    export OMP_NUM_THREADS={threads}

    LOCAL_HVG=$(mktemp /tmp/zoom_hvg_XXXXXX.h5)
    trap "rm -f $LOCAL_HVG" EXIT
    cp {input.hvg_mat_f} $LOCAL_HVG

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/bpcells_pca.R'); run_bpcells_pca(
      n_threads    = {threads},
      counts_h5_fs = '$LOCAL_HVG',
      n_dims       = {params.n_dims},
      out_pca_f    = '{output.pca_f}',
      coldata_f    = '{input.coldata_f}',
      exclude_mito = tolower('{params.exclude_mito}') == 'true'{params.regression_args})"
    """


def zoom_pca_input(wildcards):
  if ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_pca_method'] == 'bpcells':
    return f'{zoom_dir}/{wildcards.zoom_name}/pca_{FULL_TAG}_{wildcards.zoom_name}_{DATE_STAMP}.csv.gz'
  return []


rule zoom_run_integration:
  input:
    coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    hvg_mat_f     = f'{zoom_dir}/{{zoom_name}}/top_hvgs_counts_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.h5',
    sample_qc_f   = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    pca_f         = zoom_pca_input
  output:
    integration_f = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    paga_nodes_f  = f'{zoom_dir}/{{zoom_name}}/paga_nodes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    paga_edges_f  = f'{zoom_dir}/{{zoom_name}}/paga_edges_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv'
  params:
    demux_type            = config['multiplexing']['demux_type'],
    exclude_mito          = config['qc']['exclude_mito'],
    zoom_int_embedding    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_embedding'],
    zoom_int_n_dims       = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_n_dims'],
    umap_n_iter     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_umap_n_iter'],
    zoom_int_cl_method    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_cl_method'],
    zoom_int_theta        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_theta'],
    zoom_int_use_paga     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_use_paga'],
    zoom_int_paga_cl_res  = lambda wildcards: get_paga_resolution(ZOOM_PARAMS[wildcards.zoom_name]['integration']),
    zoom_int_res_ls       = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_res_ls'],
    zoom_int_use_gpu      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_use_gpu'],
    precomputed_pca_f     = lambda wildcards, input: str(input.pca_f),
    batch_var             = BATCH_VAR,
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_run_integration', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_run_integration', 'time', attempt)
  benchmark: 
    f'{benchmark_dir}/zoom/zoom_run_integration_{{zoom_name}}_{DATE_STAMP}.benchmark.txt'
  log: 
    f'{logs_dir}/zoom/zoom_run_integration_{{zoom_name}}_{DATE_STAMP}.log'
  conda: 
    '../envs/integration/integration.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/integration.py run_zoom_integration \
      --hvg_mat_f     {input.hvg_mat_f} \
      --sample_qc_f   {input.sample_qc_f} \
      --coldata_f     {input.coldata_f} \
      --demux_type    {params.demux_type} \
      --exclude_mito  "{params.exclude_mito}" \
      --embedding     {params.zoom_int_embedding} \
      --n_dims        {params.zoom_int_n_dims} \
      --umap_n_iter {params.umap_n_iter} \
      --cl_method     {params.zoom_int_cl_method} \
      --theta         {params.zoom_int_theta} \
      --res_ls_concat "{params.zoom_int_res_ls}" \
      --integration_f {output.integration_f} \
      --paga_nodes_f  {output.paga_nodes_f} \
      --paga_edges_f  {output.paga_edges_f} \
      --batch_var     {params.batch_var} \
      --paga-cl-res={params.zoom_int_paga_cl_res:q} \
      --precomputed_pca_f={params.precomputed_pca_f:q} \
      $( [ "{params.zoom_int_use_paga}" == "True" ] && echo "--use-paga" ) \
      $( [ "{params.zoom_int_use_gpu}" == "True" ] && echo "--use-gpu" )
    """


rule zoom_make_marker_pseudobulks:
  input:
    h5ads_yaml_f  = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml',
    integration_f = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    pb_dir = directory(f'{zoom_dir}/{{zoom_name}}/pb_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.bpcells')
  params:
    sel_res     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_sel_res'],
    min_cl_size = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cl_size'],
    batch_var   = BATCH_VAR,
    project_id  = FULL_TAG
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_make_marker_pseudobulks', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_make_marker_pseudobulks', 'time', attempt)
  log:
    f"{logs_dir}/zoom/zoom_make_marker_pseudobulks_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log"
  benchmark:
    f"{benchmark_dir}/zoom/zoom_make_marker_pseudobulks_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt"
  conda:
    '../envs/rlibs_bpcells/rlibs_bpcells.yaml'
  shell: """
    exec &>> {log}
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export OMP_NUM_THREADS=1

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/marker_genes_edger_bp.R'); make_pseudobulks_bpcells(
      integration_f = '{input.integration_f}',
      h5ads_yaml_f  = '{input.h5ads_yaml_f}',
      pb_dir        = '{output.pb_dir}',
      sel_res       = '{params.sel_res}',
      min_cl_size   =  {params.min_cl_size},
      batch_var     = '{params.batch_var}',
      project_id    = '{params.project_id}',
      exclude_doublets = FALSE,
      n_cores       =  {threads})"
    """


rule zoom_prepare_marker_pseudobulks:
  input:
    pb_dir        = f'{zoom_dir}/{{zoom_name}}/pb_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.bpcells'
  output:
    prepared_coldata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_coldata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    prepared_rowdata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_rowdata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  params:
    min_cells        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cells'],
    adjust_project_id = "FALSE"
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_prepare_marker_pseudobulks', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_prepare_marker_pseudobulks', 'time', attempt)
  log:
    f"{logs_dir}/zoom/zoom_prepare_marker_pseudobulks_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log"
  benchmark:
    f"{benchmark_dir}/zoom/zoom_prepare_marker_pseudobulks_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt"
  conda:
    '../envs/rlibs_bpcells/rlibs_bpcells.yaml'
  shell: """
    exec &>> {log}
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export OMP_NUM_THREADS=1

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/marker_genes_edger_bp.R'); prepare_pseudobulks_bpcells(
      pb_dir             = '{input.pb_dir}',
      prepared_coldata_f = '{output.prepared_coldata_f}',
      prepared_rowdata_f = '{output.prepared_rowdata_f}',
      min_cells          =  {params.min_cells},
      adjust_project_id  =  {params.adjust_project_id},
      n_cores            =  {threads})"
    """


rule zoom_calc_marker_hvgs:
  input:
    pb_dir             = f'{zoom_dir}/{{zoom_name}}/pb_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.bpcells',
    prepared_coldata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_coldata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  output:
    pb_hvgs_f = f'{zoom_dir}/{{zoom_name}}/pb_hvgs_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  params:
    gene_info_f = config['mapping_af']['gene_info_f']
  threads: 4
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_calc_marker_hvgs', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_calc_marker_hvgs', 'time', attempt)
  log:
    f"{logs_dir}/zoom/zoom_calc_marker_hvgs_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log"
  benchmark:
    f"{benchmark_dir}/zoom/zoom_calc_marker_hvgs_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt"
  conda:
    '../envs/rlibs_bpcells/rlibs_bpcells.yaml'
  shell: """
    exec &>> {log}
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export OMP_NUM_THREADS=1

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/marker_genes_edger_bp.R'); calculate_pseudobulk_hvgs_bpcells(
      pb_dir             = '{input.pb_dir}',
      prepared_coldata_f = '{input.prepared_coldata_f}',
      pb_hvgs_f          = '{output.pb_hvgs_f}',
      biotypes_dt        = load_gene_biotypes_bpcells('{params.gene_info_f}'),
      n_cores            =  {threads})"
    """


rule zoom_run_marker_genes:
  input:
    pb_dir             = f'{zoom_dir}/{{zoom_name}}/pb_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.bpcells',
    prepared_coldata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_coldata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    prepared_rowdata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_rowdata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  output:
    mkrs_f = f'{zoom_dir}/{{zoom_name}}/pb_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  params:
    gene_info_f       = config['mapping_af']['gene_info_f'],
    adjust_project_id = "FALSE",
    dispersion_use_clusters = lambda wildcards: str(ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_dispersion_use_clusters']).upper()
  threads: config['resources']['n_run_marker_genes']
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_run_marker_genes', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_run_marker_genes', 'time', attempt)
  log:
    f"{logs_dir}/zoom/zoom_run_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log"
  benchmark:
    f"{benchmark_dir}/zoom/zoom_run_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt"
  conda:
    '../envs/rlibs_bpcells/rlibs_bpcells.yaml'
  shell: """
    exec &>> {log}
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export OMP_NUM_THREADS=1

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/marker_genes_edger_bp.R'); calculate_marker_genes_bpcells(
      pb_dir             = '{input.pb_dir}',
      prepared_coldata_f = '{input.prepared_coldata_f}',
      prepared_rowdata_f = '{input.prepared_rowdata_f}',
      mkrs_f             = '{output.mkrs_f}',
      biotypes_dt        = load_gene_biotypes_bpcells('{params.gene_info_f}'),
      adjust_project_id  =  {params.adjust_project_id},
      dispersion_use_clusters = {params.dispersion_use_clusters},
      n_cores            =  {threads})"
    """


rule zoom_prepare_marker_plot_data:
  input:
    pb_dir             = f'{zoom_dir}/{{zoom_name}}/pb_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.bpcells',
    prepared_coldata_f = f'{zoom_dir}/{{zoom_name}}/pb_prepared_coldata_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    mkrs_f             = f'{zoom_dir}/{{zoom_name}}/pb_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    pb_hvgs_f          = f'{zoom_dir}/{{zoom_name}}/pb_hvgs_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    custom_marker_fs   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['custom_mkr_paths'].split(',') if ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['custom_mkr_paths'] else [],
    ambient_f          = f'{zoom_dir}/{{zoom_name}}/edger_empty_genes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    pb_plot_data_f = f'{zoom_dir}/{{zoom_name}}/pb_plot_data_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  params:
    min_cpm_mkr = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cpm_mkr'],
    not_ok_re   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_not_ok_re'],
    custom_mkr_paths = lambda wildcards, input: ','.join(input.custom_marker_fs)
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_prepare_marker_plot_data', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_prepare_marker_plot_data', 'time', attempt)
  log:
    f"{logs_dir}/zoom/zoom_prepare_marker_plot_data_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log"
  benchmark:
    f"{benchmark_dir}/zoom/zoom_prepare_marker_plot_data_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt"
  conda:
    '../envs/rlibs_bpcells/rlibs_bpcells.yaml'
  shell: """
    exec &>> {log}
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/utils.R'); source('{scprocess_dir}/scripts/marker_genes_edger_bp.R'); source('{scprocess_dir}/scripts/marker_genes.R'); make_report_logcpms_bpcells(
      pb_dir             = '{input.pb_dir}',
      prepared_coldata_f = '{input.prepared_coldata_f}',
      mkrs_f             = '{input.mkrs_f}',
      pb_hvgs_f          = '{input.pb_hvgs_f}',
      out_f              = '{output.pb_plot_data_f}',
      min_cpm_mkr        = {params.min_cpm_mkr},
      not_ok_re          = '{params.not_ok_re}',
      ambient_f          = '{input.ambient_f}',
      custom_mkr_paths   = strsplit('{params.custom_mkr_paths}', ',', fixed = TRUE)[[1]])"
    """


rule zoom_run_fgsea:
  input:
    mkrs_f        = f'{zoom_dir}/{{zoom_name}}/pb_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz'
  output:
    fgsea_go_bp_f = f'{zoom_dir}/{{zoom_name}}/fgsea_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_go_bp_{DATE_STAMP}.csv.gz', 
    fgsea_go_cc_f = f'{zoom_dir}/{{zoom_name}}/fgsea_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_go_cc_{DATE_STAMP}.csv.gz',
    fgsea_go_mf_f = f'{zoom_dir}/{{zoom_name}}/fgsea_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_go_mf_{DATE_STAMP}.csv.gz'
  params:
    genome_ref           = GSEA_ORGANISM,
    mkr_gsea_dir         = config['marker_genes']['mkr_gsea_dir'],
    zoom_mkr_min_cpm_go  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cpm_go'],
    zoom_mkr_max_zero_p  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_max_zero_p'],
    zoom_mkr_gsea_cut    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_gsea_cut'], 
    zoom_mkr_not_ok_re   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_not_ok_re'],
    zoom_mkr_gsea_var    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_gsea_var']
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 
      'zoom_run_fgsea', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_run_fgsea', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/zoom_run_fgsea_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_run_fgsea_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log'
  conda: '../envs/rlibs/rlibs.yaml'
  shell:"""
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/utils.R'); source('{scprocess_dir}/scripts/fgsea.R'); run_fgsea(
      mkrs_f        = '{input.mkrs_f}', 
      fgsea_go_bp_f = '{output.fgsea_go_bp_f}', 
      fgsea_go_cc_f = '{output.fgsea_go_cc_f}', 
      fgsea_go_mf_f = '{output.fgsea_go_mf_f}', 
      genome_ref    = '{params.genome_ref}',
      gsea_dir      = '{params.mkr_gsea_dir}',
      min_cpm_go    = {params.zoom_mkr_min_cpm_go},
      max_zero_p    = {params.zoom_mkr_max_zero_p},
      gsea_cut      = {params.zoom_mkr_gsea_cut},
      not_ok_re     = '{params.zoom_mkr_not_ok_re}',
      gsea_var      = '{params.zoom_mkr_gsea_var}',
      n_cores       =  {threads})"
    """

rule zoom_make_subsets:
  input:
    h5ads_yaml_f  = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml',
    integration_f = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    smpl_stats_f  = f'{zoom_dir}/{{zoom_name}}/zoom_{BATCH_VAR}_statistics_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    zoom_lbls_f   = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    f"{zoom_dir}/{{zoom_name}}/{{prefix}}_objects/{{prefix}}_cells_clean_{{batch}}_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.{{ext}}"
  params:
    batch_var     = BATCH_VAR,
    zoom_lbls_col = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    zoom_lbls     = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels']),
    save_sce      = lambda wildcards: "TRUE" if wildcards.zoom_name in zooms_to_save_sce else "FALSE",
    save_adata    = lambda wildcards: "TRUE" if wildcards.zoom_name in zooms_to_save_anndata else "FALSE",
    sce_path      = lambda wildcards: ZOOM_OUT_MAP[wildcards.zoom_name][wildcards.batch].get("sce", ""),
    adata_path    = lambda wildcards: ZOOM_OUT_MAP[wildcards.zoom_name][wildcards.batch].get("adata", "")
  threads: 1
  benchmark:
    f'{benchmark_dir}/zoom/zoom_make_subsets_{{zoom_name}}_{{prefix}}_{{ext}}_{{batch}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/zoom_make_subsets_{{zoom_name}}_{{prefix}}_{{ext}}_{{batch}}_{DATE_STAMP}.log'
  resources:
    mem_mb  = lambda w, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_make_subsets', 'memory', attempt),
    runtime = lambda w, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'zoom_make_subsets', 'time', attempt)
  conda: '../envs/rlibs/rlibs.yaml'
  shell:"""
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/zoom.R');
    make_subset_objects(
      sel_b         = '{wildcards.batch}',
      batch_var     = '{params.batch_var}',
      smpl_stats_f  = '{input.smpl_stats_f}',
      h5ads_yaml_f  = '{input.h5ads_yaml_f}',
      subset_f      = '{input.zoom_lbls_f}',
      subset_col    = '{params.zoom_lbls_col}',
      subset_str    = '{params.zoom_lbls}',
      integration_f = '{input.integration_f}',
      save_sce      = {params.save_sce},
      subset_sce_f  = '{params.sce_path}',
      save_adata    = {params.save_adata},
      subset_h5ad_f = '{params.adata_path}'
    )"
    """


rule zoom_train_xgboost_prepare:
  input:
    annots_f          = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['annots_f'],
    integration_f     = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    sample_metadata_f = config['project']['sample_metadata'],
    h5ads_yaml        = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml',
  output:
    training_metadata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz',
    coverage_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_split_coverage.csv',
    counts_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_label_counts.csv',
    metadata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz' + '.json',
  params:
    excluded_labels                  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['excluded_labels'],
    cluster_majority_vote_resolution = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('cluster_majority_vote_resolution', ''),
    cluster_majority_vote_min_purity = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['cluster_majority_vote_min_purity'],
    test_group_var                   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('test_group_var') or '',
    test_groups                      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('test_groups', []),
    validation_group_var             = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_group_var'],
    validation_fraction              = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_fraction'],
    validation_balancing_groups = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_balancing_groups'],
    sampling_balancing_groups   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['sampling_balancing_groups'],
    train_cells_per_label             = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['train_cells_per_label'],
    validation_cells_per_label        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_cells_per_label'],
    min_cells_per_label               = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['min_cells_per_label'],
    batch_var = BATCH_VAR,
    is_join   = 0,
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_prepare', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_prepare', 'time', attempt)
  log: f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz' + '.log'
  conda: '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/train_xgboost.py prepare \
      --annots_f {input.annots_f:q} --integration_f {input.integration_f:q} \
      --sample_metadata_f {input.sample_metadata_f:q} \
      --h5ads_yaml {input.h5ads_yaml:q} --batch_var {params.batch_var:q} \
      --is_join {params.is_join} \
      --excluded_labels {params.excluded_labels:q} \
      --cluster_majority_vote_resolution={params.cluster_majority_vote_resolution:q} \
      --cluster_majority_vote_min_purity {params.cluster_majority_vote_min_purity:q} \
      --test_group_var={params.test_group_var:q} \
      --test_groups {params.test_groups:q} \
      --validation_group_var {params.validation_group_var:q} \
      --validation_fraction {params.validation_fraction:q} \
      --validation_balancing_groups {params.validation_balancing_groups:q} \
      --sampling_balancing_groups {params.sampling_balancing_groups:q} \
      --train_cells_per_label {params.train_cells_per_label:q} \
      --validation_cells_per_label {params.validation_cells_per_label:q} \
      --min_cells_per_label {params.min_cells_per_label:q} \
      --training_metadata_f {output.training_metadata_f:q} \
      --coverage_f {output.coverage_f:q} --counts_f {output.counts_f:q}
    """


rule zoom_train_xgboost_train:
  input:
    training_metadata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz',
    h5ads_yaml = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml',
  output:
    model_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_xgboost_model.json',
    cls_f    = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_allowed_cls.csv',
    genes_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_selected_genes.txt',
    imp_f    = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_gene_importance.csv',
    label_imp_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_gene_importance_by_label.csv',
    preds_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_predictions.csv.gz',
    pb_f     = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_pseudobulk.h5ad',
    model_card_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_model_card.json',
  params:
    batch_var              = BATCH_VAR,
    output_dir = lambda wildcards: f'{zoom_dir}/{wildcards.zoom_name}/train_xgboost',
    xgboost_tag            = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['xgboost_tag'],
    use_gpu                = lambda wildcards: int(ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['use_gpu']),
    gene_exclude_re        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('gene_exclude_re') or '',
    min_cells_expressed    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['min_cells_expressed'],
    pass1_subsample        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass1_subsample'],
    pass1_colsample_bytree = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass1_colsample_bytree'],
    pass1_learning_rate    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass1_learning_rate'],
    pass1_nrounds          = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass1_nrounds'],
    pass1_early_stopping   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass1_early_stopping'],
    gain_threshold         = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['gain_threshold'],
    min_genes              = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['min_genes'],
    max_genes              = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['max_genes'],
    pass2_colsample_bytree = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass2_colsample_bytree'],
    pass2_learning_rate    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass2_learning_rate'],
    pass2_nrounds          = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass2_nrounds'],
    pass2_early_stopping   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['pass2_early_stopping'],
    downsample_copies      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['downsample_copies'],
    downsample_min_umis    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['downsample_min_umis'],
    downsample_max_umis    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['downsample_max_umis'],
  threads: 8
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_train', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_train', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_train_xgboost_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/zoom_train_xgboost_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.benchmark.txt'
  conda:
    lambda wildcards: '../envs/train_xgboost_gpu/train_xgboost_gpu.yaml' if ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['use_gpu'] else '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/train_xgboost.py train \
      --batch_var {params.batch_var:q} \
      --training_metadata_f {input.training_metadata_f:q} --h5ads_yaml {input.h5ads_yaml:q} \
      --xgboost_tag {params.xgboost_tag:q} \
      --use_gpu {params.use_gpu:q} \
      --gene_exclude_re={params.gene_exclude_re:q} \
      --min_cells_expressed {params.min_cells_expressed:q} \
      --pass1_subsample {params.pass1_subsample:q} \
      --pass1_colsample_bytree {params.pass1_colsample_bytree:q} \
      --pass1_learning_rate {params.pass1_learning_rate:q} \
      --pass1_nrounds {params.pass1_nrounds:q} \
      --pass1_early_stopping {params.pass1_early_stopping:q} \
      --gain_threshold {params.gain_threshold:q} \
      --min_genes {params.min_genes:q} \
      --max_genes {params.max_genes:q} \
      --pass2_colsample_bytree {params.pass2_colsample_bytree:q} \
      --pass2_learning_rate {params.pass2_learning_rate:q} \
      --pass2_nrounds {params.pass2_nrounds:q} \
      --pass2_early_stopping {params.pass2_early_stopping:q} \
      --downsample_copies {params.downsample_copies:q} \
      --downsample_min_umis {params.downsample_min_umis:q} \
      --downsample_max_umis {params.downsample_max_umis:q} \
      --output_dir {params.output_dir:q} \
      --n_cores {threads}
    """


rule zoom_train_xgboost_specs:
  input:
    cls_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_allowed_cls.csv',
    counts_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_label_counts.csv',
    predictions_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_fulldata_predictions.csv.gz',
    specifications = lambda wildcards: get_xgboost_spec_inputs(ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']),
  output:
    label_specs_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_label_specs.csv',
    coarse_label_specs_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_coarse_label_specs.csv',
    coarse_evaluation_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_coarse_evaluation.csv',
    coarse_per_label_evaluation_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_coarse_per_label_evaluation.csv',
  params:
    xgboost_tag          = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['xgboost_tag'],
    label_specs_f        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('label_specs_f') or '',
    coarse_label_specs_f = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('coarse_label_specs_f') or '',
    output_dir = lambda wildcards: str(pathlib.Path(f'{zoom_dir}/{wildcards.zoom_name}/train_xgboost/{wildcards.ref_tag}').parent),
  threads: 1
  resources:
    mem_mb = 2048,
    runtime = 5
  log: f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_specs.log'
  conda: '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/train_xgboost.py specs \
      --cls_f {input.cls_f:q} --counts_f {input.counts_f:q} \
      --predictions_f {input.predictions_f:q} --xgboost_tag {params.xgboost_tag:q} \
      --label_specs_f={params.label_specs_f:q} \
      --coarse_label_specs_f={params.coarse_label_specs_f:q} \
      --output_dir {params.output_dir:q}
    """


# Group the project's batches into prediction chunks by cell count; shared by
# every zoom's classifier evaluation.
checkpoint zoom_assign_prediction_chunks:
  input:
    h5ads_yaml_f = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml'
  output:
    chunks_f     = f'{zoom_dir}/prediction_chunks_{FULL_TAG}_{DATE_STAMP}.csv'
  log:
    f'{logs_dir}/zoom/zoom_assign_prediction_chunks_{DATE_STAMP}.log'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/label_celltypes.py assign_prediction_chunks \
      --h5ads_yaml_f {input.h5ads_yaml_f} \
      --chunks_f     {output.chunks_f}
    """


def _get_zoom_prediction_chunks():
  return get_prediction_chunks(checkpoints.zoom_assign_prediction_chunks.get().output.chunks_f)


# Predict every project cell with the zoom's classifier, in chunks of batches;
# combine keeps zoom cells.
rule zoom_train_xgboost_predict:
  input:
    adata_fs = lambda wildcards: [f'{int_dir}/anndata_cells_clean_{batch}_{FULL_TAG}_{DATE_STAMP}.h5ad'
      for batch in _get_zoom_prediction_chunks()[wildcards.chunk]],
    model_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_xgboost_model.json',
    cls_f    = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_allowed_cls.csv',
    genes_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_selected_genes.txt',
  output:
    pred_f  = temp(f'{zoom_dir}/{{zoom_name}}/train_xgboost/tmp_fulldata_predict_{{ref_tag}}_{{chunk}}.csv.gz')
  params:
    batches   = lambda wildcards: _get_zoom_prediction_chunks()[wildcards.chunk],
    batch_var = BATCH_VAR
  wildcard_constraints:
    chunk = r'chunk\d+'
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_predict', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_predict', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_train_xgboost_predict_{{zoom_name}}_{{ref_tag}}_{{chunk}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/zoom_train_xgboost_predict_{{zoom_name}}_{{ref_tag}}_{{chunk}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/label_celltypes.py xgboost_batches \
      {params.batch_var} {wildcards.ref_tag} \
      --batches  {params.batches} \
      --adata_fs {input.adata_fs} \
      --model_f  {input.model_f} \
      --cls_f    {input.cls_f} \
      --genes_f  {input.genes_f} \
      --pred_f   {output.pred_f}
    """


# Combine full-data calls for the zoom's integrated cells and evaluate each saved split.
rule zoom_train_xgboost_combine:
  input:
    pred_fs = lambda wildcards: expand(
      f'{zoom_dir}/{wildcards.zoom_name}/train_xgboost/tmp_fulldata_predict_{wildcards.ref_tag}_{{chunk}}.csv.gz',
      chunk = list(_get_zoom_prediction_chunks())),
    training_metadata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz',
    integration_f       = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
  output:
    fulldata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_fulldata_predictions.csv.gz'
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_combine', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_combine', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_train_xgboost_combine_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/zoom_train_xgboost_combine_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/train_xgboost.py combine \
      {input.pred_fs:q} \
      --training_metadata_f {input.training_metadata_f:q} \
      --integration_f       {input.integration_f:q} \
      --output_f            {output.fulldata_f:q}
    """


# Accuracy of the final model on unused zoom cells thinned to fixed depths.
rule zoom_train_xgboost_depth_evaluation:
  input:
    training_metadata_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_training_metadata.csv.gz',
    h5ads_yaml          = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml',
    model_f             = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_xgboost_model.json',
    cls_f               = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_allowed_cls.csv',
    genes_f             = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_selected_genes.txt'
  output:
    depth_evaluation_f  = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_depth_evaluation.csv.gz'
  params:
    batch_var = BATCH_VAR
  threads: 4
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_depth_evaluation', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'zoom_train_xgboost_depth_evaluation', 'time', attempt)
  log:
    f'{logs_dir}/zoom/zoom_train_xgboost_depth_evaluation_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/zoom_train_xgboost_depth_evaluation_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/train_xgboost.py depth \
      --batch_var           {params.batch_var:q} \
      --training_metadata_f {input.training_metadata_f:q} \
      --h5ads_yaml          {input.h5ads_yaml:q} \
      --model_f             {input.model_f:q} \
      --cls_f               {input.cls_f:q} \
      --genes_f             {input.genes_f:q} \
      --output_f            {output.depth_evaluation_f:q} \
      --n_cores             {threads}
    """


# Standalone classifier report, separate from the zoom report.
rule render_html_zoom_train_xgboost:
  input:
    model_card_f         = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_model_card.json',
    label_specs_f        = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_label_specs.csv',
    coarse_label_specs_f = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_coarse_label_specs.csv',
    preds_f              = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_predictions.csv.gz',
    imp_f                = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_gene_importance.csv',
    label_imp_f          = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_gene_importance_by_label.csv',
    pb_f                 = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_pseudobulk.h5ad',
    label_counts_f       = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_label_counts.csv',
    fulldata_preds_f     = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_fulldata_predictions.csv.gz',
    depth_evaluation_f   = f'{zoom_dir}/{{zoom_name}}/train_xgboost/{{ref_tag}}_depth_evaluation.csv.gz',
    integration_f        = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    template_f           = str(scprocess_dir / 'resources/rmd_templates/train_xgboost.Rmd.template'),
    r_train_f            = f'{code_dir}/train_xgboost.R',
    r_mkr_f              = f'{code_dir}/marker_genes.R',
    r_utils_f            = f'{code_dir}/utils.R'
  output:
    rmd_f  = f'{rmd_dir}/{SHORT_TAG}_zoom_{{zoom_name}}_train_{{ref_tag}}.Rmd',
    html_f = f'{docs_dir}/{SHORT_TAG}_zoom_{{zoom_name}}_train_{{ref_tag}}.html'
  params:
    your_name   = config['project']['your_name'],
    affiliation = config['project']['affiliation'],
    proj_dir    = PROJ_DIR,
    report_tag  = lambda wildcards: f'{SHORT_TAG}_zoom_{wildcards.zoom_name}',
    batch_var   = BATCH_VAR,
    min_cells   = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['min_cells_expressed'],
    test_group_var       = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('test_group_var') or '',
    test_groups          = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost'].get('test_groups', [])),
    validation_group_var = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_group_var'],
    train_cells_per_label      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['train_cells_per_label'],
    validation_cells_per_label = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['validation_cells_per_label'],
    min_cells_per_label        = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['train_xgboost']['min_cells_per_label']
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'render_html_zoom_train_xgboost', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'render_html_zoom_train_xgboost', 'time', attempt)
  log:
    f'{logs_dir}/zoom/render_html_zoom_train_xgboost_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/zoom/render_html_zoom_train_xgboost_{{zoom_name}}_{{ref_tag}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \\
      render_html(
        rule_name              = 'train_xgboost',
        proj_dir               = '{params.proj_dir}',
        temp_f                 = '{input.template_f}',
        rmd_f                  = '{output.rmd_f}',
        your_name              = '{params.your_name}',
        affiliation            = '{params.affiliation}',
        short_tag              = '{params.report_tag}',
        ref_tag                = '{wildcards.ref_tag}',
        predictions_f          = '{input.preds_f}',
        importance_f           = '{input.imp_f}',
        importance_by_label_f  = '{input.label_imp_f}',
        model_card_f           = '{input.model_card_f}',
        pseudobulk_f           = '{input.pb_f}',
        label_counts_f         = '{input.label_counts_f}',
        fulldata_predictions_f = '{input.fulldata_preds_f}',
        depth_evaluation_f     = '{input.depth_evaluation_f}',
        integration_f          = '{input.integration_f}',
        batch_var              = '{params.batch_var}',
        min_cells              = '{params.min_cells}',
        test_group_var         = '{params.test_group_var}',
        test_groups            = '{params.test_groups}',
        validation_group_var   = '{params.validation_group_var}',
        train_cells_per_label      = '{params.train_cells_per_label}',
        validation_cells_per_label = '{params.validation_cells_per_label}',
        min_cells_per_label        = '{params.min_cells_per_label}',
        n_cores                = '{threads}'
      )"
    """

# render_html_zoom
rule render_html_zoom:
  input:
    unpack(lambda wildcards: get_zoom_conditional_fgsea_files(GSEA_ORGANISM, zoom_dir,
        FULL_TAG, DATE_STAMP, ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_do_gsea'])),
    rmd_template_f        = str(scprocess_dir / "resources/rmd_templates/zoom.Rmd.template"),
    r_utils_f             = f'{code_dir}/utils.R',
    r_hvgs_f              = f'{code_dir}/hvgs.R',
    r_int_f               = f'{code_dir}/integration.R',
    r_mkr_f               = f'{code_dir}/marker_genes.R',
    metadata_f            = config['project']['sample_metadata'],
    qc_f                  = f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    zoom_lbls_f           = f'{zoom_dir}/{{zoom_name}}/filtered_labels_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    zoom_report_lbls_fs   = lambda wildcards: get_zoom_report_labels_fs(
      ZOOM_PARAMS, LABELLER_PARAMS, zoom_dir, FULL_TAG, DATE_STAMP, wildcards.zoom_name),
    pb_empty_f            = f'{pb_dir}/pb_empties_{FULL_TAG}_{DATE_STAMP}.rds',
    zoom_cell_hvgs_f      = f'{zoom_dir}/{{zoom_name}}/hvg_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    zoom_int_f            = f'{zoom_dir}/{{zoom_name}}/integrated_dt_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz',
    zoom_paga_nodes_f     = f'{zoom_dir}/{{zoom_name}}/paga_nodes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    zoom_paga_edges_f     = f'{zoom_dir}/{{zoom_name}}/paga_edges_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv',
    zoom_pb_plot_data_f   = f'{zoom_dir}/{{zoom_name}}/pb_plot_data_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    zoom_pb_hvgs_f        = f'{zoom_dir}/{{zoom_name}}/pb_hvgs_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    zoom_mkrs_f           = f'{zoom_dir}/{{zoom_name}}/pb_marker_genes_{FULL_TAG}_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.csv.gz',
    zoom_empty_gs_f       = f'{zoom_dir}/{{zoom_name}}/edger_empty_genes_{FULL_TAG}_{{zoom_name}}_{DATE_STAMP}.csv.gz'
  output:
    rmd_f                 = f'{rmd_dir}/{SHORT_TAG}_zoom_{{zoom_name}}_{{mkr_sel_res}}.Rmd',
    html_f                = f'{docs_dir}/{SHORT_TAG}_zoom_{{zoom_name}}_{{mkr_sel_res}}.html'
  params:
    your_name             = config['project']['your_name'],
    affiliation           = config['project']['affiliation'],
    short_tag             = config['project']['short_tag'],
    date_stamp            = config['project']['date_stamp'],
    proj_dir              = config['project']['proj_dir'],
    genome_ref            = GENOME_REF,
    zoom_dir              = zoom_dir,
    batch_var             = BATCH_VAR,
    zoom_original_lbls_f  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['_original_labels_f'],
    zoom_lbls_col         = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['zoom']['labels_col'],
    # one value per label_celltypes entry of the zoom, in the order of the aggregated labels files;
    # entries without a label specification table have an empty value
    zoom_label_labellers  = lambda wildcards: ' '.join(entry['labeller']
      for entry in get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name)),
    zoom_label_models     = lambda wildcards: ' '.join(entry['model']
      for entry in get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name)),
    zoom_label_hi_res_cls = lambda wildcards: ' '.join(entry['hi_res_cl']
      for entry in get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name)),
    zoom_label_specs_fs   = lambda wildcards: ' '.join(entry.get('label_specs_f') or ''
      for entry in get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name)),
    zoom_coarse_label_specs_fs = lambda wildcards: ' '.join(entry.get('coarse_label_specs_f') or ''
      for entry in get_zoom_label_entries(ZOOM_PARAMS, LABELLER_PARAMS, wildcards.zoom_name)),
    zoom_sel_labels        = lambda wildcards: ','.join(ZOOM_PARAMS[wildcards.zoom_name]['zoom']['sel_labels']),
    zoom_qc_min_counts    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_counts', ''),
    zoom_qc_max_counts    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_counts', ''),
    zoom_qc_min_feats     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_feats', ''),
    zoom_qc_max_feats     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_feats', ''),
    zoom_qc_min_mito      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_mito', ''),
    zoom_qc_max_mito      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_mito', ''),
    zoom_qc_min_splice    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_min_splice', ''),
    zoom_qc_max_splice    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['qc'].get('qc_max_splice', ''),
    meta_vars             = ','.join(config['project']['metadata_vars']),
    fgsea_args            = lambda wildcards, input: ", ".join([
      f"fgsea_go_bp_f = '{input.get('fgsea_go_bp_f', '')}'",
      f"fgsea_go_cc_f = '{input.get('fgsea_go_cc_f', '')}'",
      f"fgsea_go_mf_f = '{input.get('fgsea_go_mf_f', '')}'"
    ]),
    af_gtf_dt_f           = config['mapping_af']['gene_info_f'],
    zoom_int_res_ls       = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['integration']['int_res_ls'],
    zoom_mkr_sel_res      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_sel_res'],
    zoom_mkr_min_cpm_mkr  = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cpm_mkr'],
    zoom_mkr_min_cells    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_min_cells'],
    zoom_mkr_not_ok_re    = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_not_ok_re'],
    zoom_mkr_do_gsea      = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_do_gsea'],
    zoom_mkr_gsea_var     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_gsea_var'],
    zoom_mkr_gsea_cut     = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['mkr_gsea_cut'],
    zoom_custom_mkr_names = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['custom_mkr_names'],
    zoom_custom_mkr_paths = lambda wildcards: ZOOM_PARAMS[wildcards.zoom_name]['marker_genes']['custom_mkr_paths'],
  threads: 1
  retries: config['resources']['retries']
  conda:
    '../envs/rlibs/rlibs.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'render_html_zoom', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input,
      'render_html_zoom', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/zoom/render_html_zoom_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/zoom/render_html_zoom_{{zoom_name}}_{{mkr_sel_res}}_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    cp {scprocess_dir}/scripts/utils.R {input.r_utils_f}
    cp {scprocess_dir}/scripts/qc_doublet_id.R $(dirname {input.r_utils_f})/qc_doublet_id.R
    cp {scprocess_dir}/scripts/label_celltypes.R $(dirname {input.r_utils_f})/label_celltypes.R

    template_f=$(realpath {input.rmd_template_f})
    rule="zoom"

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
    render_html(
      rule_name         = '$rule',
      proj_dir          = '{PROJ_DIR}',
      temp_f            =  '$template_f',
      rmd_f             = '{output.rmd_f}',
      your_name         = '{params.your_name}',
      affiliation       = '{params.affiliation}',
      short_tag         = '{params.short_tag}',
      date_stamp        = '{params.date_stamp}',
      threads           =  {threads},
      zoom_dir          = '{params.zoom_dir}',
      zoom_name         = '{wildcards.zoom_name}',
      metadata_f        = '{input.metadata_f}',
      meta_vars_ls      = '{params.meta_vars}',
      gtf_dt_f          = '{params.af_gtf_dt_f}',
      qc_f              = '{input.qc_f}',
      zoom_lbls_f       = '{input.zoom_lbls_f}',
      zoom_label_files  = '{input.zoom_report_lbls_fs}',
      zoom_label_labellers = '{params.zoom_label_labellers}',
      zoom_label_models = '{params.zoom_label_models}',
      zoom_label_hi_res_cls = '{params.zoom_label_hi_res_cls}',
      zoom_original_lbls_f = '{params.zoom_original_lbls_f}',
      zoom_lbls_col     = '{params.zoom_lbls_col}',
      zoom_label_specs_fs = '{params.zoom_label_specs_fs}',
      zoom_coarse_label_specs_fs = '{params.zoom_coarse_label_specs_fs}',
      zoom_sel_labels   = '{params.zoom_sel_labels}',
      zoom_qc_min_counts = '{params.zoom_qc_min_counts}',
      zoom_qc_max_counts = '{params.zoom_qc_max_counts}',
      zoom_qc_min_feats  = '{params.zoom_qc_min_feats}',
      zoom_qc_max_feats  = '{params.zoom_qc_max_feats}',
      zoom_qc_min_mito   = '{params.zoom_qc_min_mito}',
      zoom_qc_max_mito   = '{params.zoom_qc_max_mito}',
      zoom_qc_min_splice = '{params.zoom_qc_min_splice}',
      zoom_qc_max_splice = '{params.zoom_qc_max_splice}',
      cell_hvgs_f       = '{input.zoom_cell_hvgs_f}',
      int_f             = '{input.zoom_int_f}',
      paga_nodes_f      = '{input.zoom_paga_nodes_f}',
      paga_edges_f      = '{input.zoom_paga_edges_f}',
      pb_plot_data_f    = '{input.zoom_pb_plot_data_f}',
      mkrs_f            = '{input.zoom_mkrs_f}',
      pb_hvgs_f         = '{input.zoom_pb_hvgs_f}',
      empty_gs_f        = '{input.zoom_empty_gs_f}',
      pb_empty_f        = '{input.pb_empty_f}',
      {params.fgsea_args},
      int_res_ls        = '{params.zoom_int_res_ls}',
      custom_mkr_names  = '{params.zoom_custom_mkr_names}',
      custom_mkr_paths  = '{params.zoom_custom_mkr_paths}',
      mkr_sel_res       = '{params.zoom_mkr_sel_res}',
      mkr_not_ok_re     = '{params.zoom_mkr_not_ok_re}',
      mkr_min_cpm_mkr   =  {params.zoom_mkr_min_cpm_mkr},
      mkr_min_cells     =  {params.zoom_mkr_min_cells},
      mkr_gsea_var      = '{params.zoom_mkr_gsea_var}',
      mkr_gsea_cut      =  {params.zoom_mkr_gsea_cut},
      ref_txome         = '{params.genome_ref}',
      batch_var         = '{params.batch_var}',
      do_gsea           = '{params.zoom_mkr_do_gsea}'
    )"
    """
