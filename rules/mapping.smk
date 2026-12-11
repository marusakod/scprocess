# snakemake rules for read alignment and per-sample h5 generation

import glob
import re
import yaml
import polars as pl
import os
from math import ceil

localrules: collect_chemistry_stats

# --- Pool-level mapping (assay-specific) ---

if IS_FLEX:
  rule run_mapping_flex:
    params:
      # ignored, kept only so that the params of existing outputs stay the same (a changed param reruns
      # mapping); remove it with project.arv_instance. The Arvados host is the global ARV_HOST
      arv_instance  = config['project'].get('arv_instance', ""),
      af_home_dir   = config['mapping_af']['alevin_fry_home'],
      af_index_dir  = config['mapping_af']['af_index_dir'],
      probeset_f    = config['mapping_af']['probeset_f'],
      probe_bcs_f   = config['mapping_af']['probe_bcs_f'],
      af_chemistry  = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["af_chemistry"],
      whitelist_f   = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["gex_whitelist_f"],
      where         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["where"],
      R1_fs         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["R1_fs"],
      R2_fs         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["R2_fs"],
      geometry      = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["geometry"],
      lib_pool_dir  = lib_pool_dir
    output:
      rad_f         = temp(f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_map/map.rad'),
      collate_rad_f = temp(f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_quant/map.collated.rad'),
      fry_dir       = directory(f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_quant/'),
      mtx_f         = f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_quant/alevin/quants_mat.mtx',
      cols_f        = f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_quant/alevin/quants_mat_cols.txt',
      rows_f        = f'{af_dir}/{lib_pool_dir}af_{{lib}}/flex/af_quant/alevin/quants_mat_rows.txt'
    benchmark:
      f'{benchmark_dir}/mapping/run_mapping_flex_{{lib}}_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/mapping/run_mapping_flex_{{lib}}_{DATE_STAMP}.log'
    threads: config['resources']['n_run_mapping_flex']
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping_flex', 'memory', attempt, wildcards.lib),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping_flex', 'time', attempt, wildcards.lib)
    conda:
      '../envs/alevin_fry/alevin_fry.yaml'
    shell:"""
      exec &>> {log}

      ARV_ARG=""
      if [[ "{ARV_HOST}" != "" ]]; then
        ARV_ARG="--arv_host {ARV_HOST}"
      fi

      GEOM_ARG=""
      if [[ "{params.geometry}" != "" ]]; then
        GEOM_ARG="--geometry {params.geometry}"
      fi

      python3 {scprocess_dir}/scripts/mapping.py map_flex_fastqs_to_counts {wildcards.lib} \
        --af_dir          "{af_dir}" \
        --lib_pool_dir    "{params.lib_pool_dir}" \
        --af_home_dir     "{params.af_home_dir}" \
        --where           "{params.where}" \
        --R1_fs           {params.R1_fs} \
        --R2_fs           {params.R2_fs} \
        --threads         {threads} \
        --af_index_dir    "{params.af_index_dir}" \
        --af_chemistry    "{params.af_chemistry}" \
        --gex_whitelist_f "{params.whitelist_f}" \
        --probeset_f      "{params.probeset_f}" \
        --probe_bc_f      "{params.probe_bcs_f}" \
        $ARV_ARG \
        $GEOM_ARG
      """

else:
  rule run_mapping:
    params:
      # ignored, kept only so that the params of existing outputs stay the same (a changed param reruns
      # mapping); remove it with project.arv_instance. The Arvados host is the global ARV_HOST
      arv_instance  = config['project'].get('arv_instance', ""),
      demux_type    = config['multiplexing']['demux_type'],
      af_home_dir   = config['mapping_af']['alevin_fry_home'],
      af_index_dir  = config['mapping_af']['af_index_dir'],
      wl_lu_f       = config['mapping_af']['wl_lu_f'],
      af_chemistry  = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["af_chemistry"],
      exp_ori       = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["expected_ori"],
      whitelist_f   = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["gex_whitelist_f"],
      where         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["where"],
      R1_fs         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["R1_fs"],
      R2_fs         = lambda wildcards: LIB_PARAMS[wildcards.lib]["mapping_af"]["R2_fs"],
      lib_pool_dir  = lib_pool_dir
    output:
      rad_f         = temp(f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_map/map.rad'),
      collate_rad_f = temp(f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/map.collated.rad'),
      fry_dir       = directory(f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/'),
      mtx_f         = f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat.mtx',
      cols_f        = f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat_cols.txt',
      rows_f        = f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}af_quant/alevin/quants_mat_rows.txt',
      chem_stats_f  = f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}chemistry_statistics.yaml'
    benchmark:
      f'{benchmark_dir}/mapping/run_mapping_{{lib}}_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/mapping/run_mapping_{{lib}}_{DATE_STAMP}.log'
    threads: config['resources']['n_run_mapping']
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping', 'memory', attempt, wildcards.lib),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping', 'time', attempt, wildcards.lib)
    conda:
      '../envs/alevin_fry/alevin_fry.yaml'
    shell:"""
      exec &>> {log}

      # if the setup config has an arvados section, pass its host (used only for FASTQs on Arvados)
      ARV_ARG=""
      if [[ "{ARV_HOST}" != "" ]]; then
        ARV_ARG="--arv_host {ARV_HOST}"
      fi
      # get optional flags
      if [[ "{params.af_chemistry}" != "none" ]]; then
        OPT_ARGS+=(--af_chemistry "{params.af_chemistry}")
        OPT_ARGS+=(--exp_ori "{params.exp_ori}")
        OPT_ARGS+=(--whitelist_f "{params.whitelist_f}")
      fi

      # run mapping
      python3 {scprocess_dir}/scripts/mapping.py map_fastqs_to_counts {wildcards.lib} \
        --af_dir          "{af_dir}" \
        --demux_type      "{params.demux_type}" \
        --lib_pool_dir    "{params.lib_pool_dir}" \
        --what            "rna" \
        --af_home_dir     "{params.af_home_dir}" \
        --where           "{params.where}" \
        --R1_fs           {params.R1_fs} \
        --R2_fs           {params.R2_fs} \
        --threads         {threads} \
        --af_index_dir    "{params.af_index_dir}" \
        --wl_lu_f         "{params.wl_lu_f}" \
        $ARV_ARG \
        "${{OPT_ARGS[@]}}"
      """


# --- Per-sample extraction from a pooled quant (flex and OCM) ---

# a flex or OCM pool is quantified in one go, so its count matrix covers every
# sample in the pool. These matrices routinely exceed the 2^31 - 1 nonzeros that R's
# Matrix package can index, which makes fishpond::loadFry unable to read them at
# all, so split each sample out in python before any R code touches the counts.
POOL_IS_PRESPLIT = IS_FLEX_MUXED or IS_OCM

if POOL_IS_PRESPLIT:
  rule extract_pool_sample_h5:
    input:
      fry_dir       = lambda wildcards: f'{af_dir}/{lib_pool_dir}af_{RUNS_TO_LIBS[wildcards.run]}/{af_rna_dir}af_quant/'
    output:
      af_h5_f       = f'{af_dir}/af_{{run}}/{af_rna_dir}af_counts_mat.h5'
    params:
      probe_id      = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"].get("probe_id"),
      ocm_id        = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"].get("ocm_id"),
      ocm_overhang_f = config['multiplexing'].get('ocm_overhang_f', '')
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'extract_pool_sample_h5', 'memory', attempt, wildcards.run),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'extract_pool_sample_h5', 'time', attempt, wildcards.run)
    benchmark:
      f'{benchmark_dir}/mapping/extract_pool_sample_h5_{{run}}_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/mapping/extract_pool_sample_h5_{{run}}_{DATE_STAMP}.log'
    conda:
      '../envs/hvgs/hvgs.yaml'
    shell: """
      exec &>> {log}

      OPT_ARGS=()
      if [[ "{params.probe_id}" != "" && "{params.probe_id}" != "None" ]]; then
        OPT_ARGS+=(--probe_id "{params.probe_id}")
      fi
      if [[ "{params.ocm_id}" != "" && "{params.ocm_id}" != "None" ]]; then
        OPT_ARGS+=(--ocm_id "{params.ocm_id}" --ocm_overhang_f "{params.ocm_overhang_f}")
      fi

      python3 {scprocess_dir}/scripts/split_pool.py extract_pool_sample_to_h5 \
        "{input.fry_dir}" "{output.af_h5_f}" "${{OPT_ARGS[@]}}"
      """


# --- Per-sample knee and ambient parameters (shared across all assay types) ---

rule save_alevin_to_h5:
  input:
    # for flex and OCM the counts come from extract_pool_sample_h5, for everything
    # else this rule reads the run's own alevin-fry output and writes the h5 itself
    **({'af_h5_f': f'{af_dir}/af_{{run}}/{af_rna_dir}af_counts_mat.h5'}
       if POOL_IS_PRESPLIT else
       {'fry_dir': lambda wildcards: f'{af_dir}/{lib_pool_dir}af_{RUNS_TO_LIBS[wildcards.run]}/{af_rna_dir}af_quant/'})
  output:
    **({} if POOL_IS_PRESPLIT else
       {'af_h5_f': f'{af_dir}/af_{{run}}/{af_rna_dir}af_counts_mat.h5'}),
    amb_yaml_f  = f'{af_dir}/af_{{run}}/{af_rna_dir}ambient_params_{{run}}_{DATE_STAMP}.yaml',
    knee_data_f = f'{af_dir}/af_{{run}}/{af_rna_dir}knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz'
  params:
    pool_presplit = str(POOL_IS_PRESPLIT),
    af_h5_f       = f'{af_dir}/af_{{run}}/{af_rna_dir}af_counts_mat.h5',
    fry_dir       = lambda wildcards: f'{af_dir}/{lib_pool_dir}af_{RUNS_TO_LIBS[wildcards.run]}/{af_rna_dir}af_quant/',
    knee1         = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"]["knee1"],
    shin1         = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"]["shin1"],
    knee2         = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"]["knee2"],
    shin2         = lambda wildcards: RUN_PARAMS[wildcards.run]["mapping"]["shin2"],
    exp_cells     = lambda wildcards: RUN_PARAMS[wildcards.run]["ambient"]["cb_expected_cells"],
    total_inc     = lambda wildcards: RUN_PARAMS[wildcards.run]["ambient"]["cb_total_droplets_included"],
    low_count_thr = lambda wildcards: RUN_PARAMS[wildcards.run]["ambient"]["cb_low_count_threshold"]
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_to_h5', 'memory', attempt, wildcards.run),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_to_h5', 'time', attempt, wildcards.run)
  benchmark:
    f'{benchmark_dir}/mapping/save_alevin_to_h5_{{run}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/mapping/save_alevin_to_h5_{{run}}_{DATE_STAMP}.log'
  conda:
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/mapping.R');
      save_alevin_h5_ambient_params(
        run           = '{wildcards.run}',
        fry_dir       = '{params.fry_dir}',
        pool_presplit = '{params.pool_presplit}',
        h5_f          = '{params.af_h5_f}',
        cb_yaml_f     = '{output.amb_yaml_f}',
        knee_data_f   = '{output.knee_data_f}',
        run_var       = '{RUN_VAR}',
        knee1         = '{params.knee1}',
        shin1         = '{params.shin1}',
        knee2         = '{params.knee2}',
        shin2         = '{params.shin2}',
        exp_cells     = '{params.exp_cells}',
        total_included= '{params.total_inc}',
        low_count_thr = '{params.low_count_thr}'
      )"
    """


# --- Chemistry stats (polyA only, not applicable for flex) ---

if not IS_FLEX:
  rule collect_chemistry_stats:
    input:
      chem_stats_fs  = expand(f'{af_dir}/{lib_pool_dir}af_{{lib}}/{af_rna_dir}chemistry_statistics.yaml', lib = LIBS)
    output:
      chem_stats_merged_f = f'{af_dir}/chemistry_statistics_all_runs_{DATE_STAMP}.csv'
    log:
      f'{logs_dir}/mapping/collect_chemistry_stats_{DATE_STAMP}.log'
    run:
      rows = []
      for chem_f in input.chem_stats_fs:
        with open(chem_f, "r") as stream:
          rows.append(yaml.safe_load(stream))

      chem_stats_dt = pl.from_dicts(rows)
      col_ord = ["run", "r1_read_length", "selected_tenx_chemistry", "selected_af_chemistry",
        "selected_ori", "selected_gex_whitelist", "selected_whitelist_overlap",
        "selected_hto_whitelist", "selected_translation_f", "n_cells_fw", "n_cells_rc"]

      chem_stats_dt.select(col_ord).write_csv(output.chem_stats_merged_f)
