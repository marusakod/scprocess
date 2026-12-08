
# build the HTO / ADT index of one pool: the HTOs the pool uses, plus all ADTs
rule build_hto_index:
  input:
    feature_ref_f = config["multiplexing"]["feature_ref"]
  output:
    features_f  = f'{af_dir}/hto_ref/{{run}}/features.csv',
    hto_f       = f'{af_dir}/hto_ref/{{run}}/hto.fa',
    t2g_f       = f'{af_dir}/hto_ref/{{run}}/t2g_hto.tsv',
    hto_idx_dir = directory(f'{af_dir}/hto_ref/{{run}}/hto_index')
  params:
    af_home_dir = config['mapping_af']['alevin_fry_home'],
    hto_ids     = lambda wildcards: ','.join(HTO_POOL_REFS[wildcards.run]['hto_ids']),
    adt_ids     = lambda wildcards: ','.join(HTO_POOL_REFS[wildcards.run]['adt_ids'])
  threads: 2
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'build_hto_index', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'build_hto_index', 'time', attempt)
  log:
    f'{logs_dir}/hto/build_hto_index_{{run}}_{DATE_STAMP}.log'
  benchmark:
    f'{benchmark_dir}/hto/build_hto_index_{{run}}_{DATE_STAMP}.benchmark.txt'
  conda:
    '../envs/alevin_fry/alevin_fry.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/mapping.py build_hto_index \
      --feature_ref_f "{input.feature_ref_f}" \
      --hto_ids       "{params.hto_ids}" \
      --adt_ids       "{params.adt_ids}" \
      --out_dir       "{af_dir}/hto_ref/{wildcards.run}" \
      --af_home_dir   "{params.af_home_dir}" \
      --threads       {threads}
    """


# run mapping for HTO files
rule run_mapping_hto:
  input: 
    hto_idx_dir   = f'{af_dir}/hto_ref/{{run}}/hto_index',
    t2g_f         = f'{af_dir}/hto_ref/{{run}}/t2g_hto.tsv',
    chem_stats_f  = f'{af_dir}/af_{{run}}/{af_rna_dir}chemistry_statistics.yaml'
  output:
    fry_dir       = directory(f'{af_dir}/af_{{run}}/hto/af_quant/'),
    rad_f         = temp(f'{af_dir}/af_{{run}}/hto/af_map/map.rad'),
    collate_rad_f = temp(f'{af_dir}/af_{{run}}/hto/af_quant/map.collated.rad'),
    mtx_f         = f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat.mtx',
    cols_f        = f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat_cols.txt',
    rows_f        = f'{af_dir}/af_{{run}}/hto/af_quant/alevin/quants_mat_rows.txt'
  params:
    # ignored, kept only so that the params of existing outputs stay the same (a changed param reruns
    # mapping); remove it with project.arv_instance. The Arvados host is the global ARV_HOST
    arv_instance  = config['project'].get('arv_instance', ""),
    demux_type    = config['multiplexing']['demux_type'],
    af_home_dir   = config['mapping_af']['alevin_fry_home'],
    wl_lu_f       = config['mapping_af']['wl_lu_f'],
    where         = lambda wildcards: LIB_PARAMS[wildcards.run]["multiplexing"]["where"],
    R1_fs         = lambda wildcards: LIB_PARAMS[wildcards.run]["multiplexing"]["R1_fs"],
    R2_fs         = lambda wildcards: LIB_PARAMS[wildcards.run]["multiplexing"]["R2_fs"],
    af_chemistry  = lambda wildcards: LIB_PARAMS[wildcards.run]["multiplexing"]["af_chemistry"]
  conda:
    '../envs/alevin_fry/alevin_fry.yaml'
  threads: config['resources']['n_run_mapping']
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping_hto', 'memory', attempt, wildcards.run),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_mapping_hto', 'time', attempt, wildcards.run)
  benchmark:
    f'{benchmark_dir}/hto/run_mapping_hto_{{run}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/hto/run_mapping_hto_{{run}}_{DATE_STAMP}.log'
  shell:"""
    exec &>> {log}

    # if the setup config has an arvados section, pass its host (used only for FASTQs on Arvados)
    ARV_ARG=""
    if [[ "{ARV_HOST}" != "" ]]; then
      ARV_ARG="--arv_host {ARV_HOST}"
    fi
    # get chemistry and whitelist from the RNA yaml file; feature reads are always forward,
    # so the RNA orientation is not used
    AF_CHEMISTRY=$(grep "selected_af_chemistry:" {input.chem_stats_f} | sed 's/selected_af_chemistry: //')
    WHITELIST_F=$(grep "selected_hto_whitelist:" {input.chem_stats_f} | sed 's/selected_hto_whitelist: //')

    # run mapping
    python3 {scprocess_dir}/scripts/mapping.py map_fastqs_to_counts {wildcards.run} \
      --af_dir          "{af_dir}" \
      --demux_type      "{params.demux_type}" \
      --what            "hto" \
      --af_home_dir     "{params.af_home_dir}" \
      --where           "{params.where}" \
      --R1_fs           {params.R1_fs} \
      --R2_fs           {params.R2_fs} \
      --threads         {threads} \
      --af_index_dir    "{input.hto_idx_dir}" \
      --wl_lu_f         "{params.wl_lu_f}" \
      $ARV_ARG \
      --af_chemistry    $AF_CHEMISTRY \
      --whitelist_f     $WHITELIST_F
    """


# HTO counts: the HTO rows of the pool's index (with ADTs, the index is joint)
rule save_alevin_hto_to_h5:
  input: 
    fry_dir     = f'{af_dir}/af_{{run}}/hto/af_quant/',
    features_f  = f'{af_dir}/hto_ref/{{run}}/features.csv'
  output: 
    h5_f        = f'{af_dir}/af_{{run}}/hto/af_hto_counts_mat.h5',
    knee_data_f = f'{af_dir}/af_{{run}}/hto/knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz'
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_hto_to_h5', 'memory', attempt, wildcards.run),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_hto_to_h5', 'time', attempt, wildcards.run)
  benchmark: 
    f'{benchmark_dir}/hto/save_alevin_hto_to_h5_{{run}}_{DATE_STAMP}.benchmark.txt'
  log: 
    f'{logs_dir}/hto/save_alevin_hto_to_h5_{{run}}_{DATE_STAMP}.log'
  conda: 
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/mapping.R');
      save_alevin_h5_knee_params_df(
        run         = '{wildcards.run}', 
        fry_dir     = '{input.fry_dir}', 
        hto_mat     = 1, 
        run_var     = '{RUN_VAR}',
        h5_f        = '{output.h5_f}',
        knee_data_f = '{output.knee_data_f}',
        keep_features = get_pool_feature_ids('{input.features_f}', 'hto')
      )"
    """


# ADT counts: the ADT rows of the pool's joint index (only requested if the reference has ADTs)
rule save_alevin_adt_to_h5:
  input: 
    fry_dir     = f'{af_dir}/af_{{run}}/hto/af_quant/',
    features_f  = f'{af_dir}/hto_ref/{{run}}/features.csv'
  output: 
    h5_f        = f'{af_dir}/af_{{run}}/hto/af_adt_counts_mat.h5'
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_adt_to_h5', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'save_alevin_adt_to_h5', 'time', attempt)
  benchmark: 
    f'{benchmark_dir}/hto/save_alevin_adt_to_h5_{{run}}_{DATE_STAMP}.benchmark.txt'
  log: 
    f'{logs_dir}/hto/save_alevin_adt_to_h5_{{run}}_{DATE_STAMP}.log'
  conda: 
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/mapping.R');
      save_alevin_adt_h5(
        fry_dir    = '{input.fry_dir}',
        h5_f       = '{output.h5_f}',
        features_f = '{input.features_f}'
      )"
    """


# save sce object with hto counts and demultiplex
rule make_hto_sce_objects: 
  input: 
    smpl_stats_f = f'{amb_dir}/ambient_run_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
    amb_yaml_f   = f'{amb_dir}/ambient_{{run}}/ambient_{{run}}_{DATE_STAMP}_output_paths.yaml',
    hto_h5_f     = f'{af_dir}/af_{{run}}/hto/af_hto_counts_mat.h5', 
    chem_stats_f = f'{af_dir}/af_{{run}}/{af_rna_dir}chemistry_statistics.yaml'
  params:
    ambient_method    = config['ambient']['ambient_method'],
    seurat_quantile   = config['multiplexing']['seurat_quantile'],
    sample_metadata_f = config['project']['sample_metadata']
  output:
    sce_hto_f   = f'{demux_dir}/sce_cells_htos_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds'
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'make_hto_sce_objects', 'memory', attempt, wildcards.run),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'make_hto_sce_objects', 'time', attempt, wildcards.run)
  benchmark:
    f'{benchmark_dir}/hto/make_hto_sce_objects_{{run}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/hto/make_hto_sce_objects_{{run}}_{DATE_STAMP}.log'
  conda:
   '../envs/rlibs/rlibs.yaml'
  shell: """
  exec &>> {log}
  
  # get translation file from chemistry stats
  WHITELIST_TRANS_F=$(grep "selected_translation_f:" {input.chem_stats_f} | sed 's/selected_translation_f: //')
  
  # save hto sce with demultiplexing info
  Rscript --vanilla -e "source('{scprocess_dir}/scripts/multiplexing.R'); source('{scprocess_dir}/scripts/utils.R');
    get_one_hto_sce(
      sel_pool          = '{wildcards.run}',
      sample_stats_f    = '{input.smpl_stats_f}',
      amb_yaml_f        = '{input.amb_yaml_f}',
      hto_mat_f         = '{input.hto_h5_f}',
      trans_f           = '$WHITELIST_TRANS_F',
      hto_sce_f         = '{output.sce_hto_f}',
      ambient_method    = '{params.ambient_method}',
      seurat_quantile   =  {params.seurat_quantile},
      sample_metadata_f = '{params.sample_metadata_f}'
    )"
  """

