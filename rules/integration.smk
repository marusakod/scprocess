# snakemake rule for integrating samples with harmony

def get_run_for_one_batch(batch, RUNS_TO_BATCHES):
  sel_run   = [ run for run, run_batches in RUNS_TO_BATCHES.items() if batch in run_batches ]
  return sel_run

localrules: make_clean_h5ad_paths_yaml, assign_prediction_chunks

INT_PCA_METHOD                   = config['integration']['int_pca_method']
PCA_WITH_DOUBLETS_F              = f'{int_dir}/preliminary_pca_{FULL_TAG}_{DATE_STAMP}.csv.gz'
DOUBLETS_F                       = f'{int_dir}/integration_doublets_{FULL_TAG}_{DATE_STAMP}.csv.gz'
CLEAN_CELLS_F                    = f'{int_dir}/clean_cells_{FULL_TAG}_{DATE_STAMP}.csv'
PCA_SINGLETS_ONLY_F              = f'{int_dir}/final_pca_{FULL_TAG}_{DATE_STAMP}.csv.gz'
CELL_CYCLE_REGRESSION            = (
  CELL_CYCLE_ENABLED and
  'int_cell_cycle_correction' in config['integration']
)
REGRESSION_WITH_DOUBLETS_F       = f'{cell_cycle_dir}/preliminary_cell_cycle_regression_{FULL_TAG}_{DATE_STAMP}.csv'
REGRESSION_SINGLETS_ONLY_F       = f'{cell_cycle_dir}/final_cell_cycle_regression_{FULL_TAG}_{DATE_STAMP}.csv'
REGRESSION_WITH_DOUBLETS_GENES_F = f'{cell_cycle_dir}/preliminary_cell_cycle_regression_genes_{FULL_TAG}_{DATE_STAMP}.csv.gz'
REGRESSION_SINGLETS_ONLY_GENES_F = f'{cell_cycle_dir}/final_cell_cycle_regression_genes_{FULL_TAG}_{DATE_STAMP}.csv.gz'

if INT_PCA_METHOD == 'bpcells':
  rule pca_with_doublets:
    input:
      hvg_mat_f     = f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      dbl_hvg_mat_f = f'{hvg_dir}/top_hvgs_doublet_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      tricycle_f    = TRICYCLE_SCORES_F if CELL_CYCLE_REGRESSION else []
    output:
      pca_f              = PCA_WITH_DOUBLETS_F,
      regression_f       = REGRESSION_WITH_DOUBLETS_F if CELL_CYCLE_REGRESSION else [],
      regression_genes_f = REGRESSION_WITH_DOUBLETS_GENES_F if CELL_CYCLE_REGRESSION else []
    params:
      n_dims       = config['integration']['int_n_dims'],
      exclude_mito = config['qc']['exclude_mito'],
      # Correction settings are unused when the optional score input is absent.
      harmonics    = config['integration']['int_cell_cycle_harmonics'] if CELL_CYCLE_REGRESSION else 'NULL',
      ridge_lambda = config['integration']['int_cell_cycle_ridge_lambda'] if CELL_CYCLE_REGRESSION else 'NULL',
      centering    = config['integration']['int_cell_cycle_correction'] if CELL_CYCLE_REGRESSION else ''
    threads: 8
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'time', attempt)
    conda:
      '../envs/bpcells_pca/bpcells_pca.yaml'
    benchmark:
      f'{benchmark_dir}/integration/preliminary_pca_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/integration/preliminary_pca_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}
      export OPENBLAS_NUM_THREADS={threads}
      export MKL_NUM_THREADS={threads}
      export OMP_NUM_THREADS={threads}

      LOCAL_HVG=$(mktemp /tmp/preliminary_hvg_XXXXXX.h5)
      LOCAL_DBL=$(mktemp /tmp/preliminary_doublets_XXXXXX.h5)
      trap "rm -f $LOCAL_HVG $LOCAL_DBL" EXIT
      cp {input.hvg_mat_f} $LOCAL_HVG
      cp {input.dbl_hvg_mat_f} $LOCAL_DBL

      Rscript --vanilla -e "source('{scprocess_dir}/scripts/bpcells_pca.R'); run_bpcells_pca(
        counts_h5_fs           = c('$LOCAL_HVG', '$LOCAL_DBL'),
        n_threads              = {threads},
        n_dims                 = {params.n_dims},
        out_pca_f              = '{output.pca_f}',
        coldata_f              = '{input.coldata_f}',
        exclude_mito           = tolower('{params.exclude_mito}') == 'true',
        tricycle_f             = '{input.tricycle_f}',
        harmonics              = {params.harmonics},
        ridge_lambda           = {params.ridge_lambda},
        correction_centering   = '{params.centering}',
        out_regression_f       = '{output.regression_f}',
        out_regression_genes_f = '{output.regression_genes_f}')"
      """


  rule classify_additional_doublets:
    input:
      pca_f         = PCA_WITH_DOUBLETS_F,
      hvg_mat_f     = f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      dbl_hvg_mat_f = f'{hvg_dir}/top_hvgs_doublet_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      qc_stats_f    = f'{qc_dir}/qc_{BATCH_VAR}_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
      coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz'
    output:
      doublet_f     = DOUBLETS_F,
      clean_cells_f = CLEAN_CELLS_F
    params:
      demux_type      = config['multiplexing']['demux_type'],
      int_embedding   = config['integration']['int_embedding'],
      int_cl_method   = config['integration']['int_cl_method'],
      int_batch_var   = config['integration']['int_batch_var'],
      int_n_dims      = config['integration']['int_n_dims'],
      umap_n_iter     = config['integration']['int_umap_n_iter'],
      int_dbl_res     = config['integration']['int_dbl_res'],
      int_dbl_cl_prop = config['integration'].get('int_dbl_cl_prop', 0.5),
      dbl_threshold_method = config['integration']['int_dbl_threshold_method'],
      int_use_paga    = config['integration']['int_use_paga'],
      use_gpu         = config['integration']['int_use_gpu']
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'time', attempt)
    conda:
      '../envs/integration/integration.yaml'
    benchmark:
      f'{benchmark_dir}/integration/classify_additional_doublets_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/integration/classify_additional_doublets_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}

      python3 {scprocess_dir}/scripts/integration.py run_preliminary_integration \
        --hvg_mat_f          {input.hvg_mat_f} \
        --dbl_hvg_mat_f      {input.dbl_hvg_mat_f} \
        --precomputed_pca_f  {input.pca_f} \
        --sample_qc_f        {input.qc_stats_f} \
        --coldata_f          {input.coldata_f} \
        --demux_type         {params.demux_type} \
        --embedding          {params.int_embedding} \
        --n_dims             {params.int_n_dims} \
        --umap_n_iter        {params.umap_n_iter} \
        --cl_method          {params.int_cl_method} \
        --dbl_res            {params.int_dbl_res} \
        --dbl_cl_prop        {params.int_dbl_cl_prop} \
        --dbl_threshold_method {params.dbl_threshold_method} \
        --doublet_f          {output.doublet_f} \
        --clean_cells_f      {output.clean_cells_f} \
        --batch_var          {params.int_batch_var} \
        $( [ "{params.int_use_paga}" == "True" ] && echo "--use-paga" ) \
        $( [ "{params.use_gpu}" == "True" ] && echo "--use-gpu" )
      """


  rule pca_singlets_only:
    input:
      hvg_mat_f     = f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      clean_cells_f = CLEAN_CELLS_F,
      coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      tricycle_f    = TRICYCLE_SCORES_F if CELL_CYCLE_REGRESSION else []
    output:
      pca_f              = PCA_SINGLETS_ONLY_F,
      regression_f       = REGRESSION_SINGLETS_ONLY_F if CELL_CYCLE_REGRESSION else [],
      regression_genes_f = REGRESSION_SINGLETS_ONLY_GENES_F if CELL_CYCLE_REGRESSION else []
    params:
      n_dims       = config['integration']['int_n_dims'],
      exclude_mito = config['qc']['exclude_mito'],
      # Correction settings are unused when the optional score input is absent.
      harmonics    = config['integration']['int_cell_cycle_harmonics'] if CELL_CYCLE_REGRESSION else 'NULL',
      ridge_lambda = config['integration']['int_cell_cycle_ridge_lambda'] if CELL_CYCLE_REGRESSION else 'NULL',
      centering    = config['integration']['int_cell_cycle_correction'] if CELL_CYCLE_REGRESSION else ''
    threads: 8
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'time', attempt)
    conda:
      '../envs/bpcells_pca/bpcells_pca.yaml'
    benchmark:
      f'{benchmark_dir}/integration/final_pca_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/integration/final_pca_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}
      export OPENBLAS_NUM_THREADS={threads}
      export MKL_NUM_THREADS={threads}
      export OMP_NUM_THREADS={threads}

      LOCAL_HVG=$(mktemp /tmp/final_hvg_XXXXXX.h5)
      trap "rm -f $LOCAL_HVG" EXIT
      cp {input.hvg_mat_f} $LOCAL_HVG

      Rscript --vanilla -e "source('{scprocess_dir}/scripts/bpcells_pca.R'); run_bpcells_pca(
        counts_h5_fs           = '$LOCAL_HVG',
        n_threads              = {threads},
        n_dims                 = {params.n_dims},
        out_pca_f              = '{output.pca_f}',
        coldata_f              = '{input.coldata_f}',
        cells_f                = '{input.clean_cells_f}',
        exclude_mito           = tolower('{params.exclude_mito}') == 'true',
        tricycle_f             = '{input.tricycle_f}',
        harmonics              = {params.harmonics},
        ridge_lambda           = {params.ridge_lambda},
        correction_centering   = '{params.centering}',
        out_regression_f       = '{output.regression_f}',
        out_regression_genes_f = '{output.regression_genes_f}')"
      """


  rule run_integration:
    input:
      pca_f      = PCA_SINGLETS_ONLY_F,
      doublet_f  = DOUBLETS_F,
      coldata_f  = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      tricycle_f = TRICYCLE_SCORES_F if CELL_CYCLE_ENABLED else []
    output:
      integration_f = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      paga_nodes_f  = f'{int_dir}/paga_nodes_{FULL_TAG}_{DATE_STAMP}.csv',
      paga_edges_f  = f'{int_dir}/paga_edges_{FULL_TAG}_{DATE_STAMP}.csv'
    params:
      int_embedding   = config['integration']['int_embedding'],
      int_cl_method   = config['integration']['int_cl_method'],
      int_theta       = config['integration']['int_theta'],
      int_batch_var   = config['integration']['int_batch_var'],
      int_n_dims      = config['integration']['int_n_dims'],
      umap_n_iter     = config['integration']['int_umap_n_iter'],
      int_use_paga    = config['integration']['int_use_paga'],
      int_paga_cl_res = get_paga_resolution(config['integration']),
      int_res_ls      = config['integration']['int_res_ls'],
      use_gpu         = config['integration']['int_use_gpu'],
      tricycle_f      = TRICYCLE_SCORES_F if CELL_CYCLE_ENABLED else ''
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'time', attempt)
    conda:
      '../envs/integration/integration.yaml'
    benchmark:
      f'{benchmark_dir}/integration/run_integration_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/integration/run_integration_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}

      python3 {scprocess_dir}/scripts/integration.py run_final_integration \
        --precomputed_pca_f {input.pca_f} \
        --doublet_f         {input.doublet_f} \
        --coldata_f         {input.coldata_f} \
        --embedding         {params.int_embedding} \
        --n_dims            {params.int_n_dims} \
        --umap_n_iter       {params.umap_n_iter} \
        --cl_method         {params.int_cl_method} \
        --theta             {params.int_theta} \
        --res_ls_concat     "{params.int_res_ls}" \
        --integration_f     {output.integration_f} \
        --paga_nodes_f      {output.paga_nodes_f} \
        --paga_edges_f      {output.paga_edges_f} \
        --batch_var         {params.int_batch_var} \
        --tricycle_f={params.tricycle_f:q} \
        --paga-cl-res={params.int_paga_cl_res:q} \
        $( [ "{params.int_use_paga}" == "True" ] && echo "--use-paga" ) \
        $( [ "{params.use_gpu}" == "True" ] && echo "--use-gpu" )
      """

else:
  rule run_integration:
    input:
      hvg_mat_f     = f'{hvg_dir}/top_hvgs_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      dbl_hvg_mat_f = f'{hvg_dir}/top_hvgs_doublet_counts_{FULL_TAG}_{DATE_STAMP}.h5',
      qc_flag_f     = f"{qc_dir}/qc_passed_{FULL_TAG}_{DATE_STAMP}.flag",
      qc_stats_f    = f'{qc_dir}/qc_{BATCH_VAR}_statistics_{FULL_TAG}_{DATE_STAMP}.csv',
      coldata_f     = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      tricycle_f    = TRICYCLE_SCORES_F if CELL_CYCLE_ENABLED else []
    output:
      integration_f = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      paga_nodes_f  = f'{int_dir}/paga_nodes_{FULL_TAG}_{DATE_STAMP}.csv',
      paga_edges_f  = f'{int_dir}/paga_edges_{FULL_TAG}_{DATE_STAMP}.csv'
    params:
      demux_type      = config['multiplexing']['demux_type'],
      exclude_mito    = config['qc']['exclude_mito'],
      int_embedding   = config['integration']['int_embedding'],
      int_cl_method   = config['integration']['int_cl_method'],
      int_theta       = config['integration']['int_theta'],
      int_batch_var   = config['integration']['int_batch_var'],
      int_n_dims      = config['integration']['int_n_dims'],
      umap_n_iter     = config['integration']['int_umap_n_iter'],
      int_dbl_res     = config['integration']['int_dbl_res'],
      int_dbl_cl_prop = config['integration'].get('int_dbl_cl_prop', 0.5),
      dbl_threshold_method = config['integration']['int_dbl_threshold_method'],
      int_use_paga    = config['integration']['int_use_paga'],
      int_paga_cl_res = get_paga_resolution(config['integration']),
      int_res_ls      = config['integration']['int_res_ls'],
      use_gpu         = config['integration']['int_use_gpu'],
      tricycle_f      = TRICYCLE_SCORES_F if CELL_CYCLE_ENABLED else ''
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'run_integration', 'time', attempt)
    conda:
      '../envs/integration/integration.yaml'
    benchmark:
      f'{benchmark_dir}/integration/run_integration_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/integration/run_integration_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}

      python3 {scprocess_dir}/scripts/integration.py run_integration \
        --hvg_mat_f     {input.hvg_mat_f} \
        --dbl_hvg_mat_f {input.dbl_hvg_mat_f} \
        --sample_qc_f   {input.qc_stats_f} \
        --coldata_f     {input.coldata_f} \
        --demux_type    {params.demux_type} \
        --exclude_mito  "{params.exclude_mito}" \
        --embedding     {params.int_embedding} \
        --n_dims        {params.int_n_dims} \
        --umap_n_iter   {params.umap_n_iter} \
        --cl_method     {params.int_cl_method} \
        --dbl_res       {params.int_dbl_res} \
        --dbl_cl_prop   {params.int_dbl_cl_prop} \
        --dbl_threshold_method {params.dbl_threshold_method} \
        --theta         {params.int_theta} \
        --res_ls_concat "{params.int_res_ls}" \
        --integration_f {output.integration_f} \
        --paga_nodes_f  {output.paga_nodes_f} \
        --paga_edges_f  {output.paga_edges_f} \
        --batch_var     {params.int_batch_var} \
        --tricycle_f={params.tricycle_f:q} \
        --paga-cl-res={params.int_paga_cl_res:q} \
        $( [ "{params.int_use_paga}" == "True" ] && echo "--use-paga" ) \
        $( [ "{params.use_gpu}" == "True" ] && echo "--use-gpu" )
      """


def int_get_filt_counts_f(run):
  ambient_method = config['ambient']['ambient_method']
  if ambient_method == "cellbender":
    return f'{amb_dir}/ambient_{run}/bender_{run}_{DATE_STAMP}_filtered.h5'
  elif ambient_method in ["decontx_background", "decontx_cluster"]:
    return f'{amb_dir}/ambient_{run}/decontx_{run}_{DATE_STAMP}_filtered.h5'
  elif ambient_method == "none":
    return f'{amb_dir}/ambient_{run}/uncorrected_{run}_{DATE_STAMP}_filtered.h5'

# save clean cells in per-batch H5AD files
rule make_clean_h5ads:
  input:
    integration_f           = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    h5_paths_f              = f'{hvg_dir}/hvg_paths_{FULL_TAG}_{DATE_STAMP}.csv',
    h5_filt_fs              = [int_get_filt_counts_f(run) for run in RUNS],
    coldata_f               = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    rowdata_f               = f'{qc_dir}/rowdata_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    cell_cycle_origin_f     = TRICYCLE_ORIGIN_F if CELL_CYCLE_ENABLED else [],
    cell_cycle_regression_f = REGRESSION_SINGLETS_ONLY_F if CELL_CYCLE_REGRESSION else [],
    af_h5_f                 = lambda wildcards: f'{af_dir}/af_{get_run_for_one_batch(wildcards.batch, RUNS_TO_BATCHES)[0]}/{af_rna_dir}af_counts_mat.h5',
  output:
    clean_h5ad_f = f'{int_dir}/anndata_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5ad'
  params:
    sel_run         = lambda wildcards: get_run_for_one_batch(wildcards.batch, RUNS_TO_BATCHES),
    run_var         = RUN_VAR,
    batch_var       = BATCH_VAR,
    cell_cycle_origin_f     = TRICYCLE_ORIGIN_F if CELL_CYCLE_ENABLED else '',
    cell_cycle_regression_f = REGRESSION_SINGLETS_ONLY_F if CELL_CYCLE_REGRESSION else ''
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'make_clean_h5ads', 'memory', attempt, get_run_for_one_batch(wildcards.batch, RUNS_TO_BATCHES)[0]),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'make_clean_h5ads', 'time', attempt, get_run_for_one_batch(wildcards.batch, RUNS_TO_BATCHES)[0])
  benchmark:
    f'{benchmark_dir}/integration/make_clean_h5ads_{{batch}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/integration/make_clean_h5ads_{{batch}}_{DATE_STAMP}.log'
  conda:
    '../envs/integration/integration.yaml'
  shell: """
    exec &>> {log}

    python3 {scprocess_dir}/scripts/make_clean_h5ad.py \
      {wildcards.batch} \
      {params.sel_run} \
      {input.integration_f} \
      {input.h5_paths_f} \
      {input.coldata_f} \
      {input.rowdata_f} \
      {params.run_var} \
      {params.batch_var} \
      {output.clean_h5ad_f} \
      --cell_cycle_origin_f={params.cell_cycle_origin_f:q} \
      --cell_cycle_regression_f={params.cell_cycle_regression_f:q}
    """


# make a yaml with all clean sce file paths
rule make_clean_h5ad_paths_yaml:
  input:
    clean_h5ad_fs = expand(f'{int_dir}/anndata_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5ad', batch = BATCHES)
  output:
    h5ads_yaml_f = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml'
  log:
    f'{logs_dir}/integration/make_clean_h5ad_paths_yaml_{DATE_STAMP}.log'
  run:
    import sys
    with open(str(log), "a") as f:
      rows = []
      sys.stdout = f
      sys.stderr = f
      
      # split paths and batch names
      fs = [f"{int_dir}/anndata_cells_clean_{batch}_{FULL_TAG}_{DATE_STAMP}.h5ad" for batch in BATCHES]
      fs_dict = dict(zip(BATCHES, fs))

      # write to yaml
      with open(output.h5ads_yaml_f, 'w') as f:
        yaml.dump(fs_dict, f, default_flow_style=False)


# Group batches into prediction chunks by cell count; labelling and classifier
# evaluation read this table once the clean H5ADs exist.
checkpoint assign_prediction_chunks:
  input:
    h5ads_yaml_f = f'{int_dir}/h5ads_clean_paths_{FULL_TAG}_{DATE_STAMP}.yaml'
  output:
    chunks_f     = f'{int_dir}/prediction_chunks_{FULL_TAG}_{DATE_STAMP}.csv'
  log:
    f'{logs_dir}/integration/assign_prediction_chunks_{DATE_STAMP}.log'
  conda:
    '../envs/label_celltypes/label_celltypes.yaml'
  shell: """
    exec &>> {log}
    python3 {scprocess_dir}/scripts/label_celltypes.py assign_prediction_chunks \
      --h5ads_yaml_f {input.h5ads_yaml_f} \
      --chunks_f     {output.chunks_f}
    """


rule convert_h5ad_to_sce: 
  input:
    clean_h5ad_f = f'{int_dir}/anndata_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.h5ad'
  output:
    clean_sce_f = f'{int_dir}/sce_cells_clean_{{batch}}_{FULL_TAG}_{DATE_STAMP}.rds'
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'convert_h5ad_to_sce', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'convert_h5ad_to_sce', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/integration/convert_h5ad_to_sce_{{batch}}_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/integration/convert_h5ad_to_sce_{{batch}}_{DATE_STAMP}.log'
  conda:
    '../envs/rlibs/rlibs.yaml'
  shell:"""
    exec &>> {log}
    
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/integration.R');
    make_clean_sce_from_h5ad(
      sel_batch  = '{wildcards.batch}', 
      adata_f    = '{input.clean_h5ad_f}',
      sce_f      = '{output.clean_sce_f}'
    )"
    """
