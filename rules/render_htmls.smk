
def get_conditional_fgsea_files(genome_ref, do_gsea):
  valid_refs = ['human_2024', 'human_2020', 'mouse_2024', 'mouse_2020',
                'human_v1', 'mouse_v1', 'human_v2', 'mouse_v2']
  if (genome_ref in valid_refs) & do_gsea:
    return {
      'fgsea_go_bp_f': f'{mkr_dir}/fgsea_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_go_bp_{DATE_STAMP}.csv.gz',
      'fgsea_go_cc_f': f'{mkr_dir}/fgsea_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_go_cc_{DATE_STAMP}.csv.gz',
      'fgsea_go_mf_f': f'{mkr_dir}/fgsea_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_go_mf_{DATE_STAMP}.csv.gz'
    }
  else:
    return {}


# rule render_html_mapping
rule render_html_mapping:
  input:
    knee_fs         = expand(f'{af_dir}/af_{{run}}/{af_rna_dir}knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz', run=RUNS),
    custom_params_f = [config['project']['custom_sample_params']] if config['project'].get('custom_sample_params') else []
  output:
    r_utils_f       = f"{code_dir}/utils.R",
    r_map_f         = f"{code_dir}/mapping.R",
    rmd_f           = f"{rmd_dir}/{SHORT_TAG}_mapping.Rmd",
    html_f          = f"{docs_dir}/{SHORT_TAG}_mapping.html"
  params:
    your_name       = config['project']['your_name'],
    affiliation     = config['project']['affiliation'],
    short_tag       = config['project']['short_tag'],
    date_stamp      = config['project']['date_stamp'],
    proj_dir        = config['project']['proj_dir'],
    ambient_method  = config['ambient']['ambient_method'],
    run_var         = RUN_VAR,
    runs_str        = ','.join(RUNS),
    af_rna_dir      = af_rna_dir,
    custom_params_f = config['project'].get('custom_sample_params', '')
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_mapping', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_mapping', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_mapping_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_mapping_{DATE_STAMP}.log'
  conda:
    '../envs/rlibs/rlibs.yaml'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/utils.R {output.r_utils_f}
    cp {scprocess_dir}/scripts/mapping.R {output.r_map_f}

    # define rule and template
    template_f={scprocess_dir}/resources/rmd_templates/mapping.Rmd.template
    rule="mapping"

    # rendering html
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
      render_html(
        rule_name       = '$rule', 
        proj_dir        = '{params.proj_dir}', 
        temp_f          = '$template_f', 
        rmd_f           = '{output.rmd_f}', 
        your_name       = '{params.your_name}', 
        affiliation     = '{params.affiliation}', 
        short_tag       = '{params.short_tag}', 
        date_stamp      = '{params.date_stamp}', 
        threads         =  {threads},
        runs_str        = '{params.runs_str}',
        ambient_method  = '{params.ambient_method}',
        run_var         = '{params.run_var}',
        af_dir          = '{af_dir}',
        af_rna_dir      = '{params.af_rna_dir}',
        custom_sample_params_f = '{params.custom_params_f}'
      )"
    """

if config['multiplexing']['demux_type'] == "hto":
  # rule render_html_multiplexing
  rule render_html_multiplexing:
    input:
      r_utils_f   = f'{code_dir}/utils.R', 
      metadata_f  = config['project']['sample_metadata'],
      hto_knee_fs = expand(f'{af_dir}/af_{{run}}/hto/knee_plot_data_{{run}}_{DATE_STAMP}.csv.gz', run=RUNS),
      sce_hto_fs  = expand(f'{demux_dir}/sce_cells_htos_{{run}}_{FULL_TAG}_{DATE_STAMP}.rds', run=RUNS)
    output:
      r_demux_f   = f"{code_dir}/multiplexing.R",
      rmd_f       = f"{rmd_dir}/{SHORT_TAG}_demultiplexing.Rmd",
      html_f      = f"{docs_dir}/{SHORT_TAG}_demultiplexing.html"
    params:
      your_name       = config['project']['your_name'],
      affiliation     = config['project']['affiliation'],
      short_tag       = config['project']['short_tag'],
      date_stamp      = config['project']['date_stamp'],
      proj_dir        = config['project']['proj_dir'],
      ambient_method  = config['ambient']['ambient_method'],
      run_var         = RUN_VAR,
      batch_var       = BATCH_VAR,
      runs_str        = ','.join(RUNS),
      r_map_f         = f'{code_dir}/mapping.R'
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_multiplexing', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_multiplexing', 'time', attempt)
    benchmark:
      f'{benchmark_dir}/render_htmls/render_html_multiplexing_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/render_htmls/render_html_multiplexing_{DATE_STAMP}.log'
    conda:
      '../envs/rlibs/rlibs.yaml'
    shell: """
      exec &>> {log}

      # copy R code over
      echo "copying relevant R files over"
      cp {scprocess_dir}/scripts/mapping.R {params.r_map_f}
      cp {scprocess_dir}/scripts/multiplexing.R {output.r_demux_f}
    
      # make and render Rmd file
      template_f={scprocess_dir}/resources/rmd_templates/multiplexing.Rmd.template
      rule="multiplexing"

      # rendering html
      Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
        render_html(
          rule_name       = '$rule', 
          proj_dir        = '{params.proj_dir}', 
          temp_f          =  '$template_f', 
          rmd_f           = '{output.rmd_f}', 
          your_name       = '{params.your_name}', 
          affiliation     = '{params.affiliation}', 
          short_tag       = '{params.short_tag}', 
          date_stamp      = '{params.date_stamp}', 
          threads         =  {threads},
          runs_str        = '{params.runs_str}', 
          metadata_f      = '{input.metadata_f}',
          ambient_method  = '{params.ambient_method}', 
          run_var         = '{params.run_var}', 
          batch_var       = '{params.batch_var}',
          af_dir          = '{af_dir}',
          demux_dir       = '{demux_dir}'
        )"
      """

# render_html_ambient
rule render_html_ambient:
  input:
    r_utils_f   = f"{code_dir}/utils.R",
    run_stats_f = f'{amb_dir}/ambient_run_statistics_{FULL_TAG}_{DATE_STAMP}.csv'
  output:
    r_amb_f     = f"{code_dir}/ambient.R",
    rmd_f       = f"{rmd_dir}/{SHORT_TAG}_ambient.Rmd",
    html_f      = f"{docs_dir}/{SHORT_TAG}_ambient.html"
  params:
    your_name         = config['project']['your_name'],
    affiliation       = config['project']['affiliation'],
    short_tag         = config['project']['short_tag'],
    date_stamp        = config['project']['date_stamp'],
    proj_dir          = config['project']['proj_dir'],
    metadata_f        = config['project']['sample_metadata'],
    run_var           = RUN_VAR,
    runs_str          = ','.join(RUNS),
    ambient_method    = config['ambient']['ambient_method'],
    demux_type        = config['multiplexing']['demux_type'],
    af_rna_dir        = af_rna_dir,
    cb_max_prop_kept  = config['ambient']['cb_max_prop_kept']
  threads: 4
  retries: config['resources']['retries']
  conda:
    '../envs/ambientr/ambientr.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_ambient', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_ambient', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_ambient_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_ambient_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/ambient.R {output.r_amb_f}

    # define rule and template
    template_f={scprocess_dir}/resources/rmd_templates/ambient.Rmd.template
    rule="ambient"

    # rendering html
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
      render_html(
        rule_name         = '$rule',
        temp_f            = '$template_f',
        rmd_f             = '{output.rmd_f}',
        your_name         = '{params.your_name}',
        affiliation       = '{params.affiliation}',
        proj_dir          = '{params.proj_dir}',
        short_tag         = '{params.short_tag}',
        date_stamp        = '{params.date_stamp}',
        threads           =  {threads},
        run_stats_f       = '{input.run_stats_f}',
        run_var           = '{params.run_var}',
        runs_str          = '{params.runs_str}',
        ambient_method    = '{params.ambient_method}',
        demux_type        = '{params.demux_type}',
        af_rna_dir        = '{params.af_rna_dir}',
        cb_prop_max_kept  =  {params.cb_max_prop_kept}
      )"
    """

# render_html_qc
rule render_html_qc:
  input:
    r_utils_f       = f"{code_dir}/utils.R",
    metadata_f      = config['project']['sample_metadata'],
    qc_dt_f         = f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    cuts_f          = f'{qc_dir}/qc_thresholds_by_{BATCH_VAR}_{FULL_TAG}_{DATE_STAMP}.csv',
    doublet_real_f  = f'{dbl_dir}/scDblFinder_real_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    doublet_artificial_f = f'{dbl_dir}/scDblFinder_artificial_doublets_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    doublet_summary_f = f'{dbl_dir}/scDblFinder_summary_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz'
  params:
    your_name           = config['project']['your_name'],
    affiliation         = config['project']['affiliation'],
    short_tag           = config['project']['short_tag'],
    date_stamp          = config['project']['date_stamp'],
    proj_dir            = config['project']['proj_dir'],
    min_cells           = config['qc']['qc_min_cells'],
    batch_var           = BATCH_VAR,
    run_var             = RUN_VAR,
    qc_hard_min_counts  = config['qc']['qc_hard_min_counts'],
    qc_hard_min_feats   = config['qc']['qc_hard_min_feats'],
    qc_hard_max_mito    = config['qc']['qc_hard_max_mito'],
    dbl_min_feats       = config['qc']['dbl_min_feats'],
    dbl_dbr_sd_label    = 'scDblFinder default' if config['qc']['dbl_dbr_sd'] is None else config['qc']['dbl_dbr_sd'],
    dbl_clusters_label  = 'scDblFinder default' if config['qc']['dbl_clusters'] is None else str(config['qc']['dbl_clusters']).lower()
  output:
    r_qc_doublet_id_f = f"{code_dir}/qc_doublet_id.R",
    rmd_f           = f"{rmd_dir}/{SHORT_TAG}_qc.Rmd",
    html_f          = f"{docs_dir}/{SHORT_TAG}_qc.html"
  threads: 1
  retries: config['resources']['retries'] 
  conda:
    '../envs/rlibs/rlibs.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_qc', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_qc', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_qc_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_qc_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/qc_doublet_id.R {output.r_qc_doublet_id_f}

    # define rule and template
    template_f={scprocess_dir}/resources/rmd_templates/qc_doublet_id.Rmd.template
    rule="qc"

    # rendering html
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
    render_html(
      rule_name           = '$rule',
      proj_dir            = '{params.proj_dir}', 
      temp_f              = '$template_f',
      rmd_f               = '{output.rmd_f}',
      your_name           = '{params.your_name}', 
      affiliation         = '{params.affiliation}', 
      short_tag           = '{params.short_tag}', 
      date_stamp          = '{params.date_stamp}', 
      threads             =  {threads}, 
      metadata_f          = '{input.metadata_f}',
      qc_dt_f             = '{input.qc_dt_f}',
      cuts_f              = '{input.cuts_f}',
      batch_var           = '{params.batch_var}',
      doublet_real_f      = '{input.doublet_real_f}',
      doublet_artificial_f = '{input.doublet_artificial_f}',
      doublet_summary_f   = '{input.doublet_summary_f}',
      run_var             = '{params.run_var}',
      min_cells           =  {params.min_cells},
      qc_hard_min_counts  =  {params.qc_hard_min_counts},
      qc_hard_min_feats   =  {params.qc_hard_min_feats},
      qc_hard_max_mito    =  {params.qc_hard_max_mito},
      dbl_min_feats       =  {params.dbl_min_feats},
      dbl_dbr_sd_label    = '{params.dbl_dbr_sd_label}',
      dbl_clusters_label  = '{params.dbl_clusters_label}'
      )"
    """

# render_html_hvgs — only when ambient gene calculation is possible
if CAN_CALC_AMBIENT_GENES:
  rule render_html_hvgs:
    input:
      r_utils_f   = f"{code_dir}/utils.R",
      hvgs_f      = f'{hvg_dir}/hvg_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      empty_gs_f  = f'{empty_dir}/edger_empty_genes_all_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      pb_empty_f  = f'{pb_dir}/pb_empties_{FULL_TAG}_{DATE_STAMP}.rds'
    output:
      r_hvgs_f    = f"{code_dir}/hvgs.R",
      rmd_f       = f"{rmd_dir}/{SHORT_TAG}_hvgs.Rmd",
      html_f      = f"{docs_dir}/{SHORT_TAG}_hvgs.html"
    params:
      your_name   = config['project']['your_name'],
      affiliation = config['project']['affiliation'],
      short_tag   = config['project']['short_tag'],
      date_stamp  = config['project']['date_stamp'],
      proj_dir    = config['project']['proj_dir']
    threads: 1
    retries: config['resources']['retries']
    conda:
      '../envs/rlibs/rlibs.yaml'
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_hvgs', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_hvgs', 'time', attempt)
    benchmark:
      f'{benchmark_dir}/render_htmls/render_html_hvgs_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/render_htmls/render_html_hvgs_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}

      # copy R code over
      echo "copying relevant R files over"
      cp {scprocess_dir}/scripts/hvgs.R {output.r_hvgs_f}

      # define rule and template
      template_f={scprocess_dir}/resources/rmd_templates/hvgs.Rmd.template
      rule="hvg"

      # rendering html
      Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
      render_html(
        rule_name   = '$rule',
        temp_f      = '$template_f',
        rmd_f       = '{output.rmd_f}',
        your_name   = '{params.your_name}',
        affiliation = '{params.affiliation}',
        proj_dir    = '{params.proj_dir}',
        short_tag   = '{params.short_tag}',
        date_stamp  = '{params.date_stamp}',
        threads     =  {threads},
        hvgs_f      = '{input.hvgs_f}',
        empty_gs_f  = '{input.empty_gs_f}',
        pb_empty_f  = '{input.pb_empty_f}'
      )"
      """

# render_html_cell_cycle
if CELL_CYCLE_ENABLED:
  rule render_html_cell_cycle:
    input:
      r_utils_f    = f"{code_dir}/utils.R",
      template_f   = f"{scprocess_dir}/resources/rmd_templates/cell_cycle.Rmd.template",
      scores_f     = TRICYCLE_SCORES_F,
      marker_expression_f = TRICYCLE_MARKER_EXPRESSION_F,
      origin_f     = TRICYCLE_ORIGIN_F,
      sensitivity_f = TRICYCLE_ORIGIN_SENSITIVITY_F,
      diagnostics_f = TRICYCLE_DIAGNOSTICS_F,
      ellipse_f       = TRICYCLE_ELLIPSE_F,
      coldata_f    = f'{qc_dir}/coldata_dt_all_cells_{FULL_TAG}_{DATE_STAMP}.csv.gz'
    output:
      r_cell_cycle_f = f"{code_dir}/cell_cycle.R",
      rmd_f          = f"{rmd_dir}/{SHORT_TAG}_cell_cycle.Rmd",
      html_f         = f"{docs_dir}/{SHORT_TAG}_cell_cycle.html"
    params:
      your_name   = config['project']['your_name'],
      affiliation = config['project']['affiliation'],
      short_tag   = config['project']['short_tag'],
      date_stamp  = config['project']['date_stamp'],
      proj_dir    = config['project']['proj_dir'],
      species     = config['cell_cycle']['_species']
    threads: 1
    retries: config['resources']['retries']
    conda:
      '../envs/rlibs/rlibs.yaml'
    resources:
      mem_mb = 4096,
      runtime = 30
    benchmark:
      f'{benchmark_dir}/render_htmls/render_html_cell_cycle_{DATE_STAMP}.benchmark.txt'
    log:
      f'{logs_dir}/render_htmls/render_html_cell_cycle_{DATE_STAMP}.log'
    shell: """
      exec &>> {log}
      cp {scprocess_dir}/scripts/cell_cycle.R {output.r_cell_cycle_f}
      template_f={input.template_f}
      Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
        render_html(
          rule_name='cell_cycle', proj_dir='{params.proj_dir}',
          temp_f='$template_f', rmd_f='{output.rmd_f}',
          your_name='{params.your_name}', affiliation='{params.affiliation}',
          short_tag='{params.short_tag}', date_stamp='{params.date_stamp}',
          threads={threads}, scores_f='{input.scores_f}',
          marker_expression_f='{input.marker_expression_f}',
          origin_f='{input.origin_f}', sensitivity_f='{input.sensitivity_f}',
          diagnostics_f='{input.diagnostics_f}', ellipse_f='{input.ellipse_f}',
          coldata_f='{input.coldata_f}', species='{params.species}')"
      """


# render_html_integration
rule render_html_integration:
  input:
    r_utils_f     = f"{code_dir}/utils.R",
    qc_dt_f       = f'{qc_dir}/qc_all_samples_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    integration_f = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    paga_nodes_f  = f'{int_dir}/paga_nodes_{FULL_TAG}_{DATE_STAMP}.csv',
    paga_edges_f  = f'{int_dir}/paga_edges_{FULL_TAG}_{DATE_STAMP}.csv',
    doublet_real_f = f'{dbl_dir}/scDblFinder_real_all_runs_{FULL_TAG}_{DATE_STAMP}.csv.gz'
  output:
    r_int_f     = f"{code_dir}/integration.R",
    rmd_f       = f"{rmd_dir}/{SHORT_TAG}_integration.Rmd",
    html_f      = f"{docs_dir}/{SHORT_TAG}_integration.html"
  params:
    your_name       = config['project']['your_name'],
    affiliation     = config['project']['affiliation'],
    short_tag       = config['project']['short_tag'],
    date_stamp      = config['project']['date_stamp'],
    proj_dir        = config['project']['proj_dir'],
    int_res_ls_str  = ','.join(map(str, config['integration']['int_res_ls'])),
    int_dbl_cl_prop = config['integration'].get('int_dbl_cl_prop', 0.5),
    int_embedding   = config['integration']['int_embedding'],
    demux_type      = config['multiplexing']['demux_type'],
    batch_var       = BATCH_VAR
  threads: 1
  retries: config['resources']['retries']
  conda:
    '../envs/rlibs/rlibs.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_integration', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_integration', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_integration_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_integration_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/integration.R {output.r_int_f}

    # define rule and template
    template_f={scprocess_dir}/resources/rmd_templates/integration.Rmd.template
    rule="integration"
   
    # rendering html
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
    render_html(
      rule_name       = '$rule',
      temp_f          = '$template_f',
      rmd_f           = '{output.rmd_f}',
      your_name       = '{params.your_name}',
      affiliation     = '{params.affiliation}',
      proj_dir        = '{params.proj_dir}',
      short_tag       = '{params.short_tag}',
      date_stamp      = '{params.date_stamp}',
      qc_dt_f         = '{input.qc_dt_f}',
      doublet_real_f   = '{input.doublet_real_f}',
      threads         =  {threads},
      integration_f   = '{input.integration_f}',
      paga_nodes_f    = '{input.paga_nodes_f}',
      paga_edges_f    = '{input.paga_edges_f}',
      int_res_ls_str  = '{params.int_res_ls_str}',
      int_dbl_cl_prop =  {params.int_dbl_cl_prop},
      int_embedding   = '{params.int_embedding}',
      demux_type      = '{params.demux_type}',
      batch_var       = '{params.batch_var}'
    )"
    """

# render_html_marker_genes
rule render_html_marker_genes:
  input:
    rmd_template_f = str(scprocess_dir / 'resources/rmd_templates/marker_genes.Rmd.template'),
    r_utils_f     = f"{code_dir}/utils.R",
    r_int_f       = f'{code_dir}/integration.R',
    metadata_f    = config['project']['sample_metadata'],
    pb_plot_data_f = MARKER_PLOT_DATA_F,
    mkrs_f        = f'{mkr_dir}/pb_marker_genes_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_{DATE_STAMP}.csv.gz',
    integration_f = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    hvgs_f        = f'{mkr_dir}/pb_hvgs_{FULL_TAG}_{ config['marker_genes']['mkr_sel_res'] }_{DATE_STAMP}.csv.gz',
    empty_gs_f    = f'{empty_dir}/edger_empty_genes_all_{FULL_TAG}_{DATE_STAMP}.csv.gz' if CAN_CALC_AMBIENT_GENES else [],
    **get_conditional_fgsea_files(GENOME_REF, config['marker_genes']['mkr_do_gsea'])
  output:
    r_mkr_f       = f"{code_dir}/marker_genes.R",
    r_fgsea_f     = f"{code_dir}/fgsea.R",
    rmd_f         = f'{rmd_dir}/{SHORT_TAG}_marker_genes_{ config['marker_genes']['mkr_sel_res'] }.Rmd',
    html_f        = f'{docs_dir}/{SHORT_TAG}_marker_genes_{ config['marker_genes']['mkr_sel_res'] }.html'
  threads: 8
  retries: config['resources']['retries']
  params:
    your_name         = config['project']['your_name'],
    affiliation       = config['project']['affiliation'],
    short_tag         = config['project']['short_tag'],
    date_stamp        = config['project']['date_stamp'],
    proj_dir          = config['project']['proj_dir'],
    genome_ref        = GENOME_REF,
    meta_vars         = ','.join(config['project']['metadata_vars']),
    af_gtf_dt_f       = config['mapping_af']['gene_info_f'],
    custom_mkr_names  = config['marker_genes']['custom_mkr_names'],
    custom_mkr_paths  = config['marker_genes']['custom_mkr_paths'],
    mkr_sel_res       = config['marker_genes']['mkr_sel_res'],
    mkr_not_ok_re     = config['marker_genes']['mkr_not_ok_re'],
    mkr_min_cpm_mkr   = config['marker_genes']['mkr_min_cpm_mkr'],
    mkr_min_cells     = config['marker_genes']['mkr_min_cells'],
    mkr_do_gsea       = config['marker_genes']['mkr_do_gsea'], 
    mkr_gsea_var      = config['marker_genes']['mkr_gsea_var'],
    mkr_gsea_cut      = config['marker_genes']['mkr_gsea_cut'],
    ambient_f         = f'{empty_dir}/edger_empty_genes_all_{FULL_TAG}_{DATE_STAMP}.csv.gz' if CAN_CALC_AMBIENT_GENES else '',
    fgsea_args = lambda wildcards, input: " ".join(
      [
        f"fgsea_go_bp_f = '{input.get('fgsea_go_bp_f', '')}',",
        f"fgsea_go_cc_f = '{input.get('fgsea_go_cc_f', '')}',",
        f"fgsea_go_mf_f = '{input.get('fgsea_go_mf_f', '')}',"
      ]
    ).strip()
  conda: '../envs/rlibs/rlibs.yaml'
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_marker_genes', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_marker_genes', 'time', attempt)
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_marker_genes_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_marker_genes_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/marker_genes.R {output.r_mkr_f}
    cp {scprocess_dir}/scripts/fgsea.R {output.r_fgsea_f}

    # define rule and template
    template_f={input.rmd_template_f}
    rule="markers"

    # rendering html
    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
    render_html(
      rule_name         = '$rule',
      temp_f            = '$template_f',
      rmd_f             = '{output.rmd_f}',
      your_name         = '{params.your_name}',
      affiliation       = '{params.affiliation}',
      proj_dir          = '{params.proj_dir}',
      short_tag         = '{params.short_tag}',
      date_stamp        = '{params.date_stamp}',
      threads           =  {threads},
      metadata_f        = '{input.metadata_f}',
      meta_vars_ls      = '{params.meta_vars}',
      gtf_dt_f          = '{params.af_gtf_dt_f}',
      ambient_f         = '{params.ambient_f}',
      integration_f     = '{input.integration_f}',
      pb_plot_data_f    = '{input.pb_plot_data_f}',
      hvgs_f            = '{input.hvgs_f}',
      mkrs_f            = '{input.mkrs_f}',
      custom_mkr_names  = '{params.custom_mkr_names}',
      custom_mkr_paths  = '{params.custom_mkr_paths}',
      mkr_sel_res       =  {params.mkr_sel_res},
      mkr_not_ok_re     = '{params.mkr_not_ok_re}',
      mkr_min_cpm_mkr   =  {params.mkr_min_cpm_mkr},
      mkr_min_cells     =  {params.mkr_min_cells},
      mkr_gsea_var      = '{params.mkr_gsea_var}',
      mkr_gsea_cut      =  {params.mkr_gsea_cut},
      {params.fgsea_args}
      ref_txome         = '{params.genome_ref}',
      do_gsea           = '{params.mkr_do_gsea}'
    )"
    """

rule render_html_label_celltypes:
  input:
    r_utils_f   = f"{code_dir}/utils.R",
    r_int_f     = f'{code_dir}/integration.R',
    int_f       = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
    guess_f_ls  = expand(f'{lbl_dir}/labels_{{labeller}}_model_{{model}}_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      zip,
        labeller  = [ entry['labeller'] for entry in LABELLER_PARAMS],
        model     = [ entry['model']    for entry in LABELLER_PARAMS]
      )
  output:
    r_lbl_f     = f'{code_dir}/label_celltypes.R',
    rmd_f       = f'{rmd_dir}/{SHORT_TAG}_label_celltypes.Rmd',
    html_f      = f'{docs_dir}/{SHORT_TAG}_label_celltypes.html'
  params:
    your_name       = config['project']['your_name'],
    affiliation     = config['project']['affiliation'],
    short_tag       = config['project']['short_tag'],
    date_stamp      = config['project']['date_stamp'],
    proj_dir        = config['project']['proj_dir'],
    labeller_ls     = [ entry['labeller']     for entry in LABELLER_PARAMS],
    model_ls        = [ entry['model']        for entry in LABELLER_PARAMS],
    hi_res_cl_ls    = [ entry['hi_res_cl']    for entry in LABELLER_PARAMS],
    min_cl_prop_ls  = [ entry['min_cl_prop']  for entry in LABELLER_PARAMS],
    label_specs_f_ls        = ' '.join(entry.get('label_specs_f') or '' for entry in LABELLER_PARAMS),
    coarse_label_specs_f_ls = ' '.join(entry.get('coarse_label_specs_f') or '' for entry in LABELLER_PARAMS)
  threads: 1
  retries: config['resources']['retries']
  resources:
    mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_label_celltypes', 'memory', attempt),
    runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_label_celltypes', 'time', attempt)
  conda:
    '../envs/rlibs/rlibs.yaml'
  benchmark:
    f'{benchmark_dir}/render_htmls/render_html_label_celltypes_{DATE_STAMP}.benchmark.txt'
  log:
    f'{logs_dir}/render_htmls/render_html_label_celltypes_{DATE_STAMP}.log'
  shell: """
    exec &>> {log}

    # copy R code over
    echo "copying relevant R files over"
    cp {scprocess_dir}/scripts/label_celltypes.R {output.r_lbl_f}

    template_f={scprocess_dir}/resources/rmd_templates/label_celltypes.Rmd.template
    rule="label_celltypes"

    Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \
    render_html(
      rule_name       = '$rule',
      temp_f          = '$template_f',
      rmd_f           = '{output.rmd_f}',
      your_name       = '{params.your_name}',
      affiliation     = '{params.affiliation}',
      proj_dir        = '{params.proj_dir}',
      short_tag       = '{params.short_tag}',
      date_stamp      = '{params.date_stamp}',
      threads         =  {threads},
      int_f           = '{input.int_f}',
      guess_f_ls      = '{input.guess_f_ls}',
      labeller_ls     = '{params.labeller_ls}',
      model_ls        = '{params.model_ls}',
      hi_res_cl_ls    = '{params.hi_res_cl_ls}',
      min_cl_prop_ls  = '{params.min_cl_prop_ls}',
      label_specs_f_ls        = '{params.label_specs_f_ls}',
      coarse_label_specs_f_ls = '{params.coarse_label_specs_f_ls}'
    )"
    """

if TRAIN_XGB_PARAMS is not None:
  rule render_html_train_xgboost:
    input:
      model_card_f = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_model_card.json',
      template_f = str(scprocess_dir / 'resources/rmd_templates/train_xgboost.Rmd.template'),
      label_specs_f = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_label_specs.csv',
      coarse_label_specs_f = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_coarse_label_specs.csv',
      r_mkr_f       = f"{code_dir}/marker_genes.R",
      r_utils_f     = f"{code_dir}/utils.R",
      preds_f              = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_predictions.csv.gz',
      imp_f                = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_gene_importance.csv',
      label_imp_f          = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_gene_importance_by_label.csv',
      pb_f                 = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_pseudobulk.h5ad',
      label_counts_f       = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_label_counts.csv',
      fulldata_preds_f     = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_fulldata_predictions.csv.gz',
      depth_evaluation_f   = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_depth_evaluation.csv.gz'
    output:
      r_train_f     = f"{code_dir}/train_xgboost.R",
      rmd_f         = f"{rmd_dir}/{SHORT_TAG}_train_{TRAIN_XGB_PARAMS['xgboost_tag']}.Rmd",
      html_f        = f"{docs_dir}/{SHORT_TAG}_train_{TRAIN_XGB_PARAMS['xgboost_tag']}.html"
    params:
      your_name              = config['project'].get('your_name', ''),
      affiliation            = config['project'].get('affiliation', ''),
      short_tag              = SHORT_TAG,
      ref_tag                = TRAIN_XGB_PARAMS['xgboost_tag'],
      proj_dir               = PROJ_DIR,
      output_dir             = xgb_dir,
      predictions_f          = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_predictions.csv.gz',
      importance_f           = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_gene_importance.csv',
      pseudobulk_f           = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_pseudobulk.h5ad',
      label_counts_f         = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_label_counts.csv',
      fulldata_predictions_f = f'{xgb_dir}/{TRAIN_XGB_PARAMS["xgboost_tag"]}_fulldata_predictions.csv.gz',
      integration_f          = f'{int_dir}/integrated_dt_{FULL_TAG}_{DATE_STAMP}.csv.gz',
      batch_var              = BATCH_VAR,
      min_cells              = TRAIN_XGB_PARAMS['min_cells_expressed'],
      test_group_var         = TRAIN_XGB_PARAMS.get('test_group_var') or '',
      test_groups            = ','.join(TRAIN_XGB_PARAMS.get('test_groups', [])),
      validation_group_var   = TRAIN_XGB_PARAMS['validation_group_var'],
      train_cells_per_label      = TRAIN_XGB_PARAMS['train_cells_per_label'],
      validation_cells_per_label = TRAIN_XGB_PARAMS['validation_cells_per_label'],
      min_cells_per_label        = TRAIN_XGB_PARAMS['min_cells_per_label'],
    threads: 1
    retries: config['resources']['retries']
    resources:
      mem_mb  = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_train_xgboost', 'memory', attempt),
      runtime = lambda wildcards, attempt, input: get_resources(RESOURCE_PARAMS, rules, input, 'render_html_train_xgboost', 'time', attempt)
    log: f'{logs_dir}/train_xgboost/render_html_train_xgboost_{DATE_STAMP}.log'
    benchmark: f'{benchmark_dir}/train_xgboost/render_html_train_xgboost_{DATE_STAMP}.benchmark.txt'
    conda:
      '../envs/rlibs/rlibs.yaml'
    shell: """
      exec &>> {log}
      # copy R scripts to code directory
      cp {scprocess_dir}/scripts/train_xgboost.R {output.r_train_f}

      # define template
      template_f={scprocess_dir}/resources/rmd_templates/train_xgboost.Rmd.template
      rule="train_xgboost"

      # render html
      Rscript --vanilla -e "source('{scprocess_dir}/scripts/render_htmls.R'); \\
        render_html(
          rule_name              = '$rule',
          proj_dir               = '{params.proj_dir}',
          temp_f                 = '$template_f',
          rmd_f                  = '{output.rmd_f}',
          your_name              = '{params.your_name}',
          affiliation            = '{params.affiliation}',
          short_tag              = '{params.short_tag}',
          ref_tag                = '{params.ref_tag}',
          predictions_f          = '{params.predictions_f}',
          importance_f           = '{params.importance_f}',
          importance_by_label_f  = '{input.label_imp_f}',
          model_card_f           = '{input.model_card_f}',
          pseudobulk_f           = '{params.pseudobulk_f}',
          label_counts_f         = '{params.label_counts_f}',
          fulldata_predictions_f = '{params.fulldata_predictions_f}',
          depth_evaluation_f     = '{input.depth_evaluation_f}',
          integration_f          = '{params.integration_f}',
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
