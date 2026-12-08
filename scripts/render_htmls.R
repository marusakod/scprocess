
suppressPackageStartupMessages({
    library('stringr')
    library('assertthat')
    library('workflowr')
    library('glue')
    library('stringi')
    library('data.table')
})

# function that replaces placeholder strings in template Rmds and renders html reports
render_html <- function(rule_name, proj_dir, temp_f, rmd_f, ...) {
  setwd(proj_dir)

  # get list with all values that need to be replaced in the template
  temp_ls = get_sub_ls(rule_name, proj_dir, ...)

  # make Rmd file
  message('Creating Rmd file from template ', temp_f)
  make_rmd_from_temp(rule_name, temp_f, temp_ls, rmd_f)

  # convert to html
  message('Rendering html')
  workflowr::wflow_build(
    files = rmd_f,
    view = FALSE,
    verbose = TRUE,
    delete_cache = TRUE
    )
}

make_rmd_from_temp <- function(rule_name, temp_f, temp_ls, rmd_f) {
  rmd_exists = file.exists(rmd_f)
  template_is_newer = rmd_exists && file.info(temp_f)$mtime > file.info(rmd_f)$mtime

  if (!rmd_exists | rule_name == 'index' | template_is_newer) {
    # read remplate file
    temp_str = readLines(temp_f, warn = FALSE)

    # convert into one long string
    temp_str = paste(temp_str, collapse = "\n")

    # substitute placeholders
    rmd_str = glue(temp_str, .envir = as.environment(temp_ls), .open = "${", .close = "}")

    # write to rmd file
    writeLines(rmd_str, rmd_f)
  }
}

get_sub_ls <- function(rule = c('mapping', 'multiplexing', 'ambient', 'qc', 'hvg', 'cell_cycle', 'integration',
  'markers', 'label_celltypes', 'zoom', 'index', 'train_xgboost', 'join'), proj_dir, ...) {
  # get arguments
  sel_rule = match.arg(rule)
  add_args = list(...)
  add_args_names = names(add_args)

  # check if all extra args for a specific rule are present
  if (sel_rule == 'ambient') {
    req_names = c('your_name','affiliation', 'short_tag', 'run_stats_f',
      'threads','run_var', 'ambient_method', 'demux_type', 'af_rna_dir',
      'date_stamp', 'runs_str', 'cb_prop_max_kept')

    assert_that(all(req_names %in% add_args_names))
    
    if (add_args[['ambient_method']] != "none") {
      plot_removed_title = "## How many reads were removed as ambient?{.tabset}"
      plot_removed_txt = "Plots show what proportion of reads were removed from all barcodes called as cells."
      spl_umis_pl_txt = paste0("The plots show the relationship between the number of UMIs and the percentage of spliced reads, ", 
        "separated by sample, both before and after ambient RNA removal. Ambient RNA is typically characterized by a high proportion of spliced reads, ", 
        "making the spliced percentage a useful metric for evaluating the effectiveness of an ambient RNA removal method. ", 
        "By examining changes in spliced percentages, we can assess how well the method performed in reducing ambient RNA contamination.")
    } else{
      spl_umis_pl_txt = paste0(
        "The plot shows the relationship between the number of UMIs and the percentage of spliced reads, separated by sample. ",
        "It can help diagnose potential ambient RNA contamination, as ambient RNA is typically characterized by a high proportion of spliced reads.")
      plot_removed_title = ""
      plot_removed_txt = ""
    }

    if (add_args[['ambient_method']] == "cellbender") {
      tbl_removed_title = "## Samples excluded by ambient removal step"
      tbl_removed_txt = paste0("CellBender includes all barcodes in the analysis up to the `total_droplets` threshold", 
        " covering both cell-containing droplets and empty droplets.", " If CellBender calls the majority of these included droplets as cells,", 
        " it may indicate an underlying issue. This typically occurs in low-quality samples where cell-containing barcodes and empty droplets cannot", 
        " be clearly distinguished in the barcode rank plot. The table below shows the proportion of included droplets that were classified as cells by CellBender.",
        " Samples where this proportion exceeded ", add_args[['cb_prop_max_kept']]*100,  "% were excluded from further analysis.")
    } else{
      tbl_removed_title = ""
      tbl_removed_txt = ""
    }

    params_ls = c(
      add_args[setdiff(req_names, 'cb_prop_max_kept')],
      list(spl_umis_pl_txt    = spl_umis_pl_txt, 
           plot_removed_title = plot_removed_title, 
           plot_removed_txt   = plot_removed_txt, 
           tbl_removed_title  = tbl_removed_title, 
           tbl_removed_txt    = tbl_removed_txt))

  } else if (sel_rule == 'mapping') {
    req_names = c('your_name', 'affiliation', 'short_tag', 
      'date_stamp', 'runs_str','ambient_method','run_var',
      'af_dir')

    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args
    if (!'custom_sample_params_f' %in% names(params_ls)) params_ls$custom_sample_params_f = ''

  } else if (sel_rule == 'multiplexing') {
    req_names = c('your_name', 'affiliation', 'short_tag', 
      'date_stamp', 'runs_str','ambient_method','metadata_f',
      'run_var', 'batch_var', 'af_dir', 'demux_dir')

    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args

  } else if (sel_rule == 'qc') {
    req_names = c('your_name', 'affiliation', 'short_tag',
      'date_stamp', 'threads', 'metadata_f', 'qc_dt_f', 'cuts_f', 'batch_var',
      'doublet_real_f', 'doublet_artificial_f', 'doublet_summary_f', 'run_var',
      'min_cells', 'qc_hard_min_counts', 'qc_hard_min_feats', 'qc_hard_max_mito',
      'dbl_min_feats', 'dbl_dbr_sd_label', 'dbl_clusters_label')
    setdiff(req_names, add_args_names)
    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args

  } else if (sel_rule == 'hvg') {
    req_names = c('your_name', 'affiliation', 'short_tag', 
      'date_stamp', 'threads', 'hvgs_f', 'empty_gs_f', 'pb_empty_f')
    
    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args

  } else if (sel_rule == 'cell_cycle') {
    req_names = c('your_name', 'affiliation', 'short_tag', 'date_stamp', 'threads',
      'scores_f', 'marker_expression_f', 'origin_f', 'sensitivity_f',
      'diagnostics_f', 'ellipse_f', 'coldata_f', 'species')

    assert_that(all(req_names %in% add_args_names))

    origin_is_manual = fread(add_args[['origin_f']])[['origin_method']][1] == 'manual'

    shared_intro_txt = paste0(
      "Non-cycling cells typically form one dense cluster in the projection, while actively cycling cells are spread more thinly around the rest of the \"loop\". ",
      "Left unweighted, that dense cluster can dominate a simple average and pull the origin estimate towards it rather than the loop's true centre.")

    if (origin_is_manual) {
      origin_method_txt = paste0(shared_intro_txt,
        "")
      origin_panels_txt = paste0(
        "The left panel shows all QC-passed cells as a density heatmap, the black cross marking the manually chosen origin, ",
        "and a grey path connecting the density-weighted origin estimates that would have resulted at each percentile in `cyc_density_percentile_grid`. ",
        "The right panel shows downsampled cells, chosen so that density is roughly equal across the embedding, with the same manually chosen origin marked.")
    } else {
      origin_method_txt = paste0(shared_intro_txt, " To avoid this, dense regions are down-weighted in inverse proportion to their density before averaging cell positions, with `cyc_density_percentile` setting the density threshold below which cells receive full, equal weight.")
      origin_panels_txt = paste0(
        "The left panel shows all QC-passed cells as a density heatmap, the black cross marking the chosen origin, ",
        "and a grey path connecting the origin estimates obtained at each percentile in `cyc_density_percentile_grid`, showing how sensitive that choice is to this setting. ",
        "The right panel shows downsampled cells, chosen so that density is roughly equal across the embedding, with the same chosen origin marked.")
    }

    params_ls = c(add_args[req_names], list(origin_method_txt = origin_method_txt, origin_panels_txt = origin_panels_txt))

  } else if (sel_rule == 'integration') {
    req_names = c('your_name', 'affiliation', 'short_tag', 
      'date_stamp', 'threads', 'qc_dt_f', 'doublet_real_f', 'integration_f',
      'paga_nodes_f', 'paga_edges_f', 'int_embedding', 'int_res_ls_str',
      'int_dbl_cl_prop', 'demux_type', 'batch_var')

    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args[req_names]

  } else if (sel_rule == 'markers') {
    req_names = c('your_name', 'affiliation', 'short_tag', 
      'date_stamp', 'threads', 'metadata_f','meta_vars_ls',
      'gtf_dt_f', 'integration_f', 'pb_plot_data_f', 'mkrs_f', 'hvgs_f', 'ambient_f',
      'fgsea_go_bp_f', 'fgsea_go_cc_f', 'fgsea_go_mf_f',
      'mkr_sel_res', 'custom_mkr_names', 'custom_mkr_paths',
      'mkr_not_ok_re', 'mkr_min_cpm_mkr', 'mkr_min_cells', 'mkr_gsea_var', 'mkr_gsea_cut', 
      'ref_txome', 'do_gsea')

    assert_that(all(req_names %in% add_args_names))

    metadata_vars = add_args[['meta_vars_ls']] %>% 
    str_split(pattern = ",") %>% unlist()
    if (!all(metadata_vars == "")){
      meta_bars_title = "## Cluster splits by metadata variables"
      meta_bars_txt   = paste0("For each cluster the proportion of cells coming from samples associated with", 
       " specific values of ", paste(metadata_vars, collapse = ', ') %>% stri_replace_last_fixed(",", " and"), ' is shown.')
      meta_umap_title = "## Metadata variables over UMAP{.tabset}"
      meta_umap_txt   = paste0("The plot shows a binned UMAP with facets corresponding to specific values of ", 
       (if (length(metadata_vars) == 1) print(metadata_vars) else print("different metadata variables")),
       " which allows the evaluation of whether cells sharing certain annotations are particularly abundant in some clusters.")
   }else{
      meta_bars_title = ""
      meta_bars_txt   = ""
      meta_umap_title = ""
      meta_umap_txt   = ""
   }
    do_gsea = as.logical(add_args[['do_gsea']])
    if((add_args[['ref_txome']] %in% c('human_2024', 'human_2020', 'mouse_2024', 'mouse_2020')) & do_gsea){
      fgsea_title = "## GSEA characterisation of clusters{.tabset}"
      fgsea_txt   = paste0("Gene Set Enrichment Analysis (GSEA) was performed on marker genes for each cluster, using log fold change as the ranking variable.", 
      " The top 10 pathways, grouped into five categories and selected based on a significance threshold of 0.05, are displayed for each cluster.")
    }else{
      fgsea_title = ""
      fgsea_txt   = ""
    }
  
    params_ls = c(
      add_args[req_names],
      list(meta_bars_title = meta_bars_title, 
           meta_bars_txt   = meta_bars_txt, 
           meta_umap_title = meta_umap_title, 
           meta_umap_txt   = meta_umap_txt, 
           fgsea_title     = fgsea_title,
           fgsea_txt       = fgsea_txt))

  } else if (sel_rule == 'label_celltypes') {
    req_names = c('your_name', 'affiliation', 'short_tag', 'date_stamp', 'threads',
      'int_f', 'guess_f_ls', 'labeller_ls', 'model_ls', 'hi_res_cl_ls', 'min_cl_prop_ls',
      'label_specs_f_ls', 'coarse_label_specs_f_ls')

    assert_that(all(req_names %in% add_args_names))

    params_ls = add_args
    # params_ls = c(params_ls, train_data_str = train_data_str)

  } else if (sel_rule == 'zoom') {
    req_names = c('your_name', 'affiliation', 'short_tag', 'date_stamp',
      'threads', 'zoom_dir', 'zoom_name', 'metadata_f', 'meta_vars_ls',
      'gtf_dt_f', 'qc_f', 'zoom_lbls_f', 'zoom_label_files',
      'zoom_label_labellers', 'zoom_label_models', 'zoom_label_hi_res_cls',
      'zoom_label_specs_fs', 'zoom_coarse_label_specs_fs',
      'zoom_original_lbls_f', 'zoom_lbls_col', 'zoom_sel_labels',
      'zoom_qc_min_counts', 'zoom_qc_max_counts', 'zoom_qc_min_feats', 'zoom_qc_max_feats',
      'zoom_qc_min_mito', 'zoom_qc_max_mito',
      'zoom_qc_min_splice', 'zoom_qc_max_splice',
      'cell_hvgs_f', 'int_f', 'paga_nodes_f', 'paga_edges_f',
      'pb_plot_data_f', 'pb_hvgs_f', 'mkrs_f', 'empty_gs_f', 'pb_empty_f',
      'fgsea_go_bp_f','fgsea_go_cc_f', 'fgsea_go_mf_f', 'int_res_ls',
      'custom_mkr_names', 'custom_mkr_paths', 'mkr_not_ok_re', 'mkr_min_cpm_mkr', 'mkr_sel_res',
      'mkr_min_cells', 'mkr_gsea_var', 'mkr_gsea_cut', 'ref_txome', 'batch_var', 'do_gsea')

    assert_that(all(req_names %in% add_args_names))

    metadata_vars = add_args[['meta_vars_ls']] %>% 
    str_split(pattern = ",") %>% unlist()
    if (!all(metadata_vars == "")){
      meta_bars_title = "### Cluster splits by metadata variables"
      meta_bars_txt   = paste0("For each cluster (resolution: ", add_args[['mkr_sel_res']], ")", " the proportion of cells coming from samples associated with", 
       " specific values of ", paste(metadata_vars, collapse = ', ') %>% stri_replace_last_fixed(",", " and"), ' is shown.')
      meta_umap_title = "### Metadata variables over UMAP{.tabset}"
      meta_umap_txt   = paste0("The plot shows a binned UMAP with facets corresponding to specific values of ", 
       (if (length(metadata_vars) == 1) print(metadata_vars) else print("different metadata variables")),
       " which allows the evaluation of whether cells sharing certain annotations are particularly abundant in some clusters.")
   }else{
      meta_bars_title = ""
      meta_bars_txt   = ""
      meta_umap_title = ""
      meta_umap_txt   = ""
   }
    
    do_gsea = as.logical(add_args[['do_gsea']])
    if((add_args[['ref_txome']] %in% c('human_2024', 'human_2020', 'mouse_2024', 'mouse_2020')) & do_gsea){
      fgsea_title = "### GSEA characterisation of clusters{.tabset}"
      fgsea_txt   = paste0("Gene Set Enrichment Analysis (GSEA) was performed on marker genes for each cluster, using log fold change as the ranking variable.",
      " The top 10 pathways, grouped into five categories and selected based on a significance threshold of 0.05, are displayed for each cluster.")
    }else{
      fgsea_title = ""
      fgsea_txt   = ""
    }

    do_label_celltypes = nzchar(add_args[['zoom_label_files']])
    if (do_label_celltypes) {
      zoom_label_section_title = "## Cell type labelling{.tabset}"
      zoom_label_section_txt   = paste0("Project-level raw cell-type predictions were aggregated at the level of",
        " high-resolution zoom clusters. The tabs below show how well cell-type predictions align with zoom clusters.")
    } else {
      zoom_label_section_title = ""
      zoom_label_section_txt   = ""
    }

    .parse_zoom_thr = function(x) { x = trimws(x); if (x == "" || x == "None") NA_real_ else as.numeric(x) }
    zoom_qc_values = c(
      add_args[['zoom_qc_min_counts']], add_args[['zoom_qc_max_counts']],
      add_args[['zoom_qc_min_feats']],  add_args[['zoom_qc_max_feats']],
      add_args[['zoom_qc_min_mito']],   add_args[['zoom_qc_max_mito']],
      add_args[['zoom_qc_min_splice']], add_args[['zoom_qc_max_splice']])
    has_zoom_qc = any(!is.na(sapply(zoom_qc_values, .parse_zoom_thr)))
    zoom_qc_note_txt = if (has_zoom_qc) {
      "Additional QC thresholds were applied to the zoom subset before HVG detection and integration."
    } else {
      "No additional zoom-specific QC thresholds were applied."
    }

    params_ls = c(
      add_args[req_names],
      list(meta_bars_title = meta_bars_title,
           meta_bars_txt   = meta_bars_txt,
           meta_umap_title = meta_umap_title,
           meta_umap_txt   = meta_umap_txt,
           fgsea_title     = fgsea_title,
           fgsea_txt       = fgsea_txt,
           zoom_qc_note_txt = zoom_qc_note_txt,
           do_label_celltypes = do_label_celltypes,
           zoom_label_section_title = zoom_label_section_title,
           zoom_label_section_txt   = zoom_label_section_txt))

  } else if (sel_rule == 'join') {
    req_names = c('your_name', 'affiliation', 'join_name', 'join_tag',
      'join_int_dir', 'join_mkr_dir', 'ref_txome', 'mkr_sel_res',
      'int_res_ls', 'date_stamp', 'metadata_vars',
      'custom_mkr_names', 'custom_mkr_paths',
      'label_f_ls', 'labeller_ls', 'model_ls', 'hi_res_cl_ls', 'min_cl_prop_ls',
      'label_specs_f_ls', 'coarse_label_specs_f_ls',
      'mkr_min_cpm_mkr', 'mkr_min_cells', 'mkr_gsea_cut', 'mkr_adjust_project_id',
      'integration_f', 'paga_nodes_f', 'paga_edges_f', 'qc_f', 'sample_meta_f', 'mkrs_f', 'pb_hvgs_f',
      'pb_plot_data_f',
      'fgsea_go_bp_f', 'fgsea_go_cc_f', 'fgsea_go_mf_f')

    assert_that(all(req_names %in% add_args_names))

    mkr_adjust_txt = if (as.logical(add_args[['mkr_adjust_project_id']])) {
      "`project_id` was included in the model to account for project-level technical differences."
    } else {
      ""
    }

    do_gsea = all(nzchar(c(add_args[['fgsea_go_bp_f']], add_args[['fgsea_go_cc_f']], add_args[['fgsea_go_mf_f']])))
    if (do_gsea) {
      fgsea_title = "## GSEA characterisation of clusters{.tabset}"
      fgsea_txt   = paste0("Gene Set Enrichment Analysis (GSEA) was performed on marker genes for each cluster, using log fold change as the ranking variable.",
        " The top 10 pathways, grouped into five categories and selected based on a significance threshold of 0.05, are displayed for each cluster.")
    } else {
      fgsea_title = ""
      fgsea_txt   = ""
    }

    do_labels = nzchar(add_args[['label_f_ls']])
    if (do_labels) {
      label_section_title = "## Cell type labelling{.tabset}"
      label_section_txt   = paste0("Raw cell-type predictions were aggregated",
        " at the level of high-resolution clusters via majority voting. The tabs below show how well",
        " cell-type predictions align with clusters as well as with individual source projects.")
    } else {
      label_section_title = ""
      label_section_txt   = ""
    }

    cfg_metadata_vars = add_args[['metadata_vars']] %>%
      str_split(pattern = " ") %>% unlist() %>% trimws()
    cfg_metadata_vars = cfg_metadata_vars[cfg_metadata_vars != ""]
    meta_dt_names     = names(fread(add_args[['sample_meta_f']], nrows = 0))
    metadata_vars     = intersect(cfg_metadata_vars, meta_dt_names)
    composition_vars  = unique(c('project_id', metadata_vars))

    composition_vars_desc = c('project identity', metadata_vars) %>%
      paste(collapse = ', ') %>% stri_replace_last_fixed(",", " and")
    comp_bars_txt = paste0("For each cluster the proportion of cells coming from samples associated with",
      " specific values of ", composition_vars_desc, " is shown.")
    comp_umap_txt = paste0("The plot shows a binned UMAP with facets corresponding to specific values of ",
      composition_vars_desc,
      ", which allows the evaluation of whether cells sharing certain annotations are particularly abundant in some clusters.")

    params_ls = c(
      as.list(add_args[setdiff(req_names, 'metadata_vars')]),
      list(metadata_vars    = paste(metadata_vars, collapse = " "),
           composition_vars = paste(composition_vars, collapse = " "),
           comp_bars_txt    = comp_bars_txt,
           comp_umap_txt    = comp_umap_txt,
           mkr_adjust_txt   = mkr_adjust_txt,
           fgsea_title      = fgsea_title,
           fgsea_txt        = fgsea_txt,
           label_section_title = label_section_title,
           label_section_txt   = label_section_txt))

  } else if (sel_rule == 'index') {
    req_names = c('your_name', 'affiliation', 'short_tag', 'docs_dir', 'full_tag', 'date_stamp', 'mkr_sel_res', 'config_f', 'show_arv_uuids')
    assert_that(all(req_names %in% add_args_names))

    # get list of all htmls
    short_tag = add_args[['short_tag']]
    docs_dir  = add_args[['docs_dir']]
    htmls     = list.files(docs_dir, pattern = '.*.html$')
    
    # set defaults
    mapping_link         = ""
    demultiplexing_link  = ""
    ambient_link         = ""
    qc_link              = ""
    hvgs_link            = ""
    cell_cycle_link      = ""
    integration_link     = ""
    marker_genes_link    = ""
    label_celltypes_link = ""
    zoom_title           = ""
    zoom_links           = ""
    train_title          = ""
    train_links          = ""
    config_files_section = ""

    # get placeholder replacements for all htmls
    if(paste0(short_tag, '_mapping.html') %in% htmls){
      mapping_link = sprintf("- Mapping ([link](%s_mapping.html))", short_tag)
    }

    if(paste0(short_tag, '_demultiplexing.html') %in% htmls){
      demultiplexing_link = sprintf("- Demultiplexing ([link](%s_demultiplexing.html))", short_tag)
    }

    if(paste0(short_tag, '_ambient.html') %in% htmls){
      ambient_link = sprintf("- Ambient RNA removal ([link](%s_ambient.html))", short_tag)
    }
    
    if(paste0(short_tag, '_qc.html') %in% htmls){
      qc_link = sprintf("- Doublet identification and QC ([link](%s_qc.html))", short_tag)
    }

    if(paste0(short_tag, '_hvgs.html') %in% htmls){
      hvgs_link = sprintf("- Highly variable genes ([link](%s_hvgs.html))", short_tag)
    }

    if(paste0(short_tag, '_cell_cycle.html') %in% htmls){
      cell_cycle_link = sprintf("- Cell cycle ([link](%s_cell_cycle.html))", short_tag)
    }

    if(paste0(short_tag, '_integration.html') %in% htmls){
      integration_link = sprintf("- Integration ([link](%s_integration.html))", short_tag)
    }

    if(paste0(short_tag, '_marker_genes_',  add_args[['mkr_sel_res']], '.html') %in% htmls){
      marker_genes_link = sprintf("- Marker genes ([link](%s_marker_genes_%s.html))", short_tag, add_args[['mkr_sel_res']])
    }

    if(paste0(short_tag, '_label_celltypes.html') %in% htmls){
      label_celltypes_link = sprintf("- Celltype labelling ([link](%s_label_celltypes.html))", short_tag)
    }
    
    train_pattern = paste0('^', short_tag, '_(?:zoom_(.+)_)?train_(.+)\\.html$')
    train_mat     = str_match(htmls, train_pattern)
    train_htmls   = htmls[!is.na(train_mat[, 1])]
    if (length(train_htmls)) {
      train_mat   = train_mat[!is.na(train_mat[, 1]), , drop = FALSE]
      train_names = ifelse(is.na(train_mat[, 2]), train_mat[, 3],
        paste0(train_mat[, 2], ' zoom: ', train_mat[, 3]))
      train_links = paste(sprintf("- %s ([link](%s))", train_names, train_htmls), collapse = "\n")
      train_title = "## Classifier training"
    }

    zoom_htmls = setdiff(htmls[grepl(paste0(short_tag, '_zoom.*.html'), htmls)], train_htmls)
    if (length(zoom_htmls)) {
      # extract zoom params
      pattern     = ".*?_zoom_(.+_\\d+(?:\\.\\d+)?)\\.html$"
      params_mat  = str_match(zoom_htmls, pattern)

      # Only the complete match indicates whether parsing succeeded. Optional
      # capture groups are NA for valid integer resolutions such as "1".
      if (any(is.na(params_mat[, 1]))) {
        stop("Error: Zoom html files must be named in the format '{short_tag}_zoom_{zoomname}_{resolution}.html'")
      }
      
      zoom_names  = params_mat[, 2]
      zoom_links = paste(
        sprintf("- %s ([link](%s))", zoom_names, zoom_htmls),
        collapse = "\n"
      )
      zoom_title = "## Subclustering"
     }

    # Process config files: build a bullet list and corresponding details blocks
    config_items = c()
    config_details = ""

    # Add main config file
    if (file.exists(add_args[['config_f']])) {
      cfg_f = add_args[['config_f']]
      cfg_name = basename(cfg_f)
      config_items = c(config_items, cfg_name)
      config_content = readLines(cfg_f, warn = FALSE)
      config_content = paste(config_content, collapse = "\n")
      
      # Mask arv_uuids if show_arv_uuids is FALSE
      if (!add_args[['show_arv_uuids']]) {
        config_content = gsub('ar[a-z]{3}-[a-z0-9]{5}-[a-z0-9]{15}', 'not shown', config_content, ignore.case = FALSE)
      }
      
      config_details = paste0(config_details,
        "\n<details closed>\n<summary>▸ *", cfg_name, "* (click to expand)</summary>\n\n",
        "```yaml\n", config_content, "\n```\n\n",
        "</details>\n")
    }

    # Add custom_sample_params if it exists
    if ('custom_sample_params_f' %in% names(add_args) && file.exists(add_args[['custom_sample_params_f']])) {
      custom_f = add_args[['custom_sample_params_f']]
      custom_name     = basename(custom_f)
      config_items    = c(config_items, custom_name)
      custom_content  = readLines(custom_f, warn = FALSE)
      custom_content  = paste(custom_content, collapse = "\n")
      config_details = paste0(config_details,
        "\n<details closed>\n<summary>▸ *", custom_name, "* (click to expand)</summary>\n\n",
        "```yaml\n", custom_content, "\n```\n\n",
        "</details>\n")
    }

    # Add zoom specification files if they exist
    if ('zoom_specs' %in% names(add_args) && nchar(add_args[['zoom_specs']]) > 0) {
      raw_zoom_files = strsplit(add_args[['zoom_specs']], ',')[[1]]
      zoom_files = trimws(raw_zoom_files)
      for (zoom_f in zoom_files) {
        # remove surrounding quotes if any
        zoom_f = gsub('^"|"$|^\'\'|\'\'$','', zoom_f)
        found = FALSE
        candidates = c(
          zoom_f,
          file.path(proj_dir, zoom_f),
          tryCatch(normalizePath(zoom_f, mustWork = FALSE), error = function(e) zoom_f),
          tryCatch(normalizePath(file.path(proj_dir, zoom_f), mustWork = FALSE), error = function(e) file.path(proj_dir, zoom_f))
        )
        for (cand in unique(candidates)) {
          if (file.exists(cand)) {
            zoom_path = cand
            zoom_name = basename(zoom_path)
            config_items = c(config_items, zoom_name)
            zoom_content = readLines(zoom_path, warn = FALSE)
            zoom_content = paste(zoom_content, collapse = "\n")
            config_details = paste0(config_details,
              "\n<details closed>\n<summary>▸ *", zoom_name, "* (click to expand)</summary>\n\n",
              "```yaml\n", zoom_content, "\n```\n\n",
              "</details>\n")
            found = TRUE
            break
          }
        }
        if (!found) {
          message(sprintf("Warning: zoom spec not found: %s (checked %d candidates)", zoom_f, length(candidates)))
        }
      }
    }

    # Build bullet list (plain text, not bold) if any items exist
    config_files_section = ""
    if (length(config_items) > 0) {
      config_files_section = config_details
    }

    params_ls = c(
      add_args[setdiff(req_names, c('mkr_sel_res', 'docs_dir', 'config_f'))],
      list(
        mapping_link        = mapping_link, 
        demultiplexing_link = demultiplexing_link, 
        ambient_link        = ambient_link,
        qc_link             = qc_link, 
        hvgs_link           = hvgs_link, 
        cell_cycle_link     = cell_cycle_link,
        integration_link    = integration_link, 
        marker_genes_link   = marker_genes_link,
        label_celltypes_link= label_celltypes_link,
        zoom_title          = zoom_title, 
        zoom_links          = zoom_links,
        train_title         = train_title,
        train_links         = train_links,
        config_files_section = config_files_section
      ))

  } else if (sel_rule == 'train_xgboost') {
    req_names = c('your_name', 'affiliation', 'short_tag', 'ref_tag',
      'predictions_f', 'importance_f', 'importance_by_label_f', 'pseudobulk_f', 'model_card_f', 'label_counts_f',
      'fulldata_predictions_f', 'depth_evaluation_f', 'integration_f', 'batch_var', 'min_cells', 'n_cores',
      'test_group_var', 'test_groups', 'validation_group_var',
      'train_cells_per_label', 'validation_cells_per_label', 'min_cells_per_label')
    assert_that(all(req_names %in% add_args_names))

    params_ls = as.list(add_args[req_names])

    # describe the actual train/validation/test split for this classifier
    has_test = nzchar(params_ls$test_group_var)
    params_ls$split_names_txt = if (has_test) "training, validation and test sets" else "training and validation sets"
    params_ls$validation_set_txt = sprintf(
      "Validation cells, held out based on the `%s` variable, influence training (e.g. by determining early stopping during boosting).",
      params_ls$validation_group_var)
    params_ls$test_set_txt = if (has_test) sprintf(
      "Test cells, held out based on the `%s` variable (%s), are only used for diagnostic plots and evaluation.",
      params_ls$test_group_var, gsub(',', ', ', params_ls$test_groups)
    ) else "No test cells were held out (`test_group_var`/`test_groups` were not set), so this report has no independent test-set evaluation."
    params_ls$metrics_test_txt = if (has_test) paste(
      "Test results are the most reliable.",
      "Precision and recall that are high for training cells but clearly lower for test cells",
      "indicate that the classifier has fitted features specific to its training groups. "
    ) else ""
    params_ls$test_bullet_txt = if (has_test) paste0(
      "* **Test:** cells from groups held aside from both model fitting and the decision ",
      "about when to stop training.\n"
    ) else ""
    params_ls$remaining_cells_txt = if (has_test) "; these are not independent test cells" else ""
    params_ls$eval_summary_test_txt = if (has_test) paste(
      "Accuracy and macro F1 close to 1 for test cells indicate that the classifier generalises",
      "to groups it has not seen; a large gap between train and test suggests that it relies on",
      "features specific to its training groups. "
    ) else ""
    params_ls$overall_lines_txt = if (has_test) ", with separate lines for test and remaining cells" else ""
  }

  return(params_ls)
}
