# Changelog

## Unreleased — planned 0.7.0

### Features

- In the Shiny app's Explore prevalence tab the "Update plot" button is at the
  top of the sidebar, shown for the dotplot, which is the plot that uses it.
  Buttons made by shinyWidgets (`actionBttn`, `downloadBttn`) use the app's
  purple instead of the package's default blue.

- The composition dotplot in the Shiny app's Explore prevalence tab has a
  "y-axis scale" choice under the advanced plotting options: log percent (the
  previous view and the default), natural percent, or CLR abundance. A new
  switch makes the y-axes shared across panels instead of variable. The
  "Order by mean proportion" switch follows the chosen scale. Default plots
  are unchanged.

- The Shiny app accepts colours for the combined variables made by
  `shiny.metadata_combns`. Add a `metadata_palettes` entry named after the
  combined column (`[tissue, treatment]` gives `tissue.treatment` and
  `treatment.tissue`), with `colours` and `values` as for other variables and
  levels written as the two values joined by a space. Without an entry, the
  colours still come from `nice_cols`.

- The classifier training report has an introduction, describes what each plot
  shows and how to read it, names the config parameters that change each
  result, and ends with the R session information, as the other reports do. The
  numbers of the depth evaluation in its text come from the training constants.
  Results are unchanged.

- Integration saves PAGA for every resolution in `int_res_ls`, for projects,
  zooms and joins, next to the integration table: `paga_nodes_*.csv` (one row
  per cluster: size and PAGA layout position) and `paga_edges_*.csv` (one row
  per connected pair of clusters: connectivity, and whether the pair is in the
  PAGA spanning tree). The integration, zoom and join reports show the PAGA
  graph for each resolution. `int_use_paga` still only decides whether PAGA
  initialises the UMAP, and UMAPs are unchanged. Integration reruns once for
  existing outputs, with everything downstream.

- Shiny apps show the PAGA graph at `mkr_sel_res` with the "PAGA view" switch
  in the Explore clusters tab, omitting connectivities below 0.05 as in the
  reports. `build_shiny_data` and `build_zoom_shiny_data` read the PAGA tables;
  an app whose data predate them is configured without the switch.

- Joined zoom reports show the labels of every `label_celltypes` entry of the
  parent join, with the join's settings, with a tab for each labeller and
  model. The join's cell-level predictions are re-aggregated over the zoom's
  clusters; no classifier is run, so the join must be labelled first.

- `ambient.cb_version` accepts `v0.4.0` and now defaults to it (previously
  `v0.3.2`), pulling `docker://us.gcr.io/broad-dsde-methods/cellbender:v0.4.0`
  (unlike earlier releases, which are tagged without the `v` prefix, e.g.
  `cellbender:0.3.2`).
  CellBender 0.4.0 targets Python 3.10-3.12 instead of the 0.3.2 image's
  Python 3.7, pulling a current PyTorch/CUDA build at image-build time instead
  of one pinned to CUDA capabilities up to `sm_86` — this is what fixes
  `remove-background` failing on newer GPUs (e.g. Blackwell, `sm_120`) with
  `AssertionError: Fewer than 4 cells passed to encoder minibatch`. CellBender's
  own release notes describe 0.4.0 as matching 0.3.2's/0.3.0's outputs, so
  `cb_posterior_batch_size` applies to `v0.4.0` as it does to `v0.3.2`, and
  downstream parsing is unchanged. Existing configs pinning `cb_version`
  explicitly are unaffected; this is a default change, not a removal.

### Fixes

- The classifier report of a join or zoom failed to render, because its rule did
  not pass the split and sampling settings that the report text now describes
  (`test_group_var`, `test_groups`, `validation_group_var`,
  `train_cells_per_label`, `validation_cells_per_label` and
  `min_cells_per_label`). Both rules pass them, as the project rule does. A test
  checks that every rule rendering this report passes every argument it needs.
  Results are unchanged.

- The depth evaluation of classifier training read the class list from a
  `class` column, but training writes it as `label` since the label
  specification change, so the evaluation failed on newly trained models. It
  reads `label`, like prediction.

- The zoom and join reports source `label_celltypes.R` from the `code/` folder
  that their render rule copies it to, instead of from the scprocess
  installation, so the report records the code it used.

- The Shiny header places the sidebar toggle before the app title and lets
  the title use the navbar width, wrapping on smaller displays instead of
  truncating it in the fixed-width logo area.

- Explore genes sizes the paired UMAP canvas from the browser width instead
  of reserving a fixed 680-pixel height, reducing unused vertical space.

- The Shiny Explore genes tab aligns the gene-expression and cluster UMAPs on
  one canvas with equal panel widths, reserving separate space for legends.
  Narrow views stack the maps while keeping both panels square.

- Optional command-line values (PAGA resolution, precomputed PCA, tricycle
  scores and cell-cycle files) are always passed as `--flag=value`, where an
  empty value means not set. Existing outputs rerun once, with everything
  downstream: integration for joins and zooms, and for projects with
  `int_use_paga: false`; integration and clean H5ADs for projects with
  cell-cycle scoring.

- Label aggregation in projects, zooms and joins reads each `label_celltypes`
  entry's `label_specs_f` directly; grouped labels are added only when that
  table has a `coarse_label` column. The internal `label_map_f` setting is
  removed. Join aggregation no longer fails for classifiers without a
  specification table. Aggregation reruns once for existing outputs, and
  after any edit to a label specification table, including colour-only edits.

### Breaking changes and migration

- Conda environments and their pins are made with pixi. Each environment has
  its own folder, `envs/<name>/`, holding `<name>.yaml`, `pixi.toml`,
  `pixi.lock` and a linux-64 pin file, and rules use `envs/<name>/<name>.yaml`
  (the driver environments are in `envs/scprocess/`). Snakemake builds from
  the pins, so every rule environment is rebuilt on the next run or
  `scprocess setup --create-envs`. The `rlibs` environment still installs
  scDblFinder 1.27.13 (commit `56a93ff`) with its post-deploy script.

- Classifier training reads only `cell_id` and `label` from `annots_f`; any
  other column is an error. Variables used to split or balance cells
  (`validation_group_var`, `test_group_var`, `validation_balancing_groups`,
  `sampling_balancing_groups`) come from the sample metadata (the joint sample
  metadata for joins), plus `sample_id` and `project_id`, and so are always
  sample-level. The default `validation_group_var` is the batch variable of the integration
  (`sample_id` or `pool_id`), as before.

  Internally the training metadata and predictions keep the H5AD key in the
  batch variable's own column, not in a separate `batch` column, so a sample
  metadata column called `batch` is an ordinary variable. The `train` and
  `depth` commands take `--batch_var`, and the pseudobulk file and report use
  the same column.
  Remove extra columns from `annots_f` and move any cell-level grouping
  variable into the sample metadata. The `prepare` rules take the sample
  metadata as a new input.

- `scprocess setup` no longer checks SHA-256 checksums of the support archive,
  the built-in classifier archive or their files; it downloads the Zenodo links
  and checks that the archive holds exactly the listed files. The manifests
  `resources/scprocess_data.json` and `resources/xgboost/*.json` list file
  names instead of name-to-hash maps and have no `archive_sha256`. Installed
  classifier manifests of custom models also list names only, and an installed
  model is no longer re-verified when it is loaded. The weights checksum
  (`model_sha256`) remains the identity used to decide whether joins may reuse
  predictions.

- Scripts are no longer listed under `input:` in the rules; shell commands
  call them as `{scprocess_dir}/scripts/NAME`. Editing a script, or updating
  scprocess, therefore does not rerun existing outputs by itself;
  Snakemake reruns on changed input files and changed `params` only. When a
  code change affects results, it is recorded in this changelog and existing
  outputs are rerun with `--forcerun`. Templates, reference tables and other
  data files remain inputs.

- The Arvados host is set in the setup config instead of being built as
  `api.INSTANCE.roche.com`: add `arv_host` (for example `api.arkau.roche.com`)
  to the `arvados` section of `scprocess_setup.yaml`, next to `arv_instance`.
  Both are now required when the section is present, and the section is
  required for `arv_uuids`. `project.arv_instance` is ignored: the project
  schema still accepts it, so existing configs validate, but it is no longer
  required or checked, `scprocess newproj -c` no longer writes it, and it will
  be removed later. The mapping rules still read it as a param, so that the
  mapping of existing projects is not rerun; the host is passed to them
  whenever the setup config has an `arvados` section. HTO pool UUIDs
  (`multiplexing.arv_uuids`) now follow the same cluster check as project
  UUIDs, instead of having to start with `arkau-`. A missing setup file no
  longer fails with an unbound variable.
- Zoom and joined-zoom configs no longer accept `label_celltypes`: remove the
  key. Every zoom report shows all `label_celltypes` entries of its project (or
  join), with their settings; a project or join without entries gives zooms
  without labels. Each entry's `hi_res_cl` (default `RNA_snn_res.2`) must be
  one of the zoom's `int_res_ls` resolutions, so add it there, or change
  `hi_res_cl` in the project or join config. A zoom can no longer set
  `hi_res_cl`, `min_cl_prop` or label specification tables for itself, and a
  zoom of a join needs the join labelled first.
- In joins and joined zooms, `integration.int_batch_var` can only be
  `[sample_id]` (the default) or `[sample_id, project_id]`; the schema rejects
  other values, including a plain string such as `sample_id`. `int_theta` is a
  single value or a list with one value per batch variable, in the same order
  (`[sample_id, project_id]` takes `[theta_sample, theta_project]`).
- `shiny.app_tag` is removed from project and join configs, and the schemas
  reject it. It only named the app's folder and files, so it is now fixed: the
  project's `short_tag`, the join's `join.name`, and `JOIN_join_zoom_ZOOM` for a
  joined zoom. Project zoom apps are unchanged (`public/shiny_zoom_ZOOM`).
  Delete the key from existing configs. An app built under a custom tag is
  rebuilt under the new name the next time `-r shiny` runs; the old
  `public/shiny_*` folder and its data files are left in place. Joins that
  share one `proj_dir` need distinct `join.name` values.
- `--create-envs` moves from `scprocess run` to `scprocess setup --create-envs`.
  It creates every rule environment once, without a project config or
  reference data; with `-n` it now only lists them.
- `scprocess run --zoom NAME` selects one zoom for `-r zoom`, `-r shiny` and
  `-r train_xgboost`, as `scprocess join` does. With any other rule it is an
  error, and unknown zoom names fail before Snakemake starts. `--zoom all`
  equals omitting it; `-r train_xgboost --zoom all` is removed, so train one
  zoom classifier at a time.
- Classifiers train only on request (`-r train_xgboost`, plus `--zoom NAME`
  for a zoom), never as part of `all`, `-r zoom` or the default join target.
  Each classifier has its own report, `SHORT_TAG_train_XGBOOST_TAG.html`
  (zooms: `SHORT_TAG_zoom_NAME_train_XGBOOST_TAG.html`), and zoom and join
  reports no longer contain classifier sections. Existing
  `*_train_xgboost.html` reports are left in place.
- `label_celltypes.py` subcommands `celltypist_one_batch` and
  `xgboost_one_batch` are replaced by `celltypist_batches` and
  `xgboost_batches`.
- `XGBOOST_TAG_pseudobulk.h5ad` has a new layout. The classifier report cannot
  read files from earlier trainings; `-r train_xgboost` regenerates them.
- Profile templates leave classifier-training GPU requests commented out,
  because `train_xgboost.use_gpu` defaults to `false`; uncomment them for GPU
  training. Copied profiles under `$SCPROCESS_DATA_DIR/profiles/` are not
  changed: check that their GPU entries match your `int_use_gpu` and `use_gpu`
  settings.
- The zoom classifier fitting rule is renamed `zoom_train_xgboost_train`, to
  match `train_xgboost_train` and `join_train_xgboost_train`. Rename the
  resource keys `gb_zoom_train_xgboost`/`mins_zoom_train_xgboost` to
  `gb_zoom_train_xgboost_train`/`mins_zoom_train_xgboost_train`, and any
  `zoom_train_xgboost:` entry in copied profiles.
- Unused environment files `celltypist.yaml`, `chem_detection.yaml`,
  `train_xgboost.yaml` and `xgboost_r.yaml` are removed.
- Resource defaults no longer live in the schemas. Resource models are in
  `resources/snakemake/resource_models_2026-07-07.yaml` (replacing the CSV)
  and floors, or the fixed request of a rule without a model, in
  `resources/snakemake/resource_floors.yaml`. A `gb_` or `mins_` value in the
  config `resources:` section is always used as written; before, a value equal
  to the schema default was discarded, so the model or floor was used instead
  (for example `mins_run_integration: 30` gave 10 minutes). Configs that set
  `gb_save_alevin_flex_to_h5` or `mins_save_alevin_flex_to_h5` now fail
  validation: no rule uses them, since Flex mapping runs `save_alevin_to_h5`.
- `run_qc_one_run` is split into `run_doublet_id_one_run` (loads the counts,
  runs scDblFinder) and `filter_qc_one_run` (applies the QC thresholds). Rename
  the resource keys `gb_run_qc_one_run` and `mins_run_qc_one_run` to
  `gb_run_doublet_id_one_run` and `mins_run_doublet_id_one_run`; the new
  `gb_filter_qc_one_run` and `mins_filter_qc_one_run` default to 2 GB and 5
  minutes. A new kept file per run, `qc/coldata_dt_with_doublets_RUN_*.csv.gz`,
  holds every cell with its QC measures and doublet calls. Existing QC results
  rerun once; `tmp_qc_dt_*` and `tmp_coldata_dt_*` and the merged files are
  unchanged.
- HTO mapping builds one index per pool, `mapping/hto_ref/POOL/`, instead of
  the project-wide `hto.fa`, `t2g_hto.tsv` and `hto_index`. `build_hto_index`
  runs once per pool; the HTO mapping, counts and demultiplexing rerun.
- `integration.int_pca_method` option `scanpy` is renamed `in_memory`: it
  loads the full matrix into memory and computes PCA via scanpy (CPU) or
  RAPIDS singlecell (GPU, if `int_use_gpu` is set), unlike the `bpcells`
  option, which was already named for its own implementation rather than
  what it does. Update any config using `int_pca_method: scanpy`.

### Changes affecting results

- The built-in `human_cns` classifier is `human_cns-v1.1`, replacing `human_cns-v1`
  without keeping it installable. It has the same 32 labels, uses 3,239 genes
  (v1: 2,386) and is trained with depth augmentation, so cells with few UMIs
  are classified more accurately; labels of the same cells can differ. Run
  `scprocess setup` to install it. Setup downloads the support data,
  reference indices, rRNA gene tables, tutorial inputs and this model from
  Zenodo record 10.5281/zenodo.24788834.

- HTO mapping always uses forward orientation. It took the orientation of the
  RNA reads, which is reverse for 5' kits, and then lost most feature reads
  (a 5' TotalSeqC test pool gave 87% doublets and 5.6% singlets); 3' kits are
  unchanged. The index uses k=11 (was 7) on the full R2 read and holds only the
  HTOs the pool uses (plus any ADTs), so unused hashtags no longer enter
  `HTODemux`. In the 5' test pool, whole-library mapping then gave 77%
  singlets and 19% doublets. `gb_run_mapping_hto` falls from 12 to 8 GB.
  Of eight test pools, six peaked at 2.4-4.2 GB and two at 20-24 GB; those two
  fail at 8 GB (and at 12 and 18 GB if you set `retries: 3`; they would pass
  on the fourth attempt at 27 GB). The default is `retries: 0`, so set
  `gb_run_mapping_hto` to about 25 GB for such pools.

- XGBoost training caps rise to `max_genes: 5000` (from 3000),
  `pass1_nrounds: 1000` (from 300) and `pass2_nrounds: 2000` (from 500).
  Fits that stopped early are unchanged; fits that reached a cap can select
  more genes and train longer, taking up to several times as long. Set the
  old values to reproduce earlier models.
- `cluster_majority_vote_min_purity` default drops to `0.5` (from `0.9`). When
  `cluster_majority_vote_resolution` is set, clusters now need only a
  plurality rather than a strong majority of agreeing training labels before
  cells are relabelled to the cluster's most frequent call; set `0.9` to
  reproduce the old behaviour.
- Zoom classifier training now runs full-data prediction and evaluation, as
  projects and joins already did, writing
  `XGBOOST_TAG_fulldata_predictions.csv.gz` and per-split evaluation tables.
  Zoom coarse evaluation now uses full-data predictions rather than validation
  cells only. Fitted models are unchanged.
- Resource requests for chemistries other than 3v3 and 3v4 (3v2, 5v1, 5v2,
  5v3, multiome) now use the 3v3 model (chemistry group `other`); Flex uses a
  provisional `flex` group with twice the 3v3 intercept and slope, so its
  fitted memory and time requests double. Before, `get_barcode_qc_metrics`,
  `make_one_pb_cells`, `make_one_pb_empty` and `run_doublet_id_one_run` used the 8 GB
  or 10 minute schema default for these chemistries; requests fall for small
  inputs and rise for large ones. 3v3 and 3v4 requests from the fitted models
  are unchanged.
- Rules whose resource-CSV row held only a floor (2 GB, 10 minutes) now request
  their schema default, which that row used to override: for example
  `mins_run_integration` 10 → 30, `mins_run_mapping_hto` 10 → 180 and
  `gb_run_decontx` 2 → 8. 33 rule parameters change, most upwards, a few
  downwards (`mins_convert_h5ad_to_sce` 10 → 5).
- Report only: classifier top-gene plots scale each pseudobulk by its total
  counts across all genes, rather than edgeR TMM over the stored genes.
- Report only: labelling reports use the model's label order and colours,
  which were ignored whenever more than one classifier was installed (see
  Fixes).
- Shiny data builds write the sample pseudobulk metadata in the same order as
  the pseudobulk matrix columns. Earlier builds wrote the matrix columns in
  sorted ID order but the metadata in cell order, and the app attaches values to
  metadata by position, so the sample-level dots of **Explore genes** showed each
  sample's expression under another sample. Cluster-level dots were unaffected.
  Rebuild the app data, or reorder the `shiny_sample_meta` file by the column
  order of `shiny_sample_pb_count`, to correct existing apps. Counts and
  pseudobulk values are unchanged.

### Features

- Zoom reports show the labels of every `label_celltypes` entry of the project,
  with the project's settings, including for zooms selected by `clusters` or
  `custom` labels. A zoom selected by `celltypist` or `scprocess` labels lists
  the entry that defined it first. The predictions are re-aggregated over the
  zoom's own high-resolution clusters, and no classifier is rerun. The report
  shows the labels in their own Cell type labelling section, after the
  clustering diagnostics, with a tab for each labeller and model when there
  are several.
- The aggregated labels file of a zoom is now written for each labeller and
  model, as `aggregated_labels_FULL_TAG_ZOOM_LABELLER_MODEL_DATE.csv.gz`, and
  always from the project's predictions for the cells in the zoom. Zooms
  selected by `celltypist` or `scprocess` labels rerun this step, since the
  file name changed.
- Changing a QC threshold (`qc_min_mito`, `qc_max_splice`, ...) now reruns only
  the thresholds file, the per-run filtering and the merge: on 4 tonsil pools
  (about 200,000 cells) 2 minutes and 20-second jobs, instead of the full QC
  with scDblFinder (10 minutes, 17-24 GB per run). Doublet identification
  reruns only when its own settings (`dbl_*`, `exclude_mito`) or inputs change.
  Because the cell table is saved as CSV (15 significant digits), a cell
  lying exactly on a threshold can fall on the other side compared with the
  earlier in-memory filtering: 3 of 197,720 cells at `qc_max_splice: 0.97`
  and `qc_min_splice: 0.75` in the test.
- Optional `multiplexing: hto_id_regex` marks which rows of the HTO feature
  reference are HTOs by their `hto_id`; the other rows are ADTs. HTOs and ADTs
  are mapped together on one index per pool (the pool's HTOs plus all ADTs) and
  split after quantification: HTO rows keep going to demultiplexing, ADT counts
  are saved to `af_adt_counts_mat.h5` (new rule `save_alevin_adt_to_h5`, keys
  `gb_`/`mins_save_alevin_adt_to_h5`) and are not yet used downstream. Without
  the regex every row is an HTO, as before. The index build reports features
  that share an 11-mer.
- Resource models and floors are validated when loaded, and a test checks that
  every `get_resources()` call has a model or floor. The
  `train_xgboost_prepare` rules (project, zoom, join) now use `get_resources()`,
  so their memory rises on retries like other rules. New config keys
  `gb_zoom_train_xgboost_prepare` and `mins_zoom_train_xgboost_prepare`
  (previously zooms used the project keys `gb_train_xgboost_prepare` and
  `mins_train_xgboost_prepare`).
- Optional depth augmentation for XGBoost training (`downsample_copies`,
  `downsample_min_umis`, `downsample_max_umis`; projects, joins and project
  zooms). Each training and validation cell gets thinned copies at random
  depths between the two bounds, to improve accuracy on shallow cells. Off by
  default (`downsample_copies: 0`), which gives the same models as before.
- Every classifier report shows accuracy at lower sequencing depth: up to 200
  unused cells per label with more than 2,000 UMIs are thinned to 250–2,000
  UMIs and classified again (`XGBOOST_TAG_depth_evaluation.csv.gz`), with
  overall and per-label accuracy and a 500-UMI confusion matrix.
- Per-label gene importance (`XGBOOST_TAG_gene_importance_by_label.csv`) and a
  "Top genes by label" report section; top-gene strips show the running
  cumulative gain.
- Labelling and classifier evaluation predict whole batches in chunks of up
  to 150,000 cells, loading the model once per job (Siletti atlas: 22 jobs
  instead of 598). Rule names and resource keys are unchanged; the
  `mins_run_celltypist` and `mins_run_scprocess_labeller` defaults rise from 8
  to 30 minutes, and these rules no longer use the resource-model CSV.
  Predictions are unchanged.
- XGBoost prediction is about ten times faster, with identical predictions.
- The classifier report pseudobulk keeps only the plotted genes (2.7 MB
  instead of 451 MB for the Siletti model).
- Labelling reports and zoom label diagnostics show **Labels** and **Grouped
  labels** tabs, and cluster UMAPs are numbered.
- The project index lists classifier training reports.
- The Shiny **Explore genes** dotplot has a **Minimum cells per dot** setting under
  the advanced plotting options (default 10, as before). It replaces the fixed
  10-cell cut-off that applied to cluster dots, and now also applies to sample
  dots, so a sample with fewer cells than the setting is hidden.

### Fixes

- `shiny.metadata_palettes.VARIABLE.values` is now accepted for numeric metadata
  columns, such as a week count or a plate number. The configuration check
  compared the values, which are text, with the numbers in the sample metadata
  (8.0, 3000431), so any `values` list for such a column was rejected as
  missing levels. Numeric levels are now compared as the app shows them (8.0 is
  `8`, 10.5 is `10.5`), which also gives colours in the intended order.
- The cluster UMAP in the label_celltypes report no longer has a legend: its clusters are numbered on the plot, and a legend of dozens of entries
  squeezed the UMAP. The label UMAP keeps its legend. `plot_umap_labels()` takes a new `show_legend` argument (default `TRUE`).
- The doublet environment installs scDblFinder 1.27.13 (upstream commit
  `56a93ff`) in place of 1.27.12. It removes a slowdown from scrapper's delayed
  matrix output in log normalisation; doublet scores are not expected to change.
  Environments built with 1.27.12 are rebuilt on the next `scprocess setup
  --create-envs` or run.
- `resources.gb_build_zoom_shiny_data`/`mins_build_zoom_shiny_data` are now
  valid config keys for both `scprocess run` and `scprocess join`. The
  data/configure rule split left only the pre-split names
  (`gb_build_zoom_shiny_app`/`mins_build_zoom_shiny_app`) in the schema, so
  the current rule name couldn't be set directly; both names are accepted.
- Shiny gene and cluster UMAP panels stay square. Cluster legends adapt their
  font size and column count to the label count, wrapped names and display size,
  and are recalculated when the plot is resized.
- Shiny cluster legends take only the width their columns need. A one-column
  legend no longer reserves the width of two, which left blank space to its
  right.
- Labelling reports ignored the model's label specifications whenever more
  than one classifier was installed (since 0.4.0), and the grouped totals
  table repeated the fine labels.
- Classifier reports failed for labels containing `/`, such as
  `Ependymal / ciliated`.
- The project index failed when a zoom classifier report existed.
- Project zooms without `hvg.hvg_exclude_from_file` failed at
  `zoom_get_highly_variable_genes` (since v0.2.2).
- Adding or rerunning one zoom made every other zoom's HVG matrix out of
  date, rerunning their HVGs, integration and markers. Results are unchanged.
- Driver logs recorded the version of the git repository in the current
  directory instead of scprocess's. They now record the scprocess checkout's
  `git describe` output and full commit SHA; older logs written from
  git-tracked project directories may show the project's version.
- Profile templates now list every GPU-capable rule; previously the SHPC
  template made no GPU request for zoom classifier training, and
  `slurm_default` covered only some rules.
- Categorical report colours repeat `nice_cols` instead of switching to a
  default hue palette.
- The Shiny data build makes sample pseudobulks by adding each sample's
  sample-by-cluster pseudobulks, instead of reading every count a second time.
  The saved sample pseudobulks are unchanged (same values, column names and order).
  The saving is the second pass over the H5AD files, which was about a third of
  the build time for a 3.3-million-cell atlas.

## 0.6.0 — Unreleased development candidate

- Rename `train_xgboost.validation_variable_combinations` to
  `validation_balancing_groups` and `sampling_variable_combinations` to
  `sampling_balancing_groups`, across project, zoom and join configs. Naming
  only; behaviour is unchanged. No old-input alias is provided.

- Update the shared Python rule environment from Python 3.10 to 3.12,
  including its ABI pin. Setup checksum verification uses hashlib.file_digest;
  Snakemake creates a new environment from the updated specification.

- Replace `cell_cycle.cyc_target_prop` with required `cyc_density_percentile`
  (0–100). The selected cell-density percentile sets the full-weight threshold;
  denser cells are weighted inversely by density. The diagnostic grid is now
  `cyc_density_percentile_grid`, default `[0, 0.1, 0.3, 1, 3, 10, 100]`.
  This changes origin selection: old proportions cannot simply be renamed or
  multiplied by 100. Saved origin/sensitivity tables and reports use percentile
  metadata; regenerate aggregation and affected downstream results after choosing
  a percentile. Per-run projections can be reused. No old-input alias is provided.

- Remove the retired hippocampus classifier download and its separate installer.
- Require canonical `label` input columns and the optional `label_specs_f` /
  `coarse_label_specs_f` tables; remove the old training `label_map_f` interface.
  Coarse evaluation remains separate from model fitting.
- Resolve `label_celltypes.label_specs_f`/`coarse_label_specs_f` the same way as
  `marker_genes.mkr_custom_genesets`: default to the classifier's file under
  `$SCPROCESS_DATA_DIR` when omitted, with an explicit value always taking
  priority. Both `celltypist` and `scprocess` (XGBoost) classifiers now
  validate the final file against the model's real class list, even when
  the user overrides it. Join configs can now set these two keys, previously
  rejected by the schema.
- Rename the `class` column to `label` in every `{model}_allowed_cls.csv` file
  (written for both XGBoost and CellTypist classifiers). Matches the `label`
  column used everywhere else (`label_specs_f`, training annotations).
  Existing installed `{model}_allowed_cls.csv` files still have the old
  `class` header; re-run `scprocess setup` (CellTypist) or retrain (XGBoost)
  to regenerate them. No old-input alias is provided.
- Remove deprecated `user.profile`, `shiny.var_names` and former tricycle/
  join-zoom resource names. Use the current schema names.
- Require saved doublet diagnostics and adaptive/manual integration threshold
  metadata when rendering reports; remove support for older incomplete outputs.
  Recovery guidance for future agent sessions is recorded in AGENTS.md.
- Download support data, reference annotations/indices and tutorial inputs from
  pinned Zenodo records. Verify support/model archives and members before installing.
- Reuse source-project XGBoost calls in joins only when the model checksum
  matches; retain identity fields and reject mixed-weight prediction files.
- Ship the reviewed 32-label/2,386-gene human_cns-v1 replacement, including its
  fine/coarse specifications and evaluation summaries; fitted weights are unchanged.
- Separate support-data updates from Cell Ranger whitelist extraction. Preserve
  other registered custom classifiers when refreshing the installed model list.

## 0.5.0 — Unreleased development candidate

- Add `marker_genes.mkr_dispersion_use_clusters` (default `true`) to projects,
  joins and zooms. Setting it to `false` omits cluster effects only during
  dispersion estimation; filtering, normalization and marker contrasts remain
  unchanged. Fit checkpoints distinguish the two settings.
- Use edgeR.bp as the single marker backend for projects, joins and their zooms.
  Persist BPCells pseudobulks, preparation tables and compact report expression
  data as separate workflow outputs. Existing marker CSV names are retained;
  project/zoom pseudobulk RDS outputs are replaced by `.bpcells` directories.
- Project markers adopt the join calculation: shared TMM offsets, dispersion
  estimation with a cluster design, and streamed one-versus-rest Treat tests.
  Marker statistics may change; this is not a storage-only migration.
- Rank variable pseudobulk genes by TMM-logCPM variance, as joins already do,
  instead of the former project DESeq2 transformation. Reports use this ranking.
- Preserve project doublet exclusions and zoom membership, and aggregate pooled
  libraries by biological sample rather than treating the pool as a sample.
- Replace the obsolete combined marker resource prediction with explicit defaults
  for the split stages; retain fitting memory/time override names.

## 0.4.3 — Unreleased development candidate

- Consolidate doublet-cluster thresholding, streaming diagnostic merging and
  join-report plotting into their existing implementation modules. Keep data
  dependencies and the scientific calculations unchanged.
- Improve processing helper names, function ordering, comments and layout;
  remove unused examples/commented code and place classifier setup helpers
  before CLI dispatch. Setup/download behavior is unchanged.
- Use equivalent base-R normalization calls in PCA, avoiding an undeclared
  magrittr pipe dependency, and distinguish project/join HDF5 helpers.
- Simplify cell-cycle aggregation and its numerical helpers. Move report
  preparation and plotting out of the Rmd into cell_cycle.R; preserve the
  existing report narrative, projections, origin estimates and diagnostic draws.
- Explain classifier evaluation and QC diagnostics for computational biologists.
  Use reference-label terminology, describe training/validation/test groups,
  clarify optional project adjustment and temper absolute ambient-QC claims.
- Validation includes exact threshold and real-cell prediction comparisons,
  unchanged aggregation tables and report PNGs, focused Python/R/workflow
  checks, small report renders and the documentation build. Project marker
  migration and setup/Zenodo migration remain separate future work.

## 0.4.2 — Unreleased development candidate

- Allow `scprocess join ... -r label_celltypes` to run annotation without
  marker genes or the main join report.
- Use installed XGBoost label metadata in joins, mapping both naive and
  majority-vote fine calls to coarse labels when specified. Updating the mapping
  regenerates aggregated labels; fine predictions and voting settings are unchanged.
- Reject an explicitly requested `label_celltypes` step with no classifiers.
- Refactor joined-zoom source preparation and HVG calculation for readability,
  preserving bounded sparse reads, cell selection, outputs and workflow dependencies.
- Remove the unused zoom-name CLI helper.

## 0.4.1 — Unreleased development candidate

- Give every completed version, including patch versions, an immutable annotated
  Git tag. Development-version tags do not publish a release; main promotion and
  release publication still require both maintainers' explicit approval.

- Group fine/coarse diagnostics into nested label/cell-group tabsets and move
  gain/selected-gene plots to the end of the training report.

- Revise XGBoost reports with combined train/validation hex density and local
  validation fractions, square larger UMAPs, log row-proportion confusion
  matrices by cell group, scrollable metrics and legible precision–recall plots
  with full/zoomed axes. Apply the presentation to coarse labels as well.
- Render evaluation tables as HTML and call sampled-out cells "Remaining cells"
  in report prose, tabs and tables. Stored split codes and model results are
  unchanged. Use pretty axis breaks on gain curves.


## 0.4.0 — Unreleased development candidate

### Reviewed training interface

- Consolidate training in `train_xgboost.py`, with Polars tables, explicit
  project/join context, clearer function ordering and documented split units.
- Rename the CLI stages to `prepare`, `train`, `combine` and `specs`; rename
  per-label sampling settings to `*_cells_per_label`, saved plans to
  `*_training_metadata.csv.gz`, and corresponding workflow/resource names.
  Update maintained project, join and zoom callers together.
- Add optional standard/coarse label specification CSVs with independent order
  and named colours. Carry them through reports, prediction and local setup;
  regenerate display/coarse summaries from saved predictions without refitting.
- Place model-path lookup in scprocess utilities and built-in installation in
  setup; simplify registry and model-information helpers.

### Scientific behaviour and validation

- Keep the majority-vote minimum as the named fixed 10-cell method constant.
  Break validation-unit rescue ties by cell count then unit ID, replacing the
  former incidental quicksort tie order; seeded selections can change for ties.
- Require informative training features, required metadata and valid complete
  specification CSV rows; remove silent fallbacks. Gene-type exclusion uses
  native Polars regular expressions.
- Make report gain cutoffs reflect the fitted model's actual target and selected
  gene count. Plot final-model genes only and paginate small models correctly.
- Supply schema defaults for join training preparation and import its label
  specification helper, verified with the complete native join workflow on
  1,440 real Siletti cells from six libraries, including the HTML report.
- Development candidate only. No main promotion, release tags, publication or
  replacement public model asset is included.


## 0.3.0 — Unreleased development candidate

### Training features and interface changes

- Add optional standard/coarse label specification CSVs, independent row ordering
  and named colours, carried through reports and local installation. Standardise
  new label columns as `label`, retaining legacy input names. Derive coarse
  evaluation from saved predictions without refitting or repeating inference.
- Keep optional CLI features omittable and consolidate model registry,
  installation and label-specification helpers into `train_xgboost.py`.
- Resolve current training tags during setup and support direct local source
  directories with an independent installed classifier name.

- Consolidate XGBoost planning, fitting and evaluation into `train_xgboost.py`;
  keep the existing commands, workflow stages and scientific behaviour.
- Use Polars for training plans and evaluation summaries, retaining seeded cell
  selections and model outputs. Pass named settings through project/join/zoom
  rules, with defaults defined in their schemas. Reorder the trainer by stage,
  mark internal helpers with underscores and improve code/rule layout.

- Add saved XGBoost training plans, explicit test groups, whole-group validation,
  joint variable-combination sampling and separate training/validation caps.
- Rename training `ref_tag` to `xgboost_tag`; replace `refine_labels` with optional
  `cluster_majority_vote_resolution`. Omitted resolution preserves original
  labels, changing the former smoothing default. Rename the associated purity
  option and reject obsolete YAML keys; see the XGBoost training guide.
- Compute majority votes from training annotations only, preserve original test
  labels, filter genes using training cells only, align reordered genes by ID,
  and slice exported/predicted models at the best early-stopping iteration.
- Separate independent test results from early-stopping validation and sampled
  development holdouts in full-data summaries and reports.
- GPU training selects an explicit CUDA-enabled environment and verifies real GPU
  execution before reading expression; missing CUDA/CPU fallback is an error.
- Add the built-in human_cns-v1 adult human CNS classifier (31 Siletti labels),
  pinned archive/member checksums, model metadata and donor-held-out evaluations.
- Use the shared XGBoost registry in project, join and zoom validation; remove
  the legacy R-format human_cns lookup. Save model ID/checksum in predictions.
- Development candidate only: model-asset publication and the scprocess release
  remain subject to explicit approval from both maintainers.

## 0.2.2 — Unreleased development version

- Require explicit approval from both Will Macnair and Marusa before promotion
  to main, release tags or release publication. Dev commits/pushes and VERSION
  updates do not imply release approval. Disable automatic release publication.
- Retain recent processing and Shiny fixes on dev for review. Restore main to
  the previous stable processing code, retaining the approval policy and docs CI.
- The 0.2.0 and 0.2.1 publications below were premature and withdrawn at the
  user's request; preserve their commits and analysis provenance.
- Next: train/evaluate/register the Siletti classifier as a separate feature
  version; then resume project-specific code/docs/Rmd style and tone review.


## 0.2.1 — 2026-10-25 (publication withdrawn)

### Fixes

- Keep explicit read-only HDF5 handles alive through Shiny's lazy BPCells reads.
  This prevents BPCells 0.3.1 from modifying source H5AD timestamps. Add hdf5r
  explicitly to the managed Shiny environment. Counts and analysis parameters
  are unchanged; previously touched timestamps are not reset.
- Update GitHub Pages to Python 3.12 on Ubuntu 24.04. The previous Python 3.9
  setup stopped working after ubuntu-latest migrated to Ubuntu 26.04. This fixes
  documentation deployment without altering the immutable 0.2.0 release.

### Validation

- Regression coverage checks count preservation, lazy cross-file evaluation,
  source checksums and mtimes, and closure of read-only handles. Existing Shiny
  gene-alignment, density and workflow/configuration checks are retained.
- Siletti source inputs are checked against the pre-Shiny filesystem snapshot
  before refreshing failed-build input signatures; timestamp changes alone are
  not silently accepted as proof of unchanged contents.


## 0.2.0 — 2026-10-25 (publication withdrawn)

This release promotes the accumulated dev work since the published GitHub
v0.1.1 release to main. It establishes the versioning/development policy and
records the outstanding Siletti-related fixes. See the comparison with v0.1.1
for the complete change history; this is not a claim that all Siletti processing
stages used exactly this final release.

### Breaking changes and migration

- Doublet-cluster threshold methods are now `adaptive` and `manual`. Migrate
  `split_mad_mixture` to `adaptive` and `fixed` to `manual`. `mean_mad` and
  `int_dbl_mad_multiplier` were removed.
- `adaptive` rejects an explicit `int_dbl_cl_prop`; remove it from adaptive
  configs. `manual` requires an explicit `int_dbl_cl_prop`, with no default.
- Joined marker preparation/calculation rules and disk-backed PCA stages have
  been reorganized. Update scripts targeting internal historical rule names;
  use the documented stage interfaces. Review current schemas and release
  documentation before migrating saved configs or resuming old workflows.

### Changes affecting scientific results

- Adaptive filtering uses a robust split median/MAD logit mixture over preliminary
  cluster doublet fractions. This differs from historical fixed/mean-MAD rules;
  preserve the saved effective cutoff and excluded clusters for each run.
- scDblFinder uses package-default options unless explicitly configured; optional
  per-run uncertainty overrides, cluster-based calling and a separate UMI input
  filter are supported. These settings can change doublet calls.
- The supported scDblFinder/XGBoost environment is pinned. A call-local scorer
  compatibility fix aligns predictor rows after artificial-doublet filtering;
  training failures raise an error instead of accepting fallback scores.
- Cell-cycle estimation/correction and integration options are explicit. Review
  current PCA, Harmony, GPU and cell-cycle choices rather than assuming that an
  older configuration describes identical processing.

### Features

- Expanded join and joined-zoom workflows, BPCells PCA and streamed pseudobulk
  marker fitting, optional cell-cycle correction and multi-covariate integration.
- Upper QC count/feature limits, richer doublet diagnostics, mapping knee/shin
  scatter diagnostics and updated QC/integration reports.
- Separate expensive Shiny data construction from app configuration, with cluster
  annotations and metadata presentation settings.

### Fixes

- Align identical gene sets by ID when combining differently ordered inputs for
  join pseudobulks and Shiny data; warn on reordering and reject invalid gene sets.
- Track resolved QC thresholds rather than unrelated metadata/custom-file mtimes,
  avoiding unnecessary threshold regeneration after knee/doublet-option edits.
- Bound Shiny UMAP KDE memory using chunked Gaussian-kernel accumulation while
  preserving the full-data bandwidth, grid and estimate within numerical tolerance.
- Preserve incomplete mapping-knee panel layout and improve workflow dependency,
  environment, metadata and input read-only handling.

### Development and validation

- Release validation on SHPC: 316 Python tests passed, 4 skipped; eight R
  regression scripts passed, covering Shiny alignment/density/label placement,
  scDblFinder options, doublet diagnostics and mapping knee/shin plots. The MkDocs
  build, release version/notes gate and scprocess-shpc skill validation passed.

- Introduce the release policy, rename CLAUDE.md to AGENTS.md and require agents
  to establish version impact and prefer compact commits and clean run checkouts.
- The full 3.35-million-cell Siletti Shiny build passed the earlier KDE memory
  failure but timed out later during sample pseudobulk construction at 45 minutes.
  A completed atlas-scale app build is not claimed by this release.
- The planned Siletti classifier and remaining broad wording cleanup are deferred
  to subsequent commits/releases; no new Siletti model is included here.

Earlier releases: see the immutable GitHub release records and their published tags.
