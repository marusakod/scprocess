# AGENTS.md

Instructions for coding agents working in this repository.

## Versioning, task scope and analysis provenance

### Required approval before main or release publication

Commits to `dev` are allowed within the authorized task. Ask Will for explicit
approval before pushing any branch or tag, including development versions.
Approval to push dev does not authorize promotion to `main` or a release.
Before pushing/merging to `main`,
publishing any GitHub/Conda release or marking a version as a stable release,
obtain explicit approval from **both Will Macnair and Marusa** for the concrete
candidate commit, version and release contents. If either approval is absent or
unclear, leave the reviewed work on `dev` and ask; never infer Marusa's approval
from Will's approval, a generic request to fix/commit work, or passing tests.
Preparing and incrementing VERSION on `dev` is not release approval. Review
results must be available before seeking the two approvals. Material changes
after approval require renewed approval of the changed candidate.

Every completed version, including patch versions, must have an immutable
annotated Git tag `vX.Y.Z` pointing to the committed snapshot whose VERSION
matches. Will explicitly authorized development-version tagging on 2026-10-28.
These tags may be created on dev without publishing a release; pushing them
requires Will's explicit approval. Development version tagging alone is not
main promotion or stable-release approval.
Main promotion and release publication still require both maintainers' explicit
approval. Tag after validation and commit, never tag a dirty working tree as if
its uncommitted contents were included, and never move an existing shared tag.
The explicitly withdrawn v0.2.0/v0.2.1 tags remain absent.

Automatic publication on tag pushes is disabled. Do not re-enable publication
automation without an approval mechanism that requires both maintainers. The
user's explicit instruction to withdraw the premature releases and restore main
is authorization for that rollback only, not a new release.

At the start of a new task, inspect the checkout and active jobs, and establish
with the user whether software work is a patch, small additional functionality,
or major rewriting/breaking changes. Reuse a classification already agreed in
the conversation. For an analysis using unchanged software, identify the pinned
software version instead of inventing a release bump.

Keep implementation, meaningful tests and relevant docs in neat, compact commits.
Squash unpublished fixup/WIP commits when useful; never rewrite published,
shared, tagged or analysis-cited history without explicit authorization. Preserve
unrelated user edits. Prefer clean, committed checkouts for processing, training
and report runs; document any explicitly chosen dirty-run exception with a base
SHA, complete patch and relevant untracked source snapshots before execution.

`main` is the tested release branch; `dev` integrates development. For 0.x,
compatible fixes use patch releases, while features, breaks and intentional
scientific-default changes use minor releases. After 1.0, use normal semantic
versioning. VERSION, annotated release tag and GitHub release must agree. Record
breaking changes and changes affecting results separately. Models have immutable
independent IDs/checksums. Record analysis provenance per stage; a later commit
does not retroactively identify earlier dirty runs.


### Interface changes and version identity

The public interface includes CLI arguments, YAML keys and defaults, supported
output formats and paths consumed downstream, and model-loading contracts.
Document intentional scientific-default changes even when existing configs still
validate. A bug fix can change scientific results without breaking the interface;
explain its effect separately in the changelog.

During 0.x development, compatible fixes and documentation corrections increment
the patch version; additional functionality, breaking changes and intentional
scientific-default changes increment the minor version and reset the patch to
zero. An upcoming candidate may use a prerelease such as `0.6.0-rc.1`.
After 1.0, use patch versions for compatible fixes, minor versions for compatible
features/deprecations and major versions for incompatible interface changes.
Choose 1.0 when ready to commit to interface stability, rather than simply
because a manuscript is submitted.

VERSION may contain a plain version on dev before release approval. Between
completed versions, record the full commit SHA and `git describe` output; neither
a branch name nor an unchanged VERSION identifies the code used for an analysis.
Conda packages use the upstream version, with build numbers for packaging-only
rebuilds. Translate prerelease spelling to Conda conventions when packaging is
introduced.

Use short-lived branches for substantial features and fixes. Keep scientific
behaviour changes separate from broad text cleanup. Classify changes as they
are made, but bump VERSION and create its annotated tag when completing a
version, rather than for every review commit. Never force-push shared history
or release tags as routine cleanup. A release PR is the preferred record for
reviewing promotion to main.

### Analysis and model provenance

Before production, training or report jobs, check tracked and untracked source
changes and inspect active users of the checkout. Prefer an isolated checkout
for simultaneous development. If relevant edits are uncommitted, propose a
compact tested commit before launching. An explicitly approved dirty run must
save its base SHA, complete diff, relevant untracked source files and checksums
before execution; do not describe it as an unmodified release.

Record configurations and custom overrides, resolved environments and important
dependency versions, reference/index identity, model identity/checksums and
random seeds with the code identity. Record these separately for preprocessing,
integration, training and Shiny construction when their versions differ. Label
a later snapshot with its actual date; it is not proof of an earlier dirty run.

Version trained models independently of software. Each registry entry should
identify immutable weights and checksum, training-data and label version,
features/preprocessing/reference, software and environment versions, split
assignments, evaluation and loader compatibility. Store large weights in a
versioned asset repository and a small registry entry in the code repository.
Adding an optional model is a feature. Replacing weights normally creates a new
model ID; never silently repoint an existing model version or depend on a mutable
latest URL. Record default-model changes and their effects on results explicitly.
The previously approved replacement of the unpublished human_cns-v1 candidate
is a scoped exception, not general permission to replace published model versions.
Training and evaluation must avoid donor or sample leakage.

### Completing a version and publishing a release

1. Review the full delta from the previous completed tag, including schema and
   default changes. Do not silently move a mismatched local or remote tag.
2. Run relevant unit/regression checks, representative schema/workflow dry runs
   and the documentation build in the appropriate environment. Record unavailable
   dependencies and end-to-end testing limitations honestly.
3. Update VERSION and CHANGELOG.md with breaking changes and migration, changes
   affecting results, features, fixes and validation limits. Do not imply every
   historical analysis used the complete version.
4. Commit the validated candidate and create its matching annotated development
   tag. Present the commit, version, validation results and release notes before
   requesting push approval from Will. Main promotion and release publication
   additionally require explicit approval from both Will and Marusa; record both
   approvals and their scope. Material changes require renewed approval.
5. Independently verify remote branches and tags after an approved push. If a
   stable release is jointly approved, also verify publication and documentation
   deployment. Distinguish failures from successful local preparation. Archive
   journal releases with a DOI when archive integration is available; a GitHub
   release alone is not a DOI.

The former versioning page's initial Siletti roadmap was processing fixes at
0.2.2, classifier development, then separate code/documentation review before
joint release approval. Those historical steps are recorded in CHANGELOG.md and
Git history; they are not pending tasks for the current version.


## Compatibility removals for 0.6.0 (2026-10-29)

Will explicitly approved removing the legacy hippocampus installer, the old
embedded Siletti_Macnair R model from distribution assets, annotation/fine_label
CSV aliases, train_xgboost.label_map_f, user.profile, shiny.var_names, renamed
tricycle/join-zoom resource aliases, and historical doublet/report fallbacks.
Use canonical label CSVs, label_specs_f/coarse_label_specs_f, profile_template,
metadata_labels and current rule resource names. Coarse evaluation belongs to
the specification stage; fitting and combining predictions do not read a legacy
mapping from training-metadata JSON. Current generated inference maps, custom
model installation, checksums and fitted class-index order remain supported.

### If older doublet reports are needed again

Will specifically requested this recovery note for a future agent session.
The removed support allowed reports from older outputs without artificial
doublet scores/calling thresholds, integration tables without saved threshold
metadata, old threshold method names, and joins with only per-run real scores.
Current reports require complete diagnostic tables and recorded adaptive/manual
thresholds; joins use merged real-cell diagnostics from each source project.

The complete pre-removal implementation is in immutable tag v0.5.0, commit
4aaa93242c7ec8efbd4e56a24f196d09fdf49cbf. Inspect with git show, for example:

    git show v0.5.0:scripts/integration.R
    git show v0.5.0:resources/rmd_templates/integration.Rmd.template
    git show v0.5.0:resources/rmd_templates/SampleQC.Rmd.template
    git show v0.5.0:rules/join.smk

Also compare the doublet report helpers at the end of scripts/qc_doublet_id.R
(load_doublet_id_data) for the newly required diagnostics. Restore
only the needed reader/report support after discussing the scope with Will;
do not revert current numerical processing or package changes wholesale. The
old reports explicitly marked missing diagnostics and unverified historical
settings. Preserve that distinction: a current config cannot establish an old
run's calling settings, and unavailable artificial scores must not be invented.

## Project-specific Instructions for Development

- When you have finished working on some functionality, you MUST check that the docs (in resources/mkdocs) are up-to-date.

## Project Overview

**scprocess** is a Snakemake pipeline for automated processing of single-cell and single-nuclei RNA-seq data from 10x Genomics technology. It orchestrates a series of bioinformatics steps from raw reads through QC, ambient RNA removal, dimensionality reduction, batch correction, and marker gene detection.

Stack: Python 3.12 + R + Snakemake (version pinned in `envs/scprocess/scprocess_*.yaml`), with conda environments managed per rule.

## Common Commands

```bash
# Run the full pipeline for a project
scprocess run <config.yaml>

# Dry run (show what would execute without running)
scprocess run <config.yaml> -n

# Run a specific pipeline stage
scprocess run <config.yaml> -r mapping|ambient|demux|qc|hvg|cell_cycle|integration|marker_genes|label_celltypes|train_xgboost|zoom|shiny

# Run all zooms, or only one; --zoom also works with -r shiny
scprocess run <config.yaml> -r zoom [--zoom <zoom_name>|all]
scprocess run <config.yaml> -r shiny --zoom <zoom_name>|all

# Train one classifier (never part of all, -r zoom or join all); own report each
scprocess run <config.yaml> -r train_xgboost [--zoom <zoom_name>]

# Unlock after an interrupted run
scprocess run <config.yaml> --unlock

# Create all rule conda environments only (no reference data, no workflow)
scprocess setup --create-envs

# Build Shiny app from completed pipeline outputs
scprocess run <config.yaml> -r shiny

# Dry run the shiny build
scprocess run <config.yaml> -r shiny -n

# Generate interactive knee plot for a sample
scprocess plotknee <sample> -c <config.yaml>

# Create new project directory scaffold
scprocess newproj <name> -w <where> [-s] [-c sc|sn|multiplex|flex ...]

# Create a join project scaffold, optionally pre-filling projects (-p requires -c)
scprocess newjoin <name> -w <where> [-c] [-p <project_config.yaml> ...]

# Join several scprocess projects
scprocess join <join.yaml> [-n] [--unlock] [-r all|label_celltypes|train_xgboost|shiny|zoom]

# Run all joined zooms, or only one; build a joined zoom's Shiny app
scprocess join <join.yaml> -r zoom [--zoom <zoom_name>|all]
scprocess join <join.yaml> -r shiny --zoom <zoom_name>

# Build docs site (in resources/mkdocs/)
mkdocs serve  # local preview
mkdocs build  # build static site
```

## Architecture

### Entry Point

`scprocess` (root-level executable) — a Python CLI dispatcher for `setup`, `newproj`, `newjoin`, `run`, `plotknee` and `join` subcommands. It constructs and invokes the appropriate `snakemake` command with the correct profile and flags.

### Workflow Rules (`rules/`)

Each `.smk` file is a self-contained Snakemake rule module. The core orchestrator is `rules/scprocess.smk`, which imports other modules and defines the DAG:

| Rule file | Responsibility |
|-----------|---------------|
| `scprocess.smk` | Core orchestrator; imports all modules |
| `setup.smk` | Reference genome indexing |
| `create_envs.smk` | Placeholder rule per conda env, used by `scprocess setup --create-envs`; its env list is checked against rule `conda:` directives by `tests/test_create_envs.py` |
| `mapping.smk` | Read alignment via simpleaf (alevin-fry) |
| `ambient.smk` | Ambient RNA removal (CellBender or DecontX) |
| `qc.smk` | Cell QC: `run_doublet_id_one_run` (counts, scDblFinder, per-run cell table `coldata_dt_with_doublets_*`) then `filter_qc_one_run` (thresholds; reads only that table); merges |
| `hvgs.smk` | Highly variable gene detection (chunk-wise VST) |
| `tricycle.smk` | Cell-cycle scoring (fixed-reference tricycle projection, pooled phase estimation); `-r cell_cycle` |
| `integration.smk` | Harmony batch correction, PCA/UMAP, clustering |
| `marker_genes.smk` | Pseudobulk DE with edgeR + GSEA |
| `label_celltypes.smk` | Cell type annotation (CellTypist or XGBoost); runs as part of `rule all` when configured |
| `train_xgboost.smk` | Train custom XGBoost classifier from annotated data; full-data evaluation in prediction chunks |
| `render_htmls.smk` | HTML report generation from R Markdown |
| `zoom.smk` | Project subclustering workflow for cell subsets; one Snakemake run covers all zooms, or only the zoom passed as `--config zoom_name=` by `scprocess run -r zoom --zoom NAME` |
| `shiny.smk` | Builds Shiny data, then performs a lightweight app deployment/configuration into `public/shiny_*`; invoked via `-r shiny` |
| `hto.smk` | Hashtag (multiplexing) demultiplexing; one piscem index per pool (its HTOs plus all ADTs, k=11) via `mapping.py build_hto_index`, forward-orientation mapping, HTO and ADT count matrices |
| `flex.smk` | Flex assay mapping (simpleaf multiplex-quant) |
| `join.smk` | Join multiple scprocess projects for combined analysis (BPCells PCA → Harmony) |
| `join_zoom.smk` | Joined zoom: selects source tables and HVGs, then includes `join.smk`; run per zoom by `scprocess join -r zoom` |
| `pb_empties.smk` | Pseudobulk ambient gene detection |

### Implementation Scripts (`scripts/`)

Python scripts are invoked by Snakemake rules using the `script:` directive. Key files:

- `scprocess_utils.py` — Config loading, JSON Schema validation, parameter resolution, setup verification, FASTQ metadata caching. Central to all rule setup.
- `hvgs.py` — Memory-efficient HVG detection: chunks the expression matrix and applies Seurat VST per chunk.
- `integration.py` — Scanpy-based integration: Harmony batch correction, optional GPU-accelerated RAPIDS, UMAP, Leiden clustering. Can start from precomputed PCA embeddings (`precomputed_pca_f`, written by the BPCells PCA rules).
- `label_celltypes.py` — CellTypist and XGBoost-based cell type annotation. `assign_prediction_chunks` groups batches into chunks of up to `PREDICTION_CHUNK_MAX_CELLS` cells (run as a checkpoint in integration, zoom and join); `celltypist_batches`/`xgboost_batches` predict one chunk with one model load. `xgboost_batches` is also reused by `train_xgboost` for full-data evaluation.
- `train_xgboost.py` — Train XGBoost cell type classifier. Planning, fitting, aggregation, model identity helpers and label specification export live in this single Python file. Training-only imports are local so setup/config checks remain lightweight. Optional label_specs_f/coarse_label_specs_f CSVs control mapping, ordering and colours; their separate specs stage reuses saved predictions. The file starts with planning, then count preparation, fitting, output writing and evaluation. CLI entry functions retain public names; internal helpers use leading underscores. normalize_counts is shared with inference. Rules pass named validated settings rather than config_json. annots_f has exactly the columns cell_id and label; grouping and balancing variables (validation_group_var, test_group_var, balancing groups) come from the sample metadata (joint sample metadata for joins), plus sample_id and project_id, so they are sample-level. validation_group_var defaults to the integration batch variable, resolved in config validation because the schema cannot express it (the join schema defaults to sample_id). The training metadata, predictions and pseudobulk file hold each cell's H5AD manifest key in the batch variable's own column (sample_id or pool_id), not a separate `batch` column, so `train`, `depth` and the report take `--batch_var`. CLI uses subparsers: `prepare` (cell splitting and selection; takes `--sample_metadata_f`), `train` (model training), `combine` (merge chunked predictions with annotations and split labels), `specs` (display tables and coarse evaluation) and `depth` (accuracy after thinning cells to fixed depths). Works in scprocess, join, and zoom contexts — in join, h5ad lookup keys are `{project_id}_{batch_var}`.
- `mapping.py` — Chemistry auto-detection, simpleaf alignment, per-pool mapping. Main entry point is `map_fastqs_to_counts()`, which delegates to: `_resolve_fastq_paths()` (Arvados download or local path resolution), `_resolve_chemistry()` → `_autodetect_chemistry()` or `_validate_chemistry()` (chemistry/orientation detection), and `_write_chemistry_stats()` (saves results to YAML). The `build_hto_index` subcommand builds a pool's HTO/ADT index (`HTO_KMER_LENGTH`, `HTO_MINIMIZER_LENGTH`), and `HTO_EXPECTED_ORI` fixes the HTO/ADT orientation to `fw`.

R scripts are invoked via `script:` directive or called in shell blocks:

- `mapping.R` — Converts alevin-fry output to per-sample h5 files; handles Flex (probe_id) and OCM (overhang) barcode splitting. For flex/OCM, the filtered matrix is passed in-memory via `precomputed_mat` to avoid h5 round-trip issues.
- `qc_doublet_id.R` — QC metrics, doublet identification (`main_doublet_id`), filtering (`main_filter_qc`, on the per-run cell table from `main_doublet_id`; no counts), QC visualization and the doublet-identification report helpers (`load_doublet_id_data` and the plotting functions after it).
- `marker_genes.R` — Marker report plotting and expression helpers shared with classifier reports.
- `marker_genes_edger_bp.R` — The single edgeR.bp marker backend for projects, joins and zooms: BPCells pseudobulks, persisted TMM preparation, streamed fitting and compact report expression data.
- `label_celltypes.R` — R-side cell labeling utilities.
- `train_xgboost.R` — R helpers for the XGBoost training report: `load_xgboost_report_data()` reads and prepares everything the report shows as one list, the plot functions (precision-recall plots, UMAP facets, gene importance dot plots, metrics tables) take its tables, and per-tab helpers (`print_xgboost_*()`, `plot_xgboost_*()`) draw one tab, while the template loops over the tabs, as the marker gene report does. The report's file-level constants (genes per page, depth evaluation numbers) sit in this file; tests tie the depth numbers to `train_xgboost.py`.
- `shiny.R` — Builds and deploys the Shiny app. `make_shiny_app_scprocess()` reads scprocess-format inputs (`integrated_dt`, per-batch h5ads, markers, HVGs, fgsea) and writes BPCells-backed app data. `configure_shiny_app_scprocess()` performs lightweight annotation, template, and `shinyconfig.yaml` updates without rebuilding matrices.
- `bpcells_pca.R` — Shared BPCells streaming PCA (`run_bpcells_pca()`) used by project integration, zoom and join: lazy normalization (lib size → 1e4 → log1p), delayed per-gene centering/scaling with a cap of 10, threaded `BPCells::svds()`, PC scores written to CSV.gz.
- `join_pca.R` — Join-specific BPCells steps: `write_join_bpcells_matrix()` converts the joint HDF5 counts once to persistent compressed `uint32` native BPCells storage, and `run_join_pca()` runs PCA on it using `bpcells_pca.R`.

### Configuration System

Two-level config hierarchy:

1. **Setup config** (`scprocess_setup.yaml`, user-level): HPC profile, reference genomes, environment paths.
2. **Project config** (`config-{project}.yaml`): Sample metadata, QC thresholds, ambient removal method, integration settings, subclustering definitions.

Both configs are validated against JSON Schemas in `resources/schemas/` via `jsonschema` before any Snakemake execution. Schema files:
- `resources/schemas/config.schema.json` — project config
- `resources/schemas/setup.schema.json` — setup config
- `resources/schemas/zoom.schema.json` — zoom (subclustering) config
- `resources/schemas/join.schema.json` — join config
- `resources/schemas/join_zoom.schema.json` — joined zoom config
- `resources/schemas/custom_sample_params.schema.json` — per-sample overrides

### Execution Profiles

Snakemake profiles in `profiles/` define HPC-specific executor settings (job submission, GPU bindings, resource limits). Profiles: `slurm_default`, `slurm_shpc`, `lsf_default`, `pbs_default`, `sge_default`, `htcondor_default`. GPU entries are unconditional per-rule requests: integration/doublet classification and CellBender are active, classifier-training entries are commented out because `train_xgboost.use_gpu` defaults to false. Installed profiles are copies and never update automatically. A config-driven design is recorded in `../scprocess-design/gpu_placement_from_config.md`.

Resource allocation for individual rules is predicted by linear models fitted on benchmark data from ~96 projects. The fitted coefficients are in `resources/snakemake/resource_models_2026-07-07.yaml` (named by `RESOURCE_MODELS_FILENAME` in `scprocess_utils.py`), organised as rules > rule > memory/time > chemistry group > fields (`model_var`, `rq_intercept`, `rq_slope`). A prediction is `max(floor, intercept + slope × x)` where `x` is the rule-specific predictor (input file size, number of batches, etc.), memory in MB and time in seconds. Floors are decisions, not fits, so they live in the hand-maintained `resource_floors.yaml` (rules > rule > memory/time, in GB and minutes), which a refit must not overwrite. A rule without a model requests exactly its floor. The schemas have no resource defaults: a `gb_`/`mins_` key in the config is always a user override. The files are validated when loaded (`_check_resource_models`): a model has either one `all` entry or exactly the groups `3v3`, `3v4`, `flex` and `other`, every model needs a floor, and every floor is a positive number. `tests/test_resource_coverage.py` checks that every `get_resources()` call has a model or floor, that no model or floor is stale, and that rules do not read `config['resources']` directly (call `get_resources()` instead). The chemistry groups come from `_get_chemistry_group`: `3v3`, `3v4`, `flex` (flexv1, flexv2) and `other` (every other chemistry, using the 3v3 values). The `flex` models are provisional: twice the 3v3 intercept and slope (Will, 2026-11-12), until fitted on Flex data; floors do not depend on chemistry. Zoom rules whose project rule has a fitted model (`zoom_make_tmp_csr_matrix`, `zoom_run_integration`, ...) have their own explicit `zoom_*` entries that repeat the project model and floor. Chemistry-dependent models exist for `save_alevin_to_h5`, `run_cellbender`, `get_barcode_qc_metrics`, `make_clean_h5ads`, `run_doublet_id_one_run`, `make_one_pb_cells`, `make_one_pb_empty` and `zoom_make_one_pb_cells`, so these need a run. For auto-detected chemistry, the resolved chemistry is read from `chemistry_statistics.yaml` at resource-evaluation time.

### Built-in classifiers

Built-in XGBoost classifiers are defined by manifests in `resources/xgboost/*.json` (name, model ID, archive URL, file names; no download checksums). `scprocess setup` installs every built-in model into `$SCPROCESS_DATA_DIR/xgboost/{name}/` and tracks the manifest, so changing it reinstalls on the next setup. Custom models come from the setup config's `xgboost:` entries via `setup.py add_xgboost_classifier`, which copies `{ref_tag}_*` files under the installed name. `save_available_xgboost_csv` rebuilds `xgboost_models.csv`, the registry used by labelling. `human_cns` is `human_cns-v1.1` (depth-augmented weights, 32 labels, 3,239 genes; Ependymal / ciliated is its own coarse group), published in Zenodo record 10.5281/zenodo.24788834 (scprocessData v4, 2026-12-03). It replaced `human_cns-v1` on Will's decision of 2026-11-05 without keeping v1 installable. Setup downloads the support data, reference indices, rRNA gene tables, tutorial inputs and this model from that record, and no longer writes an installed support manifest.

### Conda Environments

Each rule specifies a `conda:` environment file from `envs/`; `rules/create_envs.smk` lists every rule environment. Envs live in `envs/<name>/<name>.yaml`, alongside a `pixi.toml`/`pixi.lock` (the regeneratable source of the yaml and pin file — not consumed by Snakemake directly) and an `envs/<name>/<name>.linux-64.pin.txt`. Snakemake natively discovers that pin file next to the yaml (same basename, `.{platform}.pin.txt` suffix) and uses it to build the env via `conda create --file` (bypassing the solver, bit-for-bit reproducible), falling back to solving the yaml if the pin is missing or fails — see `snakemake/deployment/conda.py`. The explicit-spec pin format can't represent pip-only packages, so any env with a `pip:` section needs an `envs/<name>/<name>.post-deploy.sh` to install those after either path (see `integration` and `rlibs`).
- `envs/scprocess/scprocess_{local,slurm,lsf,pbs,sge,htcondor}.yaml` — the driver environment (Python, Snakemake, polars, jsonschema, plotly, arvados-python-client, plus `conda`/`conda-libmamba-solver` so Snakemake's own `--use-conda` has a conda to shell out to); the 5 non-`local` variants add only that scheduler's Snakemake executor plugin (`sge`'s is pip-only, installed via that yaml's `pip:` section). All 6 come from one `envs/scprocess/pixi.toml` using pixi features/environments with a shared `solve-group`, so they agree on every shared package version. No rule uses this env (not even `scprocess_local`) — it's purely the manual bootstrap env, created via the top-level `create_scprocess_env [scheduler]` script (defaults to `local`), not through Snakemake at all. `_find_env_path_from_yaml()` in the `scprocess` entrypoint matches either a `.yaml` or a `.pin.txt` Snakemake-stored spec copy when locating an already-built env (e.g. for rendering the HTML index via the `rlibs` env) — needed because pin-based builds leave a `.pin.txt` copy, not a `.yaml` one.
- `envs/alevin_fry/alevin_fry.yaml` — alignment
- `envs/rlibs/rlibs.yaml` — R libraries (edgeR, fgsea, ggplot2)
- `envs/rlibs_bpcells/rlibs_bpcells.yaml` — R libraries plus BPCells (edgeR.bp markers, join pseudobulks)
- `envs/hvgs/hvgs.yaml`, `envs/ambientr/ambientr.yaml`, `envs/py_env/py_env.yaml` — HVG, ambient and general Python steps
- `envs/integration/integration.yaml` — GPU-compatible scanpy/rapids stack
- `envs/bpcells_pca/bpcells_pca.yaml` — BPCells for disk-backed PCA (integration, zoom and join)
- `envs/label_celltypes/label_celltypes.yaml` — CellTypist and XGBoost prediction, and CPU XGBoost training
- `envs/train_xgboost_gpu/train_xgboost_gpu.yaml` — GPU XGBoost training (`use_gpu: true`)
- `envs/tricycle/tricycle.yaml` — cell-cycle scoring
- `envs/shiny/shiny.yaml` — Shiny app build environment (BPCells, zellkonverter, shiny, shinydashboard, ComplexHeatmap, Seurat, etc.)

### Shiny App (`resources/shiny/`)

Template files for the deployed Shiny app:
- `app.R`, `constants.R` — entry point and shared constants
- `utils/` — data I/O, colour palettes, plot helpers
- `modules/` — four tab modules: `explore_genes.R`, `explore_clusters.R`, `explore_genesets.R`, `explore_prevalence.R`
- `extdata/genesets/` — tracked `transcription_factors_{human,mouse}.txt.gz` and `genes_go_pathways_{human,mouse}.txt.gz` used by the gene-set tab

The deployed app reads `shinyconfig.yaml` (written by `scripts/shiny.R`) to locate data files. Species is inferred from `ref_txome` (GRCh/hg → human; GRCm/mm → mouse).

## Data Flow

```
Raw FASTQ → simpleaf alignment → SCE (per sample)
→ Ambient RNA removal → Cell calling → Doublet detection
→ QC filtering → HVG detection (VST) → [optional] cell-cycle scoring (tricycle)
→ PCA → Harmony integration → UMAP → Leiden clustering
→ Marker genes (edgeR + GSEA) → HTML reports
→ [optional] label_celltypes (CellTypist/XGBoost)
→ [scprocess run -r zoom] → subclustered integration/markers per zoom
→ [scprocess run -r shiny] → BPCells matrix + shinyconfig.yaml → public/shiny/
```

The primary data format throughout is `AnnData` (`.h5ad`), with intermediate SCE objects (`.rds`) for R-based steps.

The `shiny` rule (`-r shiny`) requires a completed `marker_genes` run (including GSEA). It reads `integrated_dt_*.csv.gz` for UMAP coordinates and cluster labels (`RNA_snn_res.{mkr_sel_res}` column), combines per-batch h5ad files via zellkonverter for the count matrix, and writes a density-subsampled BPCells matrix to `public/shiny/data/`.

The project config may include an optional `shiny:` section to customise `app_title`, `email`, `keyword`, `default_gene`, `n_keep` (cells to subsample, default 30000), `metadata_vars` (override which variables to show), `metadata_labels` (display names as key-value pairs), and `metadata_combns` (variable pairs to cross-tabulate).

## Chemistry Detection

The pipeline determines 10x chemistry at two stages:

### Config-time (`scprocess_utils.py:_get_lib_parameters_one_lib()`)

`tenx_chemistry` is set in the project config (default `"none"` = auto-detect). Maps to `af_chemistry` (the alevin-fry `--chemistry` flag):

- `3v2`, `5v1`, `5v2` → `af_chemistry = '10xv2'`, shared 737K whitelist
- `3v3`, `3v4`, `3LT`, `5v3`, `multiome` → `af_chemistry = '10xv3'`, chemistry-specific whitelist
- `none` → auto-detect at mapping time

Orientation: 3' chemistries → `fw`; 5' chemistries → `rc`. Whitelist files looked up from `$SCPROCESS_DATA_DIR/cellranger_ref/cellranger_whitelists.csv`. Per-sample overrides possible via `custom_sample_params.yaml`.

### Mapping-time auto-detection (`scripts/mapping.py:_autodetect_chemistry()`)

When `tenx_chemistry == "none"`, three-step auto-detection:

1. **Barcode overlap** (`_get_whitelist_overlap()`) — samples 100K R1 reads, extracts 16bp barcodes, tests overlap against all whitelists. Picks highest overlap (warns if < 70%).
2. **R1 length check** — if `10xv3` but R1 < 28bp, falls back to `10xv2` with v3 whitelist (warns).
3. **Orientation inference** — if multiple chemistries share a whitelist (e.g. `3v2`/`5v1`/`5v2`), downsamples FASTQs, maps twice (fw + rc), picks orientation with more quantified cells.

When `tenx_chemistry` is set explicitly, `_validate_chemistry()` checks R1 length compatibility and falls back to `10xv2` with a warning if R1 < 28bp.

Results saved per-run to `chemistry_statistics.yaml` via `_write_chemistry_stats()`, merged into `chemistry_statistics_all_runs_{DATE_STAMP}.csv`.

### Chemistry variable naming

Three related variables are used across the codebase:

- `tenx_chemistry` — user-facing config value (10x kit name: `3v3`, `5v2`, `flexv1`, `none`, etc.)
- `af_chemistry` — simpleaf `--chemistry` flag (`10xv2`, `10xv3`, `10x-flexv1-gex-3p`, etc.)
- `sample_tenx_chemistry` — the resolved `tenx_chemistry` for a specific sample at mapping time, written to YAML as `selected_tenx_chemistry`

## Multiplexing Architecture

Three demultiplexing modes, each with a different data flow:

| Mode | Mapping unit | H5 unit | Demux mechanism |
|------|-------------|---------|-----------------|
| `none` | sample | sample | N/A |
| `hto` | pool | pool | Seurat HTODemux on HTO counts |
| `ocm` | pool | sample | Overhang-based barcode splitting (2bp at position 8-9) |
| `flex` | pool | sample | Probe ID prefix filtering |
| `custom` | pool | pool | User-supplied demux CSV |

For Flex and OCM, pool-level mapping output is split into per-sample h5 files at the `save_alevin_to_h5` rule, so ambient/QC/doublet processing runs per-sample. The `{lib}` wildcard handles pool-level mapping; `{run}` handles per-sample downstream processing.

### Mapping output folder structure

Subdirectories under `af_{sample_or_pool}/` depend on the assay type:

- **Simple (no multiplexing)**: `af_{sample}/af_quant/`, `af_{sample}/af_counts_mat.h5` — no subdirectory
- **HTO**: `af_{pool}/rna/af_quant/` and `af_{pool}/hto/af_quant/` — `rna/` subdirectory only exists to separate RNA from HTO outputs. The pool's feature index is in `hto_ref/{pool}/` (`features.csv` with each feature's type `hto` or `adt`, `hto.fa`, `t2g_hto.tsv`, `hto_index/`). HTO counts are in `af_hto_counts_mat.h5` and, if `multiplexing.hto_id_regex` leaves ADT rows, ADT counts in `af_adt_counts_mat.h5`; HTO and ADT mapping is always `fw`, whatever the RNA orientation.
- **Flex**: `pools/af_{pool}/flex/af_quant/` — under `pools/` prefix with `flex/` subdirectory

Controlled by `af_rna_dir` in `scprocess.smk`: `'flex/'` for flex, `'rna/'` for HTO, `''` otherwise.

## Coding Conventions

The shared user preferences are in
[/home/macnairw/.codex/coding-style.md](/home/macnairw/.codex/coding-style.md).
Read that guide when available; the repository-specific conventions below
apply to scprocess. Review history and unfinished batches remain in
`../scprocess-design/style_review_plan.md` and `style_review_examples.md`.

### Implementation layout

- Use established two-space Python/Snakemake indentation and local assignment/
  argument alignment, including spaces around keyword-argument equals signs.
  Do not impose one quote style across the repository.
- Keep the established R idioms: function definitions use `<-`, ordinary local
  assignments generally use `=` with local alignment, and data.table and `%>%`
  remain appropriate. Do not change unusual assignment contexts mechanically.
- Keep related small training helpers in train_xgboost.py rather than splitting
  off tiny planning/workflow/model modules; normalize_counts remains shared with
  inference. This is the reviewed organisation of the current trainer.
- When a script runs in multiple Conda environments, keep genuinely heavy or
  training-only imports local where needed, with a brief reason. This does not
  justify repeated local NumPy imports throughout one file.
- Pass explicit project/join context (is_join) to classifier planning; batch_var
  is a column name and may be sample_id or pool_id. Use integration_f consistently
  for the integration table in scripts, CLI flags and named workflow inputs.

### Schema defaults and CLI settings

User clarification, 2026-10-13: never introduce fallback defaults for configurable
parameters in workflow rules or implementation helpers. In particular, prohibit
config.get('parameter', literal_default), config['section'].get('parameter',
literal_default), setdefault with a literal default, and equivalent expressions
that substitute a value when a validated setting is missing. Put default values
in the relevant schema and apply them during configuration validation. Consumers
must access the validated settings explicitly. A missing required value is a
validation error, not permission to choose another default locally.

Optional-feature checks may represent an inactive argument as absent/NULL;
these must not choose an alternative active-analysis value. Empty fallbacks
such as `.get('your_name', '')`, `.get('label_specs_f') or ''` or `.get(key, [])`
are permitted (user clarification, 2026-11-05), after checking that the empty
value makes sense: the setting must be optional, and downstream code must treat
the empty value as "not provided" rather than as an analysis setting. A literal
or derived non-empty value, such as `.get('min_cells_expressed', 10)` or
`.get('batch_var', BATCH_VAR)`, remains a prohibited fallback. Conditional defaults
must remain conditional, with values defined in the schema. Generic lookups for
optional sections and computed file paths are not parameter default definitions.
Review existing local fallback defaults as findings in their own batches rather
than silently expanding a style edit into a repository-wide behavior change.

The schemas are in resources/schemas/. Essential file paths, identifiers and
schema-supplied scientific settings remain explicit CLI inputs. Optional features
may be omitted; check paired options together. CLI declaration groups should be
easy to scan by type. Relative paths resolve from the project folder; data/configs/
is a location used in examples, not an implicit filename search directory.

Fixed method constants are distinct from configurable defaults. For example,
MIN_CLUSTER_MAJORITY_VOTE_CELLS is the fixed 10-training-cell minimum for a cluster
vote, not a YAML option. Keep such constants named and explained at file level.
Classifier coarse mapping is optional and comes from label_specs_f in the
specification stage. The fit and combination stages handle fine labels only.

### Snakemake workflow files

Treat workflow files as a distinct review area. `rules/join_zoom.smk` is an
historical negative example identified by the user, not a style reference.
Compare it with established setup and rule patterns in historical integration,
zoom, HVG and marker workflows. Review:

- Setup sequence: imports, config validation, parameter extraction, common
  variables/output paths, targets and rules should be easy to follow.
- Names and scope: distinguish parameter dictionaries, lists of batches, paths
  and constants. Avoid opaque aliases such as `_z` and unexplained context
  globals such as `JOIN_ZOOM_CONTEXT`; document and reduce implicit coupling
  across `include` boundaries where a concrete redesign supports that.
- Scripts are not rule inputs: a rule calls its script by path, as
  `python3 {scprocess_dir}/scripts/NAME.py`, with no file-level constant for it.
  Snakemake is run with `--rerun-triggers mtime params`, so editing or updating
  a script never reruns existing outputs by itself; when a change affects
  results, say so in the changelog and rerun with `--forcerun`. Report
  templates, reference tables and other data files stay inputs. Named rule
  inputs use descriptive lowercase names.
- Give rules descriptive names that identify their calculation and output;
  update corresponding resource keys, profile references and tests together.
- Declare file dependencies under `input:`, generated files under `output:`,
  and individual named settings under `params:`. Lists and dictionaries may be
  passed directly to `script:` rules. Avoid generic JSON `context`/`effective`
  bundles. Use the supplied join/zoom YAML files as the configuration record;
  do not add a separate resolved-configuration snapshot.
- Keep rules readable and primarily declarative. Put substantial validation,
  selection and serialization logic in appropriately named helpers; do not
  hide simple path declarations behind unnecessary helper layers.
- Use established two-space indentation, local alignment, readable multiline
  directives and shell arguments, and short section comments. Compare directive
  order with adjacent historical rules rather than blindly reformatting all files.
- Rule names and ordering should communicate the analytical stages and their
  dependencies.
- Preserve logging, resources, environment choices, wildcard behavior and DAG
  dependencies. Keep `script:` where it solves a real transport/execution need;
  do not replace it with `shell:` merely for visual consistency.
- Any restructuring must preserve rerun behavior, tracked configuration, source
  isolation, optional outputs and the distinction between join and joined zoom.
- Keep .smk files flat and declarative. Configuration checks live in the
  _check_*_parameters() functions in scprocess_utils.py, not in rule files.
- Prefer unconditional rule definitions with optional targets controlled by the
  DAG, using empty lists where appropriate rather than if blocks around rules.
- Follow directive order input → output → params → threads → retries → resources
  → log → benchmark → conda → shell, preserving justified adjacent patterns.
- Shell log redirection starts with exec &>> {log}. Preserve scoped redirection
  for local Python execution and justified script: interfaces.
- Do not pass generic config_json bundles. Changing unrelated configuration
  must not force expensive upstream recomputation.

### Reports and documentation

Review reports independently from the website/reference documentation. The
explanatory text is for computational biologists. For each substantive output
section, assess whether it:

1. Provides biological context: what question the figure/table addresses and
   what its axes, groups, colours or summary represent.
2. Indicates success and failure: recognizable evidence of a useful result,
   warning signs, and limitations of interpretation. Distinguish a technical
   failure from a biologically plausible absence of signal; do not prescribe
   an attractive plot as proof of a valid analysis.
3. Briefly explains parameter adjustment: name the relevant configuration
   parameter, explain what it affects and when changing it may help. Verify
   names and behavior against the actual schema/code. If no adjustment can
   address the concern, say that rather than inventing a tuning suggestion.

These are content criteria, not a requirement to add three repetitive headings
to every plot. Prefer concise, connected explanations near the outputs.
Avoid explaining worker pools, serialization, caching mechanics, implementation
history, seeded display draws or source-code organization unless they change
how a computational biologist should interpret or use the result. Retain
necessary methodological details such as normalization, transformations and
scaling when they change the meaning of an axis or comparison. Compact method
notes may support the explanation; developer details belong in developer notes.

Use `resources/rmd_templates/cell_cycle.Rmd.template` as the reference for the
tone and level of detail of report text, and `scripts/cell_cycle.R` for the
structure of a report helper: one loader function and plot functions that take the
loaded data. The template loops over tab values itself, as marker_genes.Rmd.template
does, and calls one-tab helpers; `render_*` helpers for a whole set of tabs are optional.

Review figure captions, tab introductions, missing-result messages and prose
generated by R chunks as well as static Markdown. Include all report stages:
mapping, ambient removal, multiplexing, QC, HVGs, integration, cell cycle,
markers, annotation/training, join, zoom and index summaries. Evaluate each
according to its purpose rather than inserting boilerplate everywhere.

Reuse established integration.Rmd.template explanations for corresponding join
outputs, checking historical and related templates before drafting new text.
Match text to the actual plot: entropy guidance does not describe a composition
UMAP. Record the reused source section and any real gap during a report review.
The superseded agent-generated join-integration preview in the examples document
is historical evidence, not an approved style reference.

Keep reusable preparation and plotting functions in associated R helpers and
heavy calculations outside rendering. Validate representative rendered HTML after
report changes. Website, schema, CLI and Shiny text have their own audiences:
retain actionable setup, resource and dependency guidance where it belongs.
Check resources/mkdocs when functionality changes. Preserve the user's existing
cell-cycle introduction and unrelated edits during review.

## Key Patterns

- **Config access in scripts**: All scripts receive `snakemake.config` and `snakemake.params`; utilities are imported from `scprocess_utils.py` for consistent parameter resolution.
- **Chunked processing**: HVG detection and some QC steps process data in chunks to handle datasets with millions of cells.
- **Batch iteration**: Rules in `scprocess.smk` expand over `batches` defined in the project config, enabling parallel sample processing.
- **HTML reports**: Rendered via `render_htmls.smk` from R Markdown templates in `resources/rmd_templates/`; generated at QC, integration, and marker gene stages.
- **BPCells PCA**: Project integration and zoom use the shared streaming PCA in `bpcells_pca.R`. The join workflow uses it for disk-backed PCA (`int_pca_method: bpcells`, default) to handle datasets exceeding GPU memory. For joins, a separate rule converts the joint HDF5 count matrix to persistent compressed `uint32` native BPCells storage, which is copied to local `/tmp` for fast I/O. Per-gene centering/scaling stay lazy through BPCells operator transformations, and threaded `BPCells::svds()` performs the iterative SVD. The resulting PC embeddings are passed to Harmony on GPU.
- **Join rule separation**: `join_build_matrix` (expensive, loads h5ads) is separate from `join_build_coldata` (lightweight, reads barcodes from HDF5). This means changing `metadata_vars` only reruns coldata + render, not the full matrix assembly. PCA reads library sizes directly from the matrix via `BPCells::colSums()`, independent of coldata.
- **label_celltypes in rule all**: When a `label_celltypes` block is present in the config, its outputs are included in `rule all` automatically. The `save_cluster_names_file: true` option generates a `cluster_names_for_shiny_*.csv` at the `marker_genes:mkr_sel_res` resolution.
- **Checkpoints for label_celltypes**: `get_qc_sample_statistics` and `assign_prediction_chunks` are Snakemake checkpoints. `_get_labelling_chunks()` in `label_celltypes.smk` reads both outputs to find the QC-passing batches and group them into prediction chunks, which `run_*` rules predict and `merge_labels` combines. This allows label_celltypes to run in a single `scprocess run` invocation without requiring QC to have completed before DAG construction. Zooms and joins have their own chunk checkpoints (`zoom_assign_prediction_chunks`, `join_assign_prediction_chunks`).
- **FASTQ metadata caching**: `_get_fastqs()` writes per-library YAML cache files (`fastq_metadata_{lib}.yaml`) to the mapping output directory after resolving FASTQ files (from filesystem or Arvados). Subsequent runs load from cache, allowing FASTQ files to be deleted after mapping without breaking downstream rules. The `_check_fastq_dir_or_cache()` helper tolerates a missing `fastq_dir` when cached metadata exists.
- **R environment isolation**: `_clean_conda_env()` in the CLI sets `R_LIBS_SITE=""`, `R_LIBS_USER=""`, `BASILISK_USE_SYSTEM_DIR=0`, and `BASILISK_EXTERNAL_DIR` to prevent conda R from loading system packages and to store basilisk Python envs alongside Snakemake conda envs. R scripts that use `zellkonverter` via parallel workers (e.g. `marker_genes.R`) pre-initialize the basilisk env before `bplapply` to avoid race conditions.
- **Join label reuse**: The join workflow checks whether source projects already have label_celltypes outputs for the same labeller/model. If they do, naive predictions are extracted from the source labels instead of re-running celltypist/XGBoost — only projects without existing labels trigger fresh runs.
- **Shiny as a rule**: Shiny is invoked via `scprocess run -r shiny` or `scprocess join -r shiny` (not a separate subcommand). `shiny.smk` separates expensive `build_*_shiny_data` rules from lightweight `configure_*_shiny_app` rules; the CLI targets configuration, which depends on data generation only when analytical inputs are stale.
- **train_xgboost across contexts**: `train_xgboost` runs in three contexts (scprocess, join, zoom), each with different h5ad key construction. It only runs when requested with `-r train_xgboost` (project or join) or `-r train_xgboost --zoom NAME` (one project zoom; no `all`), never as part of `all`, `-r zoom` or join `all`. Every classifier has its own standalone report rendered from `train_xgboost.Rmd.template` (`render_html_train_xgboost`, `render_html_zoom_train_xgboost`, `join_render_html_train_xgboost`); project, zoom and join reports must not depend on training outputs. All three contexts run full-data prediction and `combine` before `specs`, and a `depth` evaluation (`*_train_xgboost_depth_evaluation`) feeding the report. The preparation rules pass explicit is_join context: false for project/project zoom and true for join/joined zoom. Do not infer this from batch_var. Project H5AD keys match directly; joined keys are project-qualified, preserving already-qualified integration values. All shell blocks must use the `train` subcommand (`python3 scripts/train_xgboost.py train ...`). Full-data evaluation reuses `label_celltypes.py xgboost_batches` for chunked prediction, with `combine` merging results and assigning train/validation/holdout/unlabeled split labels.
