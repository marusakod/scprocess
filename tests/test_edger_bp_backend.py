import unittest
import json
import re
from pathlib import Path


ROOT = Path(__file__).parents[1]
MARKER_GENES_R = ROOT / 'scripts' / 'marker_genes.R'
ADAPTER_R = ROOT / 'scripts' / 'marker_genes_edger_bp.R'
JOIN_RULES = ROOT / 'rules' / 'join.smk'
EQUIVALENCE_TEST = ROOT / 'tests' / 'test_marker_genes_edger_bp.R'
EDGER_BP_ENV = ROOT / 'envs' / 'rlibs_bpcells' / 'rlibs_bpcells.yaml'
JOIN_SCHEMA = ROOT / 'resources' / 'schemas' / 'join.schema.json'


class TestEdgerBpBackend(unittest.TestCase):
  def test_environment_uses_public_release_channel(self):
    source = EDGER_BP_ENV.read_text()
    self.assertIn(
      'https://raw.githubusercontent.com/marusakod/edger.bp/conda-channel',
      source,
    )
    self.assertTrue(re.search(r'r-edger-bp\s*==?\s*0\.1\.2\s*=?\s*r45_0', source))
    self.assertNotIn('edger.bp-work', source)
    self.assertNotIn('r-edger-bp=0.0.0.9000', source)

  def test_join_rule_loads_adapter(self):
    source = JOIN_RULES.read_text()
    self.assertIn(
      'marker_edger_bp_script = str(scprocess_dir / '
      '"scripts/marker_genes_edger_bp.R")',
      source,
    )
    self.assertIn("source('{input.marker_script}')", source)
    self.assertIn('rule join_make_pseudobulks:', source)
    self.assertIn('rule join_marker_genes_prep:', source)
    self.assertIn('rule join_calc_hvgs:', source)
    self.assertIn('rule join_marker_genes_calc:', source)
    self.assertNotIn('rule join_prepare_pseudobulks:', source)
    self.assertNotIn('rule join_marker_genes:', source)

  def test_renamed_marker_resource_overrides(self):
    from types import SimpleNamespace
    from scripts.scprocess_utils import prep_resource_params, get_resources

    schema = json.loads(JOIN_SCHEMA.read_text())['properties']['resources']['properties']
    for old in ('n_join_marker_genes', 'gb_join_marker_genes', 'mins_join_marker_genes',
                'gb_join_prepare_pseudobulks', 'mins_join_prepare_pseudobulks'):
      self.assertNotIn(old, schema)
    config = {'resources': {
      'gb_join_marker_genes_prep': 24, 'mins_join_marker_genes_prep': 120,
      'n_join_marker_genes_calc': 32, 'gb_join_marker_genes_calc': 64,
      'mins_join_marker_genes_calc': 720,
    }}
    params = prep_resource_params(config, ROOT)
    rules = SimpleNamespace(join_marker_genes_prep=object(), join_marker_genes_calc=object())
    for rule, memory, minutes in [('join_marker_genes_prep', 24, 120),
                                  ('join_marker_genes_calc', 64, 720)]:
      self.assertEqual(get_resources(params, rules, [], rule, 'memory', 1), memory * 1024)
      self.assertEqual(get_resources(params, rules, [], rule, 'time', 1), minutes)

  def test_split_rules_track_marker_adapter_as_an_input(self):
    source = JOIN_RULES.read_text()
    self.assertEqual(
      source.count('= marker_edger_bp_script'),
      4,
    )

  def test_join_marker_threads_are_configurable(self):
    source = JOIN_RULES.read_text()
    schema = json.loads(JOIN_SCHEMA.read_text())
    thread_schema = schema['properties']['resources']['properties'][
      'n_join_marker_genes_calc'
    ]
    self.assertEqual(thread_schema['default'], 8)
    self.assertEqual(thread_schema['minimum'], 1)
    self.assertIn(
      "threads: config['resources']['n_join_marker_genes_calc']",
      source,
    )

  def test_dispersion_cluster_setting_defaults_and_validation(self):
    from jsonschema import Draft7Validator
    from scripts.scprocess_utils import _get_default_config_from_schema

    for name in ('config', 'join', 'zoom'):
      with self.subTest(schema=name):
        schema = json.loads((ROOT / f'resources/schemas/{name}.schema.json').read_text())
        setting = schema['properties']['marker_genes']['properties']['mkr_dispersion_use_clusters']
        defaults = _get_default_config_from_schema(schema)
        self.assertIs(defaults['marker_genes']['mkr_dispersion_use_clusters'], True)
        validator = Draft7Validator(setting)
        for value in (True, False):
          self.assertTrue(validator.is_valid(value))
        for value in ('true', 'false', 0, 1, None):
          self.assertFalse(validator.is_valid(value))

    # Joined zooms inherit the join marker schema and fitting rule.
    schema = json.loads((ROOT / 'resources/schemas/join_zoom.schema.json').read_text())
    self.assertEqual(schema['properties']['marker_genes']['$ref'],
      'join.schema.json#/properties/marker_genes')

  def test_project_adjustment_is_optional_and_disabled_by_default(self):
    source = JOIN_RULES.read_text()
    adapter_source = ADAPTER_R.read_text()
    schema = json.loads(JOIN_SCHEMA.read_text())
    setting = schema['properties']['marker_genes']['properties'][
      'mkr_adjust_project_id'
    ]
    self.assertEqual(setting, {'type': 'boolean', 'default': False})
    self.assertIn(
      "config['marker_genes']['mkr_adjust_project_id']",
      source,
    )
    self.assertIn('adjust_project_id = FALSE', adapter_source)
    self.assertIn('stats::model.matrix(~ group)', adapter_source)
    self.assertIn('stats::model.matrix(~ selected)', adapter_source)
    self.assertIn('stats::model.matrix(~ project_id + group)', adapter_source)
    self.assertIn('stats::model.matrix(~ project_id + selected)', adapter_source)

  def test_forked_join_rules_cap_blas_threads(self):
    source = JOIN_RULES.read_text()
    adapter_source = ADAPTER_R.read_text()
    self.assertEqual(source.count('export OPENBLAS_NUM_THREADS=1'), 4)
    self.assertEqual(source.count('export MKL_NUM_THREADS=1'), 4)
    self.assertEqual(source.count('export OMP_NUM_THREADS=1'), 4)
    self.assertIn(
      'RhpcBLASctl::blas_set_num_threads(1L)',
      adapter_source,
    )
    self.assertIn(
      'RhpcBLASctl::omp_set_num_threads(1L)',
      adapter_source,
    )

  def test_pseudobulk_counts_remain_disk_backed_for_de(self):
    marker_source = MARKER_GENES_R.read_text()
    adapter_source = ADAPTER_R.read_text()
    self.assertNotIn('as.matrix(pb_one)', adapter_source)
    self.assertNotIn('calculate_marker_genes <-', marker_source)
    self.assertNotIn('use_bpcells', marker_source)
    self.assertIn('BPCells::write_matrix_dir(', adapter_source)
    self.assertIn('file.path(pb_dir, "counts_col")', adapter_source)
    self.assertIn('file.path(pb_dir, "counts_row")', adapter_source)
    self.assertIn('edger.bp::bp_ensure_storage_order(', adapter_source)
    self.assertIn('h5ad_batches = names(h5ad_paths)', adapter_source)
    self.assertIn('ok_cells = intersect(colnames(mat), int_dt$cell_id)', adapter_source)

  def test_join_pseudobulk_is_a_directory_output(self):
    source = JOIN_RULES.read_text()
    self.assertIn('pb_dir = directory(pb_dir)', source)
    self.assertIn('.bpcells"', source)
    self.assertNotIn('pb_f          = pb_f,', source)

  def test_preparation_is_persisted_without_mutating_pseudobulk_store(self):
    source = JOIN_RULES.read_text()
    adapter_source = ADAPTER_R.read_text()
    self.assertIn('prepared_coldata_f = pb_prepared_coldata_f', source)
    self.assertIn('prepared_rowdata_f = pb_prepared_rowdata_f', source)
    self.assertIn('norm_factor = prepared$norm.factors', adapter_source)
    self.assertIn('gene_id = rownames(prepared$counts)', adapter_source)
    self.assertNotIn('marker_keep = keep', adapter_source)

  def test_variability_ranking_is_blockwise_logcpm(self):
    source = ADAPTER_R.read_text()
    self.assertIn('calc_pseudobulk_variability_bpcells <- function(', source)
    self.assertIn('blocks = .bp_row_blocks(nrow(y), block_size)', source)
    self.assertIn('block = .bp_as_matrix(y[rows, , drop = FALSE])', source)
    self.assertIn('logcpm_var = variances', source)
    self.assertIn('"tmm_logcpm_variance"', source)
    self.assertNotIn('DESeq2::vst(', source)

  def test_report_uses_compact_plot_data_not_pseudobulk(self):
    source = JOIN_RULES.read_text()
    self.assertIn('rule join_marker_plot_data:', source)
    self.assertIn('pb_plot_data_f = pb_plot_data_f', source)
    self.assertNotIn("pb_f             = '{params.pb_f}'", source)

  def test_adapter_uses_public_streaming_api(self):
    source = ADAPTER_R.read_text()
    self.assertIn('edger.bp::bp_check_versions(error = TRUE)', source)
    self.assertIn('edger.bp::bp_prepare_dge(', source)
    self.assertIn('workers = n_cores', source)
    self.assertNotIn('prepare_workers', source)
    self.assertIn('edger.bp::bp_estimate_disp_stream(', source)
    self.assertIn('edger.bp::bp_glm_lrt(', source)
    self.assertIn('edger.bp::bp_glm_treat(', source)
    self.assertIn('stats::model.matrix(~ group)', source)
    self.assertIn('stats::model.matrix(~ selected)', source)
    self.assertIn('stats::p.adjust(out$PValue, method = "BH")', source)

  def test_expected_bpcells_dense_message_is_filtered_selectively(self):
    source = ADAPTER_R.read_text()
    self.assertIn('.without_bpcells_dense_message <- function(expr)', source)
    self.assertIn(
      '"Converting to a dense matrix may use excessive memory"',
      source,
    )
    self.assertIn('invokeRestart("muffleMessage")', source)
    self.assertNotIn('suppressMessages(', source)

  def test_dense_equivalence_fixture_is_present(self):
    source = EQUIVALENCE_TEST.read_text()
    self.assertIn('estimateDisp(dge, design = dispersion_design)', source)
    self.assertIn('glmQLFit(', source)
    self.assertIn('glmTreat(fit, coef = "selectedTRUE")$table', source)
    self.assertIn('all.equal(observed$PValue, expected$PValue', source)


if __name__ == '__main__':
  unittest.main()
