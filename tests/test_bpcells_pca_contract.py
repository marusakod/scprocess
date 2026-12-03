import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_project_and_zoom_default_to_bpcells_pca():
  for schema_name in ('config.schema.json', 'zoom.schema.json'):
    schema = json.loads((ROOT / 'resources' / 'schemas' / schema_name).read_text())
    pca_method = schema['properties']['integration']['properties']['int_pca_method']
    assert pca_method['default'] == 'bpcells'
    assert pca_method['enum'] == ['bpcells', 'in_memory']


def test_bpcells_pca_uses_lazy_scaled_matrix():
  script = (ROOT / 'scripts' / 'bpcells_pca.R').read_text()
  assert 'write_matrix_dir(mat_norm' in script
  assert 'mat_scaled <- (mat_norm - gene_means) / gene_sds' in script
  assert 'pca_matrix <- t(mat_scaled)' in script
  assert 'svd_result <- BPCells::svds(' in script
  assert 'threads = n_threads' in script
  assert '.check_svd_convergence(svd_result, n_dims)' in script
  assert 'sweep(svd_result$u, 2L, svd_result$d' in script
  assert 'irlba(' not in script
  assert 'as.matrix(mat_scaled)' not in script


def test_all_pca_rules_forward_allocated_threads():
  for filename, count in [('integration.smk', 2), ('zoom.smk', 1), ('join.smk', 1)]:
    rules = (ROOT / 'rules' / filename).read_text()
    assert len(re.findall(r'n_threads\s*=\s*\{threads\}', rules)) == count


def test_pca_environment_pins_native_residual_api_without_irlba():
  environment = (ROOT / 'envs/bpcells_pca/bpcells_pca.yaml').read_text()
  assert re.search(r'r-bpcells\s*==?\s*0\.3\.1', environment)
  assert 'r-irlba' not in environment


def test_primary_integration_has_persisted_clean_cell_boundary():
  rules = (ROOT / 'rules' / 'integration.smk').read_text()
  assert 'rule classify_additional_doublets:' in rules
  assert 'clean_cells_f = CLEAN_CELLS_F' in rules
  assert 'rule pca_singlets_only:' in rules
  assert re.search(r"cells_f\s*=\s*'\{input.clean_cells_f\}'", rules)
