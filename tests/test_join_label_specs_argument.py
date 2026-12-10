"""Run the production aggregation rule without a label specification table and with one whose path has a space."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('specs_name', [None, 'label specs.csv'])
def test_join_merge_label_specs_argument(tmp_path, specs_name):
  rules = (ROOT / 'rules/join.smk').read_text()
  body = rules.split('rule join_merge_labels:', 1)[1].split(
    'rule join_save_cluster_names:', 1)[0]
  (tmp_path / 'scripts').mkdir()
  # A tiny CLI checks the actual shell arguments without running classification.
  (tmp_path / 'scripts/label_celltypes.py').write_text('''import argparse
import json
from pathlib import Path
p = argparse.ArgumentParser()
p.add_argument('--label_specs_f')
p.add_argument('--agg_f')
a, other = p.parse_known_args()
Path(a.agg_f).write_text(json.dumps(a.label_specs_f))
''')
  for name in ('pred.csv', 'integration.csv'):
    (tmp_path / name).touch()
  entry = {'hi_res_cl': 'RNA_snn_res.2', 'min_cl_prop': 0.2}
  entry['label_specs_f'] = specs_name or ''
  if specs_name:
    (tmp_path / specs_name).touch()
  (tmp_path / 'rules').mkdir()
  (tmp_path / 'envs').symlink_to(ROOT / 'envs', target_is_directory=True)
  snakefile = tmp_path / 'rules/Snakefile'
  snakefile.write_text(f'''scprocess_dir = {str(tmp_path)!r}
config = {{'resources': {{'retries': 0}}}}
join_lbl_dir, JOIN_TAG, DATE_STAMP = 'output', 'test', 'date'
logs_dir, benchmark_dir = 'logs', 'benchmarks'
joint_integration_f = 'integration.csv'
RESOURCE_PARAMS = {{}}
def _get_labeller_entry(*args): return {entry!r}
def _join_merge_labels_inputs(wildcards): return ['pred.csv']
def get_resources(*args): return 1000
rule join_merge_labels:{body}
''')
  target = 'output/labels_celltypist_model_test_test_date.csv.gz'
  env = {k: v for k, v in os.environ.items() if not k.startswith('SNAKEMAKE_')}
  env['XDG_CACHE_HOME'] = str(tmp_path / 'cache')
  env['PATH'] = str(Path(sys.executable).parent) + os.pathsep + env['PATH']
  run = subprocess.run([
    sys.executable, '-m', 'snakemake', '--snakefile', str(snakefile),
    '--directory', str(tmp_path), '--cores', '1', '--executor', 'local',
    '--profile', 'none', '--workflow-profile', 'none', '--nolock', target,
  ], text=True, capture_output=True, timeout=45, env=env)
  assert run.returncode == 0, run.stdout + run.stderr
  # without a table the argument is passed empty, which means no table
  assert json.loads((tmp_path / target).read_text()) == (specs_name or '')
