"""The Arvados host comes from the setup config; the code names no organisation or cluster."""
import json
import os
import pathlib
import re
import subprocess
import sys
import types

import jsonschema
import pytest
import yaml

from scripts import mapping
from scripts import scprocess_utils as utils


ROOT            = pathlib.Path(__file__).resolve().parents[1]
SETUP_SCHEMA_F  = ROOT / 'resources/schemas/setup.schema.json'
CONFIG_SCHEMA_F = ROOT / 'resources/schemas/config.schema.json'

USER    = {'profile_template': 'slurm_default', 'profile_name': 'p'}
ARVADOS = {'arv_instance': 'abcde', 'arv_host': 'api.abcde.example.com'}
UUID    = 'abcde-4zz18-0123456789abcde'


# ---- setup config

def _check_setup(arvados = None):
  setup = {'user': dict(USER)}
  if arvados is not None:
    setup['arvados'] = arvados
  return utils.check_setup_config(setup, SETUP_SCHEMA_F, ROOT)


def test_setup_without_arvados_section_stays_without_one():
  # a schema default must not create a section that then lacks arv_host
  assert 'arvados' not in _check_setup()


def test_setup_arvados_section_has_instance_and_host():
  assert _check_setup(ARVADOS)['arvados'] == ARVADOS


@pytest.mark.parametrize('arvados,message', [
  ({'arv_instance': 'abcde'}, "'arv_host' is a required property"),
  ({'arv_host': 'api.abcde.example.com'}, "'arv_instance' is a required property"),
  ({}, 'is a required property'),
  ({'arv_instance': '', 'arv_host': 'api.abcde.example.com'}, 'should be non-empty'),
  ({'arv_instance': 'abcde', 'arv_host': 'https://api.abcde.example.com'}, 'does not match'),
])
def test_invalid_setup_arvados_section_is_reported(capsys, arvados, message):
  with pytest.raises(SystemExit):
    _check_setup(arvados)
  captured = capsys.readouterr()
  assert message in captured.out + captured.err


# ---- check of the UUIDs against the setup

def _write_setup(scdata_dir, arvados = ARVADOS):
  setup = {'user': USER}
  if arvados is not None:
    setup['arvados'] = arvados
  (scdata_dir / 'scprocess_setup.yaml').write_text(yaml.safe_dump(setup))
  return scdata_dir


def _config(uuids = None, hto_uuids = None):
  project      = {} if uuids is None else {'arv_uuids': uuids}
  multiplexing = {} if hto_uuids is None else {'arv_uuids': hto_uuids}
  return {'project': project, 'multiplexing': multiplexing}


def test_setup_arvados_settings_are_added_to_the_config(tmp_path):
  config = utils._check_arvados_parameters(_config([UUID]), _write_setup(tmp_path))
  assert config['arvados'] == ARVADOS


@pytest.mark.parametrize('config', [
  _config(['other-4zz18-0123456789abcde']),
  _config([UUID], ['other-4zz18-0123456789abcde']),
  # a cluster is the whole first part of the UUID, not any prefix of it
  _config(['abc-4zz18-0123456789abcde']),
  _config(['abcdef-4zz18-0123456789abcde']),
])
def test_uuids_must_come_from_the_cluster_of_the_setup(tmp_path, config):
  with pytest.raises(ValueError, match="does not start with the arv_instance 'abcde'"):
    utils._check_arvados_parameters(config, _write_setup(tmp_path))


def test_hto_uuids_of_the_same_cluster_are_accepted(tmp_path):
  config = utils._check_arvados_parameters(_config(None, [UUID]), _write_setup(tmp_path))
  assert config['arvados'] == ARVADOS


def test_uuids_need_an_arvados_section(tmp_path):
  with pytest.raises(ValueError, match='no arvados section'):
    utils._check_arvados_parameters(_config([UUID]), _write_setup(tmp_path, arvados = None))


def test_missing_setup_file_is_only_an_error_for_uuids(tmp_path):
  # no setup file used to fail with an unbound variable
  assert 'arvados' not in utils._check_arvados_parameters(_config(), tmp_path)
  with pytest.raises(ValueError, match='no arvados section'):
    utils._check_arvados_parameters(_config([UUID]), tmp_path)


# ---- project config

def _errors(config):
  schema = json.loads(CONFIG_SCHEMA_F.read_text())
  return [e.message for e in jsonschema.Draft202012Validator(schema).iter_errors(config)]


def _project_config(**project):
  base = {'proj_dir': '/p', 'full_tag': 'a', 'short_tag': 'a', 'your_name': 'n',
    'affiliation': 'x', 'date_stamp': '2026-01-01', 'sample_metadata': 'm.csv'}
  return {'project': {**base, **project}}


def test_project_config_takes_arv_uuids_without_an_instance():
  assert [e for e in _errors(_project_config(arv_uuids = [UUID])) if 'arv' in e] == []


def test_project_config_still_accepts_an_ignored_arv_instance():
  # existing configs have it, and the mapping rules keep reading it so that their params do not change
  assert [e for e in _errors(_project_config(arv_uuids = [UUID], arv_instance = 'abcde')) if 'arv' in e] == []


def test_hto_uuids_are_not_tied_to_one_cluster_by_the_schema():
  config = {**_project_config(fastq_dir = '/f'),
    'multiplexing': {'demux_type': 'hto', 'arv_uuids': ['other-4zz18-0123456789abcde']}}
  assert [e for e in _errors(config) if 'arv_uuids' in e] == []


# ---- the host is used as given

class _FakeArvados:
  """Stands in for the arvados package and records how its API is opened."""
  def __init__(self):
    self.calls      = []
    self.collection = types.SimpleNamespace(Collection = lambda uuid, api_client = None: ('collection', uuid))

  def api(self, version, **kwargs):
    self.calls.append(kwargs)
    return object()


def test_download_opens_the_api_at_the_configured_host(monkeypatch, tmp_path):
  fake = _FakeArvados()
  monkeypatch.setattr(mapping, 'arvados', fake)
  monkeypatch.setattr(mapping, '_download_file_multithreaded', lambda *args, **kwargs: None)
  monkeypatch.setenv('ARVADOS_API_TOKEN', 'token-1')

  mapping._download_arvados_file_as_tempfile(
    UUID, 'api.abcde.example.com', 'f.fastq.gz', str(tmp_path), 'run', 0, 'R1', 2)

  assert fake.calls[0]['host'] == 'api.abcde.example.com'
  assert fake.calls[0]['token'] == 'token-1'


def test_fastq_listing_opens_the_api_at_the_configured_host(monkeypatch):
  fake = _FakeArvados()
  monkeypatch.setitem(sys.modules, 'arvados', fake)
  monkeypatch.setenv('ARVADOS_API_TOKEN', 'token-1')

  result = utils._list_fastq_files_arvados([], 'api.abcde.example.com')

  assert fake.calls[0]['host'] == 'api.abcde.example.com'
  assert result == {'wheres': [], 'fastqs': [], 'fastq_sizes': []}


# ---- nothing is named in the code

@pytest.mark.parametrize('path', [
  'scripts/mapping.py', 'scripts/scprocess_utils.py', 'scprocess',
  'resources/schemas/config.schema.json', 'resources/schemas/setup.schema.json',
  'rules/mapping.smk', 'rules/hto.smk', 'rules/flex.smk', 'rules/scprocess.smk'])
def test_code_names_no_organisation_or_cluster(path):
  text = (ROOT / path).read_text()
  assert 'roche' not in text.lower()
  assert 'arkau' not in text


@pytest.mark.parametrize('rule_f', ['mapping.smk', 'hto.smk', 'flex.smk'])
def test_mapping_rules_pass_the_host_without_changing_their_params(rule_f):
  # a rule param is part of Snakemake's rerun trigger, so a new or different param would rerun the
  # mapping of existing projects: the param keeps its name and value (the cluster of the setup, as
  # the project config had it) and the host is passed as the global ARV_HOST
  text = (ROOT / 'rules' / rule_f).read_text()
  assert re.search(r"^\s*arv_instance  = config\['project'\].get\('arv_instance', \"\"\),$", text, re.M)
  assert not re.search(r'^\s*arv_host\s*=', text, re.M)
  assert 'if [[ "{ARV_HOST}" != "" ]]; then' in text
  assert 'ARV_ARG="--arv_host {ARV_HOST}"' in text
  assert '--arv_instance' not in text


def test_arv_host_global_comes_from_the_setup_config():
  text = (ROOT / 'rules/scprocess.smk').read_text()
  assert "ARV_HOST            = config.get('arvados', {}).get('arv_host', '')" in text


# ---- new projects

def test_newproj_config_has_no_arvados_instance(tmp_path):
  scdata = tmp_path / 'scdata'
  scdata.mkdir()
  setup  = {'user': {**USER, 'your_name': 'Test User', 'affiliation': 'Somewhere'}, 'arvados': ARVADOS}
  (scdata / 'scprocess_setup.yaml').write_text(yaml.safe_dump(setup))
  work   = tmp_path / 'work'
  work.mkdir()

  subprocess.run([sys.executable, str(ROOT / 'scprocess'), 'newproj', 'p1', '-w', str(work), '-c', 'sc'],
    check = True, capture_output = True, text = True, timeout = 120,
    env = {**os.environ, 'SCPROCESS_DATA_DIR': str(scdata)})

  config_text = (work / 'p1' / 'config-p1.yaml').read_text()
  assert 'arv_instance' not in config_text and 'arv_host' not in config_text
  assert 'Test User' in config_text


# ---- the main mapping rule, in a Snakemake dry run

def _dry_run_mapping(tmp_path, arvados = None):
  config = {
    'multiplexing': {'demux_type': 'none'},
    'mapping_af': {'alevin_fry_home': '/af_home', 'af_index_dir': '/af_index', 'wl_lu_f': '/wl_lu.csv',
      'probeset_f': '/probes.csv', 'probe_bcs_f': '/probe_bcs.txt'},
    'project': {'sample_metadata': str(tmp_path / 'samples.csv')},
    'resources': {'retries': 0, 'n_run_mapping': 2, 'n_run_mapping_flex': 2}}
  if arvados is not None:
    config['arvados'] = arvados
  lib_params = {'lib1': {'mapping_af': {'af_chemistry': '10xv3', 'expected_ori': 'fw',
    'gex_whitelist_f': '/wl.txt', 'where': UUID, 'R1_fs': ['r1.fq'], 'R2_fs': ['r2.fq'], 'geometry': ''}}}

  snakefile = tmp_path / 'Snakefile'
  snakefile.write_text(f'''
config = {config!r}
scprocess_dir = {str(ROOT)!r}
ARV_HOST = config.get('arvados', {{}}).get('arv_host', '')
IS_FLEX, af_dir, lib_pool_dir, af_rna_dir = False, "af", "", ""
DATE_STAMP, logs_dir, benchmark_dir, RUN_VAR = "date", "logs", "benchmarks", "sample_id"
LIB_PARAMS, RUN_PARAMS, RUNS_TO_LIBS, LIBS = {lib_params!r}, {{}}, {{}}, ["lib1"]
RESOURCE_PARAMS = {{}}
def get_resources(*args):
    return 1000
include: {str(ROOT / 'rules/mapping.smk')!r}
''')
  env = {k: v for k, v in os.environ.items() if not k.startswith('SNAKEMAKE_')}
  env['XDG_CACHE_HOME'] = str(tmp_path / 'cache')
  result = subprocess.run([
    sys.executable, '-m', 'snakemake', '--snakefile', str(snakefile), '--directory', str(tmp_path),
    '--dry-run', '--printshellcmds', '--cores', '2', '--executor', 'local', '--profile', 'none',
    '--workflow-profile', 'none', '--nolock', 'af/af_lib1/af_quant/alevin/quants_mat_cols.txt'],
    text = True, capture_output = True, timeout = 60, env = env)
  output = result.stdout + result.stderr
  assert result.returncode == 0, output
  return output


def test_main_mapping_gets_the_arvados_host_of_the_setup(tmp_path):
  output = _dry_run_mapping(tmp_path, {'arv_instance': 'abcde', 'arv_host': 'api.abcde.example.com'})
  assert 'if [[ "api.abcde.example.com" != "" ]]; then' in output
  assert 'ARV_ARG="--arv_host api.abcde.example.com"' in output


def test_main_mapping_without_an_arvados_section_is_not_arvados(tmp_path):
  output = _dry_run_mapping(tmp_path)
  assert 'if [[ "" != "" ]]; then' in output

