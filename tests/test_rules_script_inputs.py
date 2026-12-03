"""Scripts are not rule inputs: a changed script must not rerun existing outputs by itself."""
import re
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
RULE_FILES = sorted((ROOT / 'rules').glob('*.smk'))
DIRECTIVES = {'input', 'output', 'params', 'threads', 'retries', 'resources', 'log', 'benchmark',
  'conda', 'shell', 'script', 'run', 'message', 'priority', 'group', 'shadow', 'container'}
# a path in scripts/, or a name with 'script' in it (marker_script, hvgs_script_f, ...), or the old
# names of the train_xgboost.py inputs; not the r_scripts targets of rule all
SCRIPT_REFERENCE = re.compile(r'scripts/[\w.]+\.(?:R|py)\b|script(?!s)|\bplanner\b|\btrainer\b', re.I)


def _input_entries(path):
  """Lines of the input blocks of every rule of a rule file, with the rule name."""
  entries, rule, rule_indent, in_input = [], None, 0, False
  for line in path.read_text().split('\n'):
    rule_match = re.match(r'^(\s*)rule\s+(\w+)\s*:', line)
    if rule_match:
      rule, rule_indent, in_input = rule_match.group(2), len(rule_match.group(1)), False
      continue
    directive = re.match(r'^(\s*)(\w+)\s*:(.*)$', line)
    if rule and directive and len(directive.group(1)) == rule_indent + 2 and directive.group(2) in DIRECTIVES:
      in_input = directive.group(2) == 'input'
      line = directive.group(3) if in_input else ''
    if in_input and line.strip() and not line.strip().startswith('#'):
      entries.append((rule, line.strip()))
  return entries


@pytest.mark.parametrize('path', RULE_FILES, ids = [p.name for p in RULE_FILES])
def test_rules_do_not_list_scripts_as_inputs(path):
  scripts = [(rule, text) for rule, text in _input_entries(path) if SCRIPT_REFERENCE.search(text)]
  assert scripts == []


def test_input_parser_finds_inputs():
  # guard against a parser that passes because it finds nothing
  entries = _input_entries(ROOT / 'rules/hvgs.smk')
  assert any(rule == 'create_hvg_matrix' and 'clean_h5_f' in text for rule, text in entries)
