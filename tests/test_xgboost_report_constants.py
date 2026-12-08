"""Numbers that the classifier report states or uses must match the training code that defines them."""
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def _constant(path, name):
  text  = (ROOT / path).read_text()
  match = re.search(rf'^{name}\s*=\s*(.+?)\s*(?:#.*)?$', text, re.M)
  assert match, f'{name} not found in {path}'
  return eval(match.group(1))


def test_depth_evaluation_numbers_of_the_report_match_the_training():
  for report_name, training_name in [
      ('XGBOOST_DEPTH_EVALUATION_CELLS_PER_LABEL', 'DEPTH_EVALUATION_CELLS_PER_LABEL'),
      ('XGBOOST_DEPTH_EVALUATION_MIN_UMIS', 'DEPTH_EVALUATION_MIN_UMIS')]:
    assert _constant('scripts/train_xgboost.R', report_name) == _constant('scripts/train_xgboost.py', training_name)


def test_depth_of_the_report_confusion_matrix_is_an_evaluated_depth():
  report_umis   = _constant('scripts/train_xgboost.R', 'XGBOOST_DEPTH_CONFUSION_UMIS')
  evaluated_umis = _constant('scripts/train_xgboost.py', 'DEPTH_EVALUATION_UMIS')
  assert report_umis in evaluated_umis


def test_report_template_states_no_depth_numbers_of_its_own():
  template = (ROOT / 'resources/rmd_templates/train_xgboost.Rmd.template').read_text()
  assert 'Up to 200 cells' not in template
  assert '2,000' not in template
