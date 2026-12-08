"""Every rule that renders the classifier report passes every argument render_html requires for it."""
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def _required_report_args():
  # req_names of the train_xgboost branch of get_sub_ls, e.g. ['your_name', 'affiliation', ...]
  text   = (ROOT / 'scripts/render_htmls.R').read_text()
  branch = text.split("sel_rule == 'train_xgboost'", 1)[1]
  match  = re.search(r'req_names\s*=\s*c\((.*?)\)', branch, re.S)
  assert match, "req_names not found in the train_xgboost branch of render_htmls.R"
  return re.findall(r"'(\w+)'", match.group(1))


def _report_rule_args():
  # arguments of the render_html() call in each rule whose input is the classifier report template
  rule_args = {}
  for smk_f in sorted((ROOT / 'rules').glob('*.smk')):
    blocks = re.split(r'^\s*rule (\w+):', smk_f.read_text(), flags = re.M)
    for rule_name, block in zip(blocks[1::2], blocks[2::2]):
      if 'train_xgboost.Rmd.template' not in block:
        continue
      call = block.split('render_html(', 1)[1].split(')"', 1)[0]
      rule_args[rule_name] = set(re.findall(r'^\s*(\w+)\s*=', call, re.M))
  return rule_args


def test_every_classifier_report_rule_passes_the_required_arguments():
  required  = _required_report_args()
  rule_args = _report_rule_args()
  assert set(rule_args) == {'render_html_train_xgboost', 'join_render_html_train_xgboost',
    'render_html_zoom_train_xgboost'}
  for rule_name, args in rule_args.items():
    missing = [name for name in required if name not in args]
    assert not missing, f'{rule_name} does not pass {missing} to render_html'
