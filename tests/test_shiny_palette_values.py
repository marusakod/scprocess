import pathlib
import sys

import pytest


SCRIPTS_DIR = pathlib.Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

from scprocess_utils import _check_metadata_palette_values, _metadata_level_as_text


def _config(tmp_path):
    meta_f = tmp_path / "metadata.csv"
    meta_f.write_text(
        "sample_id,tam_weeks,plate_pn,sex\n"
        "a,8.0,1000215,Male\nb,10.5,3000431,Female\nc,10.0,3000431,Male\n")
    return {"project": {"sample_metadata": str(meta_f)}}


def test_numeric_levels_are_compared_as_the_app_shows_them():
    assert [_metadata_level_as_text(value) for value in [8.0, 10.5, 3000431, "Male"]] == [
        "8", "10.5", "3000431", "Male"]


def test_palette_values_for_numeric_columns_are_accepted(tmp_path):
    palettes = {
        "tam_weeks": {"values": ["8", "10", "10.5"], "colours": ["#440154", "#21908C", "#FDE725"]},
        "plate_pn": {"values": ["1000215", "3000431"], "colours": ["#BDBDBD", "#636363"]},
        "sex": {"values": ["Female", "Male"], "colours": ["#E41A1C", "#377EB8"]},
    }

    _check_metadata_palette_values(
        {"metadata_palettes": palettes}, _config(tmp_path), ["tam_weeks", "plate_pn", "sex"], set())


def test_palette_values_missing_a_numeric_level_are_rejected(tmp_path):
    palettes = {"tam_weeks": {"values": ["8", "10"], "colours": ["#440154", "#FDE725"]}}

    with pytest.raises(ValueError, match="10.5"):
        _check_metadata_palette_values(
            {"metadata_palettes": palettes}, _config(tmp_path), ["tam_weeks"], set())


def test_palettes_for_combined_variables_are_not_ignored(tmp_path, recwarn):
    shiny_cfg = {
        "metadata_combns": [["sex", "plate_pn"]],
        "metadata_palettes": {
            "sex.plate_pn": {"colours": ["#E41A1C"]},
            "plate_pn.sex": {"colours": ["#377EB8"]},
            "sex.tam_weeks": {"colours": ["#4DAF4A"]}}}

    _check_metadata_palette_values(shiny_cfg, _config(tmp_path), ["tam_weeks", "plate_pn", "sex"], set())

    # only the pair that is not in metadata_combns is reported as ignored
    ignored = [str(w.message) for w in recwarn.list if "will be ignored" in str(w.message)]
    assert len(ignored) == 1 and "sex.tam_weeks" in ignored[0]
