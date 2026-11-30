import gzip
import json
import pathlib
import sys

import jsonschema
import polars as pl
import pytest


SCRIPTS_DIR = pathlib.Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

from label_celltypes import aggregate_predictions
from scprocess_utils import (
    _get_zoom_label_selection,
    get_zoom_label_entries,
    get_zoom_label_entry,
    get_zoom_parent_labels_f,
    get_zoom_report_labels_fs,
)


SCHEMA_F = pathlib.Path(__file__).resolve().parents[1] / "resources/schemas/zoom.schema.json"


def test_reaggregate_preaggregated_labels_against_zoom_clusters(tmp_path):
    labels_f = tmp_path / "parent_labels.csv.gz"
    integration_f = tmp_path / "zoom_integration.csv.gz"

    labels_df = pl.DataFrame({
        "model": ["test"] * 4,
        "sample_id": ["s1", "s1", "s2", "s2"],
        "cell_id": ["c1", "c2", "c3", "c4"],
        "hi_res_cl": ["parent1", "parent1", "parent2", "parent2"],
        "predicted_label_agg": ["old_A", "old_A", "old_B", "old_B"],
        "prop_hi_res_cl": [1.0, 1.0, 1.0, 1.0],
        "predicted_label_naive": ["A", "A", "B", "A"],
        "probability_naive": [0.9, 0.8, 0.7, 0.6],
    })
    with gzip.open(labels_f, "wb") as handle:
        labels_df.write_csv(handle)

    integration_df = pl.DataFrame({
        "cell_id": ["c1", "c2", "c3", "c4"],
        "sample_id": ["s1", "s1", "s2", "s2"],
        "RNA_snn_res.2": ["zoom1", "zoom2", "zoom2", "zoom2"],
    })
    with gzip.open(integration_f, "wb") as handle:
        integration_df.write_csv(handle)

    result = aggregate_predictions(
        [str(labels_f)], str(integration_f), "RNA_snn_res.2", 0.5, "sample_id"
    ).sort("cell_id")

    assert result["hi_res_cl"].to_list() == ["zoom1", "zoom2", "zoom2", "zoom2"]
    assert result["predicted_label_agg"].to_list() == ["A", "A", "A", "A"]
    assert result["prop_hi_res_cl"].to_list() == [1.0, 2 / 3, 2 / 3, 2 / 3]

    # a specification table with coarse labels adds grouped columns, e.g. A -> group_AB
    specs_f = tmp_path / "label_specs.csv"
    specs_f.write_text("label,coarse_label\nA,group_AB\nB,group_AB\n")
    grouped = aggregate_predictions(
        [str(labels_f)], str(integration_f), "RNA_snn_res.2", 0.5, "sample_id",
        label_specs_f = str(specs_f)
    ).sort("cell_id")
    assert grouped["coarse_predicted_label_naive"].to_list() == ["group_AB"] * 4
    assert grouped["coarse_predicted_label_agg"].to_list() == ["group_AB"] * 4

    # a table that only sets colours adds no grouped columns
    style_f = tmp_path / "style_specs.csv"
    style_f.write_text("label,colour\nA,#112233\nB,#445566\n")
    style_only = aggregate_predictions(
        [str(labels_f)], str(integration_f), "RNA_snn_res.2", 0.5, "sample_id",
        label_specs_f = str(style_f))
    assert "coarse_predicted_label_agg" not in style_only.columns


def test_save_cluster_names_requires_classifier_labels():
    with open(SCHEMA_F) as fh:
        schema = json.load(fh)
    zoom = {
        "zoom": {
            "name": "T_NK",
            "labels_source": "clusters",
            "labels_col": "RNA_snn_res.0.2",
            "sel_labels": ["0"],
            "save_cluster_names_file": True,
        }
    }

    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(zoom, schema)

    zoom["zoom"].update(labels_source="celltypist", model="Immune_All_Low")
    jsonschema.validate(zoom, schema)


def _zoom_cfg(**extra):
    cfg = {
        "name": "z",
        "labels_source": "clusters",
        "labels_col": "RNA_snn_res.0.5",
        "sel_labels": ["cl01"],
    }
    cfg.update(extra)
    return {"zoom": cfg}


def test_label_celltypes_block_schema():
    with open(SCHEMA_F) as fh:
        schema = json.load(fh)

    # several entries, with optional per-zoom settings, for any labels source
    entries = [
        {"labeller": "celltypist", "model": "Mouse_Whole_Brain", "hi_res_cl": "RNA_snn_res.1"},
        {"labeller": "scprocess", "model": "human_cns", "min_cl_prop": 0.3,
         "label_specs_f": "specs.csv", "coarse_label_specs_f": "coarse_specs.csv"},
    ]
    jsonschema.validate({**_zoom_cfg(), "label_celltypes": entries}, schema)

    # or every project entry
    jsonschema.validate({**_zoom_cfg(), "label_celltypes": "all"}, schema)
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate({**_zoom_cfg(), "label_celltypes": "some"}, schema)
    jsonschema.validate({**_zoom_cfg(labels_source="celltypist", model="M"),
                         "label_celltypes": entries[:1]}, schema)

    # labeller and model are needed, and nothing else (no min_cl_size, no save_cluster_names_file,
    # no label_map, which label_specs_f replaces)
    for bad_entry in [{"labeller": "celltypist"}, {"model": "M"},
                      {"labeller": "custom", "model": "M"},
                      {"labeller": "celltypist", "model": "M", "min_cl_size": 100},
                      {"labeller": "celltypist", "model": "M", "label_map": "map.csv"}]:
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate({**_zoom_cfg(), "label_celltypes": [bad_entry]}, schema)


def _parent_entries():
    return [
        {"labeller": "celltypist", "model": "A", "hi_res_cl": "RNA_snn_res.2", "min_cl_prop": 0.5,
         "label_specs_f": "/specs/A.csv", "coarse_label_specs_f": ""},
        {"labeller": "celltypist", "model": "B", "hi_res_cl": "RNA_snn_res.1", "min_cl_prop": 0.5,
         "label_specs_f": "", "coarse_label_specs_f": ""},
    ]


def _zoom_params(labels_source="clusters", overrides=(), int_res_ls=(0.5, 1, 2), **extra):
    zoom = {"labels_source": labels_source, "_label_overrides": list(overrides)}
    zoom.update(extra)
    return {"z": {"zoom": zoom, "integration": {"int_res_ls": list(int_res_ls)}}}


def test_all_selects_every_parent_entry():
    parent = _parent_entries()

    # 'all' lists each parent model once, so each is shown with the parent's settings
    assert _get_zoom_label_selection("all", parent, "zoom 'z'") == [
        {"labeller": "celltypist", "model": "A"}, {"labeller": "celltypist", "model": "B"}]
    params = _zoom_params(overrides=_get_zoom_label_selection("all", parent, "zoom 'z'"))
    assert [(e["model"], e["min_cl_prop"]) for e in get_zoom_label_entries(params, parent, "z")] == [
        ("A", 0.5), ("B", 0.5)]

    # a list is used as it is; 'all' needs entries in the parent config
    listed = [{"labeller": "celltypist", "model": "B"}]
    assert _get_zoom_label_selection(listed, parent, "zoom 'z'") == listed
    with pytest.raises(ValueError, match="needs label_celltypes entries"):
        _get_zoom_label_selection("all", [], "zoom 'z'")


def test_zoom_without_label_entries_shows_no_labels():
    params = _zoom_params()

    assert get_zoom_label_entries(params, _parent_entries(), "z") == []
    assert get_zoom_report_labels_fs(params, _parent_entries(), "/p/zoom", "full", "d", "z") == []


def test_cluster_zoom_shows_its_entries_with_zoom_settings_applied(tmp_path):
    # a zoom specification table replaces the project's for this zoom
    specs_f = tmp_path / "B_label_specs.csv"
    specs_f.write_text("label,coarse_label\nT cell,Immune\n")
    overrides = [
        {"labeller": "celltypist", "model": "B", "min_cl_prop": 0.2, "label_specs_f": str(specs_f)},
        {"labeller": "celltypist", "model": "A", "hi_res_cl": "RNA_snn_res.0.5"},
    ]
    params = _zoom_params(overrides=overrides)

    entries = get_zoom_label_entries(params, _parent_entries(), "z")

    # order follows the zoom's list; unset settings are inherited from the project's entry
    assert [(e["model"], e["hi_res_cl"], e["min_cl_prop"], e["label_specs_f"]) for e in entries] == [
        ("B", "RNA_snn_res.1", 0.2, str(specs_f)),
        ("A", "RNA_snn_res.0.5", 0.5, "/specs/A.csv"),
    ]
    assert get_zoom_label_entry(params, _parent_entries(), "z", "celltypist", "A")["hi_res_cl"] == "RNA_snn_res.0.5"
    assert [p.split("/")[-1] for p in get_zoom_report_labels_fs(
        params, _parent_entries(), "/p/zoom", "full", "d", "z")] == [
        "aggregated_labels_full_z_celltypist_B_d.csv.gz",
        "aggregated_labels_full_z_celltypist_A_d.csv.gz"]

    # the project's own entries are not changed
    assert _parent_entries()[1]["min_cl_prop"] == 0.5


def test_zoom_specs_are_checked(tmp_path):
    # a table without a label column is rejected when the zoom's entries are resolved
    specs_f = tmp_path / "A_label_specs.csv"
    specs_f.write_text("name,colour\nT cell,#112233\n")
    overrides = [{"labeller": "celltypist", "model": "A", "label_specs_f": str(specs_f)}]

    with pytest.raises(ValueError, match="must have a 'label' column"):
        get_zoom_label_entries(_zoom_params(overrides=overrides), _parent_entries(), "z")


def test_label_selected_zoom_always_shows_the_entry_that_defined_it():
    # no label_celltypes block: the defining entry, with the project's settings
    params = _zoom_params("celltypist", model="B")
    assert [e["model"] for e in get_zoom_label_entries(params, _parent_entries(), "z")] == ["B"]

    # the block can override it and add another entry; the defining entry stays first
    overrides = [{"labeller": "celltypist", "model": "A"},
                 {"labeller": "celltypist", "model": "B", "min_cl_prop": 0.1}]
    params = _zoom_params("celltypist", overrides=overrides, model="B")
    entries = get_zoom_label_entries(params, _parent_entries(), "z")
    assert [(e["model"], e["min_cl_prop"]) for e in entries] == [("B", 0.1), ("A", 0.5)]


def test_zoom_label_entry_errors():
    unknown = _zoom_params(overrides=[{"labeller": "celltypist", "model": "C"}])
    with pytest.raises(ValueError, match="got 0"):
        get_zoom_label_entries(unknown, _parent_entries(), "z")

    # hi_res_cl must be a clustering of the zoom, which has its own int_res_ls
    not_clustered = _zoom_params(overrides=[{"labeller": "celltypist", "model": "B"}], int_res_ls=(0.5,))
    with pytest.raises(ValueError, match="not a clustering of the zoom"):
        get_zoom_label_entries(not_clustered, _parent_entries(), "z")
    fixed = _zoom_params(overrides=[{"labeller": "celltypist", "model": "B", "hi_res_cl": "RNA_snn_res.0.5"}],
                         int_res_ls=(0.5,))
    assert get_zoom_label_entries(fixed, _parent_entries(), "z")[0]["hi_res_cl"] == "RNA_snn_res.0.5"

    with pytest.raises(ValueError, match="does not show"):
        get_zoom_label_entry(_zoom_params(), _parent_entries(), "z", "celltypist", "A")


def test_parent_predictions_file_for_an_entry():
    assert get_zoom_parent_labels_f("/proj", "short", "full", "2026-01-01", "celltypist", "M") == (
        "/proj/output/short_label_celltypes/labels_celltypist_model_M_full_2026-01-01.csv.gz")


def test_whole_parent_predictions_keep_only_the_zoom_cells(tmp_path):
    # c1-c4 are in the zoom; c5 and c6 belong to other clusters in the parent project
    labels_f = tmp_path / "parent_labels.csv.gz"
    integration_f = tmp_path / "zoom_integration.csv.gz"

    labels_df = pl.DataFrame({
        "model": ["test"] * 6,
        "sample_id": ["s1", "s1", "s2", "s2", "s1", "s2"],
        "cell_id": ["c1", "c2", "c3", "c4", "c5", "c6"],
        "predicted_label_naive": ["A", "A", "B", "A", "Z", "Z"],
        "probability_naive": [0.9, 0.8, 0.7, 0.6, 0.9, 0.9],
    })
    with gzip.open(labels_f, "wb") as handle:
        labels_df.write_csv(handle)

    integration_df = pl.DataFrame({
        "cell_id": ["c1", "c2", "c3", "c4"],
        "sample_id": ["s1", "s1", "s2", "s2"],
        "RNA_snn_res.2": ["zoom1", "zoom2", "zoom2", "zoom2"],
    })
    with gzip.open(integration_f, "wb") as handle:
        integration_df.write_csv(handle)

    result = aggregate_predictions(
        [str(labels_f)], str(integration_f), "RNA_snn_res.2", 0.5, "sample_id"
    ).sort("cell_id")

    assert result["cell_id"].to_list() == ["c1", "c2", "c3", "c4"]
    assert "Z" not in result["predicted_label_naive"].to_list()
    assert result["predicted_label_agg"].to_list() == ["A", "A", "A", "A"]
