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


def test_label_celltypes_is_not_a_zoom_setting():
    # a zoom shows the label_celltypes entries of its project (or join), so its schema has none
    with open(SCHEMA_F) as fh:
        schema = json.load(fh)
    jsonschema.validate(_zoom_cfg(), schema)

    entry = {"labeller": "celltypist", "model": "Mouse_Whole_Brain"}
    for label_celltypes in ([entry], "all"):
        with pytest.raises(jsonschema.ValidationError, match="label_celltypes"):
            jsonschema.validate({**_zoom_cfg(), "label_celltypes": label_celltypes}, schema)


def _parent_entries():
    return [
        {"labeller": "celltypist", "model": "A", "hi_res_cl": "RNA_snn_res.2", "min_cl_prop": 0.5,
         "label_specs_f": "/specs/A.csv", "coarse_label_specs_f": ""},
        {"labeller": "celltypist", "model": "B", "hi_res_cl": "RNA_snn_res.1", "min_cl_prop": 0.5,
         "label_specs_f": "", "coarse_label_specs_f": ""},
    ]


def _zoom_params(labels_source="clusters", int_res_ls=(0.5, 1, 2), **extra):
    zoom = {"labels_source": labels_source}
    zoom.update(extra)
    return {"z": {"zoom": zoom, "integration": {"int_res_ls": list(int_res_ls)}}}


def test_zoom_shows_every_parent_entry_with_its_settings():
    parent = _parent_entries()
    params = _zoom_params()

    entries = get_zoom_label_entries(params, parent, "z")

    # every entry of the project, in its order, with the project's settings
    assert [(e["model"], e["hi_res_cl"], e["min_cl_prop"], e["label_specs_f"]) for e in entries] == [
        ("A", "RNA_snn_res.2", 0.5, "/specs/A.csv"),
        ("B", "RNA_snn_res.1", 0.5, ""),
    ]
    assert get_zoom_label_entry(params, parent, "z", "celltypist", "A")["hi_res_cl"] == "RNA_snn_res.2"
    assert [p.split("/")[-1] for p in get_zoom_report_labels_fs(
        params, parent, "/p/zoom", "full", "d", "z")] == [
        "aggregated_labels_full_z_celltypist_A_d.csv.gz",
        "aggregated_labels_full_z_celltypist_B_d.csv.gz"]

    # the entries are copies: changing one does not change the project's entry
    entries[0]["min_cl_prop"] = 0.9
    assert parent[0]["min_cl_prop"] == 0.5


def test_zoom_of_a_project_without_entries_shows_no_labels():
    params = _zoom_params()

    assert get_zoom_label_entries(params, [], "z") == []
    assert get_zoom_report_labels_fs(params, [], "/p/zoom", "full", "d", "z") == []


def test_label_selected_zoom_lists_the_entry_that_defined_it_first():
    # selected by B: B first, then the other entries in the project's order
    params = _zoom_params("celltypist", model="B")
    assert [e["model"] for e in get_zoom_label_entries(params, _parent_entries(), "z")] == ["B", "A"]

    # selected by A, which is already first
    params = _zoom_params("celltypist", model="A")
    assert [e["model"] for e in get_zoom_label_entries(params, _parent_entries(), "z")] == ["A", "B"]


def test_zoom_label_entry_errors():
    # the labels that selected a zoom must come from an entry of label_celltypes
    unknown = _zoom_params("celltypist", model="C")
    with pytest.raises(ValueError, match="not an entry of label_celltypes"):
        get_zoom_label_entries(unknown, _parent_entries(), "z")

    # hi_res_cl of every entry must be a clustering of the zoom, which has its own int_res_ls
    # (entry B uses RNA_snn_res.1), and the message says how to fix it
    not_clustered = _zoom_params(int_res_ls=(0.5, 2))
    with pytest.raises(ValueError, match="not a clustering of the zoom") as error:
        get_zoom_label_entries(not_clustered, _parent_entries(), "z")
    assert "add its resolution to the zoom's int_res_ls" in str(error.value)
    assert "RNA_snn_res.0.5, RNA_snn_res.2" in str(error.value)

    with pytest.raises(ValueError, match="does not show"):
        get_zoom_label_entry(_zoom_params(), _parent_entries(), "z", "celltypist", "C")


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
