from __future__ import annotations

import csv
import json
import xml.etree.ElementTree as ET
from pathlib import Path

from conftest import CPDRAW

SVG_NS = {"svg": "http://www.w3.org/2000/svg"}


def test_version(run_cpdraw):
    result = run_cpdraw("--version")
    assert result.returncode == 0
    assert result.stdout.strip().endswith("1.0.1")


def test_normal_genbank_creates_valid_svg(run_cpdraw, genbank: Path, tmp_path: Path):
    output = tmp_path / "normal"
    result = run_cpdraw(genbank, "-o", output, "--gc-bars", "72")
    assert result.returncode == 0, result.stderr

    svg_path = output.with_suffix(".svg")
    root = ET.parse(svg_path).getroot()
    assert root.tag == "{http://www.w3.org/2000/svg}svg"
    assert root.attrib["width"] == "1200"
    assert root.find("svg:g[@id='genes']", SVG_NS) is not None
    assert root.find("svg:g[@id='labels']", SVG_NS) is not None
    assert "Created:" in result.stdout


def test_metadata_has_provenance_without_local_filename(run_cpdraw, genbank: Path, tmp_path: Path):
    output = tmp_path / "metadata"
    result = run_cpdraw(genbank, "-o", output, "--gc-bars", "36")
    assert result.returncode == 0, result.stderr

    root = ET.parse(output.with_suffix(".svg")).getroot()
    metadata = root.find("svg:metadata[@id='cpDraw_metadata']", SVG_NS)
    assert metadata is not None and metadata.text
    payload = json.loads(metadata.text)
    assert payload["generator"] == "cpDraw"
    assert payload["version"] == "1.0.1"
    assert payload["record_id"] == "TEST0001"
    assert "input_file" not in payload


def test_label_report_is_opt_in_and_has_provenance(run_cpdraw, genbank: Path, tmp_path: Path):
    output = tmp_path / "report"
    result = run_cpdraw(genbank, "-o", output, "--gc-bars", "36", "--label-report")
    assert result.returncode == 0, result.stderr

    report = tmp_path / "report_label_report.csv"
    assert report.exists()
    with report.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert rows
    assert {row["program"] for row in rows} == {"cpDraw"}
    assert {row["version"] for row in rows} == {"1.0.1"}
    assert {row["legacy_program"] for row in rows} == {"plastome_draw"}


def test_core_helpers_can_be_imported_without_biopython_side_effects():
    import importlib.util

    spec = importlib.util.spec_from_file_location("cpdraw_under_test", CPDRAW)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    assert module.category("psaA", "CDS") == "photosystem I"
    assert module.category("trnH-GUG", "tRNA") == "transfer RNAs"
    feature = module.build_feature("rps12", "CDS", 1, [(10, 20), (200, 240)], trans_gap=100)
    assert feature["is_trans"] is True
    assert feature["label"] == "rps12*"
