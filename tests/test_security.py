from __future__ import annotations

import csv
import json
import os
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

SVG_NS = {"svg": "http://www.w3.org/2000/svg"}


def test_csv_formula_prefixes_are_neutralized(run_cpdraw, hostile_genbank: Path, tmp_path: Path):
    output = tmp_path / "safe_csv"
    report = tmp_path / "labels.csv"
    result = run_cpdraw(
        hostile_genbank, "-o", output, "--gc-bars", "36", "--label-report", report
    )
    assert result.returncode == 0, result.stderr

    with report.open(encoding="utf-8-sig", newline="") as stream:
        genes = [row["gene"] for row in csv.DictReader(stream)]
    dangerous = ("=", "+", "-", "@")
    assert not any(gene.lstrip().startswith(dangerous) for gene in genes)
    assert {"'=1+1", "'+cmd", "'-2+3", "'@SUM(A1:A2)"}.issubset(set(genes))


def test_svg_text_is_escaped_and_cannot_create_script_elements(
    run_cpdraw, hostile_genbank: Path, tmp_path: Path
):
    output = tmp_path / "safe_svg"
    result = run_cpdraw(hostile_genbank, "-o", output, "--gc-bars", "36")
    assert result.returncode == 0, result.stderr

    svg_path = output.with_suffix(".svg")
    raw = svg_path.read_text(encoding="utf-8")
    root = ET.fromstring(raw)
    assert root.findall(".//svg:script", SVG_NS) == []
    assert "&lt;script" in raw


def test_existing_output_requires_force(run_cpdraw, genbank: Path, tmp_path: Path):
    output = tmp_path / "protected"
    svg = output.with_suffix(".svg")
    svg.write_text("KEEP", encoding="utf-8")

    denied = run_cpdraw(genbank, "-o", output, "--gc-bars", "36")
    assert denied.returncode != 0
    assert "--force" in denied.stderr
    assert svg.read_text(encoding="utf-8") == "KEEP"

    replaced = run_cpdraw(genbank, "-o", output, "--gc-bars", "36", "--force")
    assert replaced.returncode == 0, replaced.stderr
    assert svg.read_text(encoding="utf-8").startswith("<svg")


def test_symbolic_link_output_is_rejected_even_with_force(run_cpdraw, genbank: Path, tmp_path: Path):
    target = tmp_path / "target.txt"
    target.write_text("KEEP", encoding="utf-8")
    output = tmp_path / "linked"
    link = output.with_suffix(".svg")
    try:
        link.symlink_to(target)
    except (OSError, NotImplementedError) as exc:
        pytest.skip(f"symbolic links are unavailable: {exc}")

    result = run_cpdraw(genbank, "-o", output, "--gc-bars", "36", "--force")
    assert result.returncode != 0
    assert "symbolic link" in result.stderr
    assert target.read_text(encoding="utf-8") == "KEEP"


def test_hard_link_output_is_rejected_even_with_force(run_cpdraw, genbank: Path, tmp_path: Path):
    target = tmp_path / "target.txt"
    target.write_text("KEEP", encoding="utf-8")
    output = tmp_path / "hardlinked"
    link = output.with_suffix(".svg")
    try:
        os.link(target, link)
    except (OSError, NotImplementedError) as exc:
        pytest.skip(f"hard links are unavailable: {exc}")

    result = run_cpdraw(genbank, "-o", output, "--gc-bars", "36", "--force")
    assert result.returncode != 0
    assert "hard link" in result.stderr
    assert target.read_text(encoding="utf-8") == "KEEP"


@pytest.mark.parametrize(
    "option,value",
    [
        ("--size", "0"),
        ("--font-size", "nan"),
        ("--block-outline-width", "-1"),
        ("--collision-angle-step", "inf"),
        ("--gc-bars", "0"),
        ("--gc-bars", "20001"),
        ("--gc-window", "0"),
    ],
)
def test_invalid_numeric_options_fail_cleanly(
    run_cpdraw, genbank: Path, tmp_path: Path, option: str, value: str
):
    result = run_cpdraw(genbank, "-o", tmp_path / "invalid", option, value)
    assert result.returncode != 0
    assert "error:" in result.stderr.lower()
    assert not (tmp_path / "invalid.svg").exists()


def test_input_and_output_paths_must_not_collide(run_cpdraw, genbank: Path, tmp_path: Path):
    result = run_cpdraw(
        genbank,
        "-o",
        tmp_path / "map",
        "--label-report",
        genbank,
        "--gc-bars",
        "36",
        "--force",
    )
    assert result.returncode != 0
    assert "input path" in result.stderr
    # A parseable GenBank input proves the collision check did not overwrite it.
    assert "LOCUS" in genbank.read_text(encoding="utf-8")


def test_svg_and_csv_paths_must_be_distinct(run_cpdraw, genbank: Path, tmp_path: Path):
    output = tmp_path / "same"
    result = run_cpdraw(
        genbank,
        "-o",
        output,
        "--label-report",
        output.with_suffix(".svg"),
        "--gc-bars",
        "36",
    )
    assert result.returncode != 0
    assert "must be different" in result.stderr
    assert not output.with_suffix(".svg").exists()


def test_malformed_genbank_fails_without_traceback(run_cpdraw, tmp_path: Path):
    bad = tmp_path / "broken.gb"
    bad.write_text("this is not GenBank\n", encoding="utf-8")
    result = run_cpdraw(bad, "-o", tmp_path / "broken", "--gc-bars", "36")
    assert result.returncode != 0
    assert "could not parse GenBank" in result.stderr
    assert "Traceback" not in result.stderr
