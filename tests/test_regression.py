from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from conftest import CPDRAW, CPDRAW_V100

SVG = "{http://www.w3.org/2000/svg}"


def visual_signature(path: Path):
    """Return all SVG drawing content while excluding intentional metadata changes.

    The recursive tuple includes every element tag, sorted attribute, text node,
    and child order.  This is stricter than a pixel hash and detects changes to
    paths, coordinates, rotations, labels, fonts, colours, GC bars, region rings,
    canvas dimensions, and drawing order.
    """
    root = ET.parse(path).getroot()
    for metadata in list(root.findall(f"{SVG}metadata")):
        root.remove(metadata)

    def freeze(element: ET.Element):
        return (
            element.tag,
            tuple(sorted(element.attrib.items())),
            (element.text or "").strip(),
            tuple(freeze(child) for child in list(element)),
        )

    return freeze(root)


def test_v100_and_v101_have_identical_visual_svg(run_cpdraw, genbank: Path, tmp_path: Path):
    assert CPDRAW_V100.exists(), "the immutable v1.0.0 baseline script is required"

    old_base = tmp_path / "v100"
    new_base = tmp_path / "v101"
    common = (genbank, "--gc-bars", "72", "--show-scale")
    old = run_cpdraw(*common, "-o", old_base, script=CPDRAW_V100)
    new = run_cpdraw(*common, "-o", new_base, script=CPDRAW)
    assert old.returncode == 0, old.stderr
    assert new.returncode == 0, new.stderr

    old_svg = old_base.with_suffix(".svg")
    new_svg = new_base.with_suffix(".svg")
    assert visual_signature(old_svg) == visual_signature(new_svg)

    old_root = ET.parse(old_svg).getroot()
    new_root = ET.parse(new_svg).getroot()
    old_metadata = json.loads(old_root.find(f"{SVG}metadata").text)
    new_metadata = json.loads(new_root.find(f"{SVG}metadata").text)
    assert old_metadata["version"] == "1.0.0"
    assert new_metadata["version"] == "1.0.1"
    assert "input_file" in old_metadata
    assert "input_file" not in new_metadata
