from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[1]
CPDRAW = ROOT / "cpdraw.py"
CPDRAW_V100 = ROOT / "tests" / "baselines" / "cpdraw_v1_0_0.py"


def write_genbank(path: Path, *, hostile: bool = False) -> Path:
    sequence = Seq(("ATGCGTAC" * 1500)[:12000])
    organism = "Testus plastidicus"
    if hostile:
        organism = 'Bad </text><script id="injected">alert(1)</script>'
    record = SeqRecord(
        sequence,
        id="TEST0001",
        name="TEST0001",
        description="Synthetic chloroplast regression record",
        annotations={"molecule_type": "DNA", "organism": organism},
    )
    names = ["psaA", "rbcL", "trnH-GUG", "rrn16"]
    if hostile:
        names = ["=1+1", "+cmd", "-2+3", "@SUM(A1:A2)"]
    record.features = [
        SeqFeature(SimpleLocation(300, 1300, strand=1), type="CDS", qualifiers={"gene": [names[0]]}),
        SeqFeature(SimpleLocation(2100, 3300, strand=-1), type="CDS", qualifiers={"gene": [names[1]]}),
        SeqFeature(SimpleLocation(4200, 4300, strand=1), type="tRNA", qualifiers={"gene": [names[2]]}),
        SeqFeature(SimpleLocation(5200, 6700, strand=-1), type="rRNA", qualifiers={"gene": [names[3]]}),
        SeqFeature(
            CompoundLocation([
                SimpleLocation(7400, 7600, strand=1),
                SimpleLocation(7900, 8200, strand=1),
            ]),
            type="CDS",
            qualifiers={"gene": ["rps12"]},
        ),
        SeqFeature(SimpleLocation(0, 7000), type="misc_feature", qualifiers={"note": ["large single copy LSC"]}),
        SeqFeature(SimpleLocation(7000, 8500), type="repeat_region", qualifiers={"note": ["inverted repeat A IRA"]}),
        SeqFeature(SimpleLocation(8500, 10500), type="misc_feature", qualifiers={"note": ["small single copy SSC"]}),
        SeqFeature(SimpleLocation(10500, 12000), type="repeat_region", qualifiers={"note": ["inverted repeat B IRB"]}),
    ]
    SeqIO.write(record, path, "genbank")
    return path


@pytest.fixture
def genbank(tmp_path: Path) -> Path:
    return write_genbank(tmp_path / "sample.gb")


@pytest.fixture
def hostile_genbank(tmp_path: Path) -> Path:
    return write_genbank(tmp_path / "hostile.gb", hostile=True)


@pytest.fixture
def run_cpdraw():
    def run(
        *args: object,
        script: Path = CPDRAW,
        cwd: Path | None = None,
        check: bool = False,
    ) -> subprocess.CompletedProcess[str]:
        command = [sys.executable, str(script), *(str(arg) for arg in args)]
        return subprocess.run(
            command,
            cwd=cwd or ROOT,
            text=True,
            capture_output=True,
            check=check,
            timeout=60,
        )

    return run
