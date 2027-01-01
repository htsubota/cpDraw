# cpDraw

**cpDraw v1.0.1** is a stand-alone Python command-line program for generating editable circular plastid genome maps from annotated GenBank files. It runs locally and produces SVG output without requiring a web server.

cpDraw was developed from the former `plastome_draw` codebase. SVG metadata and optional diagnostic CSV files preserve the lineage as `plastome_draw v1.1.8`.

## Main features

- Circular plastid genome maps from annotated GenBank files
- Gene blocks displayed according to transcriptional orientation
- LSC, SSC, IRA, and IRB labels when recognizable annotations are present
- Multipart and trans-spliced feature handling
- Suppression of redundant labels from overlapping GenBank annotations
- Asterisks for multipart or spliced features
- Optional pseudogene prefix (`psi`)
- Automatic gene-label placement and leader-line routing
- GC-content display on a 0–100% radial scale
- Solid 50% GC reference circle and dashed genome-wide mean-GC circle
- Optional genomic ruler with 1-kb ticks, 5-kb medium ticks, and 10-kb labels
- Editable SVG output with embedded provenance metadata
- Optional label-placement diagnostic CSV

<img width="500" height="500" alt="example" src="https://github.com/user-attachments/assets/ff85e542-af1f-45a9-9afd-b14da8f9eb29" />

## Requirements

- Python 3
- Biopython

Install Biopython with:

```bash
python -m pip install biopython
```

On Windows, the following command may also be used:

```bash
py -m pip install biopython
```

cpDraw creates SVG output only. CairoSVG, Cairo, Poppler, and `pdftops` are not required.

## Installation

Download `cpdraw.py` and place it in a working directory. Confirm that the program starts correctly:

```bash
python cpdraw.py --help
```

## Quick start

### Use the default input filename

If the current directory contains `sequence.gb`:

```bash
python cpdraw.py
```

Output:

```text
sequence.svg
```

If `sequence.svg` already exists, cpDraw will not overwrite it unless `--force` is specified.

### Specify a GenBank file

```bash
python cpdraw.py plastome.gb
```

Output:

```text
plastome.svg
```

### Specify an output filename

```bash
python cpdraw.py plastome.gb -o figure.svg
```

### Overwrite an existing output file

Starting with v1.0.1, cpDraw does not overwrite existing output files by default.

To explicitly overwrite an existing regular output file, use `--force`:

```bash
python cpdraw.py plastome.gb -o figure.svg --force
```

Existing symbolic links and hard links are protected against unintended modification, even when `--force` is specified.

### Add the genomic coordinate ruler

```bash
python cpdraw.py plastome.gb --show-scale
```

The ruler contains 1-kb minor ticks, 5-kb medium ticks, and labeled 10-kb major ticks.

### Show pseudogene prefixes

```bash
python cpdraw.py plastome.gb --show-pseudogene
```

### Remove gene-block outlines

```bash
python cpdraw.py plastome.gb --block-outline-width 0
```

### Create a diagnostic CSV with the automatic filename

```bash
python cpdraw.py plastome.gb --label-report
```

Outputs:

```text
plastome.svg
plastome_label_report.csv
```

If either output file already exists, cpDraw will not overwrite it unless `--force` is specified.

### Create a diagnostic CSV with a specified filename

```bash
python cpdraw.py plastome.gb --label-report diagnostics.csv
```

## Sample files

The public repository includes a sample GenBank file and its cpDraw output:

```text
examples/
├── sequence.gb
├── sequence.svg
└── sequence_label_report.csv
```

Generate a sample map without overwriting the distributed SVG:

```bash
python cpdraw.py examples/sequence.gb -o sequence_test.svg
```

Generate a sample map with the genomic coordinate ruler:

```bash
python cpdraw.py examples/sequence.gb -o sequence_test.svg --show-scale
```

If `sequence_test.svg` already exists, choose another output filename or explicitly use `--force`.

To regenerate and overwrite the distributed sample SVG:

```bash
python cpdraw.py examples/sequence.gb --force
```

Generate the optional diagnostic CSV using the automatic report name:

```bash
python cpdraw.py examples/sequence.gb --label-report --force
```

This creates or overwrites:

```text
examples/sequence.svg
examples/sequence_label_report.csv
```

To preserve the distributed sample files while testing other settings, specify another output name:

```bash
python cpdraw.py examples/sequence.gb -o sequence_test.svg --show-scale
```

## Input

cpDraw accepts one annotated sequence in GenBank flat-file format. If no input filename is supplied, `sequence.gb` is used.

The program reads gene-related annotations from `gene`, `CDS`, `tRNA`, and `rRNA` features. Region annotations such as LSC, SSC, IRA, and IRB are displayed when recognizable annotations are available in the GenBank record.

## Output

### Standard output

- SVG genome map (`*.svg`)

### Optional output

- Label-placement diagnostic CSV, enabled with `--label-report`

SVG metadata records:

- program name and version
- legacy program name and version
- GenBank record ID
- organism
- genome length

Starting with v1.0.1, the local input filename is no longer included in SVG metadata.

The diagnostic CSV records `cpDraw 1.0.1` and the `plastome_draw 1.1.8` lineage in every row.

## Public command-line options

| Option | Default | Description |
|---|---:|---|
| `genbank` | `sequence.gb` | Input GenBank file |
| `-o`, `--output` | input basename | Output SVG path or basename |
| `--force` | off | Explicitly allow overwriting existing regular output files |
| `--size` | `1200` | SVG canvas size |
| `--font-size` | `10.0` | Gene-label font size |
| `--block-outline-width` | `0.25` | Gene-block outline width; `0` removes outlines |
| `--ir-region-width` | `3.0` | IRA/IRB width on the inner region ring; `0` disables the overlay |
| `--ir-backbone-width` | `6.0` | IRA/IRB width on the gene-block backbone; `0` disables thickening |
| `--show-pseudogene` | off | Prefix pseudogene labels with `psi` |
| `--show-scale` | off | Add the genomic coordinate ruler |
| `--leader-width` | `0.25` | Leader-line stroke width |
| `--leader-label-clearance` | `4.2` | Minimum leader-to-label clearance |
| `--leader-line-clearance` | `2.0` | Minimum clearance between leader lines |
| `--leader-promotion-clearance` | `6.0` | Promote a natural label when another leader enters this corridor |
| `--leader-elbow-clearance` | `5.0` | Minimum separation between leader elbows |
| `--label-report [FILE]` | off | Write diagnostic CSV; an omitted `FILE` uses `<input>_label_report.csv` |
| `--collision-angle-step` | `0.18` | Tangential search step in degrees |
| `--max-label-shift` | `7.0` | Maximum tangential shift before radial fallback |
| `--collision-padding` | `1.2` | Padding for rotated-label collision detection |
| `--gc-bars` | `3600` | Number of radial GC bars (1–20000) |
| `--gc-bar-width` | `1.0` | GC-bar stroke width at 1200 px |
| `--trans-gap` | `10000` | Gap threshold in bp for trans-spliced feature handling |
| `--center-text` | record-derived | Override center text |
| `-h`, `--help` | n/a | Show help and usage examples |

Run the following command for the authoritative option list in the installed version:

```bash
python cpdraw.py --help
```

## Multipart features and asterisks

Individual components of multipart features are represented in the map, while one label is normally assigned per biological feature and strand. An asterisk indicates a multipart or spliced feature. Independent same-name copies at different genomic positions are retained separately. Consequently, an intron-containing copy and an intronless copy of the same gene name may be displayed with and without an asterisk, respectively.

## Diagnostic CSV

The diagnostic CSV is intended for checking label placement and leader-line decisions. It is not generated during standard execution.

Use the automatic name:

```bash
python cpdraw.py plastome.gb --label-report
```

Or specify the report name:

```bash
python cpdraw.py plastome.gb --label-report diagnostics.csv
```

Starting with v1.0.1, spreadsheet-sensitive values in diagnostic CSV output are protected against formula interpretation by spreadsheet applications.

Existing CSV files are not overwritten unless `--force` is specified.

## Changes in v1.0.1

Version 1.0.1 is a maintenance release focused on security, robustness, and automated testing. The genome-map drawing algorithms remain unchanged.

### Security and robustness

- Added protection against spreadsheet formula injection in diagnostic CSV output.
- Prevented unintended overwriting of existing output files.
- Added the `--force` option for explicit overwriting.
- Added protection against writing through symbolic and hard links.
- Improved validation of numerical command-line parameters, including invalid, non-finite, and excessively large values.
- Added checks for input/output path collisions.
- Removed the local input filename from SVG metadata.

### Automated testing

- Added pytest-based functional and security tests.
- Added SVG regression testing against cpDraw v1.0.0.
- Added GitHub Actions for automated testing with Python 3.10, 3.11, 3.12, and 3.13.
- All 21 automated tests passed.

The SVG regression test confirmed identical visual SVG content between v1.0.0 and v1.0.1 for the tested GenBank input, excluding intentionally modified metadata.

For testing instructions, see `TESTING.md`.

## Known limitations

- In locally dense annotation regions, automatic leader-line routing may occasionally produce visually suboptimal bends.
- GenBank annotation practices differ among records. Outputs should be checked against the source annotation, especially for partial, linear, legacy, or unusually structured records.
- SVG output can be refined in vector-graphics software such as Inkscape, Adobe Illustrator, or Affinity Designer when final manual adjustment is needed.
- PDF and EPS conversion are intentionally outside the scope of cpDraw v1.0.1.

## Citation

Citation metadata are provided in `CITATION.cff`.

The following citation refers to the archived v1.0.0 release. Citation information for v1.0.1 will be added after its Zenodo deposition.

DOI: https://doi.org/10.5281/zenodo.23771064

If you use cpDraw, please cite the archived software release and the associated publication:

- Tsubota, H. 2026a. cpDraw (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.23771064.
- Tsubota, H. 2026b. cpDraw: a Python-based tool for generating editable circular plastid genome maps. Hikobia 19(4): 225–231. https://doi.org/10.60287/hikobia.19.4_225.
- Tsubota, H. 2027. cpDraw (Version v1.0.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25855979.

### Software releases

- **cpDraw v1.0.1 (2027):**
  https://doi.org/10.5281/zenodo.25855979

- **cpDraw v1.0.0 (2026):**
  https://doi.org/10.5281/zenodo.23771064

- **All versions (Concept DOI):**
  https://doi.org/10.5281/zenodo.23771063

## Acknowledgements

The author thanks Dr. Phan Quynh Chi and Dr. Miho Nakahara-Tsubota for testing cpDraw with plastid genome data and for providing helpful comments on its graphical output during development. The author also thanks Dr. Yuya Inoue for providing the *Timmiella anomala* plastid genome data ([LC761301](https://www.ncbi.nlm.nih.gov/nuccore/LC761301.1/)) used for testing cpDraw and as the example dataset distributed with the program.

## Supporting research and humanitarian activities

cpDraw is freely available under the MIT License. If you find this software useful, please consider supporting scientific research, natural history collections, or humanitarian activities through donations to universities, museums, botanical gardens, herbaria, or organizations of the International Red Cross and Red Crescent Movement.

Such donations are entirely voluntary and are not required to use cpDraw.

## License

cpDraw is distributed under the MIT License.

Copyright (c) 2026 Hiromi Tsubota

See `LICENSE` for the complete license text.

## Release files

A release repository should contain at least:

```text
cpDraw/
├── cpdraw.py
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── requirements-test.txt
├── pytest.ini
├── TESTING.md
├── .github/
│   └── workflows/
│       └── tests.yml
├── tests/
│   ├── conftest.py
│   ├── test_basic.py
│   ├── test_security.py
│   ├── test_regression.py
│   └── baselines/
│       └── cpdraw_v1_0_0.py
└── examples/
    ├── sequence.gb
    ├── sequence.svg
    └── sequence_label_report.csv
```

## Tested environment

### v1.0.0

cpDraw v1.0.0 was tested with:

- Windows 11
  - Python 3.12.1
  - Biopython 1.83

- Linux Mint 22.3
  - Python 3.9.18
  - Biopython 1.85

- Linux (ARM64/aarch64) Ubuntu-base
  - Python 3.14.10
  - Biopython 1.88

### v1.0.1

cpDraw v1.0.1 was tested using GitHub Actions on Ubuntu runners with:

- Python 3.10
- Python 3.11
- Python 3.12
- Python 3.13

All 21 pytest tests passed.

These automated tests complement the platform-specific tests previously performed for v1.0.0.

## Contact

Hiromi Tsubota  
Hiroshima University

For questions, bug reports, or suggestions regarding cpDraw,
please use the [GitHub Issues page](https://github.com/htsubota/cpDraw/issues).
