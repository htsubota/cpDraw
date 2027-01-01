# Automated tests

## Local run

```bash
python -m pip install -r requirements-test.txt
python -m pytest -v
```

The suite creates small synthetic GenBank records at runtime, so no biological
sample data needs to be committed.

## Coverage

- normal GenBank-to-SVG operation and XML validity;
- optional diagnostic CSV and provenance fields;
- SVG/XML escaping and spreadsheet-formula neutralization;
- existing-file, `--force`, symbolic-link, hard-link, and path-collision rules;
- numeric limit and malformed-input errors;
- an SVG regression comparison between the immutable
  `tests/baselines/cpdraw_v1_0_0.py` and the current v1.0.1 script.

The regression test removes only the `<metadata>` element, then compares the
full ordered SVG element tree, including element names, attributes, text, and
child order. It therefore checks paths, coordinates, rotation, labels, fonts,
colours, GC bars, IR/LSC/SSC rings, canvas properties, and z-order while allowing
the intentional v1.0.1 metadata changes.

## GitHub Actions

`.github/workflows/tests.yml` runs the suite on Python 3.10 through 3.13 for
every push and pull request, and also supports manual execution.
