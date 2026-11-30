# Changelog

## 0.1.1 (2026-11-30)

- Online version (`docs/index.html`, GitHub Pages): runs the released package in the browser through Pyodide; data stay local.
- Run report rebuilt for printing on A4: run identification (SHA-256 of the plate file and of the reference set), verdict
  with failed checks, results in plate order, signature fields, Figure 1 (samples against the reference negatives, cut-off,
  retest zone and the mean + 3 SD rule), appendix with the decision rule, a normal quantile plot and the run LOD calculation.
- `summary.json` records the plate file SHA-256 and the reference fingerprint.
- End-to-end browser test of the online page in continuous integration.

## 0.1.0 (2026-11-30)

First release.

- Plate input: grids from CSV, TSV, TXT and XLSX (decimal commas, several grids per file) and long tables.
- Default layout of the Anisakis simplex CL-S-ELISA protocol; custom layouts from a table.
- Reference negatives per matrix; log-scale t prediction p-values, conformal p-values, Benjamini-Hochberg q-values.
- Run acceptance as in the protocol, run limit of detection from the P1 and P10 controls.
- Calls with retest rules (discordant wells, duplicate CV, repeatability zone) and the protocol rule shown alongside.
- CSV, JSON and HTML reports; command line interface; plate simulator; validation script.
