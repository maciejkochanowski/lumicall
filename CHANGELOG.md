# Changelog

## 0.2.0 (unreleased)

- Calls use the distribution-free (conformal) p-value whenever the reference has at least 1/alpha - 1 negatives
  (99 at alpha 1%); the false-positive rate is then at most alpha for any distribution of the negatives. With fewer
  negatives calls use the log-normal t model as before. Results of 0.1 change only for references of that size.
- The rule used is named in the report, `summary.json` and the command line; Benjamini-Hochberg q-values use the
  p-value that decides.
- `validation/kemis.py`: false-positive control on 627 negative sera of two SARS-CoV-2 IgG ELISAs (KEMIS data,
  CC BY 4.0), including two Box-Cox candidates for small references that failed a criterion set in advance, and a
  cross-cohort check.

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
