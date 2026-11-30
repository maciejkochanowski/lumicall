# Changelog

## 0.1.0 (2026-11-30)

First release.

- Plate input: grids from CSV, TSV, TXT and XLSX (decimal commas, several grids per file) and long tables.
- Default layout of the Anisakis simplex CL-S-ELISA protocol; custom layouts from a table.
- Reference negatives per matrix; log-scale t prediction p-values, conformal p-values, Benjamini-Hochberg q-values.
- Run acceptance as in the protocol, run limit of detection from the P1 and P10 controls.
- Calls with retest rules (discordant wells, duplicate CV, repeatability zone) and the protocol rule shown alongside.
- CSV, JSON and HTML reports; command line interface; plate simulator; validation script.
