# Replicative ageing signature in iPSCs and iPSC-derived MSCs

Run from this folder, in order: `01_signature.py` (signature, validation, quiescence), `02_reprogramming.py` (iPSCs, iPSC-derived MSCs, meta-analysis, matched genes), `03_controls.py` (proliferation, label check, partial reprogramming), `04_figures.py` (Figures 1 to 6 and S1). `lib.py` loads all cohorts.

Paths can be changed with environment variables (end each path with `/`):
- `P4_DL`: downloads, default `downloads/`
- `P4_RES`: folder with `expression_matrix_rma_symbols.csv.gz`, the RMA matrix of the 14 Clariom S arrays, default `../gag_pathway/inputs/` (CEL files: https://doi.org/10.5281/zenodo.25610568)
- `P4_OUT`: tables and figures, default `results/`

Downloads come from the GEO series pages (`suppl/`, `matrix/`), saved under `P4_DL/m/<accession>/` with their original names; raw per-sample files go to `raw/`. Files kept directly in `P4_DL`: `a.gz` GSE310818 TPM, `c.gz` GSE242158 counts, `f658.gz` GSE264658 counts, `g465.gz` GSE310465, `g480.gz` GSE272480, `ifn.gz` GSE291956, `x128/` GSE206128 per-sample files, `hgnc.txt` HGNC complete set, `an.gz` GPL10558 annotation, `GPL570.gz`, `GPL571.gz`, `GPL6244.gz`, `GPL6480.gz` annotations.

Python 3 with pandas, numpy, scipy, statsmodels, matplotlib, openpyxl.

Notes
- GSE139669 (GPL14550) is annotated with GPL6480.
- GSE125632: deposited donor/passage order conflicts with Y-linked expression; only the pooled iMSC vs MSC contrast is used.
- A cohort enters discovery if proliferation genes fall at late passage (excludes GSE233634).
