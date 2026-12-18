# BP-WMH-VaD

This repository contains all the scripts and comments needed to download the required data and regenerate the figures and tables presented in our research.

No individual-level data are included.

[Click here](https://htmlpreview.github.io/?https://github.com/sw4rsw4r/BP-WMH-VaD/blob/main/BP-WMH-VaD.html) for an overview.

## Hypertension Research submission (December 2026)

The manuscript *White matter hyperintensities may partly mediate the association between genetically predicted blood pressure and vascular dementia* revises and extends the September 2026 snapshot above (preprint: https://doi.org/10.21203/rs.3.rs-11236498/v1). The overview HTML covers the September snapshot. The analyses added since then are in `analysis_history/`:

| Folder | Content | Used in |
|---|---|---|
| `20261112_claude_if_checks` | FinnGen R13 lookup matched by GRCh38 chromosome, position and both alleles, with an allele-frequency check for A/T and C/G variants. `archive_20261112/` keeps the superseded November run. | Harmonization (Methods) |
| `20261215_bp_wmh_mvmr` | Instrument selection, two-step and multivariable MR (IVW, Q and Qhet), conditional F statistics, chromosome jackknife and total-minus-direct contrasts. `weak/` holds the Anderson–Rubin projections and the independent R check of 208 Q and Qhet fits. `results/figure1.tsv` and `results/figure2.tsv` feed the figures. | Figures 1–2, Table 2, Tables S1 and S3–S7 |
| `20261027_if_upgrade_checks` | Sample-overlap bias bounds for the first step and an early UK Biobank F01 lookup | Table S2A |
| `20261104_method_robust_twostep` | Alternative first-step estimators (weighted median, penalized and robust IVW) | Table S2B |
| `20261105_indirect_dependence_bound` | Bound on the product interval under correlated errors between steps | Earlier check, not reported |
| `20261216_reviewer_analyses` | Genetic liability to stroke (GIGASTROKE), other FinnGen outcomes, pleiotropy-robust multivariable estimators (MendelianRandomization 0.10.0), UK Biobank replication and meta-analysis, a second WMH analysis and a first step from GERA | Table 2, Tables S8–S12 |
| `20261217_panukb_map_pp` | Post hoc analysis of mean arterial pressure and pulse pressure from Pan-UK Biobank | Tables S13–S14 |
| `20261217_map_pp_contrasts` | MAP–PP contrasts and sample checks | Table S14, Discussion |

`scripts/plot_hr_figures.py` redraws Figures 1–2 and the graphical abstract in `figures/` from the saved estimates (`python scripts/plot_hr_figures.py`).

Additional public summary statistics used in this revision:

- WMH: GWAS Catalog GCST90472808 (primary) and GCST90566691 (second WMH analysis)
- FinnGen R12 and R13 endpoints F5_VASCDEM, F5_DEMENTIA, G6_ALZHEIMER and I9_STR (https://www.finngen.fi/en/access_results)
- UK Biobank vascular dementia (ICD-10 F01): GCST90473240
- GIGASTROKE any stroke, any ischemic stroke and small vessel stroke (Mishra et al., Nature 2022)
- GERA blood pressure: GCST007095 and GCST007098
- Pan-UK Biobank mean arterial pressure and pulse pressure: https://pan.ukbb.broadinstitute.org/downloads/

Notes:

- Software: R 4.4.3 with MendelianRandomization 0.10.0, data.table, dplyr and readr; Python 3.12 with NumPy, SciPy, pandas, polars, matplotlib and PyMuPDF.
- The scripts were run from the original project folder and some use absolute paths beginning with `G:/projects/dementia/`. Replace that prefix with the path of this repository.
- Large intermediate files are not stored: `*.parquet` and `eligible.tsv` in `20261217_panukb_map_pp/results/` (rebuilt by `extract.py`, `wmh_extract.py`, `overlap.py` and `select_ivs.py`) and the tabix index in `20261027_if_upgrade_checks/results/`.
- `README_ko.md` files are working notes in Korean.
