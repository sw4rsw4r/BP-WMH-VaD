# BP-WMH-VaD

This repository contains Mendelian randomization code, instrument-level summary data and analysis results for the study of blood pressure, white matter hyperintensities and vascular dementia.

No individual-level data are included.

[Click here](https://htmlpreview.github.io/?https://github.com/sw4rsw4r/BP-WMH-VaD/blob/main/BP-WMH-VaD.html) for an overview.

## December 2026 revision

The manuscript *White matter hyperintensities may partly mediate the association between genetically predicted blood pressure and vascular dementia* revises and extends the September 2026 snapshot above (preprint: https://doi.org/10.21203/rs.3.rs-11236498/v1). The overview HTML covers the September snapshot. The analyses added since then are in the folders below.

| Folder | Content | Used in |
|---|---|---|
| `20261112_claude_if_checks` | FinnGen R13 lookup matched by GRCh38 chromosome, position and both alleles, with an allele-frequency check for A/T and C/G variants. `archive_20261112/` keeps the superseded November run. | Harmonization (Methods) |
| `20261215_bp_wmh_mvmr` | Instrument selection, two-step and multivariable MR (IVW, Q and Qhet), conditional F statistics, chromosome jackknife and total-minus-direct contrasts. `weak/` holds the Anderson–Rubin projections and the independent R check of 208 Q and Qhet fits. `results/figure1.tsv` and `results/figure2.tsv` feed the figures. | Figures 1–2, Table 2, eTables 1 and 3–7 |
| `20261027_if_upgrade_checks` | Sample-overlap bias bounds for the first step and an early UK Biobank F01 lookup | eTable 2 |
| `20261104_method_robust_twostep` | Indirect estimates with alternative first-step estimators (weighted median, penalized and robust IVW) | Earlier check, not reported |
| `20261105_indirect_dependence_bound` | Bound on the product interval under correlated errors between steps | Earlier check, not reported |
| `20261216_reviewer_analyses` | Genetic liability to stroke (GIGASTROKE), other FinnGen outcomes, pleiotropy-robust multivariable estimators (MendelianRandomization 0.10.0), cohort-specific FinnGen R13 and UK Biobank estimates, a second WMH analysis and a first step from GERA | Table 2, eTables 9–13 |
| `20261217_panukb_map_pp` | Post hoc analysis using the Pan-UK Biobank MAP and PP GWAS | Table 2, eTables 14–15 |
| [20261221_ldsc_sensitivity](analysis_history/20261221_ldsc_sensitivity) | Cross-trait LD score regression and sensitivity of the full DBP and SBP indirect estimates in FinnGen R13 and R12 to estimated error correlations | eTable 8 |
| [20261228_independent_recheck](analysis_history/20261228_independent_recheck) | Separate implementation of the main analyses, written from the Methods text. It recalculated 481 printed values and reproduced all of them. | Check of the reported estimates |
| `20261217_map_pp_contrasts` | Reparameterization of existing DBP and SBP coefficients | Additional analysis outside the submitted tables |

`scripts/make_figures.py` composes Figures 1–2 and the graphical abstract in `figures/` as editable PowerPoint slides from the saved estimates (`python scripts/make_figures.py`). Every label, line and marker is a PowerPoint object. On Windows with PowerPoint and pywin32, `--export` also writes PDF, TIFF and PNG copies.

### December revision · reproducing the results

The two outcome samples are distinct, but the BP-to-WMH coefficients are shared. Their indirect estimates can therefore be correlated. eTable 12 reports the two sets of estimates separately. The UK Biobank values are based on the outcome-specific models, including t(21) limits for multivariable and indirect estimates. The harmonized UK Biobank F01 index used for these analyses lacked chromosome 4.

| Reported analysis | Input or output files |
|---|---|
| eTable 4A · exclude palindromes | [Marginal estimates](analysis_history/20261112_claude_if_checks/results/sensitivity_ivw.tsv) and [products](analysis_history/20261112_claude_if_checks/results/sensitivity_products.tsv), scenario `no_palindromes` |
| eTable 4B · remove BP-associated WMH instruments | [10- and 9-variant models](analysis_history/20261215_bp_wmh_mvmr/results/s4b_mediator_checks.tsv) |
| eTable 4C · additional R13 checks | [Median and MR-Egger](analysis_history/20261215_bp_wmh_mvmr/results/s4c_robust.tsv) and [leave-one-out](analysis_history/20261215_bp_wmh_mvmr/results/s4c_leave_one_out.tsv) |
| Table 2 · primary and supporting estimates | [Results](analysis_history/20261216_reviewer_analyses/results/E_primary_table.tsv) including the second WMH analysis, GERA and the exploratory MAP models |
| eTable 11 · robust estimators | [Package intervals](analysis_history/20261216_reviewer_analyses/results/C_robust_mvmr.tsv) from MendelianRandomization. The n column counts all instruments in the model. |
| eTable 12 · outcome samples | [Cohort estimates](analysis_history/20261216_reviewer_analyses/results/G_cohort_estimates.tsv) with variant counts and 95% intervals for each cohort |
| eTable 14 · joint MAP and PP | [Full models](analysis_history/20261217_panukb_map_pp/results/main.tsv) and [instrument selection](analysis_history/20261217_panukb_map_pp/results/model_variants.tsv) |
| eTable 15 · sensitivity of MAP | [Model and variant changes](analysis_history/20261217_panukb_map_pp/results/sensitivity.tsv), including `common_all` for the MAP versus PP test, [step-specific restrictions](analysis_history/20261217_panukb_map_pp/results/stage_split.tsv) and [projected Anderson–Rubin tests](analysis_history/20261217_panukb_map_pp/results/strict_AR.tsv) |
| eTable 8 · GWAS estimation errors | [LDSC intercepts and correlations](analysis_history/20261221_ldsc_sensitivity/results/intercepts.tsv), [original and refitted indirect ORs](analysis_history/20261221_ldsc_sensitivity/results/indirect.tsv) and [independent R checks](analysis_history/20261221_ldsc_sensitivity/results/R_check.tsv). The primary estimates are unchanged. |

Run these commands from the repository root using the deposited inputs. The Python scripts for eTables 4 and 12 use harmonized inputs and require no raw genome-wide summary files. The R fit of the robust estimators in eTable 4C requires MendelianRandomization.

```sh
python analysis_history/20261215_bp_wmh_mvmr/table_s4.py
Rscript --vanilla analysis_history/20261215_bp_wmh_mvmr/table_s4c.R
python analysis_history/20261216_reviewer_analyses/scripts/G_analysis.py
(cd analysis_history/20261217_panukb_map_pp && python fit.py && python sensitivity_check.py && Rscript --vanilla check.R)
python analysis_history/20261216_reviewer_analyses/scripts/E_primary.py
(cd analysis_history/20261221_ldsc_sensitivity && python run_ldsc.py && python refit.py && Rscript --vanilla check.R)
python scripts/check_revision.py
```

For a full refit of the reviewer analyses, first place the 503-participant 1000 Genomes EUR panel (`EUR.bed`, `EUR.bim`, `EUR.fam`) in `data/ld_ref/` or set `BP_WMH_LD_REF` to its directory. From `analysis_history/20261216_reviewer_analyses/scripts/` run `python AB_analysis.py`, `python FH_analysis.py` and `Rscript --vanilla C_robust_mvmr.R` before updating the cohort and Table 2 files. The primary analysis has its own [refit instructions](analysis_history/20261215_bp_wmh_mvmr/README_ko.md) and [independent checks](analysis_history/20261215_bp_wmh_mvmr/weak/README.md).

To rebuild the Pan-UK Biobank inputs from genome-wide files, follow the [source and preparation steps](analysis_history/20261217_panukb_map_pp/README_ko.md). The source preparation scripts create the source directory and retrieve the F01 index if it is missing. Run the UK Biobank lookup only when rebuilding the inputs. The supplied variant matrix suffices for the analysis above.

Additional public summary statistics used in this revision:

- WMH: GWAS Catalog GCST90472808 (primary) and GCST90566691 (second WMH analysis)
- FinnGen R12 and R13 endpoints F5_VASCDEM, F5_DEMENTIA, G6_ALZHEIMER and I9_STR (https://www.finngen.fi/en/access_results)
- UK Biobank vascular dementia (ICD-10 F01): GCST90473240
- GIGASTROKE any stroke, any ischemic stroke and small vessel stroke (Mishra et al., Nature 2022)
- GERA blood pressure: GCST007095 and GCST007098
- Pan-UK Biobank mean arterial pressure and pulse pressure: https://pan.ukbb.broadinstitute.org/downloads/

Notes:

- Software: R 4.4.3 with MendelianRandomization 0.10.0, data.table, dplyr and readr; Python 3.12 with NumPy, SciPy, pandas, polars, matplotlib, python-pptx, Pillow and PyMuPDF. Rebuilding the Pan-UK Biobank inputs also uses requests and pyliftover (required by select_ivs.py, including when imported by fit.py).
- Some older scripts use absolute paths beginning with `G:/projects/dementia/`. Replace that prefix with the path of this repository.
- Large intermediate files are not stored: `*.parquet` and `eligible.tsv` in `20261217_panukb_map_pp/results/` (rebuilt by `extract.py`, `wmh_extract.py`, `overlap.py` and `select_ivs.py`) and the tabix index in `20261027_if_upgrade_checks/results/`.
- `README_ko.md` files are working notes in Korean.
