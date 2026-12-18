# FinnGen R13 reanalysis with corrected allele alignment

The 2026-12-15 run supersedes the 2026-11-12 estimates. The original [notes](archive_20261112/README.md), [scripts](archive_20261112/scripts/) and [tables](archive_20261112/results/) are preserved for comparison. The archived scripts use absolute paths to the live results folder and should be treated as historical records.

## Correction and quality checks

The November lookup stored direct and complementary allele matches in a dictionary. Complementary keys overwrote the direct matches for A/T and C/G variants. Of the previously retained R13 rows, 44 of 443 DBP, 39 of 439 SBP and 2 of 16 WMH effects had reversed signs. Counts refer to exposure-specific rows. Some variants contribute to more than one exposure.

All analyses here start with the existing clumped instruments and exclude the original GRCh37 APOE interval on chromosome 19 (44,909,039–45,912,650). The script matches the input to each forward-strand raw summary file using GRCh38 chromosome, position and both alleles. It keeps every alternate allele at a site until the ordered allele pair has been checked. It requires one matching record and checks that every palindromic effect allele frequency is closer to the exposure frequency than to its complement. The original R12 and BP-to-WMH matched effects and standard errors are checked against their local raw files.

All five previously unmatched R13 rows were recovered. Three lack rsIDs (rs2569882, rs2745599 and rs698748). At the rs992108547 coordinate the recorded R13 ID is rs507666. At rs35506078 two alternate alleles were present and only C/T matched the original variant. The corrected R13 WMH effects match all 16 archived August lookups. No R13 instrument was dropped. PP was added to this refit using the same rules.

## Marginal estimates

BP is scaled to 10 mm Hg and WMH to one input phenotype unit. R12 and R13 share a cohort. R13 is a sensitivity analysis, with more VaD cases but fewer total participants. R12 has 3,624 cases and 475,484 controls. R13 has 4,254 cases and 471,080 controls.

| Path | Instruments | R12 OR (95% CI) | R13 OR (95% CI) | R13 P |
|---|---:|---:|---:|---:|
| DBP to VaD | 446 | 1.364 (1.171–1.588) | 1.358 (1.180–1.563) | 0.0000193 |
| SBP to VaD | 441 | 1.117 (1.021–1.221) | 1.102 (1.014–1.197) | 0.0218 |
| PP to VaD | 397 | 1.005 (0.867–1.165) | 1.005 (0.876–1.154) | 0.939 |
| WMH to VaD | 16 | 1.741 (1.273–2.382) | 1.791 (1.273–2.521) | 0.000832 |

The multiplicative random-effects IVW estimator uses first-order weights and a dispersion floor of 1. All multi-variant estimates and standard errors were cross-checked against MendelianRandomization 0.10.0. Instrument counts, strength, Cochran Q and P are in [IVW results](results/r13_ivw.tsv) and [BP-to-WMH results](results/bp_wmh_ivw.tsv).

| R13 exposure | Product OR (95% CI) | 20,000-draw normal interval | Correlation +1 interval | Descriptive log-effect ratio (95% CI) |
|---|---:|---:|---:|---:|
| DBP | 1.108 (1.033–1.188) | 1.038–1.198 | 1.007–1.219 | 0.334 (0.060–0.609) |
| SBP | 1.055 (1.017–1.094) | 1.020–1.098 | 1.003–1.109 | 0.547 (−0.053–1.148) |
| PP | 1.029 (0.994–1.065) | 0.998–1.073 | 0.981–1.079 | Omitted, near-zero total |

These products use the **unadjusted** WMH-to-VaD coefficient. Results from a joint BP and WMH model answer a different question and must be identified separately. The products alone cannot establish a causal mediated fraction. The Sobel calculation assumes zero covariance between steps, and the ratio interval also assumes zero covariance between total and indirect coefficients. Normal draws use independent steps, seed 13 and the same DBP/SBP draw order as in November. [R12](results/r12_products.tsv) and [R13](results/r13_products.tsv) are separate.

The [sensitivity estimates](results/sensitivity_ivw.tsv) and [products](results/sensitivity_products.tsv) apply exclusions to all steps. Removing all palindromic variants gives R13 SBP total OR 1.088 (0.996–1.188) and DBP product OR 1.113 (1.039–1.192). A separate exploratory frequency screen excludes any exposure–outcome EAF difference above 0.10 and palindromes with either EAF within 0.08 of 0.50. Alleles, frequencies and site counts are in [matched associations](results/lookup_harmonized.tsv) and [summary](results/harmonization_summary.tsv).

The original exploratory drug screen shares the alignment routine. Correcting rs1801253 updated ADRB1 in both FinnGen releases and WMH. The [screen](results/drug_target_mr.tsv) reports WMH on its continuous scale. Its cis estimates are exploratory and are excluded from the BP mediation analysis.

## Reproduction

Run these commands from the project root with Python, pandas, NumPy and R with MendelianRandomization installed. The extraction streams the three local GWAS files. Results are written only to this analysis folder.

```powershell
python -B analysis_history/20261112_claude_if_checks/scripts/extract_r13_and_drug.py
Rscript --vanilla analysis_history/20261112_claude_if_checks/scripts/fit_r13_and_drug.R
python -B analysis_history/20261112_claude_if_checks/scripts/test_harmonization.py
```

The run used Python 3.12.9, pandas 3.1.2, NumPy 2.5.1 and R 4.4.3. The R script accepts `--base-only` for a formula-only check on machines without the MR package. [Run metadata](results/run_info.txt) indicates which implementation was used. Tests cover direct and swapped palindromes, allele-frequency ambiguity, duplicate and missing records, the archived sign discrepancies, all five recovered variants, the August WMH match and independent numerical checks.

