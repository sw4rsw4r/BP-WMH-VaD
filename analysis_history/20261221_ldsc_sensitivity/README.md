# Table S15. Sensitivity to GWAS estimation error correlations

The primary analysis, instrument sets and Figures 1–2 are unchanged. This sensitivity analysis replaces the assumed error correlations with estimates derived from [LDSC v1.0.1](https://github.com/bulik/ldsc/tree/2fdeeb3b44379408794154993dbd6101b8946b7e). It covers the full DBP and SBP models in FinnGen releases 13 and 12. These releases overlap. UK Biobank outcome models and the exploratory MAP and PP analysis are outside this check.

## Results

Indirect odds ratios (95% confidence intervals) for vascular dementia through WMH are shown per 10 mmHg higher genetically predicted pressure in FinnGen R13.

| Exposure | Original | LDSC-based |
|---|---|---|
| DBP alone | 1.097 (1.028–1.172) | 1.096 (1.026–1.171) |
| SBP alone | 1.056 (1.019–1.093) | 1.055 (1.019–1.092) |
| DBP at fixed SBP | 1.055 (0.943–1.179) | 1.053 (0.947–1.171) |
| SBP at fixed DBP | 1.034 (0.967–1.106) | 1.033 (0.969–1.102) |

In each release, intervals excluded 1 for the single-pressure models and included 1 for both mutually adjusted estimates. Conditional WMH F statistics remained below 5. These results address sensitivity to the error covariance assumptions. Weak instruments and potential overlap bias still limit causal interpretation.

- [Panel A](results/intercepts.tsv) contains the two univariate intercepts, the cross-trait intercept, their reported standard errors and the derived correlation for each pair. The standard errors refer to the intercepts. The [nine logs](results/logs) are the original LDSC reports with trailing whitespace stripped.
- [Panel B](results/indirect.tsv) gives the full estimates for both releases. The indirect OR is exp(step1 × step2). The standard error is on the log scale. [Paired deletions](results/jackknife.tsv) contain all 352 leave-one-autosome-out estimates. [R cross-check](results/R_check.tsv) records the independently refitted results.

## Reproduce the table from the deposited files

Run the following commands from this directory.

```sh
python run_ldsc.py
python refit.py
Rscript --vanilla check.R
```

The first command parses the saved LDSC logs. The second uses the instrument matrices and IVW first-step results in [the BP analysis](../20261215_bp_wmh_mvmr/results). It checks all eight original odds ratios and their confidence limits against the earlier outputs within 0.000001. The third command independently fits Qhet by Nelder–Mead in base R and checks both the coefficients and intervals. The original IVW first-step estimates and deletions are shared by design. Tested with Python 3.12.9, NumPy 2.5.1, SciPy 1.18.1, pandas 3.1.2 and R 4.6.2.

## Rebuild genome-wide inputs and rerun LDSC

The large source files and LDSC installation stay outside this folder. Supply the following paths relative to the repository root, following the source studies' access terms.

| Input | Path |
|---|---|
| Evangelou et al., PMID 30224653 | `data/GWAS/Evangelou_30224653_DBP.txt.gz` and `data/GWAS/Evangelou_30224653_SBP.txt.gz` |
| UK Biobank WMH, GCST90472808 | `data/GWAS/GCST90472808.h.tsv.gz` processed by [wmh_extract.py](../20261217_panukb_map_pp/wmh_extract.py) to `analysis_history/20261217_panukb_map_pp/results/WMH.parquet` |
| FinnGen F5_VASCDEM, R13 | `analysis_history/20260830_b9d1_cis_finngen_svd/raw/finngen_R13_F5_VASCDEM.gz` |
| FinnGen F5_VASCDEM, R12 | `data/GWAS/finngen_R12_F5_VASCDEM.gz` |

Use a fresh work directory and the unmodified [Bulik-Sullivan LDSC checkout](https://github.com/bulik/ldsc/tree/2fdeeb3b44379408794154993dbd6101b8946b7e). The driver uses Python 3 and Polars 2.1.0. The original LDSC command runs in a separate environment with Python 2.7.18, NumPy 1.16.6, SciPy 1.2.3, pandas 0.20.3 and bitarray 0.8.3. Replace the example paths below.

```sh
python ../20261217_panukb_map_pp/wmh_extract.py
python prepare_ldsc.py /path/to/work
python run_ldsc.py --work /path/to/work --python2 /path/to/python2 --ldsc /path/to/ldsc/ldsc.py
python refit.py
Rscript --vanilla check.R
```

The preparation script downloads [European reference and regression weight LD scores](https://github.com/JonJala/mtag/tree/9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc/ld_ref_panel/eur_w_ld_chr) and matching M_5_50 files. It creates LDSC input directly from signed beta/SE values and aligned alleles. BP and WMH use the per-variant sample sizes from the source files (37,322 in the WMH summary statistics). FinnGen uses total cases plus controls, 475,334 for R13 and 479,108 for R12.

We matched autosomal variants by GRCh37 position for BP and by rsID and chromosome for WMH and FinnGen. We excluded ambiguous strand pairs and the extended MHC (chromosome 6, 25–34 Mb). Reference and BP minor allele frequencies were at least 5%. BP sample sizes exceeded 67% of the maximum for each trait and WMH INFO was at least 0.9. We required absolute aligned frequency differences from WMH below 0.05 for BP and below 0.15 for FinnGen. FinnGen minor allele frequencies were at least 5%. The resulting exposure set had 1,045,081 variants, including 1,003,430 matched to R13 and 1,006,185 matched to R12.

## Estimation and limitations

Each pair used a separate unconstrained `ldsc.py --rg` fit with the standard two-step cutoff of 30 and European LD scores for both reference and regression weights. We used intercepts at the precision reported in the logs. For traits x and y, the error correlation was approximated by the cross-trait intercept divided by the square root of the product of the corresponding univariate intercepts. For example, 0.9098 / sqrt(1.2038 × 1.2005) = 0.7568 for DBP and SBP. The genetic correlation reported by LDSC is a different parameter. See [Bulik-Sullivan et al.](https://doi.org/10.1038/ng.3406) and [Turley et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5805593/).

The original correlation was 0.50 between DBP and SBP and zero for the other pairs. Each refit used the appropriate subset of the pairwise matrix, checked for positive definiteness. For each variant, the off-diagonal sampling covariance was the estimated correlation times the two reported standard errors. The diagonal variances were unchanged. The outcome model included covariances with the matching FinnGen release.

For single-pressure estimates, step 1 retained the original IVW coefficient and step 2 used Qhet. Joint models used Qhet in both steps, with 479 BP variants at step 1 and 473 variants at step 2 (Table S7A). The paired autosome jackknife kept instrument membership and error correlations fixed and used the t distribution with 21 degrees of freedom. Confidence limits exclude uncertainty in the correlations. The approximation assumes a common correlation across instruments. Residual stratification, heterogeneity across cohorts and imperfect matching of Finnish and reference LD may affect the intercepts.
