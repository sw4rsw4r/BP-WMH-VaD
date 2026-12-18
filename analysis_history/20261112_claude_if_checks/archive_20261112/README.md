# 2026-11-12 checks of the suggested IF upgrades

Same APOE-excluded instruments as the locked two-step. FinnGen R13 F5_VASCDEM is the local genome-wide file (4,254 cases / 471,080 controls). R13 is the same cohort as R12, so it is not an independent replication and was not meta-analysed with R12.

Five R13 lookups were not used (DBP rs2569882, rs992108547, rs35506078; SBP rs2745599, rs698748). Refitting R12 on the remaining SNPs reproduced the locked totals, so the R13 change is not those five SNPs.

## R13 IVW, per 10 mm Hg for BP and per SD for WMH

| Path | n | OR (95% CI) | P |
|---|---:|---|---:|
| DBP to VaD | 443 | 1.260 (1.093–1.453) | 0.0014 |
| SBP to VaD | 439 | 1.054 (0.970–1.146) | 0.215 |
| WMH to VaD | 16 | 1.624 (1.112–2.373) | 0.012 |

R12 on the same SNPs: DBP 1.365, SBP 1.116, WMH 1.741.

## Product, locked BP to WMH times R13 WMH to VaD

DBP indirect OR 1.089 (1.012–1.171). Correlation 1 widens it to 0.989–1.199. A 20,000-draw normal bootstrap at correlation 0 gives 1.017–1.180. The point ratio of log-odds coefficients is 0.37.

SBP indirect OR 1.045 (1.006–1.086). Correlation 1 lower bound is 0.994. The SBP total includes 1, so no mediated proportion is reported.

## Cis SBP instruments, gene body ±100 kb, P < 5e-8, r2 < 0.1

AGTR1 and SLC12A3 had 0 instruments. ADRB1 had 7: WMH OR 0.960 (0.666–1.383), R12 VaD 0.999 (0.496–2.012), R13 VaD 0.887 (0.465–1.691). ACE had 1 SNP, Wald only. CACNA1C had 2 SNPs, below the 3-SNP IVW rule. Neither is a class result.

## Not run

MVP European VaD is dbGaP phs001672. The MEGAVCID VaD file (8,702 cases) is private and includes UK Biobank. No public Estonian Biobank or BioBank Japan VaD summary file was found. PVS, PSMD, microbleeds, GIGASTROKE lacunar, and a newer WMH GWAS are not on disk. UK Biobank individual-level data are not available here. LHC-MR and CAUSE were not fit. The B9D1 locus audit was not opened.
