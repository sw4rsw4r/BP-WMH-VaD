# Independent recheck of the BP → WMH → VaD Mendelian randomization estimates

`recheck.py` recalculates the main estimates from the variant-level tables in `analysis_history/`. Claude Fable 5.2 wrote and ran it on 28 December 2026 from the Methods text and the supplement notes. It did not open the project's estimator scripts or saved estimates before its own numbers were on disk.

```sh
python recheck.py REPO_ROOT [LD_PREFIX]
```

The run takes about 90 seconds. `LD_PREFIX` is the PLINK prefix of the 1000 Genomes EUR panel and is needed only for the stroke models (eTable 9). The script writes one working file per section and then `recheck_results.tsv`, which compares each recalculated value with the printed value.

## Result

All 481 printed values that were compared were reproduced to the printed precision. Of the 51 estimates with intervals in the abstract and Results, 47 were reproduced. The other four come from the second WMH analysis (eTable 13A), which was not recalculated.

| Recalculated | Tables |
|---|---|
| First-step IVW | eTable 1A |
| Total, marginal and indirect estimates with Cochran Q | eTables 3A–B and 4A–B |
| Qhet models for DBP, SBP and both pressures in FinnGen R12 and R13, conditional F and indirect odds ratios | eTable 5 |
| IVW, Q and alternative error correlations | eTable 6A |
| Joint first step with 479 and 458 variants, and total minus direct effects | eTable 7 |
| Refit with the LDSC-based error correlations | eTable 8B |
| Adjustment for genetic liability to stroke, with pruning repeated in the reference panel | eTable 9 |
| Other dementia outcomes and UK Biobank | eTables 10 and 12 |
| First step from GERA | eTable 13B |
| MAP and PP, including the restrictions to the strongest variants | eTables 14 and 15B |

**Not recalculated:** weighted median, MR-Egger and Steiger tests (Figure 1, eTables 1B and 4C), sample-overlap scenarios (eTable 2), alternative intervals (eTable 3C), Anderson–Rubin sets (eTables 6B and 15C), the MendelianRandomization estimators (eTable 11), the second WMH analysis (eTable 13A), eTable 15A, the LDSC intercepts (eTable 8A, taken as printed), extraction and allele harmonization from the genome-wide files, and instrument selection for the main models.

## Estimators

- Multiplicative random-effects IVW with the scale parameter floored at 1 and normal intervals. Products use the delta method with zero covariance.
- Multivariable Q minimization with exposure error, Q(b) = Σ (G − b′g)² / (s_Y² + b′Sb − 2b′s_XY + τ²). Qhet raises τ² until the minimum of Q equals n − k.
- Conditional F with δ from an unweighted regression of one exposure on the others without an intercept, as in the MVMR R package.
- Delete-one-autosome jackknife with both steps refitted together. The standard error is taken around the mean of the replicates.

## Notes

1. The conditional F statistics depend on how δ is estimated. If Q is fully minimized over δ, every exposure in a model gets the same, lower value (3.73 for all three exposures in the 473-variant model).
2. The interval printed for the MAP first-step coefficient after the restriction to 100 variants (−0.002 to 0.185) uses t with 19 df because those variants lie on 20 autosomes. With 21 df it is −0.001 to 0.184.
3. One of the 20 stroke variants retained by pruning (rs2500281) has no FinnGen estimate, so 19 enter the models.
4. A results log and the folder README, which print some of the stroke estimates, had been displayed before the stroke code was written. The code was not adjusted to them.
