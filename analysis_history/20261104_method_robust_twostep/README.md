# Method-robust two-step products (2026-11-04)

Question: does the locked APOE-excluded indirect odds ratio stay above 1 if the blood pressure to WMH step is not random-effects IVW?

The WMH to VaD step stays the primary IVW estimate. Products use the Sobel standard error with covariance 0. Instruments are the existing APOE-excluded set in `analysis_history/20260830_twostep_bp_wmh_vad_apoe_excl/results/instruments_used.tsv`. No new GWAS and no new clump.

The 10 Mb row was already computed on 2026-09-15. It is copied into the supplement from that run. This folder recomputes the weighted median, penalized IVW, and robust IVW products.

Primary IVW product reproduced: DBP indirect OR 1.102 (1.033–1.176). All eight DBP and SBP alternatives stayed above 1. The primary product and the descriptive proportion 0.31 are unchanged.

Run:

    & "C:\Program Files\R\R-4.4.2\bin\Rscript.exe" --vanilla analysis_history\20261104_method_robust_twostep\scripts\run_method_robust_product.R
