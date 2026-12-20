"""G. External outcome: UK Biobank ICD-10 F01 vascular dementia (GCST90473240).

UK Biobank does not overlap FinnGen, so it is an independent outcome sample,
but it overlaps the BP and WMH exposure studies (bias toward the confounded
observational association). Same instruments and estimators as FinnGen.
Indirect estimates share the BP-to-WMH first step. Report cohorts separately.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "20261215_bp_wmh_mvmr"))
from common import *
import AB_analysis as ab


def main():
    u = pd.read_table(RES / "ukb_f01_rows.tsv", dtype=str)
    u = u[u.beta != "NA"]
    fg = pd.DataFrame({"chrom": u.chromosome.astype(int), "position": u.base_pair_location.astype(int),
                       "ref": u.other_allele.str.upper(), "alt": u.effect_allele.str.upper(),
                       "beta": u.beta.astype(float), "se": u.standard_error.astype(float),
                       "af_alt": pd.to_numeric(u.effect_allele_frequency, errors="coerce")})
    fg.to_csv(RES / "fg_UKB_VaD.tsv", sep="\t", index=False)
    rows = []
    ab.specificity(rows, [("UKB", "VaD")])
    g = pd.DataFrame(rows)
    g.to_csv(RES / "G_ukb_results.tsv", sep="\t", index=False)
    fg = pd.read_table(RES / "AB_results.tsv")
    fg = fg.loc[(fg.release == "R13") & (fg.outcome == "VaD") & fg.analysis.str.startswith("B_")]
    report = cohort_table(fg, g)
    report.to_csv(RES / "G_cohort_estimates.tsv", sep="\t", index=False)
    print(report.round(4).to_string(index=False))


def cohort_table(finngen, ukb):
    """Table S11. Retain the intervals and instrument counts of each fit."""
    keys = ["analysis", "exposure"]
    order = [
        ("B_total", "DBP"), ("B_total", "SBP"), ("B_marginal_WMH", "WMH"),
        ("B_adjusted_WMH", "WMH | DBP"), ("B_adjusted_WMH", "WMH | SBP"),
        ("B_adjusted_WMH", "WMH | DBP+SBP"),
        ("B_indirect_single", "DBP"), ("B_indirect_single", "SBP"),
        ("B_indirect_joint", "DBP"), ("B_indirect_joint", "SBP"),
    ]
    report = pd.DataFrame(order, columns=keys)
    for cohort, fits in (("R13", finngen), ("UKB", ukb)):
        if set(zip(fits.analysis, fits.exposure)) != set(order):
            raise ValueError(f"Unexpected set of estimates for {cohort}")
        x = fits[keys + ["n", "OR"]].copy()
        # Only total and marginal IVW fits use the normal-approximation lo/hi.
        # All other rows preserve the chromosome jackknife t(21) limits.
        marginal = fits.analysis.isin(["B_total", "B_marginal_WMH"])
        for bound in ("lo", "hi"):
            x[bound] = fits[bound].where(marginal, fits["OR_" + bound])
        if x.isna().any().any() or not x.OR.between(x.lo, x.hi).all():
            raise ValueError(f"Invalid estimates or intervals for {cohort}")
        x = x.rename(columns={k: f"{cohort}_{k}" for k in ("n", "OR", "lo", "hi")})
        report = report.merge(x, on=keys, validate="one_to_one")
    return report


if __name__ == "__main__":
    main()
