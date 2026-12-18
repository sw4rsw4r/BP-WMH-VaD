"""G. External outcome: UK Biobank ICD-10 F01 vascular dementia (GCST90473240).

UK Biobank does not overlap FinnGen, so it is an independent outcome sample,
but it overlaps the BP and WMH exposure studies (bias toward the confounded
observational association). Same instruments and estimators as FinnGen.
Fixed-effect meta-analysis of FinnGen R13 and UK Biobank on the log OR scale.
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261215_bp_wmh_mvmr")
from scipy.stats import norm, chi2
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
    fgr = pd.read_table(RES / "AB_results.tsv")
    fgr = fgr[(fgr.release == "R13") & (fgr.outcome == "VaD") & fgr.analysis.str.startswith("B_")]
    both = pd.concat([fgr, g], ignore_index=True)

    def logse(r):
        if pd.notna(r.get("OR_se")):
            return np.log(r.OR), r.OR_se
        return np.log(r.OR), (np.log(r.hi) - np.log(r.lo)) / (2 * 1.96)
    meta = []
    for (an, ex), d in both.groupby(["analysis", "exposure"], sort=False):
        if len(d) != 2:
            continue
        est = [logse(r) for _, r in d.iterrows()]
        b = np.array([e[0] for e in est]); s = np.array([e[1] for e in est])
        w = s ** -2
        m = (w * b).sum() / w.sum(); ms = np.sqrt(1 / w.sum())
        q = (w * (b - m) ** 2).sum()
        meta.append(dict(analysis=an, exposure=ex, FinnGen_R13=np.exp(b[0]), UKB=np.exp(b[1]),
                         UKB_lo=np.exp(b[1] - 1.96 * s[1]), UKB_hi=np.exp(b[1] + 1.96 * s[1]),
                         meta_OR=np.exp(m), meta_lo=np.exp(m - 1.96 * ms), meta_hi=np.exp(m + 1.96 * ms),
                         meta_p=2 * norm.sf(abs(m / ms)), Q_p=chi2.sf(q, 1)))
    out = pd.DataFrame(meta)
    g.to_csv(RES / "G_ukb_results.tsv", sep="\t", index=False)
    out.to_csv(RES / "G_meta.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
