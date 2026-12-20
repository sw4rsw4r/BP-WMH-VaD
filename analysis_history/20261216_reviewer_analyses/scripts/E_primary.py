"""E. Primary analysis for the revised manuscript and a ranked list of supporting analyses.

Primary: FinnGen R13 VaD, DBP (principal exposure), single-pressure product
a(DBP->WMH, IVW) x b(WMH->VaD | DBP, Qhet), chromosome-jackknife CI.
Everything else is labelled secondary, sensitivity or replication.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

MV = HIST / "20261215_bp_wmh_mvmr/results"
rows = []


def add(tier, analysis, estimate, data, OR, lo, hi, note=""):
    rows.append(dict(tier=tier, analysis=analysis, estimate=estimate, data=data, value=OR, lo=lo, hi=hi, note=note))


adj = pd.read_table(MV / "adjusted.tsv")
f1 = pd.read_table(MV / "figure1.tsv")
ar = pd.read_table(MV.parent / "weak/ar_projection.tsv")
both = pd.read_table(MV / "both_bp.tsv")
both = both[(both.rho_bp_bp == 0.5) & (both.rho_bp_wmh == 0)]
ab = pd.read_table(RES / "AB_results.tsv")
uk = pd.read_table(RES / "G_ukb_results.tsv")
rob = pd.read_table(RES / "C_robust_mvmr.tsv")


def q(model, rel, grid="full"):
    return adj[(adj.model == model) & (adj.release == rel) & (adj.grid == grid) & (adj.method == "Qhet") & (adj.rho == 0) & (adj.r_BP == (0.5 if "+" in model else 0))].iloc[0]


def fs(trait):
    r = f1[(f1.trait == trait) & (f1.method_or_release == "IVW") & f1.panel.str.startswith("A")].iloc[0]
    return r.estimate, r.lower, r.upper


def arp(model, rel):
    r = ar[(ar.model == model) & (ar.release == rel) & (ar.rho_bp_wmh == 0)].iloc[0]
    return r.OR_lo, r.OR_hi


for t, tier in (("DBP", "Primary"), ("SBP", "Secondary")):
    r = q(t, "R13")
    add(tier, f"{t}: first step a", f"WMH per 10 mmHg {t} (IVW)", "Evangelou -> Koohi WMH", *fs(t))
    tot = f1[(f1.trait == t) & (f1.method_or_release == "FinnGen R13")].iloc[0]
    add(tier, f"{t}: total effect", f"VaD OR per 10 mmHg {t} (IVW)", "FinnGen R13", tot.estimate, tot.lower, tot.upper)
    add(tier, f"{t}: second step b", f"VaD OR per unit WMH | {t} (Qhet)", "FinnGen R13", r.WMH_OR, r.WMH_OR_lo, r.WMH_OR_hi,
        f"conditional F={r.F_WMH:.2f}; AR projection {arp(t, 'R13')[0]:.3f}-{arp(t, 'R13')[1]:.3f}")
    add(tier, f"{t}: indirect effect", f"indirect OR per 10 mmHg {t} = exp(a x b)", "FinnGen R13", r.indirect_OR, r.indirect_OR_lo, r.indirect_OR_hi, "chromosome jackknife, t21")
    if pd.notna(r.log_share):
        add(tier, f"{t}: share", "log indirect / log total", "FinnGen R13", r.log_share, r.log_share_lo, r.log_share_hi, "not interpretable as proportion mediated on OR scale")

for t in ("DBP", "SBP"):
    r = q(t, "R12")
    add("Sensitivity: earlier release", f"{t}: indirect effect", "exp(a x b)", "FinnGen R12 (overlapping)", r.indirect_OR, r.indirect_OR_lo, r.indirect_OR_hi)
    u = uk[(uk.analysis == "B_indirect_single") & (uk.exposure == t)].iloc[0]
    add("Replication: external outcome", f"{t}: indirect effect", "exp(a x b)", "UK Biobank F01 (2,074 cases)", u.OR, u.OR_lo, u.OR_hi, "UKB overlaps exposure GWAS")

for rel in ("R13",):
    r = q("DBP+SBP", rel)
    lo, hi = arp("DBP+SBP", rel)
    add("Sensitivity: joint BP", "WMH | DBP+SBP", "VaD OR per unit WMH (Qhet)", f"FinnGen {rel}", r.WMH_OR, r.WMH_OR_lo, r.WMH_OR_hi, f"F={r.F_WMH:.2f}; AR {lo:.3f}-{hi:.3f}")
    for t in ("DBP", "SBP"):
        b = both[(both.design == "bp_union") & (both.release == rel) & (both.trait == t)].iloc[0]
        add("Sensitivity: joint BP", f"{t}: indirect (both steps joint)", "exp(a|other x b|both)", f"FinnGen {rel}", b.product_OR, b.product_OR_lo, b.product_OR_hi)

u = uk[(uk.analysis == "B_adjusted_WMH") & (uk.exposure == "WMH | DBP+SBP")].iloc[0]
add("Replication: external outcome", "WMH | DBP+SBP", "VaD OR per unit WMH (Qhet)", "UK Biobank F01", u.OR, u.OR_lo, u.OR_hi, "chromosome jackknife, t21")

for model in ("DBP", "DBP+SBP"):
    for grid in ("full", "25"):
        d = rob[(rob.model == model) & (rob.grid == grid) & (rob.release == "R13")]
        for _, r in d.iterrows():
            add("Sensitivity: pleiotropy-robust MVMR", f"WMH | {model} ({grid} BP variants)", r.method, "FinnGen R13", r.OR, r.lo, r.hi, str(r.note) if pd.notna(r.note) else "")

a = ab[(ab.analysis == "A_stroke_mvmr") & (ab.release == "R13")]
for st in ("AS", "AIS"):
    for model in ("no stroke", f"+ {st}", f"WMH + {st} only"):
        for ex in ("WMH", "STR"):
            d = a[(a.stroke == st) & (a.model == model) & (a.exposure == ex)]
            if len(d):
                r = d.iloc[0]
                add("Sensitivity: stroke adjustment", f"{ex} | {model}", "VaD OR (Qhet)", "FinnGen R13 / GIGASTROKE EUR", r.OR, r.OR_lo, r.OR_hi, f"F={r.F:.2f}")

b = ab[ab.analysis.str.startswith("B_") & (ab.release == "R13")]
for oc in ("VaD", "Dementia", "AD", "Stroke"):
    for an, ex in (("B_total", "DBP"), ("B_marginal_WMH", "WMH"), ("B_adjusted_WMH", "WMH | DBP+SBP"), ("B_indirect_single", "DBP")):
        d = b[(b.outcome == oc) & (b.analysis == an) & (b.exposure == ex)]
        if len(d):
            r = d.iloc[0]
            lo, hi = (r.lo, r.hi) if pd.notna(r.lo) else (r.OR_lo, r.OR_hi)
            add("Specificity", f"{oc}: {an[2:]} {ex}", "OR", "FinnGen R13", r.OR, lo, hi)

# Table 2 also reports a second imaging phenotype, GERA and the direct MAP GWAS.
fh = pd.read_table(RES / "FH_results.tsv")
for code, source in (("F_indirect_single", "Second WMH analysis"), ("H_indirect_GERA_a", "GERA first step")):
    r, = fh[(fh.analysis == code) & fh.estimate.str.startswith("DBP") & (fh.release == "R13")].itertuples()
    lo, hi = (r.lo, r.hi) if pd.notna(r.lo) else (r.OR_lo, r.OR_hi)
    add("Sensitivity", "DBP: indirect effect", "exp(a x b)", "FinnGen R13", r.OR, lo, hi, source)
for r in pd.read_table(HIST / "20261217_panukb_map_pp/results/main.tsv").itertuples():
    add("Exploratory", "MAP at fixed PP", "exp(a x b)", r.cohort, r.indirect_MAP, r.indirect_MAP_lo, r.indirect_MAP_hi, "Pan-UK Biobank MAP and PP GWAS")
out = pd.DataFrame(rows)
out.to_csv(RES / "E_primary_table.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(out.round(3).to_string(index=False))
