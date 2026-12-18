"""A: stroke-adjusted MVMR. B: outcome specificity (all-cause dementia, AD).

Same instruments, estimators (Qhet) and chromosome jackknife as the December
manuscript (analysis_history/20261215_bp_wmh_mvmr). Outcome rows come from the
FinnGen lookups written by A1_extract.py.
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261215_bp_wmh_mvmr")
from common import *
from analyse import coefficients, condf, ci, bp_inputs
from both_bp import first
from design import choose

MV = HIST / "20261215_bp_wmh_mvmr/results"
TAB = pd.read_table(HIST / "20261112_claude_if_checks/results/lookup_harmonized.tsv")
SITES = pd.read_table(MV / "bp_loci.tsv")


def outcome(rows, rel, ep):
    """Align FinnGen betas to rows[ea, oa] at GRCh38 chrom/position (exact alleles)."""
    fg = pd.read_table(RES / f"fg_{rel}_{ep}.tsv")
    r = rows[["chrom", "position", "ea", "oa"]].reset_index()
    r[["chrom", "position"]] = r[["chrom", "position"]].astype(int)
    d = r.merge(fg, on=["chrom", "position"], how="left")
    d["b"] = np.where((d.alt == d.ea) & (d.ref == d.oa), d.beta, np.where((d.ref == d.ea) & (d.alt == d.oa), -d.beta, np.nan))
    d = d.dropna(subset=["b"]).drop_duplicates("index").set_index("index")
    return d.b.reindex(rows.index).to_numpy(), d.se.reindex(rows.index).to_numpy()


def ivw(x, y, sy, ch):
    w = sy ** -2
    est = lambda k: (x[k] * y[k] * w[k]).sum() / (x[k] ** 2 * w[k]).sum()
    b = est(np.ones(len(x), bool))
    q = ((y - b * x) ** 2 * w).sum()
    se = np.sqrt(1 / (x ** 2 * w).sum()) * max(1, np.sqrt(q / (len(x) - 1)))
    reps = np.array([est(ch != c) for c in range(23)])
    return b, se, reps


def mv(x, sx, y, sy, ch, corr):
    reps = []
    for omit in range(23):
        k = ch != omit
        betas, tau = coefficients(x[k], sx[k], y[k], sy[k], corr)
        reps.append(betas[2])  # Qhet
    return np.array(reps)


def corrmat(names, rb=0.5):
    c = np.eye(len(names))
    if "DBP" in names and "SBP" in names:
        i, j = names.index("DBP"), names.index("SBP")
        c[i, j] = c[j, i] = rb
    return c


def specificity(rows_out, sets=None):
    mats = pd.read_table(MV / "matrices.tsv")
    al = pd.read_table(MV / "aligned.tsv")
    ld = pd.read_table(MV / "ld.tsv")
    base, _ = choose(al[al.source != "WMH"].copy(), ld, ["DBP", "SBP"])
    xa = base[["DBP", "SBP"]].to_numpy(); sxa = base[["sDBP", "sSBP"]].to_numpy()
    joint_a = np.array([first(xa[base.chr.to_numpy() != o], sxa[base.chr.to_numpy() != o], base.WMH.to_numpy()[base.chr.to_numpy() != o],
                              base.sWMH.to_numpy()[base.chr.to_numpy() != o], .5, 0.)[0] for o in range(23)])
    for rel, ep in sets or [("R12", "VaD"), ("R13", "VaD"), ("R12", "Dementia"), ("R13", "Dementia"), ("R13", "AD"), ("R13", "Stroke")]:
        # Total and marginal effects with the manuscript's single-trait sets.
        for t in ("DBP", "SBP", "WMH"):
            r = TAB[(TAB.source == "R13") & (TAB.role == "twostep") & (TAB.exposure == t)].rename(columns={"effect": "ea", "other": "oa"})
            r = r.reset_index(drop=True)
            y, sy = outcome(r, rel, ep)
            ok = np.isfinite(y)
            x = r.bx.to_numpy() / (10 if t != "WMH" else 1)
            b, se, reps = ivw(x[ok], y[ok], sy[ok], r.chrom.to_numpy()[ok])
            rows_out.append(dict(analysis="B_total" if t != "WMH" else "B_marginal_WMH", release=rel, outcome=ep, exposure=t,
                                 n=int(ok.sum()), OR=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se), p=2 * __import__("scipy.stats").stats.norm.sf(abs(b / se))))
        for model in ("DBP", "SBP", "DBP+SBP"):
            d = mats[(mats.model == model) & (mats.grid == "full")].reset_index(drop=True)
            names = model.split("+") + ["WMH"]
            y, sy = outcome(d, rel, ep)
            ok = np.isfinite(y)
            d, y, sy = d[ok].reset_index(drop=True), y[ok], sy[ok]
            x = d[names].to_numpy(); sx = d[["s" + n for n in names]].to_numpy(); ch = d.chr.to_numpy()
            th = mv(x, sx, y, sy, ch, corrmat(names))
            row = dict(analysis="B_adjusted_WMH", release=rel, outcome=ep, exposure=f"WMH | {model}", n=len(d))
            ci(row, "OR", th[0, -1], th[1:, -1])
            rows_out.append(row)
            if model != "DBP+SBP":
                (na, a), _ = bp_inputs(model, "R13", "full", TAB, SITES)
                row = dict(analysis="B_indirect_single", release=rel, outcome=ep, exposure=model, n=len(d))
                ci(row, "OR", a[0] * th[0, -1], a[1:] * th[1:, -1])
                rows_out.append(row)
            else:
                for j, t in enumerate(("DBP", "SBP")):
                    row = dict(analysis="B_indirect_joint", release=rel, outcome=ep, exposure=t, n=len(d))
                    ci(row, "OR", joint_a[0, j] * th[0, -1], joint_a[1:, j] * th[1:, -1])
                    rows_out.append(row)
        print("B", rel, ep, flush=True)


def stroke_models(rows_out):
    mats = pd.read_table(MV / "matrices.tsv")
    base = mats[(mats.model == "DBP+SBP") & (mats.grid == "full")].reset_index(drop=True)
    ivs = pd.read_table(RES / "stroke_ivs.tsv")
    for t in ("AS", "AIS", "SVS"):
        g = pd.read_table(RES / f"giga_{t}.tsv").drop_duplicates(["chr", "pos", "ea", "oa"])
        # stroke association for the BP/WMH variants
        m = base[["chr", "pos", "ea", "oa"]].reset_index().merge(g, on=["chr", "pos"], how="left", suffixes=("", "_g"))
        m["STR"] = [orient(r.ea, r.oa, r.ea_g, r.oa_g, r.beta) for r in m.itertuples()]
        m = m.dropna(subset=["STR"]).drop_duplicates("index").set_index("index")
        b0 = base.copy()
        b0["STR"], b0["sSTR"] = m.STR.reindex(b0.index), m.se.reindex(b0.index)
        # Re-prune with priority WMH > stroke > BP (r2 < 0.001 within 10 Mb, as in the manuscript).
        s = ivs[ivs.trait == t].copy()
        if s.empty:
            positive_control(t, g, rows_out)
            continue
        bim = bim_lookup(set(zip(b0.chr, b0.pos)) | set(zip(s.chr, s.pos)))
        bb = b0.reset_index().merge(bim[["chr", "pos", "rsid", "idx"]], on=["chr", "pos", "rsid"])
        geno = genotypes(list(bb.idx) + list(s.idx))
        wmh = bb[bb.source == "WMH"]
        s_keep = clump(s.sort_values("p"), geno, prior=wmh)
        bp_keep = clump(bb[bb.source != "WMH"].sort_values(["score"], ascending=False), geno,
                        prior=pd.concat([wmh[["chr", "pos", "idx"]], s_keep[["chr", "pos", "idx"]]]))
        b0 = b0.loc[list(wmh["index"]) + list(bp_keep["index"])]
        s = s_keep.copy()
        print(t, "stroke kept", len(s), "BP kept", len(bp_keep), "of", (bb.source != "WMH").sum(), flush=True)
        for bp in ("DBP", "SBP"):
            e = pd.read_table(RES / f"evangelou_{bp}_strokeivs.tsv").drop_duplicates(["chr", "pos", "ea", "oa"])
            mm = s[["chr", "pos", "ea", "oa"]].reset_index().merge(e, on=["chr", "pos"], how="left", suffixes=("", "_e"))
            mm[bp] = [orient(r.ea, r.oa, r.ea_e, r.oa_e, r.beta) for r in mm.itertuples()]
            mm = mm.dropna(subset=[bp]).drop_duplicates("index").set_index("index")
            s[bp], s["s" + bp] = mm[bp].reindex(s.index), mm.se.reindex(s.index)
        s["STR"], s["sSTR"] = s.beta, s.se
        s["source"] = "STR_" + t
        cols = ["chr", "pos", "chrom", "position", "ea", "oa", "source", "DBP", "sDBP", "SBP", "sSBP", "WMH", "sWMH", "STR", "sSTR"]
        full = pd.concat([b0[cols], s[cols]], ignore_index=True).dropna()
        for rel in ("R12", "R13"):
            for names, label in [(["DBP", "SBP", "WMH"], "no stroke"), (["DBP", "SBP", "WMH", "STR"], f"+ {t}"), (["WMH", "STR"], f"WMH + {t} only")]:
                d = full if "STR" in names else full[full.source != "STR_" + t]
                if names == ["WMH", "STR"]:
                    d = full[full.source.isin(["WMH", "STR_" + t])]
                d = d.reset_index(drop=True)
                y, sy = outcome(d, rel, "VaD")
                ok = np.isfinite(y)
                d, y, sy = d[ok].reset_index(drop=True), y[ok], sy[ok]
                x = d[names].to_numpy(); sx = d[["s" + n for n in names]].to_numpy(); ch = d.chr.to_numpy()
                corr = corrmat(names)
                fs = condf(x, sx, corr)
                try:
                    th = mv(x, sx, y, sy, ch, corr)
                except Exception as err:
                    print("fail", t, rel, label, err); continue
                for j, nm in enumerate(names):
                    row = dict(analysis="A_stroke_mvmr", release=rel, outcome="VaD", stroke=t, model=label, exposure=nm,
                               n=len(d), n_str=int((d.source == "STR_" + t).sum()), F=fs[j])
                    ci(row, "OR", th[0, j], th[1:, j])
                    rows_out.append(row)
        positive_control(t, g, rows_out)


def positive_control(t, g, rows_out):
        # positive control: WMH -> stroke (16 WMH variants, GIGASTROKE)
        al = pd.read_table(MV / "aligned.tsv")
        wa = al[al.source == "WMH"].reset_index(drop=True)
        m = wa[["chr", "pos", "ea", "oa"]].reset_index().merge(g, on=["chr", "pos"], how="left", suffixes=("", "_g"))
        m["y"] = [orient(r.ea, r.oa, r.ea_g, r.oa_g, r.beta) for r in m.itertuples()]
        m = m.dropna(subset=["y"]).drop_duplicates("index")
        b, se, _ = ivw(wa.WMH.to_numpy()[m["index"]], m.y.to_numpy(), m.se.to_numpy(), wa.chr.to_numpy()[m["index"]])
        rows_out.append(dict(analysis="A_positive_control", outcome=f"GIGASTROKE {t}", exposure="WMH", n=len(m),
                             OR=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se)))
        print("A", t, flush=True)


if __name__ == "__main__":
    rows = []
    stroke_models(rows)
    specificity(rows)
    out = pd.DataFrame(rows)
    out.to_csv(RES / "AB_results.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out[[c for c in ["analysis", "release", "outcome", "stroke", "model", "exposure", "n", "n_str", "F", "OR", "OR_lo", "OR_hi", "OR_p", "lo", "hi", "p"] if c in out]].round(4).to_string(index=False))
