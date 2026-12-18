"""F: second-step replication with an alternative WMH GWAS (GCST90566691).
H: first step with a UK Biobank-free BP GWAS (GERA), i.e. no exposure-sample overlap.
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261215_bp_wmh_mvmr")
from scipy.stats import norm, t as tdist
from common import *
from analyse import coefficients, condf, ci
from AB_analysis import outcome, ivw, mv, corrmat

MV = HIST / "20261215_bp_wmh_mvmr/results"
TAB = pd.read_table(HIST / "20261112_claude_if_checks/results/lookup_harmonized.tsv")
rows = []


def align(target, src, cols=("beta", "se")):
    """Align src[ea,oa,beta,se] (keyed on chrom/position) to target[ea,oa]."""
    m = target[["chrom", "position", "ea", "oa"]].reset_index().merge(src, on=["chrom", "position"], how="left", suffixes=("", "_s"))
    m["b"] = [orient(r.ea, r.oa, r.ea_s, r.oa_s, r.beta) for r in m.itertuples()]
    m = m.dropna(subset=["b"]).drop_duplicates("index").set_index("index")
    return m.b.reindex(target.index).to_numpy(), m.se.reindex(target.index).to_numpy()


def fg_any(rows_, rel):
    """FinnGen VaD lookups from the A1 and FH extractions combined."""
    a = pd.read_table(RES / f"fg_{rel}_VaD.tsv")
    b = pd.read_table(RES / f"fg_{rel}_VaD_fh.tsv")
    pd.concat([a, b]).drop_duplicates().to_csv(RES / f"fg_{rel}_VaDall.tsv", sep="\t", index=False)
    return outcome(rows_, rel, "VaDall")


def univariable(x, y, sy, ch):
    """IVW (multiplicative RE), weighted median, MR-Egger."""
    b, se, reps = ivw(x, y, sy, ch)
    out = {"IVW": (b, se)}
    ratio, rse = y / x, sy / np.abs(x)
    w = rse ** -2
    o = np.argsort(ratio); r, ww = ratio[o], w[o] / w.sum()
    cum = np.cumsum(ww) - ww / 2
    wm = np.interp(0.5, cum, r)
    boot = []
    rng = np.random.default_rng(1)
    for _ in range(2000):
        rb = (y + rng.normal(0, sy)) / x
        ob = np.argsort(rb); cb = np.cumsum(w[ob] / w.sum()) - w[ob] / w.sum() / 2
        boot.append(np.interp(0.5, cb, rb[ob]))
    out["Weighted median"] = (wm, np.std(boot))
    s = np.sign(x); xe, ye = np.abs(x), y * s
    X = np.column_stack([np.ones_like(xe), xe]); W = np.diag(sy ** -2)
    beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ ye)
    res = ye - X @ beta
    phi = max(1, (res ** 2 / sy ** 2).sum() / (len(x) - 2))
    cov = np.linalg.inv(X.T @ W @ X) * phi
    out["MR-Egger"] = (beta[1], np.sqrt(cov[1, 1]))
    out["Egger intercept"] = (beta[0], np.sqrt(cov[0, 0]))
    return out, reps


def add(analysis, label, rel, est, se, n, lin=False, note=""):
    f = (lambda v: v) if lin else np.exp
    rows.append(dict(analysis=analysis, estimate=label, release=rel, n=n, OR=f(est), lo=f(est - 1.96 * se), hi=f(est + 1.96 * se),
                     p=2 * norm.sf(abs(est / se)), note=note))


def part_f():
    inst = pd.read_table(RES / "wmh2_ivs.tsv")
    w2 = pd.read_table(RES / "wmh2_rows.tsv")
    w1 = pd.read_table(RES / "wmh1_newrows.tsv")
    inst["chrom"], inst["position"] = inst.chrom.astype(int), inst.position.astype(int)
    # scale: Koohi beta vs WMH2 beta at WMH2 instruments
    kb, ks = align(inst, w1)
    ok = np.isfinite(kb)
    slope = (kb[ok] * inst.beta[ok] / ks[ok] ** 2).sum() / (inst.beta[ok] ** 2 / ks[ok] ** 2).sum()
    rows.append(dict(analysis="F_scale", estimate="Koohi beta / WMH2 beta at WMH2 instruments", n=int(ok.sum()), OR=slope,
                     note=f"corr={np.corrcoef(kb[ok], inst.beta[ok])[0, 1]:.3f}"))
    # marginal WMH2 -> VaD
    for rel in ("R12", "R13"):
        y, sy = fg_any(inst, rel)
        ok = np.isfinite(y)
        res, _ = univariable(inst.beta.to_numpy()[ok], y[ok], sy[ok], inst.chr.to_numpy()[ok])
        for k, (b, se) in res.items():
            add("F_marginal_WMH2", k, rel, b, se, int(ok.sum()), lin=k == "Egger intercept")
    # BP-adjusted MVMR with WMH2 instruments + manuscript BP variants
    mats = pd.read_table(MV / "matrices.tsv")
    for model in ("DBP", "SBP", "DBP+SBP"):
        bp = model.split("+")
        base = mats[(mats.model == model) & (mats.grid == "full") & (mats.source != "WMH")].reset_index(drop=True)
        bim = bim_lookup(set(zip(base.chr, base.pos)))
        bb = base.merge(bim[["chr", "pos", "rsid", "idx"]], on=["chr", "pos", "rsid"])
        geno = genotypes(list(bb.idx) + list(inst.idx))
        keep = clump(bb.sort_values("score", ascending=False), geno, prior=inst)
        bpr = keep.copy()
        bpr["WMH2"], bpr["sWMH2"] = align(bpr, w2)
        iv = inst.copy()
        iv["WMH2"], iv["sWMH2"] = iv.beta, iv.se
        for t in bp:
            e = pd.read_table(RES / f"evangelou_{t}_wmh2ivs.tsv").drop_duplicates(["chr", "pos", "ea", "oa"])
            m = iv[["chr", "pos", "ea", "oa"]].reset_index().merge(e, on=["chr", "pos"], how="left", suffixes=("", "_e"))
            m["v"] = [orient(r.ea, r.oa, r.ea_e, r.oa_e, r.beta) for r in m.itertuples()]
            m = m.dropna(subset=["v"]).drop_duplicates("index").set_index("index")
            iv[t], iv["s" + t] = m.v.reindex(iv.index), m.se.reindex(iv.index)
        names = bp + ["WMH2"]
        cols = ["chr", "pos", "chrom", "position", "ea", "oa"] + names + ["s" + n for n in names]
        d = pd.concat([iv[cols], bpr[cols]], ignore_index=True).dropna().reset_index(drop=True)
        # first step a2: BP -> WMH2 with the manuscript first-step sets
        a_reps = {}
        for t in bp:
            fs = TAB[(TAB.source == "WMH") & (TAB.role == "first_step") & (TAB.exposure == t)].rename(columns={"effect": "ea", "other": "oa"}).reset_index(drop=True)
            yb, sb = align(fs, w2)
            ok = np.isfinite(yb)
            _, _, a_reps[t] = ivw(fs.bx.to_numpy()[ok] / 10, yb[ok], sb[ok], fs.chrom.to_numpy()[ok])
            b, se, _ = ivw(fs.bx.to_numpy()[ok] / 10, yb[ok], sb[ok], fs.chrom.to_numpy()[ok])
            if model != "DBP+SBP":
                add("F_first_step", f"{t} -> WMH2 per 10 mmHg", "", b, se, int(ok.sum()), lin=True)
        for rel in ("R12", "R13"):
            y, sy = fg_any(d, rel)
            ok = np.isfinite(y)
            dd, y, sy = d[ok].reset_index(drop=True), y[ok], sy[ok]
            x = dd[names].to_numpy(); sx = dd[["s" + n for n in names]].to_numpy(); ch = dd.chr.to_numpy()
            fs_ = condf(x, sx, corrmat(names))
            th = mv(x, sx, y, sy, ch, corrmat(names))
            row = dict(analysis="F_adjusted_WMH2", estimate=f"WMH2 | {model}", release=rel, n=len(dd), F_WMH2=fs_[-1])
            ci(row, "OR", th[0, -1], th[1:, -1]); rows.append(row)
            if len(bp) == 1:
                t = bp[0]
                row = dict(analysis="F_indirect_single", estimate=t, release=rel, n=len(dd))
                ci(row, "OR", a_reps[t][0] * th[0, -1], a_reps[t][1:] * th[1:, -1]); rows.append(row)
        print("F", model, flush=True)


def part_h():
    w1 = pd.read_table(RES / "wmh1_newrows.tsv")
    adj = pd.read_table(MV / "adjusted.tsv")
    for t in ("DBP", "SBP"):
        g = pd.read_table(RES / f"gera_{t}_ivs.tsv")
        g = g[~(g.ea + g.oa).isin(PAL)].copy()
        # units: GERA vs Evangelou (per 10 mmHg) at GERA instruments
        e = pd.read_table(RES / f"evangelou_{t}_wmh2ivs.tsv").drop_duplicates(["chr", "pos", "ea", "oa"])
        m = g[["chr", "pos", "ea", "oa"]].reset_index().merge(e, on=["chr", "pos"], how="left", suffixes=("", "_e"))
        m["v"] = [orient(r.ea, r.oa, r.ea_e, r.oa_e, r.beta) for r in m.itertuples()]
        m = m.dropna(subset=["v"]).drop_duplicates("index")
        gb = g.loc[m["index"], "beta"].to_numpy()
        slope = (gb * m.v * 10).sum() / (m.v * 10).pow(2).sum()
        rows.append(dict(analysis="H_units", estimate=f"GERA {t} beta / Evangelou beta (mmHg)", n=len(m), OR=slope,
                         note=f"corr={np.corrcoef(gb, m.v)[0, 1]:.3f}"))
        # WMH (Koohi) by rsID, exact alleles
        wm = g[["rsid", "ea", "oa"]].reset_index().merge(w1, left_on="rsid", right_on="rsid", how="left", suffixes=("", "_w"))
        alt = g[["rsid", "ea", "oa"]].reset_index().merge(w1, left_on="rsid", right_on="rs_id", how="left", suffixes=("", "_w"))
        wm = pd.concat([wm, alt.drop(columns=["rsid_w"], errors="ignore")])
        wm["y"] = [orient(r.ea, r.oa, r.ea_w, r.oa_w, r.beta) for r in wm.itertuples()]
        wm = wm.dropna(subset=["y"]).drop_duplicates("index").set_index("index")
        g["WMH"], g["sWMH"] = wm.y.reindex(g.index), wm.se.reindex(g.index)
        g["chrom"], g["position"] = wm.chrom.reindex(g.index), wm.position.reindex(g.index)
        g = g.dropna(subset=["WMH"]).reset_index(drop=True)
        x = g.beta.to_numpy() / 10  # GERA reported in mmHg; per 10 mmHg
        res, reps = univariable(x, g.WMH.to_numpy(), g.sWMH.to_numpy(), g.chr.to_numpy())
        for k, (b, se) in res.items():
            add("H_first_step_GERA", f"{t} -> WMH ({k})", "", b, se, len(g), lin=True)
        a, ase = res["IVW"]
        for rel in ("R12", "R13"):
            r = adj[(adj.model == t) & (adj.release == rel) & (adj.grid == "full")].iloc[0]
            b, bse = np.log(r.WMH_OR), r.WMH_OR_se
            est = a * b
            se = np.sqrt(a ** 2 * bse ** 2 + b ** 2 * ase ** 2)
            add("H_indirect_GERA_a", f"{t} (GERA a x manuscript BP-adjusted b)", rel, est, se, len(g))
            # total effect of GERA-instrumented BP on VaD in FinnGen
            gg = g.dropna(subset=["chrom"]).copy()
            gg["chrom"], gg["position"] = gg.chrom.astype(int), gg.position.astype(int)
            gg = gg.reset_index(drop=True)
            y, sy = fg_any(gg, rel)
            ok = np.isfinite(y)
            bt, st, _ = ivw(gg.beta.to_numpy()[ok] / 10, y[ok], sy[ok], gg.chr.to_numpy()[ok])
            add("H_total_GERA", f"{t} -> VaD", rel, bt, st, int(ok.sum()))
        print("H", t, flush=True)


if __name__ == "__main__":
    part_f()
    part_h()
    out = pd.DataFrame(rows)
    out.to_csv(RES / "FH_results.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))
