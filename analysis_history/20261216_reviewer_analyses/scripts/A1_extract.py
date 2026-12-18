"""Stroke instruments (GIGASTROKE EUR) and FinnGen lookups for analyses A and B.

Output
  results/stroke_ivs.tsv     clumped stroke instruments per stroke trait
  results/lookup_all.tsv     every needed variant x source, aligned to its effect allele
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
from concurrent.futures import ProcessPoolExecutor
from common import *

MV = HIST / "20261215_bp_wmh_mvmr/results"


def main():
    al = pd.read_table(MV / "aligned.tsv")  # hg19 chr/pos, GRCh38 chrom/position, ea/oa
    hz = pd.read_table(HIST / "20261112_claude_if_checks/results/lookup_harmonized.tsv")
    hz = hz[hz.source == "R13"][["exposure", "role", "chrom", "position", "effect", "other", "bx", "bxse"]]
    base = al.drop_duplicates(["chr", "pos"])
    keys19 = set(zip(base.chr, base.pos))
    with ProcessPoolExecutor(3) as pool:
        jobs = {t: pool.submit(read_gigastroke, p, keys19, 5e-8) for t, p in STROKE.items()}
        giga = {t: j.result() for t, j in jobs.items()}
    # Candidate stroke instruments: genome-wide significant, outside APOE, in the LD panel.
    cand = []
    for t, g in giga.items():
        s = g[(g.p < 5e-8) & ~((g.chr == APOE[0]) & g.pos.between(APOE[1], APOE[2]))].copy()
        s["trait"] = t
        cand.append(s)
    cand = pd.concat(cand)
    bim = bim_lookup(set(zip(cand.chr, cand.pos)) | keys19)
    m = cand.merge(bim, on=["chr", "pos"])
    m = m[((m.ea == m.a1) & (m.oa == m.a2)) | ((m.ea == m.a2) & (m.oa == m.a1))]
    m = m[~(m.ea + m.oa).isin(PAL)]  # avoid palindromes for new stroke instruments
    base_b = base.merge(bim, on=["chr", "pos"])
    base_b = base_b[base_b.rsid_x == base_b.rsid_y].rename(columns={"rsid_x": "rsid"})
    geno = genotypes(list(m.idx) + list(base_b.idx))
    ivs = []
    for t in STROKE:
        s = m[m.trait == t].sort_values("p")
        own = clump(s, geno)  # trait-specific instrument set
        own = own.assign(set="own")
        joint = clump(own, geno, prior=base_b)  # those independent of the WMH/BP variants
        own.loc[own.idx.isin(joint.idx), "set"] = "own+joint"
        ivs.append(own)
        print(t, "candidates", len(s), "clumped", len(own), "independent of BP/WMH set", len(joint), flush=True)
    ivs = pd.concat(ivs)
    # GRCh38 positions via rsID in the WMH GWAS file, then check alleles.
    w = read_wmh(rsids=set(ivs.rsid))
    w["key"] = np.where(w.rsid.isin(set(ivs.rsid)), w.rsid, w.rs_id)
    w = w[w.key.isin(set(ivs.rsid))]
    w["ok"] = True
    ivs = ivs.merge(w[["key", "chrom", "position", "ea", "oa", "beta", "se"]].rename(
        columns={"key": "rsid", "ea": "w_ea", "oa": "w_oa", "beta": "w_beta", "se": "w_se"}), on="rsid", how="left")
    ivs["WMH"] = [orient(r.ea, r.oa, r.w_ea, r.w_oa, r.w_beta) for r in ivs.itertuples()]
    ivs = ivs[ivs.WMH.notna()].drop_duplicates(["trait", "rsid"])
    ivs["sWMH"] = ivs.w_se
    ivs.to_csv(RES / "stroke_ivs.tsv", sep="\t", index=False)

    # Union of variants needing lookups: existing aligned set, single-trait sets, stroke instruments.
    keys38 = set(zip(al.chrom, al.position)) | set(zip(hz.chrom, hz.position)) | set(zip(ivs.chrom.astype(int), ivs.position.astype(int)))
    with ProcessPoolExecutor(6) as pool:
        jobs = {k: pool.submit(read_finngen, p, keys38) for k, p in FINNGEN.items()}
        fg = {k: j.result() for k, j in jobs.items()}
    for (rel, ep), d in fg.items():
        d.assign(release=rel, endpoint=ep).to_csv(RES / f"fg_{rel}_{ep}.tsv", sep="\t", index=False)
    # Stroke and BP associations for the new stroke instruments (hg19).
    k19 = set(zip(ivs.chr, ivs.pos))
    for t, g in giga.items():
        extra = read_gigastroke(STROKE[t], k19)
        pd.concat([g, extra]).drop_duplicates().to_csv(RES / f"giga_{t}.tsv", sep="\t", index=False)
    for t in ("DBP", "SBP"):
        read_evangelou(t, k19).to_csv(RES / f"evangelou_{t}_strokeivs.tsv", sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
