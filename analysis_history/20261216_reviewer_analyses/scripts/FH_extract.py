"""F and H: instruments from an alternative WMH GWAS (GCST90566691) and from a
UK Biobank-free BP GWAS (GERA; GCST007098 DBP, GCST007095 SBP), plus lookups.

GERA files report beta and P but no SE; SE is recovered as |beta|/z(P).
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import norm
from common import *

EXT = DATA / "GWAS/external_20261216"
WMH2 = EXT / "wmh_GCST90566691/GCST90566691.h.tsv.gz"
GERA = {"DBP": EXT / "gera_dbp/gera-dbp.tsv.gz", "SBP": EXT / "gera_sbp/gera-sbp.tsv.gz"}
MV = HIST / "20261215_bp_wmh_mvmr/results"


def read_gera(path, pmax=5e-8, rsids=None):
    rs = set(rsids or [])
    out = []
    with gzip.open(path, "rt") as f:
        f.readline()
        for line in f:
            x = line.rstrip("\n").split("\t")
            try:
                p = float(x[9])
            except ValueError:
                continue
            if p < pmax or x[0] in rs:
                a1, a2, ea = x[3].upper(), x[4].upper(), x[5].upper()
                oa = a2 if ea == a1 else a1
                b = float(x[8])
                z = norm.isf(max(p, 1e-300) / 2)
                out.append((x[0], int(x[1]), int(x[2]), ea, oa, float(x[6]), int(x[7]), b, abs(b) / z if z > 0 else np.nan, p))
    return pd.DataFrame(out, columns=["rsid", "chr", "pos", "ea", "oa", "eaf", "n", "beta", "se", "p"])


def read_wmh2(keys, pmax=5e-8):
    want = {f"{c}\t{p}\t".encode() for c, p in keys}
    out = []
    with gzip.open(WMH2, "rb") as f:
        hdr = f.readline().decode().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            i = line.find(b"\t", line.find(b"\t") + 1)
            hit = line[:i + 1] in want
            if not hit:
                try:
                    hit = float(line.split(b"\t")[ix["p_value"]]) < pmax
                except ValueError:
                    hit = False
            if hit:
                x = line.decode().rstrip("\n").split("\t")
                g = lambda k: x[ix[k]] if k in ix else "NA"
                try:
                    out.append((x[ix["chromosome"]], int(x[ix["base_pair_location"]]), g("effect_allele").upper(), g("other_allele").upper(),
                                float(g("beta")), float(g("standard_error")), float(g("effect_allele_frequency")) if g("effect_allele_frequency") not in ("NA", "") else np.nan,
                                float(g("p_value")), g("rsid") if "rsid" in ix else g("rs_id"), g("rs_id")))
                except ValueError:
                    pass
    d = pd.DataFrame(out, columns=["chrom", "position", "ea", "oa", "beta", "se", "eaf", "p", "rsid", "rs_id"])
    d["chrom"] = pd.to_numeric(d.chrom.replace({"X": "23"}), errors="coerce")
    return d, hdr


def bim_by_rsid(rsids):
    want = set(rsids)
    rows = []
    with (DATA / "ld_ref/EUR.bim").open() as f:
        for i, line in enumerate(f):
            c, name, _, p, a1, a2 = line.split()
            if name in want:
                rows.append((int(c), int(p), name, a1, a2, i))
    return pd.DataFrame(rows, columns=["chr", "pos", "rsid", "a1", "a2", "idx"])


def select(d, key19):
    """d has rsid/ea/oa/p; returns clumped instruments with hg19 chr,pos,idx (outside APOE)."""
    b = bim_by_rsid(d.rsid) if key19 is None else bim_lookup(set(zip(d.chr, d.pos)))
    m = d.merge(b, on=["rsid"] if key19 is None else ["chr", "pos"], suffixes=("", "_b"))
    m = m[((m.ea == m.a1) & (m.oa == m.a2)) | ((m.ea == m.a2) & (m.oa == m.a1))]
    if key19 is None and "chr_b" in m:
        m["chr"], m["pos"] = m.chr_b, m.pos_b
    m = m[~((m.chr == APOE[0]) & m.pos.between(APOE[1], APOE[2]))]
    m = m.sort_values("p").drop_duplicates(["chr", "pos"])
    geno = genotypes(m.idx)
    return clump(m, geno), geno


def main():
    al = pd.read_table(MV / "aligned.tsv")
    hz = pd.read_table(HIST / "20261112_claude_if_checks/results/lookup_harmonized.tsv")
    fs = hz[(hz.source == "WMH") & (hz.role == "first_step")]
    keys38 = set(zip(al.chrom, al.position)) | set(zip(fs.chrom, fs.position))
    cached = (RES / "wmh2_rows.tsv").exists() and all((RES / f"gera_{t}_top.tsv").exists() for t in GERA)
    if cached:
        w2 = pd.read_table(RES / "wmh2_rows.tsv")
        gera = {t: pd.read_table(RES / f"gera_{t}_top.tsv") for t in GERA}
    else:
        with ProcessPoolExecutor(3) as pool:
            jw = pool.submit(read_wmh2, keys38)
            jg = {t: pool.submit(read_gera, p) for t, p in GERA.items()}
            w2, hdr = jw.result()
            gera = {t: j.result() for t, j in jg.items()}
        print("WMH2 columns", hdr, flush=True)
        w2.to_csv(RES / "wmh2_rows.tsv", sep="\t", index=False)
        for t, g in gera.items():
            g.to_csv(RES / f"gera_{t}_top.tsv", sep="\t", index=False)
    # F: WMH2 instruments
    top = w2[w2.p < 5e-8].copy()
    # The harmonised file carries a current rsID and the submitted rsID; the panel may use either.
    alt = top.copy(); alt["rsid"] = top.rs_id if "rs_id" in top else top.rsid
    top = pd.concat([top, alt]).dropna(subset=["rsid"]).drop_duplicates(["chrom", "position", "ea", "oa", "rsid"])
    inst, _ = select(top, None)
    inst = inst.drop(columns=[c for c in inst.columns if c.endswith("_b")])
    inst.to_csv(RES / "wmh2_ivs.tsv", sep="\t", index=False)
    print("WMH2 instruments", len(inst), flush=True)
    # H: GERA instruments
    for t, g in gera.items():
        iv, _ = select(g, True)
        iv.to_csv(RES / f"gera_{t}_ivs.tsv", sep="\t", index=False)
        print("GERA", t, "instruments", len(iv), flush=True)
    # Lookups for new instruments: Koohi WMH (by rsID), Evangelou BP (hg19), GERA at Evangelou instruments (rsID)
    newrs = set(inst.rsid) | set().union(*[set(pd.read_table(RES / f"gera_{t}_ivs.tsv").rsid) for t in GERA])
    w1 = read_wmh(rsids=newrs)
    w1.to_csv(RES / "wmh1_newrows.tsv", sep="\t", index=False)
    k19 = set(zip(inst.chr, inst.pos))
    for t in GERA:
        gi = pd.read_table(RES / f"gera_{t}_ivs.tsv")
        k19 |= set(zip(gi.chr, gi.pos))
    for t in ("DBP", "SBP"):
        read_evangelou(t, k19).to_csv(RES / f"evangelou_{t}_wmh2ivs.tsv", sep="\t", index=False)
    # FinnGen VaD at the new instruments (GRCh38 via the Koohi file / WMH2 file positions)
    pos38 = set(zip(inst.chrom.astype(int), inst.position.astype(int))) | set(zip(w1.chrom.dropna().astype(int), w1.position.astype(int)))
    pd.DataFrame(sorted(pos38), columns=["chrom", "position"]).to_csv(RES / "fh_keys38.tsv", sep="\t", index=False)
    with ProcessPoolExecutor(2) as pool:
        jobs = {rel: pool.submit(read_finngen, FINNGEN[(rel, "VaD")], pos38) for rel in ("R12", "R13")}
        for rel, j in jobs.items():
            j.result().to_csv(RES / f"fg_{rel}_VaD_fh.tsv", sep="\t", index=False)
    print("done", flush=True)


if __name__ == "__main__":
    main()
